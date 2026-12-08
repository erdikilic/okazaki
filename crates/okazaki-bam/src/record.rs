//! Borrowed ([`RecordRef`]) and owned ([`Record`]) BAM v1 alignment records.
//!
//! Both types store the binary record exactly as it appears in a BAM file, without the leading
//! 4-byte `block_size`. Field accessors decode values on demand from those bytes.

use std::{fmt, io};

use okazaki_sam::{
    self as sam, AuxIter, AuxValue, CigarKind, CigarOp, Flags, FormatSam, Header, Tag,
    format_aux_text,
};

use crate::simd;

/// Converts a lookup key into a [`Tag`].
pub(crate) fn lookup_tag(key: impl sam::AsTag) -> io::Result<Tag> {
    key.to_tag().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "aux tag key must be exactly 2 bytes",
        )
    })
}

/// Converts a key for a tag to be written into a [`Tag`] matching `[A-Za-z][A-Za-z0-9]`.
pub(crate) fn write_tag(key: impl sam::AsTag) -> io::Result<Tag> {
    let tag = lookup_tag(key)?;
    if tag.is_valid() {
        Ok(tag)
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("aux tag {tag:?} does not match [A-Za-z][A-Za-z0-9]"),
        ))
    }
}

/// Returns the error for a present value of auxiliary `tag` that does not convert to `T`.
fn type_mismatch<T>(tag: Tag, type_code: u8) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "aux tag {tag} has type {}, which does not convert to {}",
            char::from(type_code),
            std::any::type_name::<T>()
        ),
    )
}

/// Defines named accessors that call `tag` with a [`Tag`] constant.
macro_rules! tag_accessors {
    ($($(#[$doc:meta])* $name:ident -> $ty:ty = $tag:ident;)+) => {
        $(
            $(#[$doc])*
            ///
            /// # Errors
            ///
            /// As for [`tag`](Self::tag).
            #[inline]
            pub fn $name(&self) -> io::Result<Option<$ty>> {
                self.tag(Tag::$tag)
            }
        )+
    };
}

/// BAM record core header length in bytes (SAMv1 section 4.2).
pub const FIXED_HEADER_LEN: usize = 32;

/// Canonical BAM bin for an unmapped record with `pos = -1` (`reg2bin(-1, 0)`).
pub const UNMAPPED_BIN: u16 = 4680;

/// Computes the BAI index bin for 0-based half-open interval `[beg, end)` (SAMv1 section 5.3).
/// For an unmapped record at `pos = -1`, pass `reg2bin(-1, 0)` (= `4680`).
///
/// The result is a valid BAI bin only when `end <= 2^29`; beyond that the bin ID is truncated
/// to 16 bits (as htslib and noodles do for the record `bin` field) and must not be used to
/// build a BAI index.
#[inline]
pub fn reg2bin(beg: i32, end: i32) -> u16 {
    if beg < 0 {
        return UNMAPPED_BIN;
    }
    let beg = beg as u32;
    let end = if end <= beg as i32 {
        beg
    } else {
        (end as u32) - 1
    };
    let bin = if (beg >> 14) == (end >> 14) {
        4681 + (beg >> 14)
    } else if (beg >> 17) == (end >> 17) {
        585 + (beg >> 17)
    } else if (beg >> 20) == (end >> 20) {
        73 + (beg >> 20)
    } else if (beg >> 23) == (end >> 23) {
        9 + (beg >> 23)
    } else if (beg >> 26) == (end >> 26) {
        1 + (beg >> 26)
    } else {
        0
    };
    bin as u16
}

/// Validates that `raw` contains a structurally complete BAM record (32-byte core header,
/// read name, CIGAR, 4-bit SEQ, QUAL fit within `raw.len()`).
#[inline]
pub(crate) fn validate_record_bytes(raw: &[u8]) -> io::Result<()> {
    match record_layout_error(raw) {
        None => Ok(()),
        Some(msg) => Err(io::Error::new(io::ErrorKind::InvalidData, msg)),
    }
}

/// Returns the [`io::ErrorKind::InvalidData`] message [`validate_record_bytes`] reports for
/// `raw`, or `None` if `raw` passes, without allocating.
#[inline]
pub(crate) fn record_layout_error(raw: &[u8]) -> Option<&'static str> {
    if raw.len() < FIXED_HEADER_LEN {
        return Some("truncated BAM record (< 32 bytes)");
    }
    let l_read_name = usize::from(raw[8]);
    if l_read_name == 0 {
        return Some("BAM record has l_read_name == 0");
    }
    let n_cigar_op = usize::from(u16::from_le_bytes([raw[12], raw[13]]));
    let l_seq = u32::from_le_bytes([raw[16], raw[17], raw[18], raw[19]]) as usize;

    let Some(min_end) = FIXED_HEADER_LEN
        .checked_add(l_read_name)
        .and_then(|n| n.checked_add(n_cigar_op * 4))
        .and_then(|n| n.checked_add(l_seq.div_ceil(2)))
        .and_then(|n| n.checked_add(l_seq))
    else {
        return Some("BAM record section overflow");
    };

    if raw.len() < min_end {
        return Some("truncated BAM record payload");
    }
    None
}

/// Resolved CIGAR operations of a BAM record (either inline or from `CG:B:I` long CIGAR).
#[derive(Debug, Clone, Copy)]
pub struct CigarOps<'a> {
    raw_u32_le: &'a [u8],
}

impl<'a> CigarOps<'a> {
    /// Number of CIGAR operations.
    #[inline]
    pub fn len(&self) -> usize {
        self.raw_u32_le.len() / 4
    }

    /// Returns `true` if there are no CIGAR operations.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.raw_u32_le.is_empty()
    }

    /// Raw packed little-endian `u32` CIGAR bytes.
    #[inline]
    pub fn as_bytes(&self) -> &'a [u8] {
        self.raw_u32_le
    }

    /// Iterates over decoded [`CigarOp`] values; an item is `Err` if its operation code is
    /// invalid.
    #[inline]
    pub fn iter(&self) -> impl ExactSizeIterator<Item = io::Result<CigarOp>> + 'a {
        self.raw_u32_le
            .as_chunks::<4>()
            .0
            .iter()
            .map(|&c| CigarOp::from_bam_u32(u32::from_le_bytes(c)))
    }

    /// Computes `(reference_span, query_len)` of this CIGAR.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if an operation has an invalid operation code or
    /// either accumulated length overflows `usize`.
    pub fn lengths(&self) -> io::Result<(usize, usize)> {
        // Bitmasks indexed by 4-bit BAM CIGAR op code (0..=8):
        //   reference-consuming: M(0), D(2), N(3), =(7), X(8) -> 0x18d
        //   query-consuming:     M(0), I(1), S(4), =(7), X(8) -> 0x193
        const REF_MASK: u32 = 0x18d;
        const QUERY_MASK: u32 = 0x193;

        let mut ref_span = 0u64;
        let mut query_len = 0u64;
        for &chunk in self.raw_u32_le.as_chunks::<4>().0 {
            let word = u32::from_le_bytes(chunk);
            let op = word & 0x0f;
            if op > 8 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid BAM CIGAR op code {op}"),
                ));
            }
            let len = u64::from(word >> 4);
            ref_span += len * u64::from((REF_MASK >> op) & 1);
            query_len += len * u64::from((QUERY_MASK >> op) & 1);
        }
        let ref_span = usize::try_from(ref_span).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "CIGAR reference span overflow")
        })?;
        let query_len = usize::try_from(query_len).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "CIGAR query length overflow")
        })?;
        Ok((ref_span, query_len))
    }
}

/// Borrowed view of a validated BAM v1 record (without its 4-byte `block_size` prefix).
///
/// Validation guarantees that the 32-byte core header, read name, CIGAR, SEQ and QUAL sections fit
/// in the byte slice, so the accessors for those sections do not fail. Auxiliary data and CIGAR
/// operation codes are checked only when decoded.
#[derive(Clone, Copy, PartialEq, Eq)]
pub struct RecordRef<'a> {
    raw: &'a [u8],
}

impl<'a> RecordRef<'a> {
    tag_accessors! {
        // --- PacBio ---
        /// PacBio predicted read accuracy (`rq` tag, `0.0..=1.0`).
        pacbio_rq -> f32 = PB_READ_QUAL;
        /// PacBio number of subread passes (`np` tag).
        pacbio_np -> i32 = PB_NUM_PASSES;
        /// PacBio average effective coverage (`ec` tag).
        pacbio_ec -> f32 = PB_EFFECTIVE_COVERAGE;
        /// PacBio ZMW hole number (`zm` tag).
        pacbio_zm -> i32 = PB_ZMW;
        /// PacBio barcode index pair (`bc` tag, `B:S`).
        pacbio_bc -> Vec<u16> = PB_BARCODE;
        /// PacBio barcode quality score (`bq` tag).
        pacbio_bq -> i32 = PB_BARCODE_QUAL;
        /// PacBio channel signal-to-noise ratios (`sn` tag, `B:f`).
        pacbio_sn -> Vec<f32> = PB_SNR;
        // --- ONT (Dorado / Guppy) ---
        /// ONT mean read Q-score (`qs` tag). PacBio stores a coordinate in `qs`; see
        /// [`Tag::ONT_MEAN_QSCORE`].
        ont_qs -> f32 = ONT_MEAN_QSCORE;
        /// ONT read duration in seconds (`du` tag).
        ont_du -> f32 = ONT_DURATION;
        /// ONT sequencing channel (`ch` tag).
        ont_ch -> i32 = ONT_CHANNEL;
        /// ONT read start timestamp (`st` tag).
        ont_st -> &'a str = ONT_START_TIME;
        /// ONT parent read ID (`pi` tag).
        ont_pi -> &'a str = ONT_PARENT_ID;
        /// ONT split offset in raw samples (`sp` tag).
        ont_sp -> i64 = ONT_SPLIT_OFFSET;
        /// ONT trimmed raw signal start samples (`ts` tag).
        ont_ts -> i64 = ONT_TRIM_START;
        /// ONT end of the basecalled signal interval in samples (`ns` tag).
        ont_ns -> i64 = ONT_NUM_SAMPLES;
        /// ONT move table (`mv` tag, `B:c`).
        ont_mv -> Vec<i8> = ONT_MOVE_TABLE;
        /// ONT estimated poly(A) tail length (`pt` tag).
        ont_pt -> i32 = ONT_POLYA_TAIL;
        /// ONT duplex flag (`dx` tag: `1` = duplex, `0` = simplex, `-1` = duplex parent).
        ont_dx -> i8 = ONT_DUPLEX;
        // --- Single-cell and UMI ---
        /// Cell identifier (`CB` tag).
        cell_barcode -> &'a str = CELL_BARCODE;
        /// UMI bases, possibly corrected (`RX` tag).
        umi_bases -> &'a str = UMI_BASES;
        /// Phred+33 qualities of the UMI bases (`QX` tag).
        umi_quality -> &'a str = UMI_QUALITY;
        /// UMI bases as sequenced when `RX` holds corrected bases (`OX` tag).
        original_umi_bases -> &'a str = ORIGINAL_UMI_BASES;
        /// Molecular identifier (`MI` tag).
        molecular_identifier -> &'a str = MOLECULAR_IDENTIFIER;
        /// Corrected UMI written by 10x Genomics Cell Ranger (`UB` tag).
        corrected_umi -> &'a str = CORRECTED_UMI;
    }

    /// Validates `raw` and wraps it as a `RecordRef` without copying.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if `raw` is shorter than the 32-byte core header,
    /// if `l_read_name` is 0, or if the read name, CIGAR, SEQ and QUAL sections do not fit in
    /// `raw`.
    #[inline]
    pub fn from_bytes(raw: &'a [u8]) -> io::Result<Self> {
        validate_record_bytes(raw)?;
        Ok(Self { raw })
    }

    /// Wraps pre-validated BAM record bytes without re-checking lengths.
    #[inline]
    pub(crate) const fn from_bytes_unchecked(raw: &'a [u8]) -> Self {
        Self { raw }
    }

    /// Returns the complete raw BAM record bytes (without the 4-byte `block_size` prefix).
    #[inline]
    pub const fn as_bytes(&self) -> &'a [u8] {
        self.raw
    }

    /// Appends the record to `dst` framed with its 4-byte little-endian `block_size` prefix,
    /// as stored in a BAM file.
    #[inline]
    pub fn write_framed_into(&self, dst: &mut Vec<u8>) {
        dst.extend_from_slice(&(self.raw.len() as u32).to_le_bytes());
        dst.extend_from_slice(self.raw);
    }

    /// Raw 0-based `refID` (`-1` means no reference).
    #[inline]
    pub fn raw_reference_id(&self) -> i32 {
        i32::from_le_bytes([self.raw[0], self.raw[1], self.raw[2], self.raw[3]])
    }

    /// Reference sequence index, or `None` when the stored value is negative (`-1`).
    #[inline]
    pub fn reference_id(&self) -> Option<usize> {
        let id = self.raw_reference_id();
        (id >= 0).then_some(id as usize)
    }

    /// Raw 0-based leftmost coordinate as stored in BAM (`pos`; `-1` means unavailable).
    #[inline]
    pub fn raw_alignment_start(&self) -> i32 {
        i32::from_le_bytes([self.raw[4], self.raw[5], self.raw[6], self.raw[7]])
    }

    /// 0-based leftmost alignment position, or `None` when the stored value is negative.
    #[inline]
    pub(crate) fn zero_based_start(&self) -> Option<u32> {
        let p = self.raw_alignment_start();
        (p >= 0).then_some(p as u32)
    }

    /// 1-based leftmost alignment position (SAM POS), or `None` when the stored value is
    /// negative (`-1`, unavailable).
    #[inline]
    pub fn alignment_start(&self) -> Option<u32> {
        self.zero_based_start().map(|p| p + 1)
    }

    /// Length of the NUL-terminated read name field (`l_read_name`).
    #[inline]
    pub fn l_read_name(&self) -> usize {
        usize::from(self.raw[8])
    }

    /// Raw mapping quality byte (`255` means unavailable).
    #[inline]
    pub fn raw_mapping_quality(&self) -> u8 {
        self.raw[9]
    }

    /// Mapping quality, or `None` when unavailable (`255`).
    #[inline]
    pub fn mapping_quality(&self) -> Option<u8> {
        let m = self.raw[9];
        (m != 255).then_some(m)
    }

    /// Stored BAI bin.
    #[inline]
    pub fn bin(&self) -> u16 {
        u16::from_le_bytes([self.raw[10], self.raw[11]])
    }

    /// Inline CIGAR operation count (`n_cigar_op`).
    #[inline]
    pub fn n_cigar_op(&self) -> u16 {
        u16::from_le_bytes([self.raw[12], self.raw[13]])
    }

    /// Alignment bitflags.
    #[inline]
    pub fn flags(&self) -> Flags {
        Flags::from_bits(u16::from_le_bytes([self.raw[14], self.raw[15]]))
    }

    /// Sequence length in bases (`l_seq`).
    #[inline]
    pub fn sequence_len(&self) -> usize {
        u32::from_le_bytes([self.raw[16], self.raw[17], self.raw[18], self.raw[19]]) as usize
    }

    /// Raw mate reference sequence ID (`next_refID`; `-1` means unavailable).
    #[inline]
    pub fn raw_mate_reference_id(&self) -> i32 {
        i32::from_le_bytes([self.raw[20], self.raw[21], self.raw[22], self.raw[23]])
    }

    /// Mate reference sequence index, or `None` when the stored value is negative (`-1`).
    #[inline]
    pub fn mate_reference_id(&self) -> Option<usize> {
        let id = self.raw_mate_reference_id();
        (id >= 0).then_some(id as usize)
    }

    /// Raw 0-based mate leftmost coordinate as stored in BAM (`next_pos`; `-1` means
    /// unavailable).
    #[inline]
    pub fn raw_mate_alignment_start(&self) -> i32 {
        i32::from_le_bytes([self.raw[24], self.raw[25], self.raw[26], self.raw[27]])
    }

    /// 1-based mate alignment position (SAM PNEXT), or `None` when the stored value is
    /// negative (`-1`, unavailable).
    #[inline]
    pub fn mate_alignment_start(&self) -> Option<u32> {
        let p = self.raw_mate_alignment_start();
        (p >= 0).then(|| p as u32 + 1)
    }

    /// Observed template length (`tlen`).
    #[inline]
    pub fn template_length(&self) -> i32 {
        i32::from_le_bytes([self.raw[28], self.raw[29], self.raw[30], self.raw[31]])
    }

    #[inline]
    fn cigar_offset(&self) -> usize {
        FIXED_HEADER_LEN + self.l_read_name()
    }

    #[inline]
    fn seq_offset(&self) -> usize {
        self.cigar_offset() + usize::from(self.n_cigar_op()) * 4
    }

    #[inline]
    fn qual_offset(&self) -> usize {
        self.seq_offset() + self.sequence_len().div_ceil(2)
    }

    #[inline]
    fn aux_offset(&self) -> usize {
        self.qual_offset() + self.sequence_len()
    }

    /// Read name bytes without trailing NUL (`b"*"` is returned as `b"*"`).
    #[inline]
    pub fn raw_name(&self) -> &'a [u8] {
        let end = FIXED_HEADER_LEN + self.l_read_name();
        let s = &self.raw[FIXED_HEADER_LEN..end];
        s.strip_suffix(b"\0").unwrap_or(s)
    }

    /// Read name bytes without trailing NUL, or `None` for the missing-name sentinel `*`.
    #[inline]
    pub fn name(&self) -> Option<&'a [u8]> {
        let n = self.raw_name();
        (n != b"*").then_some(n)
    }

    /// Raw inline packed CIGAR bytes (`n_cigar_op * 4` bytes).
    #[inline]
    pub fn raw_cigar(&self) -> &'a [u8] {
        let start = self.cigar_offset();
        let end = start + usize::from(self.n_cigar_op()) * 4;
        &self.raw[start..end]
    }

    /// Returns the resolved CIGAR operations, expanding SAMv1 §4.2.2 `CG:B:I` long CIGARs when
    /// the two-operation placeholder `<l_seq>S<k>N` is present.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the inline placeholder has an invalid operation
    /// code or if the auxiliary data is malformed while looking up `CG`.
    pub fn cigar(&self) -> io::Result<CigarOps<'a>> {
        self.resolve_cigar().map(|(ops, _)| ops)
    }

    /// Returns the resolved CIGAR and whether it was read from the `CG` field.
    pub(crate) fn resolve_cigar(&self) -> io::Result<(CigarOps<'a>, bool)> {
        let raw = self.raw_cigar();
        if raw.len() == 8 {
            let op0 = CigarOp::from_bam_u32(u32::from_le_bytes([raw[0], raw[1], raw[2], raw[3]]))?;
            let op1 = CigarOp::from_bam_u32(u32::from_le_bytes([raw[4], raw[5], raw[6], raw[7]]))?;
            if op0.kind() == CigarKind::SoftClip
                && op0.len() as usize == self.sequence_len()
                && op1.kind() == CigarKind::Skip
                && let Some(AuxValue::Array(arr)) = self.aux_get(Tag::CIGAR_OVERFLOW)?
                && arr.subtype() == okazaki_sam::ArraySubtype::UInt32
            {
                let ops = CigarOps {
                    raw_u32_le: arr.raw_bytes(),
                };
                return Ok((ops, true));
            }
        }
        Ok((CigarOps { raw_u32_le: raw }, false))
    }

    /// Returns the 1-based inclusive end of the alignment on the reference: the alignment start
    /// plus the reference span of the CIGAR, minus one. A CIGAR without reference-consuming
    /// operations counts as a span of one base, as in htslib. Returns `None` for unmapped
    /// records and records without a position.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if a CIGAR operation code is invalid, or the
    /// auxiliary data is malformed while looking up a `CG` long CIGAR.
    pub fn alignment_end(&self) -> io::Result<Option<u32>> {
        let Some(start) = self.alignment_start() else {
            return Ok(None);
        };
        if self.flags().is_unmapped() {
            return Ok(None);
        }
        let (span, _) = self.cigar()?.lengths()?;
        let end = u64::from(start) + span.max(1) as u64 - 1;
        u32::try_from(end).map(Some).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "alignment end exceeds the BAM coordinate range",
            )
        })
    }

    /// Raw 4-bit packed BAM sequence slice (`(l_seq + 1) / 2` bytes).
    #[inline]
    pub fn raw_sequence(&self) -> &'a [u8] {
        let start = self.seq_offset();
        let end = start + self.sequence_len().div_ceil(2);
        &self.raw[start..end]
    }

    /// Unpacks the 4-bit BAM sequence into ASCII bases in `dst`, replacing its contents (see
    /// [`simd::unpack_seq`]).
    #[inline]
    pub fn unpack_sequence_into(&self, dst: &mut Vec<u8>) {
        simd::unpack_seq(self.raw_sequence(), self.sequence_len(), dst);
    }

    /// Unpacks the 4-bit BAM sequence into a newly allocated ASCII `Vec<u8>`.
    #[inline]
    pub fn sequence_to_vec(&self) -> Vec<u8> {
        let mut dst = Vec::new();
        self.unpack_sequence_into(&mut dst);
        dst
    }

    /// Iterates over the bases as uppercase ASCII (`=ACMGRSVTWYHKDBN`), decoding the 4-bit
    /// sequence on the fly without allocating.
    #[inline]
    pub fn sequence_iter(&self) -> impl ExactSizeIterator<Item = u8> + 'a {
        let packed = self.raw_sequence();
        (0..self.sequence_len()).map(move |i| base_at(packed, i))
    }

    /// Returns base `i` (0-based) as uppercase ASCII, or `None` if `i` is past the end of the
    /// sequence.
    #[inline]
    pub fn sequence_base(&self, i: usize) -> Option<u8> {
        (i < self.sequence_len()).then(|| base_at(self.raw_sequence(), i))
    }

    /// Returns base `index` (0-based) as uppercase ASCII (`=ACMGRSVTWYHKDBN`) via an O(1)
    /// 4-bit lookup without allocating, or `None` if `index` is out of bounds.
    #[inline]
    pub fn seq_base(&self, index: usize) -> Option<u8> {
        self.sequence_base(index)
    }

    /// Returns the 0-based start index of the aligned portion of the query sequence: the total
    /// length of leading soft clips (`S`), skipping any leading hard clips (`H`).
    ///
    /// Returns `Ok(0)` for unmapped records or records without a CIGAR.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the CIGAR contains an invalid operation code,
    /// overflows `usize`, or has a malformed `CG` long-CIGAR auxiliary field.
    pub fn query_alignment_start(&self) -> io::Result<usize> {
        if self.flags().is_unmapped() {
            return Ok(0);
        }
        let mut start = 0usize;
        for op in self.cigar()?.iter() {
            let op = op?;
            match op.kind() {
                CigarKind::HardClip => {},
                CigarKind::SoftClip => {
                    start = start.checked_add(op.len() as usize).ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            "CIGAR query alignment start overflow",
                        )
                    })?;
                },
                _ => break,
            }
        }
        Ok(start)
    }

    /// Returns the 0-based exclusive end index of the aligned portion of the query sequence
    /// (excluding trailing soft clips `S` and hard clips `H`).
    ///
    /// Returns `Ok(0)` for unmapped records or records without a CIGAR.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the CIGAR contains an invalid operation code,
    /// overflows `usize`, or has a malformed `CG` long-CIGAR auxiliary field.
    pub fn query_alignment_end(&self) -> io::Result<usize> {
        if self.flags().is_unmapped() {
            return Ok(0);
        }
        let mut qpos = 0usize;
        let mut end = 0usize;
        let mut leading = true;
        for op in self.cigar()?.iter() {
            let op = op?;
            let len = op.len() as usize;
            match op.kind() {
                CigarKind::HardClip => {},
                CigarKind::SoftClip => {
                    qpos = qpos.checked_add(len).ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            "CIGAR query alignment end overflow",
                        )
                    })?;
                    if leading {
                        end = qpos;
                    }
                },
                kind => {
                    leading = false;
                    if kind.consumes_query() {
                        qpos = qpos.checked_add(len).ok_or_else(|| {
                            io::Error::new(
                                io::ErrorKind::InvalidData,
                                "CIGAR query alignment end overflow",
                            )
                        })?;
                    }
                    end = qpos;
                },
            }
        }
        Ok(end)
    }

    /// Returns contiguous aligned blocks `(ref_pos_0based, query_pos_0based, len)` for every
    /// non-empty `M`, `=`, or `X` CIGAR operation.
    ///
    /// Returns an empty `Vec` for unmapped records or records without a position.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the CIGAR contains an invalid operation code,
    /// coordinates overflow, or a `CG` long-CIGAR auxiliary field is malformed.
    pub fn aligned_blocks(&self) -> io::Result<Vec<(u32, usize, u32)>> {
        if self.flags().is_unmapped() {
            return Ok(Vec::new());
        }
        let Some(mut rpos) = self.zero_based_start() else {
            return Ok(Vec::new());
        };
        let cigar = self.cigar()?;
        let mut blocks = Vec::new();
        let mut qpos = 0usize;
        for op in cigar.iter() {
            let op = op?;
            let len = op.len();
            match op.kind() {
                CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                    if len > 0 {
                        blocks.push((rpos, qpos, len));
                    }
                    rpos = rpos.checked_add(len).ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            "aligned block reference coordinate overflow",
                        )
                    })?;
                    qpos = qpos.checked_add(len as usize).ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            "aligned block query coordinate overflow",
                        )
                    })?;
                },
                CigarKind::Insertion | CigarKind::SoftClip => {
                    qpos = qpos.checked_add(len as usize).ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            "aligned block query coordinate overflow",
                        )
                    })?;
                },
                CigarKind::Deletion | CigarKind::Skip => {
                    rpos = rpos.checked_add(len).ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            "aligned block reference coordinate overflow",
                        )
                    })?;
                },
                CigarKind::HardClip | CigarKind::Pad => {},
            }
        }
        Ok(blocks)
    }

    /// Returns per-position `(query_pos_0based, ref_pos_0based)` alignment pairs across `M`, `=`,
    /// `X`, `I`, `S`, `D`, and `N` CIGAR operations.
    ///
    /// - `M`, `=`, `X` emit `(Some(query_pos), Some(ref_pos))`.
    /// - `I`, `S` emit `(Some(query_pos), None)`.
    /// - `D`, `N` emit `(None, Some(ref_pos))`.
    /// - `H`, `P` emit no pairs.
    ///
    /// Returns an empty `Vec` for unmapped records or records without a position.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the CIGAR contains an invalid operation code,
    /// coordinates overflow, or a `CG` long-CIGAR auxiliary field is malformed.
    pub fn aligned_pairs(&self) -> io::Result<Vec<(Option<usize>, Option<u32>)>> {
        if self.flags().is_unmapped() {
            return Ok(Vec::new());
        }
        let Some(mut rpos) = self.zero_based_start() else {
            return Ok(Vec::new());
        };
        let cigar = self.cigar()?;
        let mut pairs = Vec::new();
        let mut qpos = 0usize;
        for op in cigar.iter() {
            let op = op?;
            let len = op.len();
            match op.kind() {
                CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                    let next_r = rpos.checked_add(len).ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            "aligned pair reference coordinate overflow",
                        )
                    })?;
                    let next_q = qpos.checked_add(len as usize).ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            "aligned pair query coordinate overflow",
                        )
                    })?;
                    pairs.reserve(len as usize);
                    for i in 0..len {
                        pairs.push((Some(qpos + i as usize), Some(rpos + i)));
                    }
                    rpos = next_r;
                    qpos = next_q;
                },
                CigarKind::Insertion | CigarKind::SoftClip => {
                    let next_q = qpos.checked_add(len as usize).ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            "aligned pair query coordinate overflow",
                        )
                    })?;
                    pairs.reserve(len as usize);
                    for i in 0..len as usize {
                        pairs.push((Some(qpos + i), None));
                    }
                    qpos = next_q;
                },
                CigarKind::Deletion | CigarKind::Skip => {
                    let next_r = rpos.checked_add(len).ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            "aligned pair reference coordinate overflow",
                        )
                    })?;
                    pairs.reserve(len as usize);
                    for i in 0..len {
                        pairs.push((None, Some(rpos + i)));
                    }
                    rpos = next_r;
                },
                CigarKind::HardClip | CigarKind::Pad => {},
            }
        }
        Ok(pairs)
    }

    /// Decodes `MM`/`ML` (or legacy `Mm`/`Ml`) base modification auxiliary tags against this
    /// record's sequence and strand orientation.
    ///
    /// Selects `MM` (or legacy `Mm` when `MM` is absent) and, independently, `ML` (or legacy
    /// `Ml` when `ML` is absent), as htslib does, so `MM` may pair with `Ml`. Returns an empty
    /// `Vec` if neither `MM` nor `Mm` is present.
    ///
    /// When an `MN` tag is present and `SEQ` is not empty, `MN` must be an integer equal to the
    /// `SEQ` length; otherwise the `MM` deltas were computed against a different (for example
    /// unclipped) sequence and the record is rejected.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if auxiliary data is malformed, if `MM`/`Mm` is not
    /// a `Z` string, if `MN` does not match the `SEQ` length, if `ML`/`Ml` is not a `B:C` array,
    /// or under any error condition of [`okazaki_sam::base_mods::decode_base_modifications`].
    pub fn base_modifications(&self) -> io::Result<Vec<sam::base_mods::BaseModification>> {
        const LEGACY_MM: Tag = Tag::new(b'M', b'm');
        const LEGACY_ML: Tag = Tag::new(b'M', b'l');

        let mut mm: Option<AuxValue<'a>> = None;
        let mut legacy_mm: Option<AuxValue<'a>> = None;
        let mut ml: Option<AuxValue<'a>> = None;
        let mut legacy_ml: Option<AuxValue<'a>> = None;
        let mut mn: Option<AuxValue<'a>> = None;

        for field in self.aux_iter() {
            let field = field?;
            let slot = match field.tag {
                Tag::BASE_MODIFICATIONS => &mut mm,
                LEGACY_MM => &mut legacy_mm,
                Tag::BASE_MODIFICATION_PROBABILITIES => &mut ml,
                LEGACY_ML => &mut legacy_ml,
                Tag::BASE_MODIFICATION_SEQUENCE_LENGTH => &mut mn,
                _ => continue,
            };
            if slot.is_none() {
                *slot = Some(field.value);
            }
        }

        let Some(mm_val) = mm.or(legacy_mm) else {
            return Ok(Vec::new());
        };
        let mm_bytes = mm_val.as_str_bytes().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "MM/Mm auxiliary tag must be a Z string",
            )
        })?;
        let seq_len = self.sequence_len();
        if let Some(mn) = mn
            && seq_len != 0
            && mn.as_int() != i64::try_from(seq_len).ok()
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "MM/MN data length is incompatible with SEQ length",
            ));
        }
        let ml_bytes = match ml.or(legacy_ml) {
            None => None,
            Some(val) => {
                let bytes = val.as_array().and_then(|a| a.as_u8()).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        "ML/Ml auxiliary tag must be a B:C array",
                    )
                })?;
                Some(bytes)
            },
        };

        let seq = self.sequence_to_vec();
        sam::base_mods::decode_base_modifications(
            mm_bytes,
            ml_bytes,
            &seq,
            self.flags().is_reverse_complemented(),
        )
    }

    /// Computes `(MD, NM)` auxiliary tag values for this record against `reference`, where
    /// `reference` begins at 0-based coordinate `reference_start`.
    ///
    /// Convenience wrapper around [`crate::compute_md_nm`].
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`crate::compute_md_nm`].
    pub fn compute_md_nm(
        &self,
        reference: &[u8],
        reference_start: u32,
    ) -> io::Result<(Vec<u8>, u32)> {
        crate::md_nm::compute_md_nm(*self, reference, reference_start)
    }

    /// Counts `G` and `C` bases on the packed 4-bit sequence without unpacking it (see
    /// [`simd::count_gc_packed`]).
    #[inline]
    pub fn gc_count(&self) -> usize {
        simd::count_gc_packed(self.raw_sequence(), self.sequence_len())
    }

    /// Raw Phred base quality slice (no +33 offset; length equals
    /// [`sequence_len`](Self::sequence_len)).
    #[inline]
    pub fn quality_scores(&self) -> &'a [u8] {
        let start = self.qual_offset();
        let end = start + self.sequence_len();
        &self.raw[start..end]
    }

    /// Returns `true` if QUAL is absent (`0xFF` in every base position). Returns `false` for a
    /// record with an empty sequence.
    #[inline]
    pub fn quality_scores_absent(&self) -> bool {
        simd::qual_is_absent(self.quality_scores())
    }

    /// Raw binary auxiliary TLV data block.
    #[inline]
    pub fn raw_aux(&self) -> &'a [u8] {
        &self.raw[self.aux_offset()..]
    }

    /// Iterator over all auxiliary fields, borrowing values from the record bytes.
    #[inline]
    pub fn aux_iter(&self) -> AuxIter<'a> {
        AuxIter::new(self.raw_aux())
    }

    /// Looks up a single auxiliary tag without decoding unrelated fields.
    ///
    /// Returns `Ok(None)` if the tag is absent.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if an auxiliary field up to and including the
    /// requested tag is truncated or has an unknown type byte.
    #[inline]
    pub fn aux_get(&self, tag: Tag) -> io::Result<Option<AuxValue<'a>>> {
        Ok(AuxIter::find_tag(self.raw_aux(), tag)?.map(|f| f.value))
    }

    /// Returns the value of auxiliary `tag` converted to `T` (e.g. `rec.tag::<f32>("rq")?`), or
    /// `Ok(None)` if the tag is absent. See [`sam::FromAuxValue`] for the types each Rust type
    /// accepts. `okazaki_sam::Record::tag` has the same signature.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the key is not 2 bytes long, and
    /// [`io::ErrorKind::InvalidData`] if an auxiliary field up to and including `tag` is
    /// malformed, or the tag is present but its value does not convert to `T` (a different type,
    /// or an integer out of `T`'s range).
    #[inline]
    pub fn tag<T: sam::FromAuxValue<'a>>(&self, tag: impl sam::AsTag) -> io::Result<Option<T>> {
        let tag = lookup_tag(tag)?;
        match self.aux_get(tag)? {
            None => Ok(None),
            Some(value) => T::from_aux_value(value)
                .map(Some)
                .ok_or_else(|| type_mismatch::<T>(tag, value.type_code())),
        }
    }

    /// Returns the borrowed value of auxiliary `tag` as stored, or `Ok(None)` if the tag is
    /// absent.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the key is not 2 bytes long, and
    /// [`io::ErrorKind::InvalidData`] if auxiliary bytes up to `tag` are malformed.
    #[inline]
    pub fn tag_raw(&self, tag: impl sam::AsTag) -> io::Result<Option<AuxValue<'a>>> {
        self.aux_get(lookup_tag(tag)?)
    }

    /// Evaluates a composable [`sam::TagPredicate`] directly over the raw BAM auxiliary bytes.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the predicate names a key that is not 2 bytes
    /// long, and [`io::ErrorKind::InvalidData`] if the BAM auxiliary block is malformed.
    #[inline]
    pub fn matches_tag(&self, predicate: &sam::TagPredicate) -> io::Result<bool> {
        predicate.matches_raw_bam_aux(self.raw_aux())
    }

    /// Returns a value whose `Display` output is this record as a SAM line, with reference
    /// names taken from `header` (e.g. `println!("{}", rec.display(&header))`).
    ///
    /// The output equals [`FormatSam::format_sam_into`] without the trailing newline.
    #[inline]
    pub fn display<'h>(&self, header: &'h Header) -> SamLine<'a, 'h> {
        SamLine {
            record: *self,
            header,
        }
    }

    /// Clones this borrowed view into an owned [`Record`].
    pub fn to_owned(&self) -> Record {
        Record(self.raw.to_vec())
    }

    /// Decodes this record into a SAM record, clearing `dst` first and reusing its allocations.
    ///
    /// Reference indices become names from `header`, the 4-bit sequence becomes ASCII bases, and
    /// absent qualities (`0xFF`) become an empty QUAL (`*`). A CIGAR stored in a `CG` field
    /// (SAMv1 §4.2.2) becomes the record's CIGAR and the `CG` field is dropped, as in htslib.
    /// [`RecordBuilder::from_sam_record`](crate::RecordBuilder::from_sam_record) converts back,
    /// giving the same bytes for records whose `bin` is the one computed from position and
    /// CIGAR, as BAM writers compute it.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if a reference index is not in `header`, a CIGAR
    /// operation code is invalid, an auxiliary field is malformed, or a tag appears twice. The
    /// contents of `dst` are unspecified after an error.
    pub fn to_sam_record_into(&self, header: &Header, dst: &mut sam::Record) -> io::Result<()> {
        dst.clear();
        if let Some(name) = self.name() {
            dst.name.extend_from_slice(name);
        }
        dst.flags = self.flags();
        dst.reference_name = reference_name(header, self.reference_id())?.map(<[u8]>::to_vec);
        dst.alignment_start = self.alignment_start();
        dst.mapping_quality = self.mapping_quality();
        let (cigar, cigar_in_aux) = self.resolve_cigar()?;
        dst.cigar.reserve(cigar.len());
        for op in cigar.iter() {
            dst.cigar.push(op?);
        }
        dst.mate_reference_name =
            reference_name(header, self.mate_reference_id())?.map(<[u8]>::to_vec);
        dst.mate_alignment_start = self.mate_alignment_start();
        dst.template_length = self.template_length();
        self.unpack_sequence_into(&mut dst.sequence);
        if !self.quality_scores_absent() {
            dst.quality_scores.extend_from_slice(self.quality_scores());
        }
        for field in self.aux_iter() {
            let field = field?;
            if cigar_in_aux && field.tag == Tag::CIGAR_OVERFLOW {
                continue;
            }
            if dst.aux.iter().any(|(t, _)| *t == field.tag) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("duplicate BAM aux tag {}", field.tag),
                ));
            }
            dst.aux.push((field.tag, field.value.to_owned_buf()));
        }
        Ok(())
    }

    /// Decodes this record into a new SAM record; see
    /// [`to_sam_record_into`](Self::to_sam_record_into).
    ///
    /// # Errors
    ///
    /// As for [`to_sam_record_into`](Self::to_sam_record_into).
    pub fn to_sam_record(&self, header: &Header) -> io::Result<sam::Record> {
        let mut dst = sam::Record::new();
        self.to_sam_record_into(header, &mut dst)?;
        Ok(dst)
    }
}

/// Decodes base `i` of a 4-bit packed sequence.
#[inline]
fn base_at(packed: &[u8], i: usize) -> u8 {
    let byte = packed[i / 2];
    let code = if i.is_multiple_of(2) {
        byte >> 4
    } else {
        byte & 0x0f
    };
    simd::BAM_BASES[usize::from(code)]
}

/// Returns the name of reference `id` in `header`.
fn reference_name(header: &Header, id: Option<usize>) -> io::Result<Option<&[u8]>> {
    let Some(id) = id else { return Ok(None) };
    match header.references().get(id) {
        Some(r) => Ok(Some(r.name.as_slice())),
        None => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "reference index {id} is not in the header ({} references)",
                header.references().len()
            ),
        )),
    }
}

const DIGIT_PAIRS: [[u8; 2]; 100] = {
    let mut t = [[0u8; 2]; 100];
    let mut i = 0;
    while i < 100 {
        t[i] = [b'0' + (i / 10) as u8, b'0' + (i % 10) as u8];
        i += 1;
    }
    t
};

#[inline]
pub(crate) fn push_u32(out: &mut Vec<u8>, mut n: u32) {
    if n < 10 {
        out.push(b'0' + n as u8);
        return;
    }
    if n < 100 {
        out.extend_from_slice(&DIGIT_PAIRS[n as usize]);
        return;
    }
    let mut buf = [0u8; 10];
    let mut i = buf.len();
    while n >= 100 {
        let rem = (n % 100) as usize;
        n /= 100;
        i -= 2;
        let pair = DIGIT_PAIRS[rem];
        buf[i] = pair[0];
        buf[i + 1] = pair[1];
    }
    if n >= 10 {
        let pair = DIGIT_PAIRS[n as usize];
        i -= 2;
        buf[i] = pair[0];
        buf[i + 1] = pair[1];
    } else {
        i -= 1;
        buf[i] = b'0' + n as u8;
    }
    out.extend_from_slice(&buf[i..]);
}

#[inline]
fn push_i32(out: &mut Vec<u8>, n: i32) {
    if n < 0 {
        out.push(b'-');
    }
    push_u32(out, n.unsigned_abs());
}

impl FormatSam for RecordRef<'_> {
    /// Formats the record as a SAM line without building a SAM record; the output equals
    /// formatting the result of [`RecordRef::to_sam_record`] with
    /// [`sam::Record::format_into`], except that a repeated tag is written rather than
    /// rejected.
    fn format_sam_into(&self, header: &Header, out: &mut Vec<u8>) -> io::Result<()> {
        let len = self.sequence_len();
        out.reserve(
            self.l_read_name()
                + usize::from(self.n_cigar_op()) * 4
                + len * 2
                + self.raw_aux().len() * 2
                + 64,
        );
        match self.name() {
            Some(name) if !name.is_empty() => out.extend_from_slice(name),
            _ => out.push(b'*'),
        }
        out.push(b'\t');
        push_u32(out, u32::from(self.flags().bits()));
        out.push(b'\t');
        let reference = reference_name(header, self.reference_id())?;
        out.extend_from_slice(reference.unwrap_or(b"*"));
        out.push(b'\t');
        push_u32(out, self.alignment_start().unwrap_or(0));
        out.push(b'\t');
        push_u32(out, u32::from(self.raw_mapping_quality()));
        out.push(b'\t');
        let (cigar, cigar_in_aux) = self.resolve_cigar()?;
        if cigar.is_empty() {
            out.push(b'*');
        }
        for op in cigar.iter() {
            let op = op?;
            push_u32(out, op.len());
            out.push(op.kind().as_byte());
        }
        out.push(b'\t');
        let mate = reference_name(header, self.mate_reference_id())?;
        match mate {
            Some(_) if self.mate_reference_id() == self.reference_id() => out.push(b'='),
            Some(name) => out.extend_from_slice(name),
            None => out.push(b'*'),
        }
        out.push(b'\t');
        push_u32(out, self.mate_alignment_start().unwrap_or(0));
        out.push(b'\t');
        push_i32(out, self.template_length());
        out.push(b'\t');
        if len == 0 {
            out.extend_from_slice(b"*\t*");
        } else {
            simd::unpack_seq_append(self.raw_sequence(), len, out);
            out.push(b'\t');
            if self.quality_scores_absent() {
                out.push(b'*');
            } else {
                simd::append_phred_as_ascii(self.quality_scores(), out);
            }
        }
        for field in self.aux_iter() {
            let field = field?;
            if cigar_in_aux && field.tag == Tag::CIGAR_OVERFLOW {
                continue;
            }
            out.push(b'\t');
            format_aux_text(out, field.tag, field.value);
        }
        out.push(b'\n');
        Ok(())
    }
}

impl FormatSam for Record {
    /// Formats the record as [`RecordRef`] does.
    fn format_sam_into(&self, header: &Header, out: &mut Vec<u8>) -> io::Result<()> {
        self.as_ref().format_sam_into(header, out)
    }
}

impl fmt::Debug for RecordRef<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("RecordRef")
            .field("name", &self.name().map(|n| String::from_utf8_lossy(n)))
            .field("flags", &self.flags())
            .field("reference_id", &self.reference_id())
            .field("alignment_start", &self.alignment_start())
            .field("sequence_len", &self.sequence_len())
            .field("aux_bytes", &self.raw_aux().len())
            .finish()
    }
}

/// Formats a BAM record as a SAM text line, with reference names from a header; returned by
/// [`RecordRef::display`].
///
/// The line has no trailing newline. A record that cannot be formatted (a reference index missing
/// from the header, or malformed CIGAR or auxiliary data) is shown as
/// `<invalid BAM record: ...>` with the error.
#[derive(Debug, Clone, Copy)]
pub struct SamLine<'a, 'h> {
    record: RecordRef<'a>,
    header: &'h Header,
}

impl fmt::Display for SamLine<'_, '_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut buf = Vec::new();
        match self.record.format_sam_into(self.header, &mut buf) {
            Ok(()) => {
                if buf.last() == Some(&b'\n') {
                    buf.pop();
                }
                f.write_str(&String::from_utf8_lossy(&buf))
            },
            Err(e) => write!(f, "<invalid BAM record: {e}>"),
        }
    }
}

/// Owned BAM v1 record holding the raw binary record bytes (without `block_size` prefix).
///
/// The bytes are validated on construction. [`Record::default`] is a minimal unmapped
/// record named `*` with an empty sequence. Use [`Record::as_ref`] for field access.
#[derive(Clone, PartialEq, Eq)]
pub struct Record(pub(crate) Vec<u8>);

/// Raw bytes of the minimal valid unmapped record returned by [`Record::default`].
const DEFAULT_RECORD_BYTES: [u8; 34] = [
    0xff, 0xff, 0xff, 0xff, // ref_id = -1
    0xff, 0xff, 0xff, 0xff, // pos = -1
    0x02, // l_read_name = 2 ("*\0")
    0xff, // mapq = 255
    0x48, 0x12, // bin = 4680
    0x00, 0x00, // n_cigar_op = 0
    0x04, 0x00, // flag = UNMAPPED
    0x00, 0x00, 0x00, 0x00, // l_seq = 0
    0xff, 0xff, 0xff, 0xff, // next_ref_id = -1
    0xff, 0xff, 0xff, 0xff, // next_pos = -1
    0x00, 0x00, 0x00, 0x00, // tlen = 0
    b'*', 0x00, // read_name
];

impl Default for Record {
    fn default() -> Self {
        Self(DEFAULT_RECORD_BYTES.to_vec())
    }
}

impl Record {
    /// Validates and takes ownership of raw BAM record bytes.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`RecordRef::from_bytes`].
    pub fn from_bytes(raw: Vec<u8>) -> io::Result<Self> {
        validate_record_bytes(&raw)?;
        Ok(Self(raw))
    }

    /// Returns a [`RecordRef`] view borrowing this record's bytes.
    #[inline]
    pub fn as_ref(&self) -> RecordRef<'_> {
        RecordRef::from_bytes_unchecked(&self.0)
    }

    /// Returns the raw BAM record bytes (without the 4-byte `block_size` prefix).
    #[inline]
    pub fn as_bytes(&self) -> &[u8] {
        &self.0
    }

    /// Returns the value of auxiliary `tag` converted to `T` (e.g. `rec.tag::<f32>("rq")?`), as
    /// [`RecordRef::tag`] does.
    ///
    /// ```
    /// use okazaki_bam::RecordBuilder;
    ///
    /// let rec = RecordBuilder::new()
    ///     .set_name("r1")
    ///     .set_tag("rq", 0.995_f32)
    ///     .set_tag("RG", "grpA")
    ///     .build()?;
    /// assert_eq!(rec.tag::<f32>("rq")?, Some(0.995));
    /// assert_eq!(rec.tag::<&str>("RG")?, Some("grpA"));
    /// assert_eq!(rec.tag::<i64>("NM")?, None);
    /// # Ok::<(), std::io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// As for [`RecordRef::tag`].
    #[inline]
    pub fn tag<'s, T: sam::FromAuxValue<'s>>(
        &'s self,
        tag: impl sam::AsTag,
    ) -> io::Result<Option<T>> {
        self.as_ref().tag(tag)
    }

    /// Returns the borrowed value of auxiliary `tag` as stored, as [`RecordRef::tag_raw`] does.
    ///
    /// # Errors
    ///
    /// As for [`RecordRef::tag_raw`].
    #[inline]
    pub fn tag_raw(&self, tag: impl sam::AsTag) -> io::Result<Option<AuxValue<'_>>> {
        self.as_ref().tag_raw(tag)
    }

    /// Evaluates a tag predicate against this record's auxiliary fields, as
    /// [`RecordRef::matches_tag`] does.
    ///
    /// # Errors
    ///
    /// As for [`RecordRef::matches_tag`].
    #[inline]
    pub fn matches_tag(&self, predicate: &sam::TagPredicate) -> io::Result<bool> {
        self.as_ref().matches_tag(predicate)
    }

    /// Overwrites this record with [`Record::default`] contents, reusing its buffer.
    pub(crate) fn reset(&mut self) {
        self.0.clear();
        self.0.extend_from_slice(&DEFAULT_RECORD_BYTES);
    }

    /// Consumes the record and returns its backing byte vector.
    #[inline]
    pub fn into_bytes(self) -> Vec<u8> {
        self.0
    }
}

impl fmt::Debug for Record {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.as_ref().fmt(f)
    }
}
