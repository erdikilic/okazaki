//! SAM v1 text alignment records: a borrowed line view ([`RecordRef`]) and an owned, reusable
//! record ([`Record`]).

use std::{fmt, io};

use crate::aux::{
    AsTag, AuxValueBuf, DIGIT_PAIRS, FromAuxValue, IntoAuxValue, Tag, TagPredicate,
    format_aux_buf_text, lookup_tag, lookup_tags, parse_aux_text_fields,
    parse_aux_text_fields_into, type_mismatch, write_tag,
};

/// Defines named accessors that call `tag` with a [`Tag`] constant.
macro_rules! tag_accessors {
    ($($(#[$doc:meta])* $name:ident -> $ty:ty = $tag:ident;)+) => {
        $(
            $(#[$doc])*
            ///
            /// # Errors
            ///
            /// As for [`tag`](Self::tag).
            pub fn $name(&self) -> io::Result<Option<$ty>> {
                self.tag(Tag::$tag)
            }
        )+
    };
}
use crate::cigar::{CigarKind, CigarOp};
use crate::flags::Flags;

/// Parses a SAM CIGAR string (e.g. `10M2I3D5S` or `*`) into `dst`, clearing `dst` first.
///
/// Each operation is `[0-9]+[MIDNSHP=X]`; zero-length operations are accepted as the SAM
/// specification permits. An empty string is rejected (an absent CIGAR is written as `*`).
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] if `raw` is empty, contains a byte other than a digit
/// or an op letter, has an op without a length or trailing digits without an op, or has a length
/// that overflows `u32`. `dst` holds the operations parsed before the error.
pub fn parse_cigar_into(raw: &[u8], dst: &mut Vec<CigarOp>) -> io::Result<()> {
    dst.clear();
    if raw == b"*" {
        return Ok(());
    }
    if raw.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "empty SAM CIGAR field",
        ));
    }
    let mut len: u32 = 0;
    let mut have_digits = false;
    for &b in raw {
        let d = b.wrapping_sub(b'0');
        if d <= 9 {
            len = len
                .checked_mul(10)
                .and_then(|v| v.checked_add(u32::from(d)))
                .ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "SAM CIGAR op length overflow")
                })?;
            have_digits = true;
        } else if let Some(kind) = CigarKind::from_byte(b) {
            if !have_digits {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "SAM CIGAR op missing length",
                ));
            }
            dst.push(CigarOp::new(kind, len));
            len = 0;
            have_digits = false;
        } else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid SAM CIGAR byte 0x{b:02x}"),
            ));
        }
    }
    if have_digits {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "trailing digits in SAM CIGAR string",
        ));
    }
    Ok(())
}

#[inline]
fn parse_u32_ascii(raw: &[u8]) -> io::Result<u32> {
    if raw.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "empty SAM integer field",
        ));
    }
    let mut acc: u32 = 0;
    for &b in raw {
        let d = b.wrapping_sub(b'0');
        if d > 9 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid digit in SAM unsigned integer",
            ));
        }
        acc = acc
            .checked_mul(10)
            .and_then(|v| v.checked_add(u32::from(d)))
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "SAM u32 field overflow"))?;
    }
    Ok(acc)
}

#[inline]
fn parse_i32_ascii(raw: &[u8]) -> io::Result<i32> {
    let (neg, digits) = match raw {
        [b'-', rest @ ..] => (true, rest),
        [b'+', rest @ ..] => (false, rest),
        _ => (false, raw),
    };
    if digits.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "empty SAM signed integer field",
        ));
    }
    let mut mag: u64 = 0;
    for &b in digits {
        let d = b.wrapping_sub(b'0');
        if d > 9 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid digit in SAM signed integer",
            ));
        }
        mag = mag
            .checked_mul(10)
            .and_then(|v| v.checked_add(u64::from(d)))
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "SAM i32 overflow"))?;
    }
    let val = if neg {
        0i64.checked_sub_unsigned(mag)
    } else {
        i64::try_from(mag).ok()
    }
    .and_then(|v| i32::try_from(v).ok())
    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "SAM i32 out of range"))?;
    Ok(val)
}

/// Parses a 1-based SAM position column (POS or PNEXT); `0` means unavailable.
fn parse_position(raw: &[u8], what: &str) -> io::Result<Option<u32>> {
    let p = parse_u32_ascii(raw)?;
    if p > i32::MAX as u32 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("SAM {what} exceeds 2147483647"),
        ));
    }
    Ok((p > 0).then_some(p))
}

#[inline]
fn push_u32(out: &mut Vec<u8>, mut n: u32) {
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

/// Replaces `slot` with `src`, reusing any existing `Vec<u8>` allocation when both are `Some`.
#[inline]
fn assign_opt_bytes(slot: &mut Option<Vec<u8>>, src: Option<&[u8]>) {
    match (slot, src) {
        (Some(buf), Some(bytes)) => {
            buf.clear();
            buf.extend_from_slice(bytes);
        },
        (slot @ None, Some(bytes)) => {
            *slot = Some(bytes.to_vec());
        },
        (slot, None) => {
            *slot = None;
        },
    }
}

/// Zero-allocation iterator over raw SAM text auxiliary fields (`TAG:TYPE:VALUE`), yielding
/// `(tag, type_byte, raw_value)` tuples borrowing the record line.
///
/// Returned by [`RecordRef::aux_text_iter`].
#[derive(Debug, Clone)]
pub struct AuxTextIter<'a> {
    raw: &'a [u8],
    tabs: memchr::Memchr<'a>,
    pos: usize,
    done: bool,
}

impl<'a> AuxTextIter<'a> {
    #[inline]
    fn new(raw: &'a [u8]) -> Self {
        Self {
            raw,
            tabs: memchr::memchr_iter(b'\t', raw),
            pos: 0,
            done: raw.is_empty(),
        }
    }
}

impl<'a> Iterator for AuxTextIter<'a> {
    type Item = (Tag, u8, &'a [u8]);

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        while !self.done {
            let end = match self.tabs.next() {
                Some(tab) => tab,
                None => {
                    self.done = true;
                    self.raw.len()
                },
            };
            let field = &self.raw[self.pos..end];
            self.pos = end + 1;
            if field.len() >= 5 && field[2] == b':' && field[4] == b':' {
                return Some((Tag::new(field[0], field[1]), field[3], &field[5..]));
            }
        }
        None
    }
}

/// Borrowed view of one SAM v1 alignment line: 11 mandatory TAB-separated columns followed by
/// optional `TAG:TYPE:VALUE` fields, without the line terminator.
///
/// Construction ([`parse_line`](Self::parse_line)) only locates the column boundaries. Accessors
/// return borrowed column bytes; numeric columns are parsed on each call and return an error if
/// malformed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RecordRef<'a> {
    line: &'a [u8],
    /// End byte indices of the first 10 TAB separators (splitting 11 mandatory columns) +
    /// optional 11th TAB starting the aux fields (`tab_pos[10] == line.len()` if no aux).
    tabs: [usize; 11],
}

/// Maximum QNAME length permitted by SAMv1 (`l_read_name` in BAM includes a trailing NUL).
const MAX_QNAME_LEN: usize = 254;

impl<'a> RecordRef<'a> {
    /// Splits a SAM alignment line (with the trailing `\r`/`\n` already removed) into its 11
    /// mandatory columns and the optional aux tail, without allocating.
    ///
    /// Validates column count, non-empty mandatory columns, QNAME length, and absence of a
    /// trailing TAB after QUAL.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the line has fewer than 11 columns, any mandatory
    /// column is empty, QNAME is longer than 254 bytes, or a trailing TAB follows QUAL with no
    /// auxiliary field.
    pub fn parse_line(line: &'a [u8]) -> io::Result<Self> {
        let mut tabs = [line.len(); 11];
        let mut iter = memchr::memchr_iter(b'\t', line);
        let mut pos = 0usize;
        for (i, slot) in tabs.iter_mut().enumerate().take(10) {
            let tab = iter.next().ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "SAM record has fewer than 11 columns (stopped at col {})",
                        i + 1
                    ),
                )
            })?;
            if i > 0 && tab == pos {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("empty mandatory SAM column {}", i + 1),
                ));
            }
            *slot = tab;
            pos = tab + 1;
        }
        // Optional 11th tab separating QUAL from optional aux tags.
        if let Some(tab) = iter.next() {
            tabs[10] = tab;
            if tab + 1 == line.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "trailing TAB after SAM QUAL column",
                ));
            }
        }
        if tabs[10] == pos {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "empty mandatory SAM column 11",
            ));
        }
        // QNAME is `*` or 1..=254 bytes; longer names cannot be represented in BAM.
        if tabs[0] == 0 || tabs[0] > MAX_QNAME_LEN {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "SAM QNAME must be 1..={MAX_QNAME_LEN} bytes (got {})",
                    tabs[0]
                ),
            ));
        }
        Ok(Self { line, tabs })
    }

    /// Returns the entire line this view was parsed from.
    #[inline]
    pub fn raw_line(&self) -> &'a [u8] {
        self.line
    }

    #[inline]
    fn col(&self, idx: usize) -> &'a [u8] {
        let start = if idx == 0 { 0 } else { self.tabs[idx - 1] + 1 };
        let end = self.tabs[idx];
        &self.line[start..end]
    }

    /// Raw QNAME column (`*` if missing).
    #[inline]
    pub fn raw_name(&self) -> &'a [u8] {
        self.col(0)
    }

    /// Read name (`None` if `*`).
    #[inline]
    pub fn name(&self) -> Option<&'a [u8]> {
        let q = self.col(0);
        (q != b"*").then_some(q)
    }

    /// Parses the FLAG column into [`Flags`].
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the column is not a decimal integer in
    /// `0..=65535`.
    #[inline]
    pub fn flags(&self) -> io::Result<Flags> {
        let bits = parse_u32_ascii(self.col(1))?;
        let bits = u16::try_from(bits)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "SAM FLAG exceeds u16"))?;
        Ok(Flags::from_bits(bits))
    }

    /// Reference sequence name (`None` if `*`).
    #[inline]
    pub fn reference_name(&self) -> Option<&'a [u8]> {
        let r = self.col(2);
        (r != b"*").then_some(r)
    }

    /// Parses POS, the 1-based leftmost mapping position (`None` if `0`).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the column is not a decimal integer in
    /// `0..=2147483647` (SAMv1 `[0, 2^31-1]`).
    #[inline]
    pub fn alignment_start(&self) -> io::Result<Option<u32>> {
        parse_position(self.col(3), "POS")
    }

    /// Parses MAPQ (`None` if `255`, meaning unavailable).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the column is not a decimal integer in
    /// `0..=255`.
    #[inline]
    pub fn mapping_quality(&self) -> io::Result<Option<u8>> {
        let m = parse_u32_ascii(self.col(4))?;
        let m = u8::try_from(m)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "SAM MAPQ exceeds u8"))?;
        Ok((m != 255).then_some(m))
    }

    /// Raw CIGAR column bytes (e.g. `b"100M"` or `b"*"`).
    #[inline]
    pub fn raw_cigar(&self) -> &'a [u8] {
        self.col(5)
    }

    /// Parses the CIGAR column into `dst`, clearing it first; `*` yields no operations.
    ///
    /// # Errors
    ///
    /// Same conditions as [`parse_cigar_into`].
    #[inline]
    pub fn cigar_into(&self, dst: &mut Vec<CigarOp>) -> io::Result<()> {
        parse_cigar_into(self.col(5), dst)
    }

    /// Raw RNEXT column (`*`, `=`, or reference name).
    #[inline]
    pub fn raw_mate_reference_name(&self) -> &'a [u8] {
        self.col(6)
    }

    /// Mate reference sequence name, resolving `=` to
    /// [`reference_name`](Self::reference_name) and `*` to `None`.
    #[inline]
    pub fn mate_reference_name(&self) -> Option<&'a [u8]> {
        let r = self.col(6);
        if r == b"*" {
            None
        } else if r == b"=" {
            self.reference_name()
        } else {
            Some(r)
        }
    }

    /// Parses PNEXT, the 1-based mate mapping position (`None` if `0`).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the column is not a decimal integer in
    /// `0..=2147483647` (SAMv1 `[0, 2^31-1]`).
    #[inline]
    pub fn mate_alignment_start(&self) -> io::Result<Option<u32>> {
        parse_position(self.col(7), "PNEXT")
    }

    /// Parses TLEN, the signed observed template length.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the column is not a decimal integer in the `i32`
    /// range.
    #[inline]
    pub fn template_length(&self) -> io::Result<i32> {
        parse_i32_ascii(self.col(8))
    }

    /// Raw SEQ column (`*` if absent).
    #[inline]
    pub fn raw_sequence(&self) -> &'a [u8] {
        self.col(9)
    }

    /// Sequence bytes (empty slice when `*`).
    #[inline]
    pub fn sequence(&self) -> &'a [u8] {
        let s = self.col(9);
        if s == b"*" { &[] } else { s }
    }

    /// Raw QUAL column (`*` if absent).
    #[inline]
    pub fn raw_quality_scores(&self) -> &'a [u8] {
        self.col(10)
    }

    /// QUAL bytes as written, ASCII Phred+33 (empty slice when `*`).
    #[inline]
    pub fn quality_scores(&self) -> &'a [u8] {
        let q = self.col(10);
        if q == b"*" { &[] } else { q }
    }

    /// Optional aux fields as written, TAB-delimited (empty if there are none).
    #[inline]
    pub fn raw_aux(&self) -> &'a [u8] {
        if self.tabs[10] < self.line.len() {
            &self.line[self.tabs[10] + 1..]
        } else {
            &[]
        }
    }

    /// Iterates over optional `TAG:TYPE:VALUE` auxiliary fields as borrowed
    /// `(tag, type_byte, raw_value)` tuples without allocating.
    ///
    /// Fields lacking the 5-byte `XX:T:` header prefix are skipped. Values are returned verbatim
    /// without decoding or validation; use [`parse_aux`](Self::parse_aux) for full validation.
    #[inline]
    pub fn aux_text_iter(&self) -> AuxTextIter<'a> {
        AuxTextIter::new(self.raw_aux())
    }

    /// Returns the raw `(type_byte, value_bytes)` of the first optional auxiliary field matching
    /// `tag`, without allocating or decoding unrelated fields.
    ///
    /// Returns `None` if `tag` is absent or does not have a valid `XX:T:` prefix.
    #[inline]
    pub fn aux_get_raw(&self, tag: Tag) -> Option<(u8, &'a [u8])> {
        self.aux_text_iter()
            .find_map(|(t, ty, val)| (t == tag).then_some((ty, val)))
    }

    /// Parses all optional `TAG:TYPE:VALUE` fields into owned values, in line order.
    ///
    /// # Errors
    ///
    /// Same conditions as [`parse_aux_text_fields`].
    pub fn parse_aux(&self) -> io::Result<Vec<(Tag, AuxValueBuf)>> {
        parse_aux_text_fields(self.raw_aux())
    }

    /// Decodes this view into `dst`, clearing it first and reusing its allocations.
    ///
    /// QNAME `*` becomes an empty name. QUAL is converted from Phred+33 to raw Phred scores.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if a numeric column or the CIGAR is malformed, QUAL
    /// is present without SEQ or with a different length, a QUAL byte is outside `!..=~` (raw Phred
    /// `0..=93`), or an aux field is invalid or repeated. The contents of `dst` are unspecified
    /// after an error.
    pub fn decode_into(&self, dst: &mut Record) -> io::Result<()> {
        let mut ref_buf = dst.reference_name.take();
        let mut mate_ref_buf = dst.mate_reference_name.take();
        dst.clear();
        if let Some(n) = self.name() {
            dst.name.extend_from_slice(n);
        }
        dst.flags = self.flags()?;
        assign_opt_bytes(&mut ref_buf, self.reference_name());
        dst.reference_name = ref_buf;
        dst.alignment_start = self.alignment_start()?;
        dst.mapping_quality = self.mapping_quality()?;
        self.cigar_into(&mut dst.cigar)?;
        assign_opt_bytes(&mut mate_ref_buf, self.mate_reference_name());
        dst.mate_reference_name = mate_ref_buf;
        dst.mate_alignment_start = self.mate_alignment_start()?;
        dst.template_length = self.template_length()?;
        dst.sequence.extend_from_slice(self.sequence());
        let qa = self.quality_scores();
        if !qa.is_empty() && dst.sequence.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "SAM QUAL is present but SEQ is `*`",
            ));
        }
        if !qa.is_empty() && qa.len() != dst.sequence.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "SAM QUAL length {} does not match SEQ length {}",
                    qa.len(),
                    dst.sequence.len()
                ),
            ));
        }
        if !qa.is_empty() {
            dst.quality_scores.reserve(qa.len());
            let spare = &mut dst.quality_scores.spare_capacity_mut()[..qa.len()];
            let mut max_q = 0u8;
            for (d, &b) in spare.iter_mut().zip(qa) {
                let q = b.wrapping_sub(33);
                d.write(q);
                max_q = max_q.max(q);
            }
            if max_q > 93 {
                let pos = qa
                    .iter()
                    .position(|&b| b.wrapping_sub(33) > 93)
                    .unwrap_or(0);
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("SAM quality byte 0x{:02x} outside Phred+33 range", qa[pos]),
                ));
            }
            // SAFETY: `dst.quality_scores` is empty and every element of `spare[..qa.len()]`
            // was initialized in the loop above.
            unsafe {
                dst.quality_scores.set_len(qa.len());
            }
        }
        let aux_raw = self.raw_aux();
        if !aux_raw.is_empty() {
            parse_aux_text_fields_into(aux_raw, &mut dst.aux)?;
        }
        Ok(())
    }
}

/// Owned, reusable SAM v1 alignment record.
///
/// Positions are 1-based as in SAM text, and qualities are raw Phred scores (not +33).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Record {
    /// Read name (`QNAME`; empty formats as `*`).
    pub name: Vec<u8>,
    /// Bitwise SAM [`Flags`].
    pub flags: Flags,
    /// Reference sequence name (`RNAME`; `None` formats as `*`).
    pub reference_name: Option<Vec<u8>>,
    /// 1-based leftmost alignment position (`POS`; `None` formats as `0`).
    pub alignment_start: Option<u32>,
    /// Mapping quality (`MAPQ`; `None` formats as `255`).
    pub mapping_quality: Option<u8>,
    /// Parsed CIGAR operations (empty formats as `*`).
    pub cigar: Vec<CigarOp>,
    /// Mate reference sequence name (`RNEXT`; `None` formats as `*`; equal to
    /// `reference_name` formats as `=`).
    pub mate_reference_name: Option<Vec<u8>>,
    /// 1-based mate alignment position (`PNEXT`; `None` formats as `0`).
    pub mate_alignment_start: Option<u32>,
    /// Observed template length (`TLEN`).
    pub template_length: i32,
    /// ASCII nucleotide sequence (`SEQ`; empty formats as `*`).
    pub sequence: Vec<u8>,
    /// Raw Phred quality scores (`QUAL` without the +33 offset, `0..=93`; empty formats as
    /// `*`).
    pub quality_scores: Vec<u8>,
    /// Optional auxiliary fields (`TAG:TYPE:VALUE`).
    pub aux: Vec<(Tag, AuxValueBuf)>,
}

impl Record {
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
        ont_st -> &str = ONT_START_TIME;
        /// ONT parent read ID (`pi` tag).
        ont_pi -> &str = ONT_PARENT_ID;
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
        cell_barcode -> &str = CELL_BARCODE;
        /// UMI bases, possibly corrected (`RX` tag).
        umi_bases -> &str = UMI_BASES;
        /// Phred+33 qualities of the UMI bases (`QX` tag).
        umi_quality -> &str = UMI_QUALITY;
        /// UMI bases as sequenced when `RX` holds corrected bases (`OX` tag).
        original_umi_bases -> &str = ORIGINAL_UMI_BASES;
        /// Molecular identifier (`MI` tag).
        molecular_identifier -> &str = MOLECULAR_IDENTIFIER;
        /// Corrected UMI written by 10x Genomics Cell Ranger (`UB` tag).
        corrected_umi -> &str = CORRECTED_UMI;
    }

    /// Creates an empty record; equivalent to [`Default::default`].
    pub fn new() -> Self {
        Self::default()
    }

    /// Resets every field to its empty or default value, keeping allocated capacity.
    pub fn clear(&mut self) {
        self.name.clear();
        self.flags = Flags::empty();
        self.reference_name = None;
        self.alignment_start = None;
        self.mapping_quality = None;
        self.cigar.clear();
        self.mate_reference_name = None;
        self.mate_alignment_start = None;
        self.template_length = 0;
        self.sequence.clear();
        self.quality_scores.clear();
        self.aux.clear();
    }

    /// Returns the value of the first auxiliary field with `tag`, or `None` if absent.
    ///
    /// The `aux_*` methods are the low-level layer: they take a [`Tag`] and the stored value and
    /// check nothing. The tag methods ([`tag`](Self::tag), [`tag_raw`](Self::tag_raw),
    /// [`set_tag`](Self::set_tag), [`remove_tag`](Self::remove_tag), ...) accept any key type,
    /// convert values, check that written values are valid SAM, and match the BAM record and
    /// builder methods of `okazaki-bam`.
    pub fn aux_get(&self, tag: Tag) -> Option<&AuxValueBuf> {
        self.aux.iter().find(|(t, _)| *t == tag).map(|(_, v)| v)
    }

    /// Returns the value of the first auxiliary field with `tag` mutably, or `None` if absent.
    pub fn aux_get_mut(&mut self, tag: Tag) -> Option<&mut AuxValueBuf> {
        self.aux.iter_mut().find(|(t, _)| *t == tag).map(|(_, v)| v)
    }

    /// Sets auxiliary field `tag` to `value`: the first field with `tag` is replaced in place,
    /// keeping its position, or the field is appended if absent. Returns the replaced value.
    pub fn aux_insert(&mut self, tag: Tag, value: AuxValueBuf) -> Option<AuxValueBuf> {
        match self.aux_get_mut(tag) {
            Some(slot) => Some(std::mem::replace(slot, value)),
            None => {
                self.aux.push((tag, value));
                None
            },
        }
    }

    /// Removes the first auxiliary field with `tag`, keeping the order of the others, and
    /// returns its value, or `None` if absent.
    pub fn aux_remove(&mut self, tag: Tag) -> Option<AuxValueBuf> {
        let i = self.aux.iter().position(|(t, _)| *t == tag)?;
        Some(self.aux.remove(i).1)
    }

    /// Returns the value of auxiliary `tag` converted to `T` (e.g. `rec.tag::<f32>("rq")?`), or
    /// `Ok(None)` if the tag is absent. See [`FromAuxValue`] for the types each Rust type accepts.
    ///
    /// The BAM `RecordRef::tag` of `okazaki-bam` has the same signature.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the key is not 2 bytes long, and
    /// [`io::ErrorKind::InvalidData`] if the tag is present but its value does not convert to `T`
    /// (a different type, or an integer out of `T`'s range).
    pub fn tag<'a, T: FromAuxValue<'a>>(&'a self, tag: impl AsTag) -> io::Result<Option<T>> {
        let tag = lookup_tag(tag)?;
        match self.aux_get(tag) {
            None => Ok(None),
            Some(value) => T::from_aux_value_buf(value)
                .map(Some)
                .ok_or_else(|| type_mismatch::<T>(tag, value.type_code())),
        }
    }

    /// Returns the value of auxiliary `tag` as stored, or `Ok(None)` if the tag is absent.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the key is not 2 bytes long.
    pub fn tag_raw(&self, tag: impl AsTag) -> io::Result<Option<&AuxValueBuf>> {
        Ok(self.aux_get(lookup_tag(tag)?))
    }

    /// Sets auxiliary `tag` to a typed value (e.g. `rec.set_tag("rq", 0.995)?`), replacing the
    /// first field with `tag` in place and removing any later copy, or appending the field.
    /// Returns the replaced value of the first field. See
    /// [`IntoAuxValue`] for the SAM type each Rust type is written as.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `tag` does not match `[A-Za-z][A-Za-z0-9]` or
    /// `value` cannot be stored (see [`IntoAuxValue::into_aux_value`]). The record is unchanged
    /// on error.
    pub fn set_tag(
        &mut self,
        tag: impl AsTag,
        value: impl IntoAuxValue,
    ) -> io::Result<Option<AuxValueBuf>> {
        let tag = write_tag(tag)?;
        let value = value.into_aux_value()?;
        let old = self.aux_insert(tag, value);
        if old.is_some() {
            self.remove_later_copies(tag);
        }
        Ok(old)
    }

    /// Removes every field with `tag` after the first.
    fn remove_later_copies(&mut self, tag: Tag) {
        let mut seen = false;
        self.aux.retain(|(t, _)| {
            if *t != tag {
                return true;
            }
            !std::mem::replace(&mut seen, true)
        });
    }

    /// Removes every auxiliary field with `tag`, returning the value of the first, or `Ok(None)`
    /// if it was absent. The `okazaki-bam` record builder and editor also remove every copy.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the key is not 2 bytes long.
    pub fn remove_tag(&mut self, tag: impl AsTag) -> io::Result<Option<AuxValueBuf>> {
        let tag = lookup_tag(tag)?;
        let first = self.aux_remove(tag);
        if first.is_some() {
            self.aux.retain(|(t, _)| *t != tag);
        }
        Ok(first)
    }

    /// Keeps only the auxiliary fields whose tag is in `keep`, in their order.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if a key is not 2 bytes long; the record is then
    /// unchanged.
    pub fn retain_tags<K: AsTag>(&mut self, keep: impl IntoIterator<Item = K>) -> io::Result<()> {
        let keep = lookup_tags(keep)?;
        self.aux.retain(|(t, _)| keep.contains(t));
        Ok(())
    }

    /// Removes every auxiliary field whose tag is in `drop`, keeping the order of the others (for
    /// example `rec.strip_tags(Tag::PB_KINETICS)?`).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if a key is not 2 bytes long; the record is then
    /// unchanged.
    pub fn strip_tags<K: AsTag>(&mut self, drop: impl IntoIterator<Item = K>) -> io::Result<()> {
        let drop = lookup_tags(drop)?;
        self.aux.retain(|(t, _)| !drop.contains(t));
        Ok(())
    }

    /// Renames the first auxiliary field with tag `from` to `to` in place, removing any other
    /// field with tag `to`. Returns `Ok(false)`, leaving the record unchanged, if `from` is
    /// absent.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `from` is not 2 bytes long or `to` does not
    /// match `[A-Za-z][A-Za-z0-9]`.
    pub fn rename_tag(&mut self, from: impl AsTag, to: impl AsTag) -> io::Result<bool> {
        let from = lookup_tag(from)?;
        let to = write_tag(to)?;
        let Some(pos) = self.aux.iter().position(|(t, _)| *t == from) else {
            return Ok(false);
        };
        if from == to {
            return Ok(true);
        }
        self.aux[pos].0 = to;
        let mut idx = 0;
        self.aux.retain(|(t, _)| {
            let keep = idx == pos || *t != to;
            idx += 1;
            keep
        });
        Ok(true)
    }

    /// Evaluates a composable [`TagPredicate`] against this record.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the predicate names a key that is not 2 bytes
    /// long.
    pub fn matches_tag(&self, predicate: &TagPredicate) -> io::Result<bool> {
        predicate.matches_sam(self)
    }

    /// Appends this record to `out` as a SAM v1 alignment line terminated by `\n`.
    ///
    /// Missing values are written as `*`, `0`, or `255` as documented on each field. RNEXT is
    /// written as `=` when it equals RNAME, and qualities are clamped to 93 before adding 33.
    /// Values are not validated, so a record with embedded TABs or newlines yields invalid
    /// SAM.
    pub fn format_into(&self, out: &mut Vec<u8>) {
        let est = self.name.len().max(1)
            + self.reference_name.as_ref().map_or(1, Vec::len)
            + self.mate_reference_name.as_ref().map_or(1, Vec::len)
            + self.cigar.len() * 4
            + self.sequence.len().max(1)
            + self.quality_scores.len().max(1)
            + self.aux.len() * 12
            + 48;
        out.reserve(est);

        // 1. QNAME
        if self.name.is_empty() {
            out.push(b'*');
        } else {
            out.extend_from_slice(&self.name);
        }
        out.push(b'\t');

        // 2. FLAG
        push_u32(out, u32::from(self.flags.bits()));
        out.push(b'\t');

        // 3. RNAME
        match self.reference_name.as_deref() {
            Some(r) if !r.is_empty() => out.extend_from_slice(r),
            _ => out.push(b'*'),
        }
        out.push(b'\t');

        // 4. POS (1-based, 0 if missing)
        push_u32(out, self.alignment_start.unwrap_or(0));
        out.push(b'\t');

        // 5. MAPQ (255 if missing)
        push_u32(out, u32::from(self.mapping_quality.unwrap_or(255)));
        out.push(b'\t');

        // 6. CIGAR
        if self.cigar.is_empty() {
            out.push(b'*');
        } else {
            for op in &self.cigar {
                push_u32(out, op.len());
                out.push(op.kind().as_byte());
            }
        }
        out.push(b'\t');

        // 7. RNEXT (`=` if equal to RNAME)
        match (&self.mate_reference_name, &self.reference_name) {
            (Some(rn), Some(r)) if !rn.is_empty() && rn == r => out.push(b'='),
            (Some(rn), _) if !rn.is_empty() => out.extend_from_slice(rn),
            _ => out.push(b'*'),
        }
        out.push(b'\t');

        // 8. PNEXT
        push_u32(out, self.mate_alignment_start.unwrap_or(0));
        out.push(b'\t');

        // 9. TLEN
        push_i32(out, self.template_length);
        out.push(b'\t');

        // 10. SEQ
        if self.sequence.is_empty() {
            out.push(b'*');
        } else {
            out.extend_from_slice(&self.sequence);
        }
        out.push(b'\t');

        // 11. QUAL (Phred+33, clamped at 93)
        if self.quality_scores.is_empty() {
            out.push(b'*');
        } else {
            let len = self.quality_scores.len();
            out.reserve(len);
            let base = out.len();
            let spare = &mut out.spare_capacity_mut()[..len];
            for (d, &q) in spare.iter_mut().zip(&self.quality_scores) {
                d.write(q.min(93) + 33);
            }
            // SAFETY: every element of `spare[..len]` was initialized in the loop above.
            unsafe {
                out.set_len(base + len);
            }
        }

        // 12+. Optional AUX fields
        for (tag, val) in &self.aux {
            out.push(b'\t');
            format_aux_buf_text(out, *tag, val);
        }

        out.push(b'\n');
    }
}

impl fmt::Display for Record {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut buf = Vec::new();
        self.format_into(&mut buf);
        if buf.last() == Some(&b'\n') {
            buf.pop();
        }
        f.write_str(&String::from_utf8_lossy(&buf))
    }
}
