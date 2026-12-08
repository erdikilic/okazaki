//! BAM record construction from individual fields ([`RecordBuilder`]) and copying of an existing
//! record with selected changes ([`RecordEditor`]).

use std::io;

use okazaki_sam::{self as sam, AuxArrayBuf, AuxValueBuf, CigarKind, CigarOp, Flags, Header, Tag};

use crate::record::{Record, RecordRef, UNMAPPED_BIN, lookup_tag, reg2bin, write_tag};
use crate::simd;

mod clip;
mod editor;

pub use clip::ClipMode;
pub use editor::RecordEditor;

/// Builds a BAM v1 record (aligned or unaligned) from individual fields.
///
/// The defaults describe an unmapped, unplaced record: name `*`, flags
/// [`Flags::UNMAPPED`], reference and mate reference `-1`, positions `-1`, MAPQ `255`, template
/// length `0`, and empty CIGAR, SEQ, QUAL and auxiliary data.
///
/// The `bin` field is computed with [`reg2bin`] from the position and the CIGAR reference span.
/// CIGARs with more than 65,535 operations are stored with the SAMv1 §4.2.2 convention: the inline
/// CIGAR becomes `<l_seq>S<ref_span>N` and the full CIGAR is appended as a `CG:B:I` auxiliary
/// field after the other auxiliary fields.
#[derive(Debug, Clone)]
pub struct RecordBuilder {
    /// `-1` means unavailable. Checked against the BAM range on encoding.
    reference_id: i64,
    /// 0-based position; `-1` means unavailable. Checked against the BAM range on encoding.
    pos: i64,
    mapping_quality: u8,
    flags: Flags,
    /// `-1` means unavailable. Checked on encoding.
    mate_reference_id: i64,
    /// 0-based mate position; `-1` means unavailable. Checked on encoding.
    mate_pos: i64,
    template_length: i32,
    name: Vec<u8>,
    cigar: Vec<CigarOp>,
    sequence: Vec<u8>,
    quality_scores: Vec<u8>,
    aux: Vec<(Tag, AuxValueBuf)>,
    /// First error from a typed tag method (all of kind `InvalidInput`), returned when encoding.
    error: Option<String>,
}

impl Default for RecordBuilder {
    fn default() -> Self {
        Self {
            reference_id: -1,
            pos: -1,
            mapping_quality: 255,
            flags: Flags::UNMAPPED,
            mate_reference_id: -1,
            mate_pos: -1,
            template_length: 0,
            name: b"*".to_vec(),
            cigar: Vec::new(),
            sequence: Vec::new(),
            quality_scores: Vec::new(),
            aux: Vec::new(),
            error: None,
        }
    }
}

impl RecordBuilder {
    /// Creates a builder with the default field values listed on [`RecordBuilder`].
    pub fn new() -> Self {
        Self::default()
    }

    /// Creates a builder holding every field of `record`, to build a changed copy.
    ///
    /// A CIGAR stored in a `CG` field becomes the builder's CIGAR and the `CG` field is dropped;
    /// [`encode_into`](Self::encode_into) stores it in `CG` again if it still has more than
    /// 65,535 operations. Absent qualities (`0xFF`) become empty. Building without changes
    /// gives the bytes of `record` when its `bin` is the one computed from position and CIGAR.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if a CIGAR operation code is invalid or an
    /// auxiliary field is malformed.
    pub fn from_record(record: RecordRef<'_>) -> io::Result<Self> {
        let (cigar, cigar_in_aux) = record.resolve_cigar()?;
        let cigar = cigar.iter().collect::<io::Result<Vec<_>>>()?;
        let mut aux = Vec::new();
        for field in record.aux_iter() {
            let field = field?;
            if !(cigar_in_aux && field.tag == Tag::CIGAR_OVERFLOW) {
                aux.push((field.tag, field.value.to_owned_buf()));
            }
        }
        let quality_scores = if record.quality_scores_absent() {
            Vec::new()
        } else {
            record.quality_scores().to_vec()
        };
        Ok(Self {
            reference_id: i64::from(record.raw_reference_id()),
            pos: i64::from(record.raw_alignment_start()),
            mapping_quality: record.raw_mapping_quality(),
            flags: record.flags(),
            mate_reference_id: i64::from(record.raw_mate_reference_id()),
            mate_pos: i64::from(record.raw_mate_alignment_start()),
            template_length: record.template_length(),
            name: record.raw_name().to_vec(),
            cigar,
            sequence: record.sequence_to_vec(),
            quality_scores,
            aux,
            error: None,
        })
    }

    /// Creates a builder from a SAM record, resolving reference names to indices with `header`.
    ///
    /// An empty name becomes `*`. [`RecordRef::to_sam_record`] converts the other way.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if a reference name is not in `header`.
    pub fn from_sam_record(record: &sam::Record, header: &Header) -> io::Result<Self> {
        let id = |name: &Option<Vec<u8>>| -> io::Result<i64> {
            let Some(name) = name else { return Ok(-1) };
            header
                .reference_id(name)
                .map(reference_index)
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "reference {} is not in the header",
                            String::from_utf8_lossy(name)
                        ),
                    )
                })
        };
        Ok(Self {
            reference_id: id(&record.reference_name)?,
            pos: record.alignment_start.map_or(-1, |p| i64::from(p) - 1),
            mapping_quality: record.mapping_quality.unwrap_or(255),
            flags: record.flags,
            mate_reference_id: id(&record.mate_reference_name)?,
            mate_pos: record.mate_alignment_start.map_or(-1, |p| i64::from(p) - 1),
            template_length: record.template_length,
            name: if record.name.is_empty() {
                b"*".to_vec()
            } else {
                record.name.clone()
            },
            cigar: record.cigar.clone(),
            sequence: record.sequence.clone(),
            quality_scores: record.quality_scores.clone(),
            aux: record.aux.clone(),
            error: None,
        })
    }

    /// Sets the read name, without the trailing NUL; must be 1 to 254 bytes when encoding.
    #[must_use]
    pub fn set_name(mut self, name: impl AsRef<[u8]>) -> Self {
        self.name = name.as_ref().to_vec();
        self
    }

    /// Sets the alignment flags.
    #[must_use]
    pub fn set_flags(mut self, flags: Flags) -> Self {
        self.flags = flags;
        self
    }

    /// Sets the 0-based reference sequence index (`None` stores `-1`).
    #[must_use]
    pub fn set_reference_id(mut self, reference_id: Option<usize>) -> Self {
        self.reference_id = reference_id.map_or(-1, reference_index);
        self
    }

    /// Sets the 1-based alignment start (SAM POS). `None` and `Some(0)` store `-1`
    /// (unavailable).
    #[must_use]
    pub fn set_alignment_start(mut self, alignment_start: Option<u32>) -> Self {
        self.pos = alignment_start.map_or(-1, |p| i64::from(p) - 1);
        self
    }

    /// Sets the mapping quality (`None` stores `255`, meaning unavailable).
    #[must_use]
    pub fn set_mapping_quality(mut self, mapping_quality: Option<u8>) -> Self {
        self.mapping_quality = mapping_quality.unwrap_or(255);
        self
    }

    /// Sets the 0-based mate reference sequence index (`None` stores `-1`).
    #[must_use]
    pub fn set_mate_reference_id(mut self, reference_id: Option<usize>) -> Self {
        self.mate_reference_id = reference_id.map_or(-1, reference_index);
        self
    }

    /// Sets the 1-based mate alignment start (SAM PNEXT). `None` and `Some(0)` store `-1`
    /// (unavailable).
    #[must_use]
    pub fn set_mate_alignment_start(mut self, alignment_start: Option<u32>) -> Self {
        self.mate_pos = alignment_start.map_or(-1, |p| i64::from(p) - 1);
        self
    }

    /// Sets the observed template length (`TLEN`).
    #[must_use]
    pub fn set_template_length(mut self, template_length: i32) -> Self {
        self.template_length = template_length;
        self
    }

    /// Sets the CIGAR operations; an empty list means no CIGAR (`*`).
    #[must_use]
    pub fn set_cigar(mut self, ops: impl Into<Vec<CigarOp>>) -> Self {
        self.cigar = ops.into();
        self
    }

    /// Sets the sequence as ASCII bases.
    ///
    /// Bases are packed into the 4-bit BAM encoding as htslib does: case-insensitively, `U` as
    /// `T`, the digits `0123` as `ACGT`, and other characters outside `=ACMGRSVTWYHKDBN` as `N`.
    #[must_use]
    pub fn set_sequence(mut self, ascii: impl AsRef<[u8]>) -> Self {
        self.sequence = ascii.as_ref().to_vec();
        self
    }

    /// Sets raw Phred quality scores (no +33 offset). Leave empty for absent (`*` / `0xFF`).
    #[must_use]
    pub fn set_quality_scores(mut self, phred: impl AsRef<[u8]>) -> Self {
        self.quality_scores = phred.as_ref().to_vec();
        self
    }

    /// Records the first error of a typed tag method.
    fn fail(mut self, error: &io::Error) -> Self {
        self.error.get_or_insert_with(|| error.to_string());
        self
    }

    /// Sets auxiliary `tag` to a typed value (e.g. `.set_tag("rq", 0.995)`), replacing the first
    /// field with `tag` in place and removing any later copy, or appending the field, as
    /// `okazaki_sam::Record::set_tag` does.
    /// See [`sam::IntoAuxValue`] for the SAM type each Rust type is written as.
    ///
    /// A string (`&str`, `String`) is written as `Z`, while a byte slice or vector (`&[u8]`,
    /// `b"ACGT"`, `Vec<u8>`) is a `B:C` array of bytes, not a string as in noodles:
    ///
    /// ```
    /// use okazaki_bam::RecordBuilder;
    /// use okazaki_sam::Header;
    ///
    /// let rec = RecordBuilder::new()
    ///     .set_name("r1")
    ///     .set_tag("BC", "ACGT")
    ///     .set_tag("XB", b"ACGT")
    ///     .build()?;
    /// let sam = rec.as_ref().display(&Header::new()).to_string();
    /// assert!(sam.ends_with("\tBC:Z:ACGT\tXB:B:C,65,67,71,84"));
    /// # Ok::<(), std::io::Error>(())
    /// ```
    ///
    /// A `tag` that does not match `[A-Za-z][A-Za-z0-9]` or a value that cannot be stored (see
    /// [`sam::IntoAuxValue::into_aux_value`]) makes encoding fail with
    /// [`io::ErrorKind::InvalidInput`].
    #[must_use]
    pub fn set_tag(self, tag: impl sam::AsTag, value: impl sam::IntoAuxValue) -> Self {
        match write_tag(tag).and_then(|tag| Ok((tag, value.into_aux_value()?))) {
            Ok((tag, value)) => self.set_aux(tag, value),
            Err(e) => self.fail(&e),
        }
    }

    /// Removes every auxiliary field with `tag`. A key that is not 2 bytes long makes encoding
    /// fail with [`io::ErrorKind::InvalidInput`].
    #[must_use]
    pub fn remove_tag(self, tag: impl sam::AsTag) -> Self {
        match lookup_tag(tag) {
            Ok(tag) => self.remove_aux(tag),
            Err(e) => self.fail(&e),
        }
    }

    /// Removes every auxiliary field whose tag is in `drop`. A key that is not 2 bytes long makes
    /// encoding fail with [`io::ErrorKind::InvalidInput`].
    #[must_use]
    pub fn strip_tags<K: sam::AsTag>(mut self, drop: impl IntoIterator<Item = K>) -> Self {
        for key in drop {
            self = self.remove_tag(key);
        }
        self
    }

    /// Keeps only the auxiliary fields whose tag is in `keep`. A key that is not 2 bytes long
    /// makes encoding fail with [`io::ErrorKind::InvalidInput`].
    #[must_use]
    pub fn retain_tags<K: sam::AsTag>(mut self, keep: impl IntoIterator<Item = K>) -> Self {
        let mut tags = Vec::new();
        for key in keep {
            match lookup_tag(key) {
                Ok(tag) => tags.push(tag),
                Err(e) => return self.fail(&e),
            }
        }
        self.aux.retain(|(t, _)| tags.contains(t));
        self
    }

    /// Renames the first auxiliary field with tag `from` to `to`, removing any other field with
    /// tag `to`; does nothing if `from` is absent. A `from` key that is not 2 bytes long or a `to`
    /// that does not match `[A-Za-z][A-Za-z0-9]` makes encoding fail with
    /// [`io::ErrorKind::InvalidInput`].
    #[must_use]
    pub fn rename_tag(mut self, from: impl sam::AsTag, to: impl sam::AsTag) -> Self {
        let (from, to) = match lookup_tag(from).and_then(|from| Ok((from, write_tag(to)?))) {
            Ok(pair) => pair,
            Err(e) => return self.fail(&e),
        };
        if let Some(pos) = self.aux.iter().position(|(t, _)| *t == from)
            && from != to
        {
            self.aux[pos].0 = to;
            let mut idx = 0;
            self.aux.retain(|(t, _)| {
                let keep = idx == pos || *t != to;
                idx += 1;
                keep
            });
        }
        self
    }

    /// Appends an auxiliary field without checking the tag or the value. Fields are encoded in
    /// the order they were pushed; duplicate tags are not detected.
    #[must_use]
    pub fn push_aux(mut self, tag: Tag, value: AuxValueBuf) -> Self {
        self.aux.push((tag, value));
        self
    }

    /// Sets auxiliary field `tag`: the first field with `tag` is replaced in place and any later
    /// copy is removed, or the field is appended if absent. Neither the tag nor the value is
    /// checked; [`set_tag`](Self::set_tag) checks both.
    #[must_use]
    pub fn set_aux(mut self, tag: Tag, value: AuxValueBuf) -> Self {
        match self.aux.iter().position(|(t, _)| *t == tag) {
            Some(i) => {
                self.aux[i].1 = value;
                let mut idx = 0;
                self.aux.retain(|(t, _)| {
                    let keep = idx <= i || *t != tag;
                    idx += 1;
                    keep
                });
            },
            None => self.aux.push((tag, value)),
        }
        self
    }

    /// Removes every auxiliary field with `tag`.
    #[must_use]
    pub fn remove_aux(mut self, tag: Tag) -> Self {
        self.aux.retain(|(t, _)| *t != tag);
        self
    }

    /// Appends the encoded record to `dst` (without the 4-byte `block_size` prefix).
    ///
    /// When QUAL is empty and SEQ is not, QUAL is stored as `0xFF` bytes (absent).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if a typed tag method failed (see
    /// [`set_tag`](Self::set_tag)), if the name is empty or longer than 254 bytes,
    /// if QUAL is non-empty and its length differs from SEQ, if the reference index, mate
    /// reference index, alignment start, mate alignment start or alignment end exceeds
    /// `i32::MAX`, if SEQ is longer than `u32::MAX`, or if the CIGAR has more than 65,535
    /// operations while `self` already contains a `CG` auxiliary field or its reference span
    /// exceeds [`CigarOp::MAX_LEN`].
    /// Returns an error if a CIGAR operation length or an auxiliary value cannot be encoded. On
    /// error `dst` may contain a partially encoded record.
    pub fn encode_into(&self, dst: &mut Vec<u8>) -> io::Result<()> {
        if let Some(msg) = &self.error {
            return Err(io::Error::new(io::ErrorKind::InvalidInput, msg.clone()));
        }
        if self.name.is_empty() || self.name.len() > 254 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "BAM read name must be 1..=254 bytes",
            ));
        }
        if !self.quality_scores.is_empty() && self.quality_scores.len() != self.sequence.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "BAM QUAL length must equal SEQ length (or be empty)",
            ));
        }

        let mut ref_span = 0u64;
        for &op in &self.cigar {
            if op.kind().consumes_reference() {
                ref_span += u64::from(op.len());
            }
        }
        let reference_id = bam_i32(self.reference_id, "reference index")?;
        let mate_reference_id = bam_i32(self.mate_reference_id, "mate reference index")?;
        let pos = bam_i32(self.pos, "alignment start")?;
        let mate_pos = bam_i32(self.mate_pos, "mate alignment start")?;
        let effective_span = if self.flags.is_unmapped() {
            1u64
        } else {
            ref_span.max(1)
        };
        let bin = if pos < 0 {
            UNMAPPED_BIN
        } else {
            let end = i64::from(pos)
                .checked_add(i64::try_from(effective_span).unwrap_or(i64::MAX))
                .and_then(|v| i32::try_from(v).ok())
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "alignment end exceeds the BAM coordinate limit (i32::MAX)",
                    )
                })?;
            reg2bin(pos, end)
        };

        let long_cigar = self.cigar.len() > usize::from(u16::MAX);
        let inline_cigar_count: u16 = if long_cigar {
            2
        } else {
            self.cigar.len() as u16
        };

        let l_read_name = (self.name.len() + 1) as u8;
        let l_seq = u32::try_from(self.sequence.len())
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;

        let long_cigar_placeholder = if long_cigar {
            if self.aux.iter().any(|(tag, _)| *tag == Tag::CIGAR_OVERFLOW) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "cannot supply a CG aux field when CIGAR has more than 65535 operations",
                ));
            }
            let s_op = CigarOp::new(CigarKind::SoftClip, l_seq).to_bam_u32()?;
            let ref_span_u32 = u32::try_from(ref_span).map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "long CIGAR reference span exceeds 28-bit BAM limit",
                )
            })?;
            let n_op = CigarOp::new(CigarKind::Skip, ref_span_u32).to_bam_u32()?;
            Some((s_op, n_op))
        } else {
            None
        };

        let mut hdr = [0u8; 32];
        hdr[0..4].copy_from_slice(&reference_id.to_le_bytes());
        hdr[4..8].copy_from_slice(&pos.to_le_bytes());
        hdr[8] = l_read_name;
        hdr[9] = self.mapping_quality;
        hdr[10..12].copy_from_slice(&bin.to_le_bytes());
        hdr[12..14].copy_from_slice(&inline_cigar_count.to_le_bytes());
        hdr[14..16].copy_from_slice(&self.flags.bits().to_le_bytes());
        hdr[16..20].copy_from_slice(&l_seq.to_le_bytes());
        hdr[20..24].copy_from_slice(&mate_reference_id.to_le_bytes());
        hdr[24..28].copy_from_slice(&mate_pos.to_le_bytes());
        hdr[28..32].copy_from_slice(&self.template_length.to_le_bytes());

        let long_cigar_aux_bytes = if long_cigar {
            8 + self.cigar.len() * 4
        } else {
            0
        };
        dst.reserve(
            32 + usize::from(l_read_name)
                + usize::from(inline_cigar_count) * 4
                + self.sequence.len().div_ceil(2)
                + self.sequence.len()
                + self.aux.len() * 8
                + long_cigar_aux_bytes,
        );
        dst.extend_from_slice(&hdr);
        dst.extend_from_slice(&self.name);
        dst.push(0);

        if let Some((s_op, n_op)) = long_cigar_placeholder {
            dst.extend_from_slice(&s_op.to_le_bytes());
            dst.extend_from_slice(&n_op.to_le_bytes());
        } else {
            for &op in &self.cigar {
                dst.extend_from_slice(&op.to_bam_u32()?.to_le_bytes());
            }
        }

        simd::pack_seq(&self.sequence, dst);

        if self.quality_scores.is_empty() && !self.sequence.is_empty() {
            dst.resize(dst.len() + self.sequence.len(), 0xff);
        } else {
            dst.extend_from_slice(&self.quality_scores);
        }

        for (tag, val) in &self.aux {
            val.encode_bam(*tag, dst)?;
        }

        if long_cigar {
            let mut words = Vec::with_capacity(self.cigar.len());
            for &op in &self.cigar {
                words.push(op.to_bam_u32()?);
            }
            AuxValueBuf::Array(AuxArrayBuf::UInt32(words)).encode_bam(Tag::CIGAR_OVERFLOW, dst)?;
        }
        Ok(())
    }

    /// Builds an owned [`Record`].
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`RecordBuilder::encode_into`].
    pub fn build(&self) -> io::Result<Record> {
        let mut buf = Vec::new();
        self.encode_into(&mut buf)?;
        debug_assert!(crate::record::validate_record_bytes(&buf).is_ok());
        Ok(Record(buf))
    }
}

/// Widens a reference index for storage; indices beyond `i64::MAX` saturate and are rejected
/// on encoding like any other index above `i32::MAX`.
fn reference_index(i: usize) -> i64 {
    i64::try_from(i).unwrap_or(i64::MAX)
}

/// Converts a 0-based position or reference index (`-1` for unavailable) to its BAM `i32`
/// field.
fn bam_i32(value: i64, what: &str) -> io::Result<i32> {
    i32::try_from(value).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{what} exceeds the BAM limit (i32::MAX)"),
        )
    })
}
