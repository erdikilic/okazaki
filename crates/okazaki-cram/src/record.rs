//! Decoded alignment records.

use std::io;

use okazaki_bam::{self as bam, RecordBuilder};
use okazaki_sam as sam;
use okazaki_sam::{AuxValueBuf, CigarOp, Flags, FormatSam, Header, Tag};

/// An alignment record decoded from CRAM.
///
/// All fields are reconstructed: the sequence is rebuilt from the reference and the read
/// features, the CIGAR is derived from the features, attached mates are resolved, the read
/// group is restored as an `RG` auxiliary field, and `MD` and `NM` are computed when not
/// stored (see [`Reader::set_generate_md_nm`](crate::Reader::set_generate_md_nm)). Positions
/// are 1-based, as in SAM text.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Record {
    /// Read name. Names that were not stored are generated; see
    /// [`Reader::set_name_prefix`](crate::Reader::set_name_prefix).
    pub name: Vec<u8>,
    /// SAM flags.
    pub flags: Flags,
    /// Reference sequence index into the header's `@SQ` lines.
    pub reference_id: Option<usize>,
    /// 1-based leftmost reference position.
    pub alignment_start: Option<u32>,
    /// Mapping quality; `None` means 255 (unavailable).
    pub mapping_quality: Option<u8>,
    /// CIGAR operations; empty for unmapped reads.
    pub cigar: Vec<CigarOp>,
    /// Reference sequence index of the mate.
    pub mate_reference_id: Option<usize>,
    /// 1-based leftmost reference position of the mate.
    pub mate_alignment_start: Option<u32>,
    /// Observed template length.
    pub template_length: i32,
    /// Bases as ASCII; empty when the sequence is not stored (`*`).
    pub sequence: Vec<u8>,
    /// Raw Phred quality scores; empty when absent (`*`).
    pub quality_scores: Vec<u8>,
    /// Auxiliary fields in stored order, followed by `RG` when the record has a read group.
    pub aux: Vec<(Tag, AuxValueBuf)>,
}

impl Record {
    /// Returns the 1-based inclusive end of the alignment on the reference, from the alignment
    /// start and the reference-consuming CIGAR operations. Unmapped records and records without
    /// a position return `None`.
    pub fn alignment_end(&self) -> Option<u32> {
        let start = self.alignment_start?;
        if self.flags.is_unmapped() {
            return None;
        }
        let span: u32 = self
            .cigar
            .iter()
            .filter(|op| op.kind().consumes_reference())
            .fold(0u32, |acc, op| acc.saturating_add(op.len()));
        Some(start.saturating_add(span.max(1) - 1))
    }

    /// Converts a BAM record.
    ///
    /// A CIGAR stored in a `CG` field becomes the record's CIGAR and the `CG` field is dropped.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] for a malformed CIGAR or auxiliary field.
    pub fn from_bam_record(record: bam::RecordRef<'_>) -> io::Result<Self> {
        let resolved = record.cigar()?;
        let cigar_in_aux = !std::ptr::eq(resolved.as_bytes(), record.raw_cigar());
        let cigar = resolved.iter().collect::<io::Result<Vec<_>>>()?;
        let aux = record
            .aux_iter()
            .filter(|f| !(cigar_in_aux && f.as_ref().is_ok_and(|f| f.tag == Tag::CIGAR_OVERFLOW)))
            .map(|f| f.map(|f| (f.tag, f.value.to_owned_buf())))
            .collect::<io::Result<Vec<_>>>()?;
        let quality_scores = if record.quality_scores_absent() {
            Vec::new()
        } else {
            record.quality_scores().to_vec()
        };
        Ok(Self {
            name: record.name().map_or_else(Vec::new, <[u8]>::to_vec),
            flags: record.flags(),
            reference_id: record.reference_id(),
            alignment_start: record.alignment_start(),
            mapping_quality: record.mapping_quality(),
            cigar,
            mate_reference_id: record.mate_reference_id(),
            mate_alignment_start: record.mate_alignment_start(),
            template_length: record.template_length(),
            sequence: record.sequence_to_vec(),
            quality_scores,
            aux,
        })
    }

    /// Converts a SAM record, resolving reference names to ids with `header`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] for a reference name that is not in the header.
    pub fn from_sam_record(record: &sam::Record, header: &Header) -> io::Result<Self> {
        let id = |name: &Option<Vec<u8>>| -> io::Result<Option<usize>> {
            let Some(name) = name else { return Ok(None) };
            header.reference_id(name).map(Some).ok_or_else(|| {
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
            name: record.name.clone(),
            flags: record.flags,
            reference_id: id(&record.reference_name)?,
            alignment_start: record.alignment_start,
            mapping_quality: record.mapping_quality,
            cigar: record.cigar.clone(),
            mate_reference_id: id(&record.mate_reference_name)?,
            mate_alignment_start: record.mate_alignment_start,
            template_length: record.template_length,
            sequence: record.sequence.clone(),
            quality_scores: record.quality_scores.clone(),
            aux: record.aux.clone(),
        })
    }

    /// Copies this record into a SAM record, clearing `dst` first and resolving reference ids to
    /// names with `header`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if a reference id is not in `header`. The contents
    /// of `dst` are unspecified after an error.
    pub fn to_sam_record_into(&self, header: &Header, dst: &mut sam::Record) -> io::Result<()> {
        let name_of = |id: Option<usize>| -> io::Result<Option<Vec<u8>>> {
            let Some(id) = id else { return Ok(None) };
            match header.references().get(id) {
                Some(r) => Ok(Some(r.name.clone())),
                None => Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "reference index {id} is not in the header ({} references)",
                        header.references().len()
                    ),
                )),
            }
        };
        dst.clear();
        dst.name.extend_from_slice(&self.name);
        dst.flags = self.flags;
        dst.reference_name = name_of(self.reference_id)?;
        dst.alignment_start = self.alignment_start;
        dst.mapping_quality = self.mapping_quality;
        dst.cigar.extend_from_slice(&self.cigar);
        dst.mate_reference_name = name_of(self.mate_reference_id)?;
        dst.mate_alignment_start = self.mate_alignment_start;
        dst.template_length = self.template_length;
        dst.sequence.extend_from_slice(&self.sequence);
        dst.quality_scores.extend_from_slice(&self.quality_scores);
        dst.aux.extend(self.aux.iter().cloned());
        Ok(())
    }

    /// Returns this record as a SAM record; see [`Record::to_sam_record_into`].
    ///
    /// # Errors
    ///
    /// As for [`Record::to_sam_record_into`].
    pub fn to_sam_record(&self, header: &Header) -> io::Result<sam::Record> {
        let mut dst = sam::Record::new();
        self.to_sam_record_into(header, &mut dst)?;
        Ok(dst)
    }

    /// Encodes this record as a BAM record.
    ///
    /// # Errors
    ///
    /// As for [`RecordBuilder::build`], for example when a field exceeds BAM limits.
    pub fn to_bam_record(&self) -> io::Result<bam::Record> {
        let mut builder = RecordBuilder::new()
            .set_name(&self.name)
            .set_flags(self.flags)
            .set_reference_id(self.reference_id)
            .set_alignment_start(self.alignment_start)
            .set_mapping_quality(self.mapping_quality)
            .set_mate_reference_id(self.mate_reference_id)
            .set_mate_alignment_start(self.mate_alignment_start)
            .set_template_length(self.template_length)
            .set_cigar(self.cigar.clone())
            .set_sequence(&self.sequence)
            .set_quality_scores(&self.quality_scores);
        for (tag, value) in &self.aux {
            builder = builder.push_aux(*tag, value.clone());
        }
        builder.build()
    }
}

impl FormatSam for Record {
    /// Formats the record through [`Record::to_sam_record`].
    fn format_sam_into(&self, header: &Header, out: &mut Vec<u8>) -> io::Result<()> {
        self.to_sam_record(header)?.format_into(out);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use okazaki_sam::CigarKind;

    use super::*;

    #[test]
    fn alignment_end_saturates_on_overflow() {
        let record = Record {
            alignment_start: Some(u32::MAX - 2),
            cigar: vec![
                CigarOp::new(CigarKind::Match, u32::MAX),
                CigarOp::new(CigarKind::Deletion, 10),
            ],
            ..Record::default()
        };
        assert_eq!(record.alignment_end(), Some(u32::MAX));
    }
}
