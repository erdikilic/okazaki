//! `MD` (mismatching positions/bases) and `NM` (edit distance) tag computation for BAM records.
//!
//! Follows `samtools calmd` (`bam_md.c`):
//! - `M`, `=`, and `X` compare 4-bit base codes: the query base as stored in the record and the
//!   reference base through htslib's `seq_nt16_table`, so case is ignored, a reference `U` equals
//!   `T`, and the reference digits `0123` equal `ACGT`. A query `=` always matches; otherwise the
//!   bases match when their codes are equal and not `N`. A mismatch emits the uppercased reference
//!   character into `MD` and adds 1 to `NM`.
//! - `D` emits `^<ref_bases>` into `MD`, even for a zero-length op or at the end of the reference,
//!   and adds the number of reference bases emitted to `NM`.
//! - `I` adds the insertion length to `NM` without affecting `MD`.
//! - `N`, `S`, `H`, and `P` advance reference or query coordinates without affecting `MD` or `NM`.
//! - An alignment extending past the end of the supplied `reference` slice stops at its end, as
//!   `samtools calmd` does.

use std::io;

use okazaki_sam::CigarKind;

use crate::record::{RecordRef, push_u32};
use crate::simd::ASCII_TO_4BIT;

/// Computes the `(MD, NM)` auxiliary tag values for a mapped BAM record against a reference slice.
///
/// `reference` holds the reference sequence starting at 0-based coordinate `reference_start` and
/// covering the alignment span. Bases in `reference` are compared case-insensitively and written
/// in uppercase to `MD`.
///
/// # Example
///
/// ```
/// use okazaki_bam::{RecordBuilder, compute_md_nm};
/// use okazaki_sam::{CigarKind, CigarOp, Flags};
///
/// let record = RecordBuilder::new()
///     .set_name("r1")
///     .set_flags(Flags::empty())
///     .set_reference_id(Some(0))
///     .set_alignment_start(Some(1)) // 1-based -> 0-based pos 0
///     .set_cigar(vec![
///         CigarOp::new(CigarKind::Match, 3),
///         CigarOp::new(CigarKind::Deletion, 2),
///         CigarOp::new(CigarKind::Match, 3),
///     ])
///     .set_sequence("ACTGGG")
///     .build()?;
///
/// let (md, nm) = compute_md_nm(record.as_ref(), b"ACGAATTT", 0)?;
/// assert_eq!(md, b"2G0^AA0T0T0T0");
/// assert_eq!(nm, 6);
/// # Ok::<(), std::io::Error>(())
/// ```
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidInput`] if `record` is unmapped, has no alignment start, or
/// starts before `reference_start`. Returns [`io::ErrorKind::InvalidData`] if the CIGAR is
/// malformed or consumes more query bases than `record.sequence_len()`.
pub fn compute_md_nm(
    record: RecordRef<'_>,
    reference: &[u8],
    reference_start: u32,
) -> io::Result<(Vec<u8>, u32)> {
    if record.flags().is_unmapped() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "cannot compute MD/NM for an unmapped record",
        ));
    }
    let Some(aln_start) = record.zero_based_start() else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "cannot compute MD/NM for a record without an alignment start",
        ));
    };
    if aln_start < reference_start {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("alignment start {aln_start} precedes reference slice start {reference_start}"),
        ));
    }

    let mut ref_idx = (aln_start - reference_start) as usize;
    let mut query_idx = 0usize;
    let seq_len = record.sequence_len();
    let packed_seq = record.raw_sequence();
    let cigar = record.cigar()?;

    let mut md = Vec::with_capacity(16);
    let mut match_run: u32 = 0;
    let mut nm: u32 = 0;

    for op in cigar.iter() {
        let op = op?;
        let len = op.len() as usize;
        match op.kind() {
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                if query_idx.checked_add(len).is_none_or(|end| end > seq_len) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "CIGAR query length exceeds sequence length",
                    ));
                }
                let mut truncated = false;
                for _ in 0..len {
                    let Some(&ref_char) = reference.get(ref_idx) else {
                        truncated = true;
                        break;
                    };
                    let shift = if query_idx.is_multiple_of(2) { 4 } else { 0 };
                    let read_code = (packed_seq[query_idx / 2] >> shift) & 0x0f;
                    let ref_code = ASCII_TO_4BIT[usize::from(ref_char)];
                    if read_code != 0 && (read_code != ref_code || read_code == 15) {
                        push_u32(&mut md, match_run);
                        md.push(ref_char.to_ascii_uppercase());
                        match_run = 0;
                        nm = nm.saturating_add(1);
                    } else {
                        match_run = match_run.saturating_add(1);
                    }
                    ref_idx += 1;
                    query_idx += 1;
                }
                if truncated {
                    break;
                }
            },
            CigarKind::Deletion => {
                let rest = reference.get(ref_idx..).unwrap_or_default();
                let avail = len.min(rest.len());
                push_u32(&mut md, match_run);
                md.push(b'^');
                md.extend(rest[..avail].iter().map(u8::to_ascii_uppercase));
                match_run = 0;
                nm = nm.saturating_add(avail as u32);
                ref_idx += avail;
                if avail < len {
                    break;
                }
            },
            CigarKind::Insertion => {
                if query_idx.checked_add(len).is_none_or(|end| end > seq_len) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "CIGAR query length exceeds sequence length",
                    ));
                }
                query_idx += len;
                nm = nm.saturating_add(len as u32);
            },
            CigarKind::SoftClip => {
                if query_idx.checked_add(len).is_none_or(|end| end > seq_len) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "CIGAR query length exceeds sequence length",
                    ));
                }
                query_idx += len;
            },
            CigarKind::Skip => {
                ref_idx = ref_idx.saturating_add(len);
            },
            CigarKind::HardClip | CigarKind::Pad => {},
        }
    }

    push_u32(&mut md, match_run);
    Ok((md, nm))
}
