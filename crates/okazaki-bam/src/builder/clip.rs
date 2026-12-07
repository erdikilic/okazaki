//! Soft and hard clipping of alignment ends for [`RecordEditor`].

use std::io;

use okazaki_sam::{CigarKind, CigarOp};

use super::RecordEditor;
use crate::record::reg2bin;

/// How [`RecordEditor::clip_alignment_start`] and [`RecordEditor::clip_alignment_end`] clip
/// bases.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ClipMode {
    /// Convert the clipped bases to a soft clip (`S`); SEQ and QUAL keep every base.
    Soft,
    /// Convert the clipped bases, and any soft clip already at that end, to a hard clip (`H`)
    /// and remove those bases from SEQ and QUAL.
    Hard,
}

/// Result of clipping the leading end of a CIGAR.
struct LeadingClip {
    ops: Vec<CigarOp>,
    /// Reference bases the clip removes from the alignment at this end.
    ref_removed: u64,
    /// Bases to remove from this end of SEQ and QUAL.
    seq_removed: usize,
}

/// Clips `n` aligned read bases from the start of `ops`.
///
/// Existing hard and soft clips at the start are kept (and merged into the new clip). Read
/// bases are counted on `M`, `=`, `X` and `I` operations; an insertion that overlaps or directly
/// follows the clip point is clipped whole, and deletions, skips and padding at the new
/// boundary are dropped, so the remaining alignment starts with `M`, `=` or `X`.
fn clip_leading(ops: &[CigarOp], n: u32, mode: ClipMode) -> io::Result<LeadingClip> {
    let mut i = 0;
    let mut hard = 0u64;
    let mut soft = 0u64;
    while let Some(op) = ops.get(i).filter(|op| op.kind() == CigarKind::HardClip) {
        hard += u64::from(op.len());
        i += 1;
    }
    while let Some(op) = ops.get(i).filter(|op| op.kind() == CigarKind::SoftClip) {
        soft += u64::from(op.len());
        i += 1;
    }

    let mut remaining = u64::from(n);
    let mut clipped = 0u64;
    let mut ref_removed = 0u64;
    let mut split: Option<CigarOp> = None;
    while let Some(&op) = ops.get(i) {
        let len = u64::from(op.len());
        if len == 0 {
            i += 1;
            continue;
        }
        match op.kind() {
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                if remaining == 0 {
                    break;
                }
                let take = len.min(remaining);
                remaining -= take;
                clipped += take;
                ref_removed += take;
                i += 1;
                if take < len {
                    // `take < len <= u32::MAX`.
                    split = Some(CigarOp::new(op.kind(), (len - take) as u32));
                    break;
                }
            },
            CigarKind::Insertion => {
                remaining = remaining.saturating_sub(len);
                clipped += len;
                i += 1;
            },
            CigarKind::Deletion | CigarKind::Skip => {
                ref_removed += len;
                i += 1;
            },
            CigarKind::Pad => i += 1,
            CigarKind::SoftClip | CigarKind::HardClip => break,
        }
    }

    let rest = split.iter().chain(&ops[i..]);
    if !rest.clone().any(|op| {
        !op.is_empty()
            && matches!(
                op.kind(),
                CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch
            )
    }) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "clipping would leave no aligned bases",
        ));
    }

    let to_len = |v: u64| {
        u32::try_from(v).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidInput, "clip length exceeds u32::MAX")
        })
    };
    let mut out = Vec::with_capacity(ops.len() - i + 3);
    let seq_removed = match mode {
        ClipMode::Soft => {
            if hard > 0 {
                out.push(CigarOp::new(CigarKind::HardClip, to_len(hard)?));
            }
            if soft + clipped > 0 {
                out.push(CigarOp::new(CigarKind::SoftClip, to_len(soft + clipped)?));
            }
            0
        },
        ClipMode::Hard => {
            if hard + soft + clipped > 0 {
                out.push(CigarOp::new(
                    CigarKind::HardClip,
                    to_len(hard + soft + clipped)?,
                ));
            }
            // Bounded by the read length, which fits in `u32`.
            (soft + clipped) as usize
        },
    };
    out.extend(rest);
    Ok(LeadingClip {
        ops: out,
        ref_removed,
        seq_removed,
    })
}

/// Clipped CIGAR and the header fields and SEQ range that follow from it.
pub(super) struct ClipPlan {
    pub(super) cigar: Vec<CigarOp>,
    pub(super) pos: i32,
    pub(super) bin: u16,
    pub(super) seq_start: usize,
    pub(super) seq_end: usize,
}

impl RecordEditor<'_> {
    /// Computes the clipped CIGAR, `pos`, `bin` and SEQ range for the requested clips.
    pub(super) fn plan_clip(&self) -> io::Result<ClipPlan> {
        let src = self.src;
        let invalid = |msg: &str| io::Error::new(io::ErrorKind::InvalidInput, msg.to_owned());
        let pos = match (src.reference_id(), src.zero_based_start()) {
            (Some(_), Some(pos)) if !src.flags().is_unmapped() => u64::from(pos),
            _ => return Err(invalid("only mapped records can be clipped")),
        };
        if self.seq_range.is_some() {
            return Err(invalid("clipping cannot be combined with slicing SEQ/QUAL"));
        }
        let (cigar, cigar_in_aux) = src.resolve_cigar()?;
        if cigar_in_aux {
            return Err(invalid(
                "cannot clip a record whose CIGAR is stored in a CG tag",
            ));
        }
        if cigar.is_empty() {
            return Err(invalid("cannot clip a record without CIGAR operations"));
        }
        let mut ops = cigar.iter().collect::<io::Result<Vec<_>>>()?;
        let seq_len = src.sequence_len();
        let (_, query_len) = cigar.lengths()?;
        if seq_len != 0 && seq_len != query_len {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "CIGAR query length does not match the SEQ length",
            ));
        }

        let mut new_pos = pos;
        let mut front = 0;
        let mut back = 0;
        if let Some((n, mode)) = self.clip_start {
            let clip = clip_leading(&ops, n, mode)?;
            ops = clip.ops;
            new_pos += clip.ref_removed;
            front = clip.seq_removed;
        }
        if let Some((n, mode)) = self.clip_end {
            ops.reverse();
            let clip = clip_leading(&ops, n, mode)?;
            ops = clip.ops;
            ops.reverse();
            back = clip.seq_removed;
        }
        if ops.len() > usize::from(u16::MAX) {
            return Err(invalid("clipped CIGAR has more than 65535 operations"));
        }

        let ref_span: u64 = ops
            .iter()
            .filter(|op| op.kind().consumes_reference())
            .map(|op| u64::from(op.len()))
            .sum();
        let new_pos = i32::try_from(new_pos).map_err(|_| {
            invalid("clipped alignment start exceeds the BAM coordinate limit (i32::MAX)")
        })?;
        let end = i64::from(new_pos)
            .checked_add(i64::try_from(ref_span.max(1)).unwrap_or(i64::MAX))
            .and_then(|v| i32::try_from(v).ok())
            .ok_or_else(|| {
                invalid("clipped alignment end exceeds the BAM coordinate limit (i32::MAX)")
            })?;
        let (seq_start, seq_end) = if seq_len == 0 {
            (0, 0)
        } else {
            (front, seq_len - back)
        };
        Ok(ClipPlan {
            cigar: ops,
            pos: new_pos,
            bin: reg2bin(new_pos, end),
            seq_start,
            seq_end,
        })
    }
}
