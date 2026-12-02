//! Reconstruction of the sequence, quality scores and CIGAR of a mapped read from its read
//! features and the reference.

use std::io;

use okazaki_sam::{CigarKind, CigarOp};

use super::md_nm::MdNm;
use super::{
    CF_NO_SEQUENCE, CF_QUALITY_AS_ARRAY, DEFAULT_QUALITY, Feature, Pending, ReferenceWindows,
};
use crate::num::invalid_data;
use crate::record::Record;

/// Builds the sequence, quality scores and CIGAR of a decoded record, and its MD and NM fields
/// when `reference_length` (the `@SQ` length of its reference) is given.
pub(super) fn finish_record(
    record: &mut Record,
    p: &mut Pending,
    windows: &ReferenceWindows,
    matrix: &crate::compression_header::SubstitutionMatrix,
    reference_length: Option<i64>,
) -> io::Result<()> {
    let rl = p.read_length;
    if record.flags.is_unmapped() {
        record.sequence = std::mem::take(&mut p.bases);
        record.quality_scores = std::mem::take(&mut p.scores);
        if record.quality_scores.iter().all(|&q| q == 0xff) {
            record.quality_scores.clear();
        }
        return Ok(());
    }

    let arena = &p.arena;
    let with_sequence = p.cram_flags & CF_NO_SEQUENCE == 0;
    let mut seq = if with_sequence {
        vec![b'N'; rl]
    } else {
        Vec::new()
    };
    // Reads that store scores for some bases only give the other bases a default score; reads
    // without any stored score have none (`*`).
    let has_scores = p.features.iter().any(|(_, f)| {
        matches!(
            f,
            Feature::ReadBase(..) | Feature::QualityScore(_) | Feature::Scores(..)
        )
    });
    let missing_score = if has_scores { DEFAULT_QUALITY } else { 0xff };
    let mut qual_from_features = vec![
        missing_score;
        if p.cram_flags & CF_QUALITY_AS_ARRAY == 0 {
            rl
        } else {
            0
        }
    ];
    let mut cigar: Vec<CigarOp> = Vec::new();
    let mut push_op = |kind: CigarKind, len: usize| {
        if len == 0 {
            return;
        }
        let len = len as u32;
        match cigar.last_mut() {
            Some(last) if last.kind() == kind => *last = CigarOp::new(kind, last.len() + len),
            _ => cigar.push(CigarOp::new(kind, len)),
        }
    };

    let ref_id = record.reference_id;
    let mut ref_pos = i64::from(record.alignment_start.unwrap_or(0));
    let mut md_nm = reference_length
        .filter(|_| with_sequence && ref_pos > 0)
        .map(|len| MdNm::new(windows, ref_id, len));
    // 1-based position of the next read base.
    let mut read_pos = 1usize;
    let range_err = || invalid_data("read feature lies outside the read");

    let copy_ref = |seq: &mut Vec<u8>, read_pos: usize, ref_pos: i64, n: usize| -> io::Result<()> {
        if with_sequence {
            let dst = seq
                .get_mut(read_pos - 1..read_pos - 1 + n)
                .ok_or_else(range_err)?;
            for (k, d) in dst.iter_mut().enumerate() {
                *d = windows.base(ref_id, ref_pos + k as i64);
            }
        }
        Ok(())
    };
    let copy_bytes = |seq: &mut Vec<u8>, read_pos: usize, bytes: &[u8]| -> io::Result<()> {
        if with_sequence {
            seq.get_mut(read_pos - 1..read_pos - 1 + bytes.len())
                .ok_or_else(range_err)?
                .copy_from_slice(bytes);
        }
        Ok(())
    };
    let set_qual = |q: &mut Vec<u8>, read_pos: usize, v: &[u8]| {
        if let Some(dst) = q.get_mut(read_pos - 1..read_pos - 1 + v.len()) {
            dst.copy_from_slice(v);
        }
    };

    for &(fpos, f) in &p.features {
        if fpos < read_pos {
            // Quality-only features may share a position with the preceding feature.
            match f {
                Feature::QualityScore(q) => {
                    set_qual(&mut qual_from_features, fpos.max(1), &[q]);
                    continue;
                },
                Feature::Scores(s, n) => {
                    set_qual(&mut qual_from_features, fpos.max(1), &arena[s..s + n]);
                    continue;
                },
                Feature::HardClip(n) => {
                    push_op(CigarKind::HardClip, n as usize);
                    continue;
                },
                Feature::Padding(n) => {
                    push_op(CigarKind::Pad, n as usize);
                    continue;
                },
                _ if fpos == 0 => return Err(range_err()),
                _ => {},
            }
        }
        if fpos > read_pos {
            let n = fpos - read_pos;
            copy_ref(&mut seq, read_pos, ref_pos, n)?;
            if let Some(m) = &mut md_nm {
                m.matches(ref_pos, n);
            }
            push_op(CigarKind::Match, n);
            read_pos += n;
            ref_pos += n as i64;
        }
        match f {
            Feature::ReadBase(base, q) => {
                copy_bytes(&mut seq, read_pos, &[base])?;
                if let Some(m) = &mut md_nm {
                    m.read_base(ref_pos);
                }
                set_qual(&mut qual_from_features, read_pos, &[q]);
                push_op(CigarKind::Match, 1);
                read_pos += 1;
                ref_pos += 1;
            },
            Feature::Substitution(code) => {
                if with_sequence {
                    let r = windows.base(ref_id, ref_pos);
                    copy_bytes(&mut seq, read_pos, &[matrix.read_base(r, code)])?;
                }
                if let Some(m) = &mut md_nm {
                    m.substitution(ref_pos);
                }
                push_op(CigarKind::Match, 1);
                read_pos += 1;
                ref_pos += 1;
            },
            Feature::Bases(s, n) => {
                copy_bytes(&mut seq, read_pos, &arena[s..s + n])?;
                if let Some(m) = &mut md_nm {
                    m.bases(ref_pos, n);
                }
                push_op(CigarKind::Match, n);
                read_pos += n;
                ref_pos += n as i64;
            },
            Feature::Insertion(s, n) => {
                copy_bytes(&mut seq, read_pos, &arena[s..s + n])?;
                if let Some(m) = &mut md_nm {
                    m.insertion(n);
                }
                push_op(CigarKind::Insertion, n);
                read_pos += n;
            },
            Feature::InsertBase(base) => {
                copy_bytes(&mut seq, read_pos, &[base])?;
                if let Some(m) = &mut md_nm {
                    m.insertion(1);
                }
                push_op(CigarKind::Insertion, 1);
                read_pos += 1;
            },
            Feature::SoftClip(s, n) => {
                copy_bytes(&mut seq, read_pos, &arena[s..s + n])?;
                push_op(CigarKind::SoftClip, n);
                read_pos += n;
            },
            Feature::Deletion(n) => {
                if let Some(m) = &mut md_nm {
                    m.deletion(ref_pos, n);
                }
                push_op(CigarKind::Deletion, n as usize);
                ref_pos += i64::from(n);
            },
            Feature::ReferenceSkip(n) => {
                push_op(CigarKind::Skip, n as usize);
                ref_pos += i64::from(n);
            },
            Feature::Padding(n) => push_op(CigarKind::Pad, n as usize),
            Feature::HardClip(n) => push_op(CigarKind::HardClip, n as usize),
            Feature::QualityScore(q) => set_qual(&mut qual_from_features, read_pos, &[q]),
            Feature::Scores(s, n) => set_qual(&mut qual_from_features, read_pos, &arena[s..s + n]),
        }
    }
    if read_pos <= rl {
        let n = rl - read_pos + 1;
        copy_ref(&mut seq, read_pos, ref_pos, n)?;
        if let Some(m) = &mut md_nm {
            m.matches(ref_pos, n);
        }
        push_op(CigarKind::Match, n);
    }
    if let Some(m) = md_nm {
        let at = record.aux.len() - usize::from(p.read_group_appended);
        m.finish(&mut record.aux, at, p.tag_flags);
    }

    record.cigar = cigar;
    record.sequence = seq;
    record.quality_scores = if p.cram_flags & CF_QUALITY_AS_ARRAY != 0 {
        std::mem::take(&mut p.scores)
    } else {
        qual_from_features
    };
    if record.quality_scores.iter().all(|&q| q == 0xff) {
        record.quality_scores.clear();
    }
    Ok(())
}
