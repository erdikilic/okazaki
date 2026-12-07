//! Reconstruction of the sequence, quality scores and CIGAR of a mapped read from its read
//! features and the reference.

use std::io;

use okazaki_sam::{CigarKind, CigarOp, Tag};

use super::md_nm::MdNm;
use super::{
    CF_NO_SEQUENCE, CF_QUALITY_AS_ARRAY, CF_TAG_NO_MD, CF_TAG_NO_NM, DEFAULT_QUALITY, Feature,
    Pending, SliceArena, window_base,
};
use crate::num::invalid_data;
use crate::record::Record;

/// Builds the sequence, quality scores and CIGAR of a decoded record, and its MD and NM fields
/// when `reference_length` (the `@SQ` length of its reference) is given.
pub(super) fn finish_record(
    record: &mut Record,
    p: &mut Pending,
    arena: &SliceArena,
    window: Option<(i64, &[u8])>,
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

    let features = p.features(arena);
    let arena_bytes = &arena.bytes;
    let with_sequence = p.cram_flags & CF_NO_SEQUENCE == 0;
    let mut seq = if with_sequence {
        vec![b'N'; rl]
    } else {
        Vec::new()
    };
    // Reads that store scores for some bases only give the other bases a default score; reads
    // without any stored score have none (`*`).
    let has_scores = features.iter().any(|(_, f)| {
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
    let mut push_op = |kind: CigarKind, len: usize| -> io::Result<()> {
        if len == 0 {
            return Ok(());
        }
        let len = u32::try_from(len)
            .map_err(|_| invalid_data("CIGAR operation length exceeds u32::MAX"))?;
        match cigar.last_mut() {
            Some(last) if last.kind() == kind => {
                let merged = last
                    .len()
                    .checked_add(len)
                    .ok_or_else(|| invalid_data("CIGAR operation length overflows u32"))?;
                *last = CigarOp::new(kind, merged);
            },
            _ => cigar.push(CigarOp::new(kind, len)),
        }
        Ok(())
    };

    let mut ref_pos = i64::from(record.alignment_start.unwrap_or(0));
    let mut md_nm = reference_length
        .filter(|_| with_sequence && ref_pos > 0)
        .and_then(|len| {
            let mut want_md = p.tag_flags & CF_TAG_NO_MD == 0;
            let mut want_nm = p.tag_flags & CF_TAG_NO_NM == 0;
            if want_md || want_nm {
                for (t, _) in &record.aux {
                    if *t == Tag::from(*b"MD") {
                        want_md = false;
                    } else if *t == Tag::from(*b"NM") {
                        want_nm = false;
                    }
                }
            }
            (want_md || want_nm).then(|| MdNm::new(window, len, want_md, want_nm))
        });
    // 1-based position of the next read base.
    let mut read_pos = 1usize;
    let range_err = || invalid_data("read feature lies outside the read");
    let check_span = |read_pos: usize, n: usize| -> io::Result<std::ops::Range<usize>> {
        let start = read_pos.checked_sub(1).ok_or_else(range_err)?;
        let end = start
            .checked_add(n)
            .filter(|&e| e <= rl)
            .ok_or_else(range_err)?;
        Ok(start..end)
    };

    let copy_ref = |seq: &mut Vec<u8>, read_pos: usize, ref_pos: i64, n: usize| -> io::Result<()> {
        let range = check_span(read_pos, n)?;
        if with_sequence && let Some((wstart, bases)) = window {
            let dst = &mut seq[range];
            let rel = ref_pos.saturating_sub(wstart);
            let lead = if rel < 0 {
                usize::try_from(rel.unsigned_abs()).unwrap_or(n).min(n)
            } else {
                0
            };
            let woff = if rel > 0 {
                usize::try_from(rel).unwrap_or(bases.len())
            } else {
                0
            };
            let avail = bases.len().saturating_sub(woff);
            let copy_len = (n - lead).min(avail);
            if copy_len > 0 {
                dst[lead..lead + copy_len].copy_from_slice(&bases[woff..woff + copy_len]);
            }
        }
        Ok(())
    };
    let copy_bytes = |seq: &mut Vec<u8>, read_pos: usize, bytes: &[u8]| -> io::Result<()> {
        let range = check_span(read_pos, bytes.len())?;
        if with_sequence {
            seq[range].copy_from_slice(bytes);
        }
        Ok(())
    };
    let set_qual = |q: &mut Vec<u8>, read_pos: usize, v: &[u8]| {
        if let Some(end) = read_pos.checked_sub(1).and_then(|s| s.checked_add(v.len()))
            && let Some(dst) = q.get_mut(read_pos - 1..end)
        {
            dst.copy_from_slice(v);
        }
    };

    for &(fpos, f) in features {
        if fpos > rl + 1 {
            return Err(range_err());
        }
        if fpos < read_pos {
            // Quality-only and zero-width clipping/padding features may share a position with the
            // preceding feature.
            match f {
                Feature::QualityScore(q) => {
                    set_qual(&mut qual_from_features, fpos.max(1), &[q]);
                    continue;
                },
                Feature::Scores(s, n) => {
                    set_qual(&mut qual_from_features, fpos.max(1), &arena_bytes[s..s + n]);
                    continue;
                },
                Feature::HardClip(n) => {
                    push_op(CigarKind::HardClip, n as usize)?;
                    continue;
                },
                Feature::Padding(n) => {
                    push_op(CigarKind::Pad, n as usize)?;
                    continue;
                },
                _ if fpos == 0 => return Err(range_err()),
                _ => return Err(invalid_data("overlapping or out-of-order read feature")),
            }
        }
        if fpos > read_pos {
            let n = fpos - read_pos;
            copy_ref(&mut seq, read_pos, ref_pos, n)?;
            if let Some(m) = &mut md_nm {
                m.matches(ref_pos, n);
            }
            push_op(CigarKind::Match, n)?;
            read_pos += n;
            ref_pos = ref_pos.saturating_add(n as i64);
        }
        match f {
            Feature::ReadBase(base, q) => {
                copy_bytes(&mut seq, read_pos, &[base])?;
                if let Some(m) = &mut md_nm {
                    m.read_base(ref_pos);
                }
                set_qual(&mut qual_from_features, read_pos, &[q]);
                push_op(CigarKind::Match, 1)?;
                read_pos += 1;
                ref_pos = ref_pos.saturating_add(1);
            },
            Feature::Substitution(code) => {
                let range = check_span(read_pos, 1)?;
                if with_sequence {
                    let r = window_base(window, ref_pos);
                    seq[range.start] = matrix.read_base(r, code);
                }
                if let Some(m) = &mut md_nm {
                    m.substitution(ref_pos);
                }
                push_op(CigarKind::Match, 1)?;
                read_pos += 1;
                ref_pos = ref_pos.saturating_add(1);
            },
            Feature::Bases(s, n) => {
                let bytes = &arena_bytes[s..s + n];
                copy_bytes(&mut seq, read_pos, bytes)?;
                if let Some(m) = &mut md_nm {
                    m.bases(ref_pos, n);
                }
                push_op(CigarKind::Match, n)?;
                read_pos += n;
                ref_pos = ref_pos.saturating_add(n as i64);
            },
            Feature::Insertion(s, n) => {
                copy_bytes(&mut seq, read_pos, &arena_bytes[s..s + n])?;
                if let Some(m) = &mut md_nm {
                    m.insertion(n);
                }
                push_op(CigarKind::Insertion, n)?;
                read_pos += n;
            },
            Feature::InsertBase(base) => {
                copy_bytes(&mut seq, read_pos, &[base])?;
                if let Some(m) = &mut md_nm {
                    m.insertion(1);
                }
                push_op(CigarKind::Insertion, 1)?;
                read_pos += 1;
            },
            Feature::SoftClip(s, n) => {
                copy_bytes(&mut seq, read_pos, &arena_bytes[s..s + n])?;
                push_op(CigarKind::SoftClip, n)?;
                read_pos += n;
            },
            Feature::Deletion(n) => {
                if let Some(m) = &mut md_nm {
                    m.deletion(ref_pos, n);
                }
                push_op(CigarKind::Deletion, n as usize)?;
                ref_pos = ref_pos.saturating_add(i64::from(n));
            },
            Feature::ReferenceSkip(n) => {
                push_op(CigarKind::Skip, n as usize)?;
                ref_pos = ref_pos.saturating_add(i64::from(n));
            },
            Feature::Padding(n) => push_op(CigarKind::Pad, n as usize)?,
            Feature::HardClip(n) => push_op(CigarKind::HardClip, n as usize)?,
            Feature::QualityScore(q) => set_qual(&mut qual_from_features, read_pos, &[q]),
            Feature::Scores(s, n) => {
                set_qual(&mut qual_from_features, read_pos, &arena_bytes[s..s + n]);
            },
        }
    }
    if read_pos <= rl {
        let n = rl - read_pos + 1;
        copy_ref(&mut seq, read_pos, ref_pos, n)?;
        if let Some(m) = &mut md_nm {
            m.matches(ref_pos, n);
        }
        push_op(CigarKind::Match, n)?;
    }
    if let Some(m) = md_nm {
        let at = record.aux.len() - usize::from(p.read_group_appended);
        m.finish(&mut record.aux, at);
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compression_header::SubstitutionMatrix;

    #[test]
    fn merged_cigar_op_overflow_returns_invalid_data() {
        let mut record = Record {
            reference_id: Some(0),
            alignment_start: Some(1),
            ..Record::default()
        };
        let arena = SliceArena {
            features: vec![(1, Feature::Deletion(u32::MAX)), (1, Feature::Deletion(1))],
            bytes: Vec::new(),
        };
        let mut p = Pending {
            read_length: 4,
            features_start: 0,
            features_len: 2,
            ..Pending::default()
        };
        let err = finish_record(
            &mut record,
            &mut p,
            &arena,
            None,
            &SubstitutionMatrix::default(),
            None,
        )
        .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }
}
