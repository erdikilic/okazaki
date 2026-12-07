//! Mate resolution: links mates within a slice, fills in mate fields and template lengths, and
//! generates read names.

use std::io;

use okazaki_sam::Flags;

use super::{Pending, SliceArena};
use crate::num::{invalid_data, push_i64};
use crate::record::Record;

/// Reference span of a record for template length calculation, as computed from its features.
fn alignment_end(record: &Record, p: &Pending, arena: &SliceArena) -> Option<i64> {
    let start = i64::from(record.alignment_start?);
    start.checked_add(p.reference_span(arena).max(1) - 1)
}

/// Links records whose mates follow in the same slice, fills in mate fields and template lengths,
/// and names records that were stored without a name.
///
/// Generated names are `<prefix>:<n>`, where `n` is the 1-based number of the record in the file,
/// as in htslib; attached mates share the name of the first segment.
pub(super) fn resolve_mates(
    records: &mut [Record],
    pending: &[Pending],
    arena: &SliceArena,
    counter: i64,
    prefix: &[u8],
) -> io::Result<()> {
    let n = records.len();
    let mut next: Vec<Option<usize>> = Vec::with_capacity(n);
    let mut has_prev = vec![false; n];
    for (i, p) in pending.iter().enumerate() {
        let j = match p.mate_distance {
            Some(d) => {
                let j = i
                    .checked_add(d)
                    .and_then(|x| x.checked_add(1))
                    .filter(|&j| j < n)
                    .ok_or_else(|| {
                        invalid_data("mate distance points past the end of the slice")
                    })?;
                if std::mem::replace(&mut has_prev[j], true) {
                    return Err(invalid_data(
                        "multiple records reference the same downstream mate",
                    ));
                }
                Some(j)
            },
            None => None,
        };
        next.push(j);
    }

    let mut named: Vec<bool> = pending.iter().map(|p| p.has_name).collect();
    let mut chain_buf: Vec<usize> = Vec::new();
    for i in 0..n {
        if !named[i] {
            let name = &mut records[i].name;
            name.clear();
            name.extend_from_slice(prefix);
            name.push(b':');
            let id = counter.wrapping_add(i as i64).wrapping_add(1);
            push_i64(name, id);
            named[i] = true;
        }
        let Some(first_mate) = next[i] else {
            continue;
        };

        // Fast path for the common 2-read pair; longer chains reuse `chain_buf`.
        let pair;
        let chain: &[usize] = if next[first_mate].is_none() {
            pair = [i, first_mate];
            &pair
        } else {
            chain_buf.clear();
            chain_buf.push(i);
            let mut j = first_mate;
            chain_buf.push(j);
            while let Some(k) = next[j] {
                chain_buf.push(k);
                j = k;
            }
            &chain_buf
        };

        for w in 0..chain.len() {
            let (a, b) = (chain[w], chain[(w + 1) % chain.len()]);
            let (mate_flags, mate_ref, mate_start) = (
                records[b].flags,
                records[b].reference_id,
                records[b].alignment_start,
            );
            let r = &mut records[a];
            r.flags |= Flags::SEGMENTED;
            if mate_flags.is_reverse_complemented() {
                r.flags |= Flags::MATE_REVERSE_COMPLEMENTED;
            }
            if mate_flags.is_unmapped() {
                r.flags |= Flags::MATE_UNMAPPED;
            }
            r.mate_reference_id = mate_ref;
            r.mate_alignment_start = mate_start;
        }
        for &k in &chain[1..] {
            if !named[k] {
                let (left, right) = records.split_at_mut(k);
                right[0].name.clone_from(&left[i].name);
                named[k] = true;
            }
        }

        let span = template_span(chain, records, pending, arena);
        for &k in chain {
            records[k].template_length =
                span.map_or(0, |s| s.signed(&records[k], &pending[k], arena));
            next[k] = None;
        }
    }
    Ok(())
}

#[derive(Debug, Clone, Copy)]
struct TemplateSpan {
    min_start: i64,
    min_start_count: usize,
    max_end: i64,
    max_end_count: usize,
    len: i32,
}

impl TemplateSpan {
    /// Positive for the leftmost segment; ties at the leftmost start are broken by the segment
    /// whose end is not the rightmost, and then by the first-segment flag.
    fn signed(&self, record: &Record, p: &Pending, arena: &SliceArena) -> i32 {
        let positive = match (record.alignment_start, alignment_end(record, p, arena)) {
            (Some(start), Some(end)) if i64::from(start) == self.min_start => {
                if self.min_start_count == 1 || end < self.max_end {
                    true
                } else if self.max_end_count > 1 {
                    record.flags.is_first_segment()
                } else {
                    false
                }
            },
            _ => false,
        };
        if positive { self.len } else { -self.len }
    }
}

/// Template span of a chain of segments, or `None` if any is unmapped, lacks a position, or
/// lies on a different reference than the first.
fn template_span(
    chain: &[usize],
    records: &[Record],
    pending: &[Pending],
    arena: &SliceArena,
) -> Option<TemplateSpan> {
    let first = &records[chain[0]];
    if first.flags.is_unmapped() {
        return None;
    }
    let ref_id = first.reference_id?;
    let mut min_start = i64::from(first.alignment_start?);
    let mut max_end = alignment_end(first, &pending[chain[0]], arena)?;
    let (mut min_start_count, mut max_end_count) = (1, 1);
    for &k in &chain[1..] {
        let r = &records[k];
        if r.flags.is_unmapped() || r.reference_id != Some(ref_id) {
            return None;
        }
        let start = i64::from(r.alignment_start?);
        let end = alignment_end(r, &pending[k], arena)?;
        if start < min_start {
            min_start = start;
            min_start_count = 1;
        } else if start == min_start {
            min_start_count += 1;
        }
        if end > max_end {
            max_end = end;
            max_end_count = 1;
        } else if end == max_end {
            max_end_count += 1;
        }
    }
    let len = max_end
        .checked_sub(min_start)
        .and_then(i64::checked_abs)
        .and_then(|d| d.checked_add(1))
        .and_then(|d| i32::try_from(d).ok())?;
    Some(TemplateSpan {
        min_start,
        min_start_count,
        max_end,
        max_end_count,
        len,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::slice::Feature;

    #[test]
    fn converging_mate_chains_are_rejected() {
        let mut records = vec![Record::default(); 3];
        let pending = vec![
            Pending {
                mate_distance: Some(1), // 0 -> 2
                ..Pending::default()
            },
            Pending {
                mate_distance: Some(0), // 1 -> 2
                ..Pending::default()
            },
            Pending::default(),
        ];
        let arena = SliceArena::default();
        let err = resolve_mates(&mut records, &pending, &arena, 0, b"cram").unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }

    #[test]
    fn zero_span_alignment_end_and_max_counter_do_not_overflow() {
        let mut records = vec![
            Record {
                reference_id: Some(0),
                alignment_start: Some(100),
                flags: Flags::SEGMENTED | Flags::FIRST_SEGMENT,
                ..Record::default()
            },
            Record {
                reference_id: Some(0),
                alignment_start: Some(100),
                flags: Flags::SEGMENTED | Flags::LAST_SEGMENT,
                ..Record::default()
            },
        ];
        // All-soft-clipped reads have reference_span() == 0; alignment_end uses max(1) -> 100.
        let arena = SliceArena {
            features: vec![(1, Feature::SoftClip(0, 5)), (1, Feature::SoftClip(0, 5))],
            bytes: Vec::new(),
        };
        let pending = vec![
            Pending {
                read_length: 5,
                mate_distance: Some(0),
                features_start: 0,
                features_len: 1,
                ..Pending::default()
            },
            Pending {
                read_length: 5,
                features_start: 1,
                features_len: 1,
                ..Pending::default()
            },
        ];
        resolve_mates(&mut records, &pending, &arena, i64::MAX, b"cram").unwrap();
        assert_eq!(records[0].template_length, 1);
        assert_eq!(records[1].template_length, -1);
    }
}
