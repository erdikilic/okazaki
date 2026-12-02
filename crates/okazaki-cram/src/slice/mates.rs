//! Mate resolution: links mates within a slice, fills in mate fields and template lengths, and
//! generates read names.

use std::io;

use okazaki_sam::Flags;

use super::Pending;
use crate::num::invalid_data;
use crate::record::Record;

/// Reference span of a record for template length calculation, as computed from its features.
fn alignment_end(record: &Record, p: &Pending) -> Option<i64> {
    let start = i64::from(record.alignment_start?);
    Some(start + p.reference_span() - 1)
}

/// Links records whose mates follow in the same slice, fills in mate fields and template lengths,
/// and names records that were stored without a name.
///
/// Generated names are `<prefix>:<n>`, where `n` is the 1-based number of the record in the file,
/// as in htslib; attached mates share the name of the first segment.
pub(super) fn resolve_mates(
    records: &mut [Record],
    pending: &[Pending],
    counter: i64,
    prefix: &[u8],
) -> io::Result<()> {
    let n = records.len();
    let mut next: Vec<Option<usize>> = Vec::with_capacity(n);
    for (i, p) in pending.iter().enumerate() {
        let j = match p.mate_distance {
            Some(d) => {
                let j = i + d + 1;
                if j >= n {
                    return Err(invalid_data(
                        "mate distance points past the end of the slice",
                    ));
                }
                Some(j)
            },
            None => None,
        };
        next.push(j);
    }

    let mut named: Vec<bool> = pending.iter().map(|p| p.has_name).collect();
    for i in 0..n {
        if !named[i] {
            let name = &mut records[i].name;
            name.clear();
            name.extend_from_slice(prefix);
            name.push(b':');
            name.extend_from_slice((counter + i as i64 + 1).to_string().as_bytes());
            named[i] = true;
        }
        if next[i].is_none() {
            continue;
        }

        // Walk the chain i -> j -> ... -> last; each record takes the fields of its successor
        // and the last takes the fields of the first.
        let mut chain = vec![i];
        let mut j = i;
        while let Some(k) = next[j] {
            chain.push(k);
            j = k;
        }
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
        let name = records[i].name.clone();
        for &k in &chain[1..] {
            if !named[k] {
                records[k].name.clone_from(&name);
                named[k] = true;
            }
        }

        let span = template_span(&chain, records, pending);
        for &k in &chain {
            records[k].template_length = span.map_or(0, |s| s.signed(&records[k], &pending[k]));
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
    fn signed(&self, record: &Record, p: &Pending) -> i32 {
        let positive = match (record.alignment_start, alignment_end(record, p)) {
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
fn template_span(chain: &[usize], records: &[Record], pending: &[Pending]) -> Option<TemplateSpan> {
    let first = &records[chain[0]];
    if first.flags.is_unmapped() {
        return None;
    }
    let ref_id = first.reference_id?;
    let mut min_start = i64::from(first.alignment_start?);
    let mut max_end = alignment_end(first, &pending[chain[0]])?;
    let (mut min_start_count, mut max_end_count) = (1, 1);
    for &k in &chain[1..] {
        let r = &records[k];
        if r.flags.is_unmapped() || r.reference_id != Some(ref_id) {
            return None;
        }
        let start = i64::from(r.alignment_start?);
        let end = alignment_end(r, &pending[k])?;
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
    let len = i32::try_from((max_end - min_start).abs() + 1).ok()?;
    Some(TemplateSpan {
        min_start,
        min_start_count,
        max_end,
        max_end_count,
        len,
    })
}
