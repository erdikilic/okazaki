//! Record-boundary walking split between the BGZF inflate threads and the consuming thread.
//!
//! The record boundaries of a decompressed batch form a chain: from a record start `p`, the next
//! start is `p + 4 + block_size`. The consuming thread only learns where the chain enters a batch
//! (the end of the record straddling the previous batch) after finishing the previous batch, so
//! walking the chain is a serial stage.
//!
//! [`spec_walk`] runs as the BGZF batch scanner on the inflate thread. It guesses a start near the
//! beginning of the batch and walks the chain from there with the same step as the consumer,
//! leaving every boundary as a mark. [`locate`] runs on the consuming thread from the true start:
//! once its walk reaches a marked position, the rest of its walk is the marked chain, because the
//! chain from a given position is fully determined by the batch bytes. A wrong guess only means
//! that the walks never meet and the consumer walks the whole batch itself; the records, errors and
//! tail it reports never depend on the marks.
//!
//! Marks layout: `[status, b0, b1, .., bn]`. `b0` is the guessed start and `b(i+1)` the end of a
//! complete record at `b(i)` that passes [`validate_record_bytes`]. The walk stops at `bn` because
//! the record there is incomplete ([`TAIL`]) or fails validation ([`INVALID`]); [`NO_START`] (with
//! no boundaries) means no plausible start was found.
//!
//! [`validate_record_bytes`]: crate::record::validate_record_bytes

use std::io;
use std::ops::Range;

use crate::record::record_layout_error;

/// Status mark: no plausible start was found; no boundaries follow.
pub(super) const NO_START: u32 = 0;
/// Status mark: the walk stopped at a record that is not complete within the batch.
pub(super) const TAIL: u32 = 1;
/// Status mark: the walk stopped at a complete record that fails validation.
pub(super) const INVALID: u32 = 2;

/// Number of leading batch bytes searched for a start. Records straddling a batch boundary
/// usually end well within this distance; longer ones leave the batch unmarked.
const START_SEARCH_LIMIT: usize = 64 * 1024;
/// Consecutive plausible records required to accept a start (fewer if the batch ends first).
const START_CONFIRM_RECORDS: usize = 3;
/// Smallest `block_size` accepted for a start: the 32-byte core plus a one-character read name
/// and its NUL.
const MIN_START_BLOCK_SIZE: usize = 34;
/// Largest `block_size` accepted for a start.
const MAX_START_BLOCK_SIZE: usize = 1 << 24;

/// Steps the record chain at `pos`: returns the end of the record starting at `pos` (its
/// `block_size` prefix included), `Ok(None)` if that record is not complete within `data`, or the
/// validation message if it is complete but invalid.
///
/// This is the only step used by both [`spec_walk`] and [`locate`].
#[inline]
fn next_record(data: &[u8], pos: usize) -> Result<Option<usize>, &'static str> {
    let Some(prefix) = data.get(pos..).and_then(|rest| rest.first_chunk::<4>()) else {
        return Ok(None);
    };
    let bsz = u32::from_le_bytes(*prefix) as usize;
    let start = pos + 4;
    if bsz > data.len() - start {
        return Ok(None);
    }
    let end = start + bsz;
    match record_layout_error(&data[start..end]) {
        None => Ok(Some(end)),
        Some(msg) => Err(msg),
    }
}

/// Returns the end of the record at `pos` if it is complete, valid, and plausible as the first
/// record of a guessed start: moderate `block_size`, NUL-terminated read name, and reference ids
/// and positions of at least -1.
#[inline]
fn plausible_record(data: &[u8], pos: usize) -> Option<usize> {
    let prefix = data.get(pos..)?.first_chunk::<4>()?;
    let bsz = u32::from_le_bytes(*prefix) as usize;
    if !(MIN_START_BLOCK_SIZE..MAX_START_BLOCK_SIZE).contains(&bsz) {
        return None;
    }
    let raw = data.get(pos + 4..pos + 4 + bsz)?;
    if record_layout_error(raw).is_some() {
        return None;
    }
    let l_read_name = usize::from(raw[8]);
    if raw[32 + l_read_name - 1] != 0 {
        return None;
    }
    for off in [0, 4, 20, 24] {
        let v = i32::from_le_bytes([raw[off], raw[off + 1], raw[off + 2], raw[off + 3]]);
        if v < -1 {
            return None;
        }
    }
    Some(pos + 4 + bsz)
}

/// Returns `true` if [`START_CONFIRM_RECORDS`] plausible records follow each other from `pos`,
/// or at least one does and the chain then reaches an incomplete record at the end of `data`.
fn confirms_start(data: &[u8], pos: usize) -> bool {
    let mut p = pos;
    for i in 0..START_CONFIRM_RECORDS {
        match plausible_record(data, p) {
            Some(end) => p = end,
            None => return i > 0 && next_record(data, p) == Ok(None),
        }
    }
    true
}

/// Batch scanner: guesses the first record boundary of `data` and writes the boundary chain from
/// it to `marks` in the layout described in the module documentation.
///
/// The guess tries offset 0 first (htslib ends BGZF blocks at record boundaries), then every
/// later offset within [`START_SEARCH_LIMIT`].
pub(crate) fn spec_walk(data: &[u8], marks: &mut Vec<u32>) {
    marks.clear();
    let start = if u32::try_from(data.len()).is_ok() {
        (0..data.len().min(START_SEARCH_LIMIT)).find(|&p| confirms_start(data, p))
    } else {
        None
    };
    let Some(start) = start else {
        marks.push(NO_START);
        return;
    };
    marks.reserve(data.len() / 160 + 2);
    marks.push(TAIL);
    // `data.len()` fits in u32, so every boundary does.
    marks.push(start as u32);
    let mut pos = start;
    loop {
        match next_record(data, pos) {
            Ok(Some(end)) => {
                marks.push(end as u32);
                pos = end;
            },
            Ok(None) => return,
            Err(_) => {
                marks[0] = INVALID;
                return;
            },
        }
    }
}

/// Result of [`locate`].
#[derive(Debug, PartialEq, Eq)]
pub(super) struct Located {
    /// Range of the boundaries (`marks[1..]`) whose consecutive pairs delimit the records after
    /// the walked prefix: record `i` spans `bounds[i] + 4 .. bounds[i + 1]` for consecutive
    /// indices in the range. Empty if the walks did not meet.
    pub(super) chain: Range<usize>,
    /// Offset of the first byte after the last complete record: the start of an incomplete
    /// trailing record, or `data.len()`.
    pub(super) tail: usize,
}

impl Located {
    /// Number of records delimited by `chain`.
    #[inline]
    pub(super) fn chain_records(&self) -> usize {
        self.chain.len().saturating_sub(1)
    }
}

/// Returns the boundaries of `marks` (empty unless `marks` holds a chain).
#[inline]
pub(super) fn bounds(marks: &[u32]) -> &[u32] {
    match marks.split_first() {
        Some((&status, bounds)) if status != NO_START => bounds,
        _ => &[],
    }
}

/// Finds the complete records of `data` from the true record start `start`, using the marks
/// [`spec_walk`] wrote for `data`.
///
/// `marks` must be empty or written by [`spec_walk`] for `data`, possibly cut short: the boundaries
/// between the meeting point and the last one are taken as they are, without walking them.
///
/// Records walked before meeting the marked chain are pushed to `prefix` as `(start, end)` spans
/// of the record bytes without the `block_size` prefix; the records from the meeting point on
/// are returned as a range of the marks. The records, their order, the tail, and any error are
/// those of walking `data` from `start` without marks: the walk meets the chain only where both
/// stand at the same offset, and the chain from an offset is determined by `data`.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`], as [`validate_record_bytes`] does, for the first
/// complete record that fails validation.
///
/// [`validate_record_bytes`]: crate::record::validate_record_bytes
pub(super) fn locate(
    data: &[u8],
    marks: &[u32],
    start: usize,
    prefix: &mut Vec<(usize, usize)>,
) -> io::Result<Located> {
    let invalid = |msg: &'static str| io::Error::new(io::ErrorKind::InvalidData, msg);
    let mut bounds = bounds(marks);
    let mut k = bounds.partition_point(|&b| (b as usize) < start);
    let mut pos = start;
    loop {
        if let Some(&b) = bounds.get(k)
            && b as usize == pos
        {
            let last = bounds.len() - 1;
            let end = bounds[last] as usize;
            // A complete chain written by `spec_walk` ends at a record that is incomplete or
            // invalid. A chain cut short ends at a valid record: it is then walked record by
            // record like the rest.
            match next_record(data, end) {
                Ok(None) => {
                    return Ok(Located {
                        chain: k..bounds.len(),
                        tail: end,
                    });
                },
                Err(msg) => return Err(invalid(msg)),
                Ok(Some(_)) => bounds = &[],
            }
        }
        match next_record(data, pos) {
            Ok(Some(end)) => {
                prefix.push((pos + 4, end));
                pos = end;
                while bounds.get(k).is_some_and(|&b| (b as usize) < pos) {
                    k += 1;
                }
            },
            Ok(None) => {
                return Ok(Located {
                    chain: 0..0,
                    tail: pos,
                });
            },
            Err(msg) => return Err(invalid(msg)),
        }
    }
}

#[cfg(test)]
mod tests {
    use okazaki_sam::{AuxArrayBuf, AuxValueBuf, Flags, Tag};

    use super::*;
    use crate::RecordBuilder;
    use crate::record::validate_record_bytes;

    /// Serializes a record with its `block_size` prefix.
    fn framed(name: &str, seq_len: usize) -> Vec<u8> {
        let seq: Vec<u8> = (0..seq_len).map(|i| b"ACGT"[i % 4]).collect();
        let rec = RecordBuilder::new()
            .set_name(name)
            .set_flags(Flags::UNMAPPED)
            .set_sequence(&seq)
            .set_quality_scores(vec![30u8; seq_len])
            .build()
            .unwrap();
        let mut out = (rec.as_bytes().len() as u32).to_le_bytes().to_vec();
        out.extend_from_slice(rec.as_bytes());
        out
    }

    /// Record spans and tail, or the error's kind and message.
    type Walk = Result<(Vec<(usize, usize)>, usize), String>;

    /// Reference walk without marks.
    fn cold(data: &[u8], start: usize) -> Walk {
        let mut spans = Vec::new();
        let mut pos = start;
        while pos + 4 <= data.len() {
            let bsz = u32::from_le_bytes(data[pos..pos + 4].try_into().unwrap()) as usize;
            if pos + 4 + bsz > data.len() {
                break;
            }
            validate_record_bytes(&data[pos + 4..pos + 4 + bsz])
                .map_err(|e| format!("{:?}: {e}", e.kind()))?;
            spans.push((pos + 4, pos + 4 + bsz));
            pos += 4 + bsz;
        }
        Ok((spans, pos))
    }

    /// Runs `locate` and expands its result into spans; also returns the number of records it
    /// walked before meeting the marks.
    fn located(data: &[u8], marks: &[u32], start: usize) -> (Walk, usize) {
        let mut spans = Vec::new();
        match locate(data, marks, start, &mut spans) {
            Ok(loc) => {
                let walked = spans.len();
                let chain = &bounds(marks)[loc.chain.clone()];
                assert_eq!(chain.windows(2).count(), loc.chain_records());
                spans.extend(chain.windows(2).map(|w| (w[0] as usize + 4, w[1] as usize)));
                (Ok((spans, loc.tail)), walked)
            },
            Err(e) => (Err(format!("{:?}: {e}", e.kind())), 0),
        }
    }

    /// Asserts `locate` agrees with the cold walk and returns the number of records it walked.
    fn check(data: &[u8], marks: &[u32], start: usize) -> usize {
        let (got, walked) = located(data, marks, start);
        assert_eq!(got, cold(data, start), "start {start}, marks {marks:?}");
        walked
    }

    fn records(n: usize) -> (Vec<u8>, Vec<usize>) {
        let mut data = Vec::new();
        let mut starts = Vec::new();
        for i in 0..n {
            starts.push(data.len());
            data.extend(framed(&format!("r{i}"), 10 + i % 7));
        }
        (data, starts)
    }

    #[test]
    fn spec_walk_marks_every_boundary_of_an_aligned_batch() {
        let (mut data, starts) = records(20);
        let full = data.len();
        data.extend_from_slice(&framed("cut", 40)[..17]);
        let mut marks = Vec::new();
        spec_walk(&data, &mut marks);
        let mut expected = vec![TAIL];
        expected.extend(starts.iter().map(|&s| s as u32));
        expected.push(full as u32);
        assert_eq!(marks, expected);
    }

    #[test]
    fn spec_walk_skips_the_tail_of_a_straddling_record() {
        let (records_data, starts) = records(10);
        let seam = framed("seam", 60);
        let mut data = seam[25..].to_vec();
        let off = data.len();
        data.extend_from_slice(&records_data);
        let mut marks = Vec::new();
        spec_walk(&data, &mut marks);
        assert_eq!(marks[0], TAIL);
        assert_eq!(marks[1] as usize, off + starts[0]);
        assert_eq!(*marks.last().unwrap() as usize, data.len());
    }

    #[test]
    fn spec_walk_reports_invalid_and_no_start() {
        let (mut data, _) = records(5);
        let bad_at = data.len();
        let mut bad = framed("bad", 8);
        bad[4 + 8] = 0; // l_read_name == 0
        data.extend_from_slice(&bad);
        data.extend(records(3).0);
        let mut marks = Vec::new();
        spec_walk(&data, &mut marks);
        assert_eq!(marks[0], INVALID);
        assert_eq!(*marks.last().unwrap() as usize, bad_at);

        spec_walk(&[0xffu8; 1000], &mut marks);
        assert_eq!(marks, [NO_START]);
        spec_walk(&[], &mut marks);
        assert_eq!(marks, [NO_START]);
    }

    #[test]
    fn locate_meets_at_start() {
        let (data, _) = records(12);
        let mut marks = Vec::new();
        spec_walk(&data, &mut marks);
        assert_eq!(check(&data, &marks, 0), 0);
    }

    #[test]
    fn locate_meets_after_a_walked_prefix() {
        let (data, starts) = records(12);
        // Marks guessed at the fourth record: the walk from 0 meets them after three records.
        let mut marks = vec![TAIL];
        marks.extend(starts[3..].iter().map(|&s| s as u32));
        marks.push(data.len() as u32);
        assert_eq!(check(&data, &marks, 0), 3);
        // Starting between marks walks to the next one.
        assert_eq!(check(&data, &marks, starts[5]), 0);
    }

    #[test]
    fn locate_without_a_meeting_walks_everything() {
        let (data, starts) = records(12);
        // A chain of offsets the true walk never visits.
        let marks = vec![TAIL, 1, 3, 7, data.len() as u32 - 1];
        assert_eq!(check(&data, &marks, 0), starts.len());
        assert_eq!(check(&data, &[NO_START], 0), starts.len());
        assert_eq!(check(&data, &[], 0), starts.len());
        // Status NO_START hides any boundaries.
        let mut marks = vec![NO_START];
        marks.extend(starts.iter().map(|&s| s as u32));
        assert_eq!(check(&data, &marks, 0), starts.len());
    }

    #[test]
    fn locate_reports_invalid_record_after_meeting() {
        let (mut data, _) = records(6);
        let mut bad = framed("bad", 8);
        bad[4 + 12] = 0xff; // n_cigar_op far past the record end
        bad[4 + 13] = 0xff;
        data.extend_from_slice(&bad);
        data.extend(records(2).0);
        let mut marks = Vec::new();
        spec_walk(&data, &mut marks);
        assert_eq!(marks[0], INVALID);
        let (got, _) = located(&data, &marks, 0);
        assert_eq!(got, cold(&data, 0));
        assert_eq!(
            got.unwrap_err(),
            "InvalidData: truncated BAM record payload"
        );
    }

    #[test]
    fn locate_with_a_chain_cut_short_matches_cold_walk() {
        let (data, starts) = records(8);
        // A chain stopping at the fourth record although it is complete and valid.
        let marks = vec![TAIL, 0, starts[1] as u32, starts[3] as u32];
        assert_eq!(check(&data, &marks, 0), starts.len());
        // An empty batch and a start at the end.
        check(&[], &[], 0);
        check(&data, &[], data.len());
    }

    #[test]
    fn locate_with_split_prefix_and_record_larger_than_batch() {
        let rec = framed("long", 5000);
        for cut in [1, 2, 3, 4, 5, 100, rec.len() - 1] {
            let data = &rec[..cut];
            let mut marks = Vec::new();
            spec_walk(data, &mut marks);
            assert_eq!(marks, [NO_START]);
            check(data, &marks, 0);
        }
    }

    #[test]
    fn false_chain_inside_aux_array_never_changes_results() {
        // A record whose final aux field is a B:C array holding serialized records: a guess
        // inside the array finds a convincing false chain.
        let (inner, _) = records(5);
        let host_seq = vec![b'A'; 30];
        let host = RecordBuilder::new()
            .set_name("host")
            .set_flags(Flags::UNMAPPED)
            .set_sequence(&host_seq)
            .set_quality_scores(vec![20u8; 30])
            .push_aux(
                Tag::new(b'X', b'B'),
                AuxValueBuf::Array(AuxArrayBuf::UInt8(inner.clone())),
            )
            .build()
            .unwrap();
        let mut host_framed = (host.as_bytes().len() as u32).to_le_bytes().to_vec();
        host_framed.extend_from_slice(host.as_bytes());
        let array_at = host_framed.len() - inner.len();
        let (after, _) = records(6);

        // The batch begins inside the host record, before the embedded records.
        for cut in [10, array_at - 3, array_at] {
            let mut data = host_framed[cut..].to_vec();
            let true_start = data.len();
            data.extend_from_slice(&after);
            let mut marks = Vec::new();
            spec_walk(&data, &mut marks);
            assert_ne!(
                marks[1] as usize, true_start,
                "cut {cut}: the guess is false"
            );
            // The embedded records end where the host record ends, so the false chain joins the
            // true one at the true start.
            assert_eq!(check(&data, &marks, true_start), 0, "cut {cut}");
        }

        // An array followed by bytes that break the false chain: the walks never meet.
        let mut tail_junk = inner;
        tail_junk.extend_from_slice(&[0xee; 9]);
        let host = RecordBuilder::new()
            .set_name("host2")
            .set_flags(Flags::UNMAPPED)
            .push_aux(
                Tag::new(b'X', b'B'),
                AuxValueBuf::Array(AuxArrayBuf::UInt8(tail_junk.clone())),
            )
            .push_aux(Tag::new(b'X', b'I'), AuxValueBuf::Int32(-7))
            .build()
            .unwrap();
        let mut host_framed = (host.as_bytes().len() as u32).to_le_bytes().to_vec();
        host_framed.extend_from_slice(host.as_bytes());
        let array_at = host_framed.len() - 7 - tail_junk.len();
        let mut data = host_framed[array_at..].to_vec();
        let true_start = data.len();
        data.extend_from_slice(&after);
        let mut marks = Vec::new();
        spec_walk(&data, &mut marks);
        assert_eq!(marks[1], 0, "the guess starts at the embedded records");
        assert_eq!(check(&data, &marks, true_start), 6, "the walks never meet");
    }

    #[test]
    fn locate_matches_cold_walk_on_random_batches() {
        let mut x = 0x1234_5678_9abc_def0_u64;
        let mut rand = move |n: usize| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x % n as u64) as usize
        };
        for round in 0..300 {
            let mut data = Vec::new();
            let mut starts = Vec::new();
            for i in 0..(5 + rand(60)) {
                starts.push(data.len());
                data.extend(framed(&format!("q{round}_{i}"), rand(300)));
            }
            if round % 3 == 0 {
                let at = starts[rand(starts.len())] + 4 + rand(40);
                data[at] ^= 1 << rand(8);
            }
            let a = rand(data.len() / 2);
            let b = a + rand(data.len() - a + 1);
            let batch = &data[a..b];
            let true_start = starts
                .iter()
                .find(|&&s| s >= a)
                .map_or(0, |&s| (s - a).min(batch.len()));
            let mut marks = Vec::new();
            spec_walk(batch, &mut marks);
            check(batch, &marks, true_start);
            check(batch, &marks, rand(batch.len() + 1));
            // A chain cut short.
            let cut = 1 + rand(marks.len());
            check(batch, &marks[..cut], true_start);
        }
    }
}
