//! Record scanning of inflated BGZF batches split between the inflate threads and the
//! coordinating thread.
//!
//! The records of a batch form a chain: from a record start, [`next_record`] finds the record and
//! the start of the next one. The coordinating thread only learns where the chain enters a batch
//! (the end of the record straddling the previous batch) after finishing the previous batch, so
//! scanning the chain is a serial stage.
//!
//! [`scan_batch`] runs as the BGZF batch scanner on the inflate thread. It guesses a record start
//! near the beginning of the batch and scans the chain from there with [`next_record`], leaving
//! every record as a mark. [`locate`] runs on the coordinating thread from the true start: once
//! its walk reaches the start of a marked record, the rest of its walk is the marked chain,
//! because the chain from a given offset is determined by the batch bytes. A wrong guess only
//! means that the walks never meet and the coordinating thread scans the whole batch itself; the
//! records, errors and tail it reports never depend on the marks.
//!
//! Marks layout: `[status, end, r0, r1, .., rn]`, where each `ri` is the [`FastqSpan`] of a record
//! as [`SPAN_WORDS`] values in field order. The first record starts at the guessed offset and
//! each following one where the previous ends; the chain stops at `end`, where no complete record
//! follows ([`TAIL`]) or the record is invalid ([`INVALID`]). [`NO_START`] (with nothing after it)
//! means no plausible start was found.

use std::ops::Range;

use crate::record::FastqSpan;
use crate::scan::{QualityLines, ScanError, next_record};

/// Status mark: no plausible start was found; nothing follows.
pub(super) const NO_START: u32 = 0;
/// Status mark: the chain stops where no complete record follows within the batch.
pub(super) const TAIL: u32 = 1;
/// Status mark: the chain stops at an invalid record.
pub(super) const INVALID: u32 = 2;

/// Number of marks per record.
pub(super) const SPAN_WORDS: usize = 4;
/// Consecutive records required to accept a start (fewer if the batch ends first).
const START_CONFIRM_RECORDS: usize = 3;

/// Appends `span` to `marks`.
#[inline]
fn push_span(marks: &mut Vec<u32>, span: FastqSpan) {
    marks.extend_from_slice(&[
        span.head_start,
        span.seq_start,
        span.qual_start,
        span.seq_len,
    ]);
}

/// Reads the span stored in `words`.
#[inline]
pub(super) fn span_at(words: &[u32; SPAN_WORDS]) -> FastqSpan {
    FastqSpan {
        head_start: words[0],
        seq_start: words[1],
        qual_start: words[2],
        seq_len: words[3],
    }
}

/// Confirmed prefix of a record chain returned by [`confirms_start`].
struct ConfirmedStart {
    spans: [FastqSpan; START_CONFIRM_RECORDS],
    len: usize,
    end: usize,
}

/// Returns the confirmed spans and end offset if [`START_CONFIRM_RECORDS`] valid records follow
/// each other from `pos`, or at least one does and the chain then reaches the end of `data`
/// without a complete record.
fn confirms_start(data: &[u8], pos: usize, qual: QualityLines) -> Option<ConfirmedStart> {
    let mut spans = [FastqSpan {
        head_start: 0,
        seq_start: 0,
        qual_start: 0,
        seq_len: 0,
    }; START_CONFIRM_RECORDS];
    let mut p = pos;
    for (i, slot) in spans.iter_mut().enumerate() {
        match next_record(data, p, false, qual) {
            Ok(Some((span, end))) => {
                *slot = span;
                p = end;
            },
            Ok(None) => {
                return (i > 0).then_some(ConfirmedStart {
                    spans,
                    len: i,
                    end: p,
                });
            },
            Err(_) => return None,
        }
    }
    Some(ConfirmedStart {
        spans,
        len: START_CONFIRM_RECORDS,
        end: p,
    })
}

/// Returns the confirmed spans at the first line start of `data` (offset 0 or just after a
/// newline) that begins with `@` and confirms as a record start. A quality line beginning with
/// `@` almost never confirms: the line after next would have to begin with `+` and the following
/// lines match in length.
fn find_start(data: &[u8], qual: QualityLines) -> Option<ConfirmedStart> {
    let mut p = 0usize;
    loop {
        if data.get(p) == Some(&b'@')
            && let Some(confirmed) = confirms_start(data, p, qual)
        {
            return Some(confirmed);
        }
        p += memchr::memchr(b'\n', data.get(p..)?)? + 1;
    }
}

/// The BGZF batch scanner [`scan_batch`] for quality mode `qual`.
pub(super) fn batch_scanner(qual: QualityLines) -> okazaki_bgzf::BatchScanner {
    std::sync::Arc::new(move |data: &[u8], marks: &mut Vec<u32>| scan_batch(data, marks, qual))
}

/// Batch scanner: guesses the first record start of `data` and writes the record chain from it
/// to `marks` in the layout described in the module documentation.
pub(super) fn scan_batch(data: &[u8], marks: &mut Vec<u32>, qual: QualityLines) {
    marks.clear();
    let confirmed = if u32::try_from(data.len()).is_ok() {
        find_start(data, qual)
    } else {
        None
    };
    let Some(confirmed) = confirmed else {
        marks.push(NO_START);
        return;
    };
    marks.extend_from_slice(&[TAIL, 0]);
    for &span in &confirmed.spans[..confirmed.len] {
        push_span(marks, span);
    }
    let mut pos = confirmed.end;
    if confirmed.len == START_CONFIRM_RECORDS {
        loop {
            match next_record(data, pos, false, qual) {
                Ok(Some((span, end))) => {
                    push_span(marks, span);
                    pos = end;
                },
                Ok(None) => break,
                Err(_) => {
                    marks[0] = INVALID;
                    break;
                },
            }
        }
    }
    // `data.len()` fits in u32, so every offset does.
    marks[1] = pos as u32;
}

/// Returns the record spans of `marks` and the offset where the chain stops; no spans and no
/// offset unless `marks` holds a chain.
#[inline]
pub(super) fn chain(marks: &[u32]) -> (&[[u32; SPAN_WORDS]], Option<usize>) {
    match marks {
        [status, end, spans @ ..] if *status != NO_START => match spans.as_chunks() {
            (records, []) => (records, Some(*end as usize)),
            _ => (&[], None),
        },
        _ => (&[], None),
    }
}

/// Returns the spans of the records `range` of the chain in `marks`.
#[inline]
pub(super) fn chain_records(marks: &[u32], range: Range<usize>) -> &[[u32; SPAN_WORDS]] {
    &chain(marks).0[range]
}

/// Result of [`locate`].
#[derive(Debug, PartialEq, Eq)]
pub(super) struct Located {
    /// Range of the records of the marked chain that follow the walked prefix, as record indices
    /// for [`chain_records`]. Empty if the walks did not meet.
    pub(super) chain: Range<usize>,
    /// Offset of the first byte after the last complete record: the start of an incomplete
    /// trailing record or of trailing blank lines, or `data.len()`.
    pub(super) tail: usize,
}

/// Offset of the first byte of the record with span `words`, the `@` just before its header.
#[inline]
fn record_start(words: &[u32; SPAN_WORDS]) -> usize {
    (words[0] as usize).wrapping_sub(1)
}

/// Finds the complete records of `data` from the true record start `start`, using the marks
/// [`scan_batch`] wrote for `data` with the same `qual`.
///
/// `marks` must be empty or written by [`scan_batch`] for `data` and `qual`, possibly cut short:
/// the records between the meeting point and the end of the chain are taken as they are, without
/// scanning them.
///
/// Records walked before meeting the marked chain are pushed to `prefix`; the records from the
/// meeting point on are returned as a range of the chain. The records, their order, the tail, and
/// any error are those of scanning `data[start..]` with
/// [`scan_fastq_chunk`](crate::scan::scan_fastq_chunk) without `eof` and with `qual`, with
/// offsets relative to `data`: the walk meets the chain only where both stand at the same offset,
/// and the chain from an offset is determined by `data` and `qual`.
///
/// # Errors
///
/// Returns the defect of the first invalid record, placed after the records of this call before
/// it.
pub(super) fn locate(
    data: &[u8],
    marks: &[u32],
    start: usize,
    prefix: &mut Vec<FastqSpan>,
    qual: QualityLines,
) -> Result<Located, ScanError> {
    let first = prefix.len();
    let (mut spans, mut end) = chain(marks);
    let mut n = spans.len();
    let mut k = spans.partition_point(|w| record_start(w) < start);
    let mut pos = start;
    loop {
        let meets = if k < n {
            record_start(&spans[k]) == pos
        } else {
            end == Some(pos)
        };
        if let (true, Some(stop)) = (meets, end) {
            // A complete chain written by `scan_batch` stops where no complete record follows
            // or at an invalid record. A chain cut short stops before a valid record: it is then
            // walked record by record like the rest.
            match next_record(data, stop, false, qual) {
                Ok(None) => {
                    return Ok(Located {
                        chain: k..n,
                        tail: stop,
                    });
                },
                Err(defect) => {
                    let before = prefix.len() - first + (n - k);
                    return Err(ScanError::new(defect, before as u64));
                },
                Ok(Some(_)) => {
                    (spans, end, n) = (&[], None, 0);
                },
            }
        }
        match next_record(data, pos, false, qual) {
            Ok(Some((span, next))) => {
                prefix.push(span);
                pos = next;
                while k < n && record_start(&spans[k]) < pos {
                    k += 1;
                }
            },
            Ok(None) => {
                return Ok(Located {
                    chain: 0..0,
                    tail: pos,
                });
            },
            Err(defect) => {
                return Err(ScanError::new(defect, (prefix.len() - first) as u64));
            },
        }
    }
}

#[cfg(test)]
mod tests;
