//! The FASTQ record scanner shared by every reader.

use crate::error::{ParseError, ParseErrorKind};
use crate::record::FastqSpan;

#[inline]
pub(crate) fn strip_cr(buf: &[u8], end: usize) -> usize {
    if end > 0 && buf[end - 1] == b'\r' {
        end - 1
    } else {
        end
    }
}

/// Returns `true` if `b` consists only of line terminators (blank lines).
#[inline]
pub(crate) fn is_blank_tail(b: &[u8]) -> bool {
    b.iter().all(|&c| c == b'\n' || c == b'\r')
}

/// How the scanner finds the end of each quality line.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub(crate) enum QualityLines {
    /// Searches every quality line for its newline and requires the quality to be as long as the
    /// sequence.
    #[default]
    Scan,
    /// Takes the sequence-length bytes after the separator line as the quality and requires only
    /// a line end (or, at the end of the input, nothing) right after them. Every input that
    /// [`Scan`](Self::Scan) accepts is parsed into the same records; in addition, a quality that
    /// contains line breaks is accepted.
    Skip,
}

/// Where a record whose quality is taken by length ends, for [`QualityLines::Skip`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum QualityEnd {
    /// The record ends just before this offset.
    Next(usize),
    /// The input ends before the line end that must follow the quality.
    Incomplete,
    /// No line end follows the quality: the record is invalid.
    Invalid,
}

/// The end of a record whose quality ends at offset `qual_end`, with `byte(i)` the input byte at
/// offset `i` (`None` past the bytes available) and `qual_end >= 1`.
///
/// A line end is `\n`, or `\r\n`, or with `eof` the end of the input. A `\n` right after a
/// quality ending in `\r` is not accepted, nor is the end of the input there: the 4-line scanner
/// strips that `\r` from the quality line, which then is shorter than the sequence.
#[inline(always)]
pub(crate) fn quality_end_by(
    byte: impl Fn(usize) -> Option<u8>,
    qual_end: usize,
    eof: bool,
) -> QualityEnd {
    match byte(qual_end) {
        Some(b'\n') if byte(qual_end - 1) != Some(b'\r') => QualityEnd::Next(qual_end + 1),
        Some(b'\r') => match byte(qual_end + 1) {
            Some(b'\n') => QualityEnd::Next(qual_end + 2),
            Some(_) => QualityEnd::Invalid,
            None if eof => QualityEnd::Next(qual_end + 1),
            None => QualityEnd::Incomplete,
        },
        Some(_) => QualityEnd::Invalid,
        None if !eof => QualityEnd::Incomplete,
        // `byte(qual_end - 1)` exists only if the quality ends exactly at the end of the input.
        None => match byte(qual_end - 1) {
            Some(b) if b != b'\r' => QualityEnd::Next(qual_end),
            _ => QualityEnd::Invalid,
        },
    }
}

/// [`quality_end_by`] over the bytes of `buf`.
#[inline(always)]
fn quality_end(buf: &[u8], qual_end: usize, eof: bool) -> QualityEnd {
    quality_end_by(|i| buf.get(i).copied(), qual_end, eof)
}

/// Scans all complete 4-line FASTQ records inside `buf`, pushing compact [`FastqSpan`]s into
/// `spans`.
///
/// Returns the byte offset immediately after the last complete record (so `&buf[consumed..]`
/// holds any trailing incomplete record). If `eof` is true, also accepts a final record lacking
/// a trailing newline, accepts trailing blank lines, and errors on any truncated record.
///
/// Span offsets are `u32`; only the first 4 GiB of `buf` are scanned in one call.
pub(crate) fn scan_fastq_chunk(
    buf: &[u8],
    spans: &mut Vec<FastqSpan>,
    eof: bool,
    qual: QualityLines,
) -> Result<usize, ScanError> {
    match scan_fastq_chunk_partial(buf, spans, eof, qual) {
        (consumed, None) => Ok(consumed),
        (_, Some(e)) => Err(e),
    }
}

/// Like [`scan_fastq_chunk`], but on invalid input keeps the records parsed before the error in
/// `spans` and returns the offset just past the last of them together with the error.
pub(crate) fn scan_fastq_chunk_partial(
    buf: &[u8],
    spans: &mut Vec<FastqSpan>,
    eof: bool,
    qual: QualityLines,
) -> (usize, Option<ScanError>) {
    let (buf, eof) = if buf.len() > u32::MAX as usize {
        (&buf[..u32::MAX as usize], false)
    } else {
        (buf, eof)
    };
    let first = spans.len();
    let mut pos = 0usize;
    let mut unfinished = None;
    let res = scan_records(buf, 0, spans, eof, qual, &mut pos, &mut unfinished);
    scan_result(res, pos, spans.len() - first)
}

/// Builds the result of a scan that pushed `pushed` spans and stopped at `pos`.
#[inline]
fn scan_result(res: Result<(), Defect>, pos: usize, pushed: usize) -> (usize, Option<ScanError>) {
    match res {
        Ok(()) => (pos, None),
        Err((kind, line, name)) => (
            pos,
            Some(ScanError {
                kind,
                index: pushed as u64,
                line,
                name,
            }),
        ),
    }
}

/// The line ends found so far in an incomplete record, so that a later scan of the same record
/// with more bytes appended searches only the new bytes.
///
/// Offsets are relative to the start of the record (its `@`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Unfinished {
    /// The first `count` newlines of the record.
    nls: [usize; 3],
    count: usize,
    /// Length of the record prefix searched: it holds no newline after `nls[..count]`. Not used
    /// with [`QualityLines::Skip`] once `count` is 3, since the quality is not searched then.
    searched: usize,
}

/// Outcome of [`Unfinished::resume`].
enum Resumed {
    /// The record is complete and valid: its span and the offset just past it.
    Record(FastqSpan, usize),
    /// The record is invalid; [`next_record`] reports the defect.
    Invalid,
    /// The record is incomplete and not known to be invalid.
    Incomplete,
}

impl Unfinished {
    /// Length of the record prefix already searched for newlines.
    #[cfg(test)]
    pub(crate) fn searched(&self) -> usize {
        self.searched
    }

    /// Continues with `rec`, the record at offset 0 extended by appending, from the line ends
    /// found so far, searching only the bytes not yet searched. A complete valid record is the
    /// one [`next_record`] returns without `eof`. While the record is incomplete, the state then
    /// covers all of `rec`.
    fn resume(&mut self, rec: &[u8], qual: QualityLines) -> Resumed {
        // Line ends to find: all four lines, or with `Skip` up to the end of the separator.
        let lines = match qual {
            QualityLines::Scan => 4,
            QualityLines::Skip => 3,
        };
        let mut nl4 = None;
        if self.count < lines {
            for off in memchr::memchr_iter(b'\n', &rec[self.searched..]) {
                let nl = self.searched + off;
                if self.count == 3 {
                    nl4 = Some(nl);
                    break;
                }
                self.nls[self.count] = nl;
                self.count += 1;
                if self.count == lines {
                    break;
                }
            }
        }
        let [nl1, nl2, nl3] = self.nls;
        let outcome = match (qual, nl4) {
            (QualityLines::Scan, Some(nl4)) => {
                match record_from_newlines(rec, [nl1, nl2, nl3, nl4]) {
                    Some(span) => Resumed::Record(span, nl4 + 1),
                    None => Resumed::Invalid,
                }
            },
            (QualityLines::Skip, _) if self.count == 3 => record_by_length(rec, [nl1, nl2, nl3]),
            _ => Resumed::Incomplete,
        };
        if let Resumed::Incomplete = outcome {
            self.searched = rec.len();
            if separator_mismatch(rec, self) {
                return Resumed::Invalid;
            }
        }
        outcome
    }
}

/// Like [`scan_fastq_chunk_partial`] without `eof`, for a buffer that grows by appending: the
/// result is that of `scan_fastq_chunk_partial(buf, spans, false, qual)`.
///
/// `unfinished` receives the state of the incomplete record at the returned offset, when it is
/// known. That state describes the record relative to its own first byte, so it stays valid for
/// any later buffer that starts with that record and extends it: pass it as `resume`, with the
/// same `qual`, whether the record stayed where it was (the call consumed nothing) or was moved
/// to the start of the buffer. Otherwise pass `None`. Requires `buf.len() <= u32::MAX`.
#[cfg(any(unix, windows, test))]
pub(crate) fn scan_fastq_chunk_resume(
    buf: &[u8],
    spans: &mut Vec<FastqSpan>,
    resume: Option<Unfinished>,
    unfinished: &mut Option<Unfinished>,
    qual: QualityLines,
) -> (usize, Option<ScanError>) {
    debug_assert!(buf.len() <= u32::MAX as usize);
    let first = spans.len();
    *unfinished = None;
    let mut start = 0usize;
    if let Some(mut u) = resume {
        match u.resume(buf, qual) {
            Resumed::Record(span, next) => {
                spans.push(span);
                start = next;
            },
            // The full scan below reports the defect.
            Resumed::Invalid => {},
            Resumed::Incomplete => {
                *unfinished = Some(u);
                return (0, None);
            },
        }
    }
    let mut pos = start;
    let res = scan_records(buf, start, spans, false, qual, &mut pos, unfinished);
    scan_result(res, pos, spans.len() - first)
}

/// Returns `true` if the separator line of the incomplete record `u` (at offset 0 of `buf`) is
/// known not to start with `+`, so that scanning it reports an error.
#[inline]
fn separator_mismatch(buf: &[u8], u: &Unfinished) -> bool {
    u.count >= 2 && buf.get(u.nls[1] + 1).is_some_and(|&b| b != b'+')
}

/// The record at offset 0 of `buf` whose first four newlines are `nl`, if it is valid; then it
/// is the record that [`next_record`] returns with [`QualityLines::Scan`]. `None` if
/// `next_record` reports a defect.
#[inline]
fn record_from_newlines(buf: &[u8], nl: [usize; 4]) -> Option<FastqSpan> {
    if buf.first() != Some(&b'@') || buf.get(nl[1] + 1) != Some(&b'+') {
        return None;
    }
    let seq_start = nl[0] + 1;
    let seq_end = strip_cr(buf, nl[1]);
    let qual_start = nl[2] + 1;
    let qual_end = strip_cr(buf, nl[3]);
    let seq_len = seq_end - seq_start;
    if seq_len != qual_end - qual_start {
        return None;
    }
    Some(FastqSpan {
        head_start: 1,
        seq_start: seq_start as u32,
        qual_start: qual_start as u32,
        seq_len: seq_len as u32,
    })
}

/// The record at offset 0 of `buf` whose header, sequence and separator lines end at the newlines
/// `nl`, with its quality taken by length, as [`next_record`] finds it with
/// [`QualityLines::Skip`] and without `eof`.
#[inline]
fn record_by_length(buf: &[u8], nl: [usize; 3]) -> Resumed {
    if buf.first() != Some(&b'@') || buf.get(nl[1] + 1) != Some(&b'+') {
        return Resumed::Invalid;
    }
    let seq_start = nl[0] + 1;
    let seq_len = strip_cr(buf, nl[1]) - seq_start;
    let qual_start = nl[2] + 1;
    match quality_end(buf, qual_start + seq_len, false) {
        QualityEnd::Next(next) => Resumed::Record(
            FastqSpan {
                head_start: 1,
                seq_start: seq_start as u32,
                qual_start: qual_start as u32,
                seq_len: seq_len as u32,
            },
            next,
        ),
        QualityEnd::Incomplete => Resumed::Incomplete,
        QualityEnd::Invalid => Resumed::Invalid,
    }
}

/// Defect found by the scanner: what is wrong, the number of records accepted before the defect
/// in the same scan, the 1-based line within the record, and the read name if the header line
/// was complete. [`at`](Self::at) places it in the input.
#[derive(Debug, Clone)]
pub(crate) struct ScanError {
    kind: ParseErrorKind,
    index: u64,
    line: u8,
    name: Option<Vec<u8>>,
}

impl ScanError {
    /// Converts the defect into a [`ParseError`], given the number of records that precede the
    /// scanned buffer in the input; `None` if that number is unknown.
    pub(crate) fn at(self, records_before: Option<u64>) -> ParseError {
        let record = records_before.map(|n| n + self.index + 1);
        let line = record.map(|r| 4 * (r - 1) + u64::from(self.line));
        ParseError::new(self.kind, record, line, self.name)
    }
}

/// Defect reported by [`next_record`]: the kind, the line within the record, and the read name.
pub(crate) type Defect = (ParseErrorKind, u8, Option<Vec<u8>>);

impl ScanError {
    /// Places `defect` after the `index` records accepted before it in the same scan.
    pub(crate) fn new(defect: Defect, index: u64) -> Self {
        let (kind, line, name) = defect;
        Self {
            kind,
            index,
            line,
            name,
        }
    }
}

/// The read name of a header: the text up to the first space or tab.
#[cold]
fn read_name(head: &[u8]) -> Option<Vec<u8>> {
    let end = memchr::memchr2(b' ', b'\t', head).unwrap_or(head.len());
    Some(head[..end].to_vec())
}

/// Record scanner behind [`scan_fastq_chunk_partial`], starting at the record start `start`;
/// `pos_out` receives the offset just past the last accepted record, also on error. Without
/// `eof`, `unfinished` receives the state of the incomplete record at that offset when the scan
/// ends there and the AVX2 pass found its line ends. Requires `buf.len() <= u32::MAX`.
#[inline]
fn scan_records(
    buf: &[u8],
    start: usize,
    spans: &mut Vec<FastqSpan>,
    eof: bool,
    qual: QualityLines,
    pos_out: &mut usize,
    unfinished: &mut Option<Unfinished>,
) -> Result<(), Defect> {
    let mut pos = start;
    *unfinished = None;

    #[cfg(target_arch = "x86_64")]
    if buf.len() - (start & !63) >= 64 && std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: AVX2 availability was verified dynamically above, the block holding `start`
        // lies within `buf`, and `buf.len() <= u32::MAX` is required of the callers.
        pos = unsafe {
            match qual {
                QualityLines::Scan => scan_records_avx2::<false>(buf, start, spans, unfinished),
                QualityLines::Skip => scan_records_avx2::<true>(buf, start, spans, unfinished),
            }
        };
    }

    if eof {
        *unfinished = None;
    } else if let Some(u) = unfinished.as_mut() {
        // The AVX2 pass ran out of newlines in the record at `pos`: search the bytes it did not
        // cover. If the record is still incomplete and not yet known to be invalid, the scalar
        // walk below would return `Ok(None)` for it.
        match u.resume(&buf[pos..], qual) {
            Resumed::Incomplete => {
                *pos_out = pos;
                return Ok(());
            },
            Resumed::Record(span, next) => {
                spans.push(FastqSpan {
                    head_start: span.head_start + pos as u32,
                    seq_start: span.seq_start + pos as u32,
                    qual_start: span.qual_start + pos as u32,
                    seq_len: span.seq_len,
                });
                pos += next;
            },
            Resumed::Invalid => {},
        }
        *unfinished = None;
    }

    loop {
        match next_record(buf, pos, eof, qual) {
            Ok(Some((span, next))) => {
                spans.push(span);
                pos = next;
            },
            Ok(None) => {
                // With `eof`, only blank lines remain: they end the input.
                if eof {
                    pos = buf.len();
                }
                break;
            },
            Err(defect) => {
                *pos_out = pos;
                return Err(defect);
            },
        }
    }
    *pos_out = pos;
    Ok(())
}

/// With [`QualityLines::Skip`], the AVX2 pass jumps over a quality only if it ends at least this
/// many bytes after the start of the 64-byte block holding the end of the separator line. A jump
/// costs a dependent load per record, which on short reads is slower than searching the quality
/// for its newline.
#[cfg(target_arch = "x86_64")]
const SKIP_QUALITY_MIN: usize = 512;

/// AVX2 newline-bitmask fast path for [`scan_records`].
///
/// Scans complete valid FASTQ records from the record start `start` using 64-byte
/// (`2 × 256-bit`) newline bitmasks and 128-byte steps across long sequence and quality lines.
/// With `SKIP` ([`QualityLines::Skip`]), it jumps over each quality that ends at least
/// [`SKIP_QUALITY_MIN`] bytes ahead by the sequence length, and reloads the bitmask at the next
/// record. Stops on any defect, blank line, or record that does not end before the final
/// `len % 64` bytes, so that the scalar walk in [`scan_records`] reports errors and handles the
/// end of the input exactly; with `SKIP`, a record whose quality was jumped over may also end in
/// those bytes, since its line end is checked directly. If it stops because it found no
/// further newline in the 64-byte blocks it covers, or with `SKIP` because the input ends before
/// the line end after a quality, `unfinished` receives the newlines found in the record it
/// stopped at.
///
/// # Safety
///
/// Caller must ensure `avx2` is available on the current CPU, the 64-byte block holding `start`
/// lies within `buf`, and `buf.len() <= u32::MAX`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn scan_records_avx2<const SKIP: bool>(
    buf: &[u8],
    start: usize,
    spans: &mut Vec<FastqSpan>,
    unfinished: &mut Option<Unfinished>,
) -> usize {
    use std::arch::x86_64::{
        __m256i, _mm256_cmpeq_epi8, _mm256_loadu_si256, _mm256_movemask_epi8, _mm256_or_si256,
        _mm256_set1_epi8,
    };

    #[target_feature(enable = "avx2")]
    #[inline(never)]
    unsafe fn refill_nl(
        ptr: *const u8,
        len: usize,
        nl: __m256i,
        chunk_base: &mut usize,
        mask: &mut u64,
    ) -> Option<usize> {
        let mut base = *chunk_base + 64;
        while base + 128 <= len {
            // SAFETY: `base + 128 <= len`, so all four 32-byte unaligned loads stay within `buf`.
            let (v0, v1, v2, v3) = unsafe {
                (
                    _mm256_loadu_si256(ptr.add(base).cast()),
                    _mm256_loadu_si256(ptr.add(base + 32).cast()),
                    _mm256_loadu_si256(ptr.add(base + 64).cast()),
                    _mm256_loadu_si256(ptr.add(base + 96).cast()),
                )
            };
            let c0 = _mm256_cmpeq_epi8(v0, nl);
            let c1 = _mm256_cmpeq_epi8(v1, nl);
            let c2 = _mm256_cmpeq_epi8(v2, nl);
            let c3 = _mm256_cmpeq_epi8(v3, nl);
            let any = _mm256_or_si256(_mm256_or_si256(c0, c1), _mm256_or_si256(c2, c3));
            if _mm256_movemask_epi8(any) == 0 {
                base += 128;
                continue;
            }
            let m01 = u64::from(_mm256_movemask_epi8(c0) as u32)
                | (u64::from(_mm256_movemask_epi8(c1) as u32) << 32);
            if m01 != 0 {
                let bit = m01.trailing_zeros() as usize;
                *chunk_base = base;
                *mask = m01 & (m01 - 1);
                return Some(base + bit);
            }
            let m23 = u64::from(_mm256_movemask_epi8(c2) as u32)
                | (u64::from(_mm256_movemask_epi8(c3) as u32) << 32);
            let bit = m23.trailing_zeros() as usize;
            *chunk_base = base + 64;
            *mask = m23 & (m23 - 1);
            return Some(base + 64 + bit);
        }

        while base + 64 <= len {
            // SAFETY: `base + 64 <= len`, so both 32-byte unaligned loads stay within `buf`.
            let (v0, v1) = unsafe {
                (
                    _mm256_loadu_si256(ptr.add(base).cast()),
                    _mm256_loadu_si256(ptr.add(base + 32).cast()),
                )
            };
            let m = u64::from(_mm256_movemask_epi8(_mm256_cmpeq_epi8(v0, nl)) as u32)
                | (u64::from(_mm256_movemask_epi8(_mm256_cmpeq_epi8(v1, nl)) as u32) << 32);
            if m != 0 {
                let bit = m.trailing_zeros() as usize;
                *chunk_base = base;
                *mask = m & (m - 1);
                return Some(base + bit);
            }
            base += 64;
        }

        *chunk_base = base;
        *mask = 0;
        None
    }

    macro_rules! pop_nl {
        ($ptr:expr, $len:expr, $nl:expr, $chunk_base:expr, $mask:expr) => {
            if $mask != 0 {
                let bit = $mask.trailing_zeros() as usize;
                $mask &= $mask - 1;
                Some($chunk_base + bit)
            } else {
                // SAFETY: `ptr` points to `len` valid bytes and `avx2` is enabled.
                unsafe { refill_nl($ptr, $len, $nl, &mut $chunk_base, &mut $mask) }
            }
        };
    }

    let len = buf.len();
    let ptr = buf.as_ptr();
    let nl = _mm256_set1_epi8(b'\n' as i8);

    // The newlines of the record at `pos` found before the pass ran out of covered bytes.
    macro_rules! ran_out {
        ($pos:expr, $count:expr, $nls:expr, $chunk_base:expr) => {{
            let n: [usize; 3] = $nls;
            *unfinished = Some(Unfinished {
                nls: [
                    n[0].wrapping_sub($pos),
                    n[1].wrapping_sub($pos),
                    n[2].wrapping_sub($pos),
                ],
                count: $count,
                searched: $chunk_base - $pos,
            });
            break;
        }};
    }

    let mut chunk_base = start & !63;
    // SAFETY: Caller ensures that the 64-byte block holding `start` lies within `buf`.
    let (init0, init1) = unsafe {
        (
            _mm256_loadu_si256(ptr.add(chunk_base).cast()),
            _mm256_loadu_si256(ptr.add(chunk_base + 32).cast()),
        )
    };
    let mut mask = (u64::from(_mm256_movemask_epi8(_mm256_cmpeq_epi8(init0, nl)) as u32)
        | (u64::from(_mm256_movemask_epi8(_mm256_cmpeq_epi8(init1, nl)) as u32) << 32))
        & (u64::MAX << (start - chunk_base));

    let mut pos = start;
    while pos < len {
        // SAFETY: `pos < len`.
        if unsafe { *ptr.add(pos) } != b'@' {
            break;
        }
        let Some(nl1) = pop_nl!(ptr, len, nl, chunk_base, mask) else {
            ran_out!(pos, 0, [0; 3], chunk_base)
        };
        let seq_start = nl1 + 1;
        let Some(nl2) = pop_nl!(ptr, len, nl, chunk_base, mask) else {
            ran_out!(pos, 1, [nl1, 0, 0], chunk_base)
        };
        let plus_start = nl2 + 1;
        if plus_start >= len {
            // `nl2` is the last byte: every byte was searched.
            ran_out!(pos, 2, [nl1, nl2, 0], len)
        }
        // SAFETY: `plus_start < len`.
        if unsafe { *ptr.add(plus_start) } != b'+' {
            break;
        }
        let Some(nl3) = pop_nl!(ptr, len, nl, chunk_base, mask) else {
            ran_out!(pos, 2, [nl1, nl2, 0], chunk_base)
        };
        let qual_start = nl3 + 1;

        // SAFETY: `nl2 > seq_start` implies `nl2 - 1 >= 1` and `< len`.
        let seq_end = if nl2 > seq_start && unsafe { *ptr.add(nl2 - 1) } == b'\r' {
            nl2 - 1
        } else {
            nl2
        };

        let seq_len = seq_end - seq_start;

        // With `SKIP`, the record ends at the line end after the `seq_len` quality bytes. Where
        // that lies at least `SKIP_QUALITY_MIN` bytes past the current block, jump there and
        // reload the newline bitmask. Nearer, searching the quality for its newline is as fast,
        // and if the newline ends a quality line as long as the sequence, the record is the one
        // taken by length.
        if SKIP && qual_start + seq_len >= chunk_base + SKIP_QUALITY_MIN {
            match quality_end(buf, qual_start + seq_len, false) {
                QualityEnd::Next(next) => {
                    spans.push(FastqSpan {
                        head_start: (pos + 1) as u32,
                        seq_start: seq_start as u32,
                        qual_start: qual_start as u32,
                        seq_len: seq_len as u32,
                    });
                    pos = next;
                    // Continue the newline search at `next`, in the block holding it. The
                    // newlines popped so far all lie before `next`, so that block is the
                    // current one or a later one.
                    let block = next & !63;
                    if block != chunk_base {
                        if block + 64 > len {
                            break;
                        }
                        // SAFETY: `block + 64 <= len`, so both 32-byte loads stay within
                        // `buf`.
                        let (v0, v1) = unsafe {
                            (
                                _mm256_loadu_si256(ptr.add(block).cast()),
                                _mm256_loadu_si256(ptr.add(block + 32).cast()),
                            )
                        };
                        mask = u64::from(_mm256_movemask_epi8(_mm256_cmpeq_epi8(v0, nl)) as u32)
                            | (u64::from(_mm256_movemask_epi8(_mm256_cmpeq_epi8(v1, nl)) as u32)
                                << 32);
                        chunk_base = block;
                    }
                    mask &= u64::MAX << (next - chunk_base);
                    continue;
                },
                QualityEnd::Incomplete => ran_out!(pos, 3, [nl1, nl2, nl3], len),
                QualityEnd::Invalid => break,
            }
        }

        let Some(nl4) = pop_nl!(ptr, len, nl, chunk_base, mask) else {
            ran_out!(pos, 3, [nl1, nl2, nl3], chunk_base)
        };
        // SAFETY: `nl4 > qual_start` implies `nl4 - 1 >= 1` and `< len`.
        let qual_end = if nl4 > qual_start && unsafe { *ptr.add(nl4 - 1) } == b'\r' {
            nl4 - 1
        } else {
            nl4
        };
        let qual_len = qual_end - qual_start;
        if seq_len != qual_len {
            // With `SKIP`, a quality holding line breaks may still be taken by length: the scalar
            // walk decides.
            break;
        }

        spans.push(FastqSpan {
            head_start: (pos + 1) as u32,
            seq_start: seq_start as u32,
            qual_start: qual_start as u32,
            seq_len: seq_len as u32,
        });
        pos = nl4 + 1;
    }

    pos
}

/// Scans the record starting at `pos`: returns its span and the offset just past it, `Ok(None)`
/// if `buf` holds no further complete record from `pos` (it ends inside the record, or only blank
/// lines remain), or the defect of the record.
///
/// With `eof`, `buf` ends the input: a final quality line may lack its newline, and a record cut
/// short is a defect, so `Ok(None)` means that only blank lines remain (or none at all).
///
/// With [`QualityLines::Skip`], the quality is taken by length; a record that has no line end
/// after it is reported with the defect that [`QualityLines::Scan`] finds.
///
/// The outcome depends only on `buf[pos..]`, so walking records from a given offset yields the
/// same records wherever the walk started. Every reader scans records with this function.
/// Requires `buf.len() <= u32::MAX`.
#[inline(always)]
pub(crate) fn next_record(
    buf: &[u8],
    pos: usize,
    eof: bool,
    qual: QualityLines,
) -> Result<Option<(FastqSpan, usize)>, Defect> {
    let len = buf.len();
    let Some(&b0) = buf.get(pos) else {
        return Ok(None);
    };
    if b0 != b'@' {
        // Blank lines are accepted only as the final lines of the input.
        if (b0 == b'\n' || b0 == b'\r') && is_blank_tail(&buf[pos..]) {
            return Ok(None);
        }
        let kind = if b0 == b'\n' || b0 == b'\r' {
            ParseErrorKind::BlankLine
        } else {
            ParseErrorKind::InvalidRecordStart { found: b0 }
        };
        return Err((kind, 1, None));
    }

    // Line 1: @header\n
    let Some(nl1_rel) = memchr::memchr(b'\n', &buf[pos..]) else {
        if eof {
            return Err((ParseErrorKind::Truncated, 1, None));
        }
        return Ok(None);
    };
    let nl1 = pos + nl1_rel;
    let head_start = pos + 1;
    let head_end = strip_cr(buf, nl1);

    // Line 2: sequence\n
    let seq_start = nl1 + 1;
    let Some(nl2_rel) = memchr::memchr(b'\n', &buf[seq_start..]) else {
        if eof {
            return Err((
                ParseErrorKind::Truncated,
                2,
                read_name(&buf[head_start..head_end]),
            ));
        }
        return Ok(None);
    };
    let nl2 = seq_start + nl2_rel;
    let seq_end = strip_cr(buf, nl2);

    // Line 3: +[optional header]\n
    let plus_start = nl2 + 1;
    if plus_start >= len {
        if eof {
            return Err((
                ParseErrorKind::Truncated,
                3,
                read_name(&buf[head_start..head_end]),
            ));
        }
        return Ok(None);
    }
    if buf[plus_start] != b'+' {
        let found = buf[plus_start];
        return Err((
            ParseErrorKind::InvalidSeparator { found },
            3,
            read_name(&buf[head_start..head_end]),
        ));
    }
    // Fast path for the common bare `+\n` or `+\r\n` separator line.
    let nl3 = if plus_start + 1 < len && buf[plus_start + 1] == b'\n' {
        plus_start + 1
    } else if plus_start + 2 < len && buf[plus_start + 1] == b'\r' && buf[plus_start + 2] == b'\n' {
        plus_start + 2
    } else {
        let Some(nl3_rel) = memchr::memchr(b'\n', &buf[plus_start..]) else {
            if eof {
                return Err((
                    ParseErrorKind::Truncated,
                    3,
                    read_name(&buf[head_start..head_end]),
                ));
            }
            return Ok(None);
        };
        plus_start + nl3_rel
    };

    // Line 4: quality\n (or EOF without trailing newline when `eof == true`)
    let qual_start = nl3 + 1;
    if qual == QualityLines::Skip {
        let seq_len = seq_end - seq_start;
        return match quality_end(buf, qual_start + seq_len, eof) {
            QualityEnd::Next(next_pos) => Ok(Some((
                FastqSpan {
                    head_start: head_start as u32,
                    seq_start: seq_start as u32,
                    qual_start: qual_start as u32,
                    seq_len: seq_len as u32,
                },
                next_pos,
            ))),
            QualityEnd::Incomplete => Ok(None),
            QualityEnd::Invalid => scan_invalid_record(buf, pos, eof),
        };
    }
    let (qual_end, next_pos) = match memchr::memchr(b'\n', &buf[qual_start..]) {
        Some(nl4_rel) => {
            let nl4 = qual_start + nl4_rel;
            (strip_cr(buf, nl4), nl4 + 1)
        },
        None if eof => (strip_cr(buf, len), len),
        None => return Ok(None),
    };

    let seq_len = seq_end - seq_start;
    let qual_len = qual_end - qual_start;
    if seq_len != qual_len {
        return Err((
            ParseErrorKind::LengthMismatch {
                sequence: seq_len,
                quality: qual_len,
            },
            4,
            read_name(&buf[head_start..head_end]),
        ));
    }

    let span = FastqSpan {
        head_start: head_start as u32,
        seq_start: seq_start as u32,
        qual_start: qual_start as u32,
        seq_len: seq_len as u32,
    };
    Ok(Some((span, next_pos)))
}

/// [`next_record`] with [`QualityLines::Scan`], for a record whose quality taken by length is not
/// followed by a line end: it reports the defect of the record.
#[cold]
#[inline(never)]
fn scan_invalid_record(
    buf: &[u8],
    pos: usize,
    eof: bool,
) -> Result<Option<(FastqSpan, usize)>, Defect> {
    next_record(buf, pos, eof, QualityLines::Scan)
}

/// Incremental scanner for a FASTQ record sync point (two complete consecutive FASTQ records with
/// valid Phred+33 quality bytes followed by `@`), preserving its search cursor across appended
/// slabs so rejected candidates and incomplete lines are not rescanned.
#[derive(Debug, Default)]
pub(crate) struct FastqSyncScanner {
    /// Byte offset in `buf` where the next `\n` search starts.
    search: usize,
    /// Candidate offset awaiting more bytes, together with the buffer length already scanned and
    /// whether a new `\n` is required before re-checking the candidate.
    pending: Option<(usize, usize, bool)>,
}

enum CandidateStatus {
    Match,
    Reject,
    Incomplete { need_nl: bool },
}

fn check_sync_candidate(buf: &[u8], cand: usize) -> CandidateStatus {
    // Require two complete consecutive FASTQ records followed by '@'.
    let mut p = cand;
    let mut ok_records = 0usize;
    while ok_records < 2 {
        if p >= buf.len() {
            return CandidateStatus::Incomplete { need_nl: false };
        }
        if buf[p] != b'@' {
            return CandidateStatus::Reject;
        }
        let Some(nl1) = memchr::memchr(b'\n', &buf[p..]).map(|r| p + r) else {
            return CandidateStatus::Incomplete { need_nl: true };
        };
        let seq_s = nl1 + 1;
        let Some(nl2) = memchr::memchr(b'\n', &buf[seq_s..]).map(|r| seq_s + r) else {
            return CandidateStatus::Incomplete { need_nl: true };
        };
        let seq_e = strip_cr(buf, nl2);
        let plus_s = nl2 + 1;
        if plus_s >= buf.len() {
            return CandidateStatus::Incomplete { need_nl: false };
        }
        if buf[plus_s] != b'+' {
            return CandidateStatus::Reject;
        }
        let Some(nl3) = memchr::memchr(b'\n', &buf[plus_s..]).map(|r| plus_s + r) else {
            return CandidateStatus::Incomplete { need_nl: true };
        };
        let qual_s = nl3 + 1;
        let Some(nl4) = memchr::memchr(b'\n', &buf[qual_s..]).map(|r| qual_s + r) else {
            return CandidateStatus::Incomplete { need_nl: true };
        };
        let qual_e = strip_cr(buf, nl4);
        let seq = &buf[seq_s..seq_e];
        let qual = &buf[qual_s..qual_e];
        if seq.len() != qual.len() || crate::simd::validate_phred33(qual).is_err() {
            return CandidateStatus::Reject;
        }
        p = nl4 + 1;
        ok_records += 1;
    }
    if p >= buf.len() {
        return CandidateStatus::Incomplete { need_nl: false };
    }
    if buf[p] == b'@' {
        CandidateStatus::Match
    } else {
        CandidateStatus::Reject
    }
}

impl FastqSyncScanner {
    /// Offset of the first byte of the buffer that a later [`scan`](Self::scan) still reads.
    /// The bytes before it can be removed with [`discard_front`](Self::discard_front).
    #[cfg(any(unix, windows, test))]
    pub(crate) fn needed_from(&self) -> usize {
        match self.pending {
            Some((cand, _, _)) => cand.min(self.search),
            None => self.search,
        }
    }

    /// Accounts for the first `n` bytes of the buffer having been removed. Requires
    /// `n <= self.needed_from()`.
    #[cfg(any(unix, windows, test))]
    pub(crate) fn discard_front(&mut self, n: usize) {
        debug_assert!(n <= self.needed_from());
        self.search -= n;
        if let Some((cand, checked_len, _)) = &mut self.pending {
            *cand -= n;
            *checked_len -= n;
        }
    }

    /// Resumes scanning `buf` (which grows by appending) from the saved cursor.
    pub(crate) fn scan(&mut self, buf: &[u8]) -> Option<usize> {
        if let Some((cand, checked_len, need_nl)) = self.pending {
            if buf.len() <= checked_len {
                return None;
            }
            if need_nl && memchr::memchr(b'\n', &buf[checked_len..]).is_none() {
                self.pending = Some((cand, buf.len(), true));
                return None;
            }
            self.pending = None;
            match check_sync_candidate(buf, cand) {
                CandidateStatus::Match => return Some(cand),
                CandidateStatus::Reject => {},
                CandidateStatus::Incomplete { need_nl } => {
                    self.pending = Some((cand, buf.len(), need_nl));
                    return None;
                },
            }
        }

        while let Some(nl_rel) = memchr::memchr(b'\n', &buf[self.search..]) {
            let cand = self.search + nl_rel + 1;
            if cand >= buf.len() {
                self.search = cand - 1;
                return None;
            }
            self.search = cand;
            if buf[cand] != b'@' {
                continue;
            }
            match check_sync_candidate(buf, cand) {
                CandidateStatus::Match => return Some(cand),
                CandidateStatus::Reject => {},
                CandidateStatus::Incomplete { need_nl } => {
                    self.pending = Some((cand, buf.len(), need_nl));
                    return None;
                },
            }
        }
        self.search = buf.len();
        None
    }
}

/// Scans `buf` for the first position where two structurally complete FASTQ records start
/// (`@` header line, sequence line, `+` line, quality line of the sequence's length with valid
/// Phred+33 bytes) followed by another `@` line, returning the offset of the first `@`.
///
/// The sequence alphabet is not checked (`N`, `.`, IUPAC codes, colour-space digits, and empty
/// reads are all accepted). A wrong guess cannot go unnoticed: the bytes before the returned
/// offset are later re-parsed as part of a seam that must consist of whole records.
#[cfg(test)]
pub(crate) fn find_fastq_sync_offset(buf: &[u8]) -> Option<usize> {
    FastqSyncScanner::default().scan(buf)
}

#[cfg(test)]
mod tests {
    use std::io::Write as _;

    use super::*;

    /// The `next_record` walk without the AVX2 pass: records, the offset after the last one, and
    /// the defect with the number of records before it.
    fn scalar_scan(
        buf: &[u8],
        eof: bool,
        qual: QualityLines,
    ) -> (usize, Vec<FastqSpan>, Option<(ParseErrorKind, u64, u8)>) {
        let mut spans = Vec::new();
        let mut pos = 0usize;
        loop {
            match next_record(buf, pos, eof, qual) {
                Ok(Some((span, next))) => {
                    spans.push(span);
                    pos = next;
                },
                Ok(None) => {
                    if eof {
                        pos = buf.len();
                    }
                    return (pos, spans, None);
                },
                Err((kind, line, _)) => {
                    let n = spans.len() as u64;
                    return (pos, spans, Some((kind, n, line)));
                },
            }
        }
    }

    /// Mixed LF and CRLF records with lengths around 64 and 128, headers containing `@` and `+`,
    /// `+name` separators, and quality lines starting with `@` or `+`.
    fn tricky_corpus(seed: u64, records: usize) -> Vec<u8> {
        let mut x = seed | 1;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let mut out = Vec::new();
        for i in 0..records {
            let eol: &[u8] = if rnd() % 3 == 0 { b"\r\n" } else { b"\n" };
            let len = match rnd() % 6 {
                0 => 0,
                1 => 1,
                2 => (rnd() % 64) as usize,
                3 => 62 + (rnd() % 4) as usize,
                4 => 126 + (rnd() % 4) as usize,
                _ => (rnd() % 300) as usize,
            };
            write!(out, "@r{i}").unwrap();
            if rnd() % 2 == 0 {
                out.extend_from_slice(b" k=@+");
            }
            out.extend_from_slice(eol);
            out.extend((0..len).map(|k| b"ACGTN"[(k + i) % 5]));
            out.extend_from_slice(eol);
            out.push(b'+');
            if rnd() % 4 == 0 {
                write!(out, "r{i}").unwrap();
            }
            out.extend_from_slice(eol);
            out.extend((0..len).map(|k| match (k + i) % 7 {
                0 => b'@',
                1 => b'+',
                _ => b'!' + ((k * 7 + i) % 60) as u8,
            }));
            out.extend_from_slice(eol);
        }
        out
    }

    /// Records in the corpora of the parity tests; Miri runs a smaller one.
    const PARITY_RECORDS: usize = if cfg!(miri) { 4 } else { 25 };

    const MODES: [QualityLines; 2] = [QualityLines::Scan, QualityLines::Skip];

    /// The full scan: consumed bytes, records, and the defect with the records before it.
    fn full_scan(
        buf: &[u8],
        eof: bool,
        qual: QualityLines,
    ) -> (usize, Vec<FastqSpan>, Option<(ParseErrorKind, u64, u8)>) {
        let mut spans = Vec::new();
        let (consumed, err) = scan_fastq_chunk_partial(buf, &mut spans, eof, qual);
        (consumed, spans, err.map(|e| (e.kind, e.index, e.line)))
    }

    /// The full scan (with the AVX2 pass where the CPU has AVX2; scalar under Miri) agrees with
    /// the scalar walk on every prefix of the corpus, with and without `eof`, in both quality
    /// modes; and both modes give the same result on every prefix of valid input.
    #[test]
    fn simd_scan_matches_scalar_on_every_prefix_and_tail_length() {
        let full = tricky_corpus(0x9e37_79b9_7f4a_7c15, PARITY_RECORDS);
        for end in 0..=full.len() {
            // Exact-size allocation: a load past `end` is out of bounds under Miri and ASan.
            let buf: Box<[u8]> = full[..end].into();
            for eof in [false, true] {
                for qual in MODES {
                    let got = full_scan(&buf, eof, qual);
                    let expected = scalar_scan(&buf, eof, qual);
                    assert_eq!(got, expected, "end={end} eof={eof} {qual:?}");
                }
                assert_eq!(
                    full_scan(&buf, eof, QualityLines::Skip),
                    full_scan(&buf, eof, QualityLines::Scan),
                    "end={end} eof={eof}"
                );
            }
        }
    }

    /// The AVX2 pass takes exactly the records whose last newline lies in the prefix it covers
    /// with 64-byte blocks, and stops on a record boundary, for every tail length 0..=63.
    #[cfg(target_arch = "x86_64")]
    #[test]
    fn simd_avx2_pass_takes_exactly_the_covered_records() {
        if !std::arch::is_x86_feature_detected!("avx2") {
            return;
        }
        let full = tricky_corpus(7, PARITY_RECORDS);
        for end in 64..=full.len() {
            let buf: Box<[u8]> = full[..end].into();
            let mut spans = Vec::new();
            // SAFETY: AVX2 was detected above; `64 <= buf.len() <= u32::MAX`.
            let pos = unsafe { scan_records_avx2::<false>(&buf, 0, &mut spans, &mut None) };

            let mut ends = Vec::new();
            let mut p = 0;
            while let Ok(Some((_, next))) = next_record(&buf, p, false, QualityLines::Scan) {
                ends.push(next);
                p = next;
            }
            let covered = end / 64 * 64;
            let expect = ends.iter().filter(|&&e| e - 1 < covered).count();
            assert_eq!(spans.len(), expect, "end={end}");
            assert_eq!(
                pos,
                if expect == 0 { 0 } else { ends[expect - 1] },
                "end={end}"
            );
            let (_, r_spans, _) = scalar_scan(&buf, false, QualityLines::Scan);
            assert_eq!(spans[..], r_spans[..expect], "end={end}");
        }
    }

    /// With qualities taken by length, the AVX2 pass takes a prefix of the records of the scalar
    /// walk, stops just after the last of them, and takes every record whose next record starts
    /// at least 64 bytes before the end of the buffer, on short records and on records whose
    /// qualities it jumps over.
    #[cfg(target_arch = "x86_64")]
    #[test]
    fn simd_avx2_pass_skipping_qualities_takes_a_prefix_of_the_records() {
        if !std::arch::is_x86_feature_detected!("avx2") {
            return;
        }
        let short = tricky_corpus(13, PARITY_RECORDS);
        let long = long_corpus(17, 12);
        let ends = (64..=short.len())
            .map(|end| (&short, end))
            .chain((64..=long.len()).step_by(13).map(|end| (&long, end)));
        for (full, end) in ends {
            let buf: Box<[u8]> = full[..end].into();
            let mut spans = Vec::new();
            // SAFETY: AVX2 was detected above; `64 <= buf.len() <= u32::MAX`.
            let pos = unsafe { scan_records_avx2::<true>(&buf, 0, &mut spans, &mut None) };
            let (_, r_spans, _) = scalar_scan(&buf, false, QualityLines::Skip);
            assert!(spans.len() <= r_spans.len(), "end={end}");
            assert_eq!(spans[..], r_spans[..spans.len()], "end={end}");
            let r_ends: Vec<usize> = r_spans
                .iter()
                .map(|s| {
                    let q = s.qual_end();
                    q + 1 + usize::from(buf[q] == b'\r')
                })
                .collect();
            assert_eq!(
                pos,
                spans.len().checked_sub(1).map_or(0, |i| r_ends[i]),
                "end={end}"
            );
            let must = r_ends.iter().filter(|&&e| e + 64 <= end).count();
            assert!(spans.len() >= must, "end={end}: {} < {must}", spans.len());
        }
    }

    /// Scanning a growing buffer with the state of its incomplete record gives the result of a
    /// full scan at every step, for clean input and with one byte replaced, in both quality
    /// modes.
    #[test]
    fn simd_resumable_scan_matches_full_scan_as_the_buffer_grows() {
        let base = tricky_corpus(5, PARITY_RECORDS);
        let mut inputs = vec![base.clone()];
        let stride = if cfg!(miri) { base.len() / 2 } else { 97 };
        for off in (0..base.len()).step_by(stride.max(1)) {
            for b in *b"\n+A" {
                let mut v = base.clone();
                v[off] = b;
                inputs.push(v);
            }
        }
        let steps: &[usize] = if cfg!(miri) {
            &[37]
        } else {
            &[1, 7, 64, 100, 333]
        };
        let mut resumed = 0usize;
        for (case, full) in inputs.iter().enumerate() {
            for (&step, qual) in steps
                .iter()
                .flat_map(|s| MODES.iter().map(move |&q| (s, q)))
            {
                let (mut start, mut end) = (0usize, 0usize);
                let mut resume = None;
                while end < full.len() {
                    end = (end + step).min(full.len());
                    let buf: Box<[u8]> = full[start..end].into();
                    let (mut spans, mut unfinished) = (Vec::new(), None);
                    let (consumed, err) =
                        scan_fastq_chunk_resume(&buf, &mut spans, resume, &mut unfinished, qual);
                    let mut r_spans = Vec::new();
                    let (r_consumed, r_err) =
                        scan_fastq_chunk_partial(&buf, &mut r_spans, false, qual);
                    let ctx = format!("case={case} step={step} {qual:?} start={start} end={end}");
                    assert_eq!((consumed, &spans), (r_consumed, &r_spans), "{ctx}");
                    let (err, r_err) = (
                        err.map(|e| (e.kind, e.index, e.line)),
                        r_err.map(|e| (e.kind, e.index, e.line)),
                    );
                    assert_eq!(err, r_err, "{ctx}");
                    if err.is_some() {
                        break;
                    }
                    start += consumed;
                    resume = unfinished;
                    resumed += usize::from(resume.is_some());
                }
            }
        }
        #[cfg(all(target_arch = "x86_64", not(miri)))]
        if std::arch::is_x86_feature_detected!("avx2") {
            assert!(resumed > 1000, "the resumed path ran {resumed} times");
        }
        let _ = resumed;
    }

    /// Both paths report the same defect, after the same records, wherever one byte is replaced,
    /// in both quality modes. Taking qualities by length accepts every record the 4-line scan
    /// accepts, and gives the same result wherever the 4-line scan finds no defect.
    #[test]
    #[cfg_attr(
        miri,
        ignore = "slow under Miri; the prefix test covers the scalar path"
    )]
    fn simd_scan_reports_the_same_defect_as_scalar_at_every_offset() {
        let base = tricky_corpus(11, 16);
        for off in 0..base.len() {
            for b in *b"\n\r@+A" {
                let mut buf = base.clone();
                buf[off] = b;
                for eof in [false, true] {
                    for qual in MODES {
                        let got = full_scan(&buf, eof, qual);
                        let expected = scalar_scan(&buf, eof, qual);
                        assert_eq!(got, expected, "off={off} b={b} eof={eof} {qual:?}");
                    }
                    let scan = full_scan(&buf, eof, QualityLines::Scan);
                    let skip = full_scan(&buf, eof, QualityLines::Skip);
                    let ctx = format!("off={off} b={b} eof={eof}");
                    assert!(skip.1.len() >= scan.1.len(), "{ctx}");
                    assert_eq!(skip.1[..scan.1.len()], scan.1[..], "{ctx}");
                    if scan.2.is_none() {
                        assert_eq!(skip, scan, "{ctx}");
                    }
                }
            }
        }
    }

    /// Records of 400 to 2,400 bases, so that the AVX2 pass jumps over their qualities, mixed with
    /// short ones.
    fn long_corpus(seed: u64, records: usize) -> Vec<u8> {
        let mut out = Vec::new();
        let mut x = seed | 1;
        for i in 0..records {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            let eol: &[u8] = if x.is_multiple_of(3) { b"\r\n" } else { b"\n" };
            let len = if x.is_multiple_of(4) {
                (x % 90) as usize
            } else {
                400 + (x % 2000) as usize
            };
            write!(out, "@L{i}").unwrap();
            out.extend_from_slice(eol);
            out.extend((0..len).map(|k| b"ACGT"[(k + i) % 4]));
            out.extend_from_slice(eol);
            out.push(b'+');
            out.extend_from_slice(eol);
            out.extend((0..len).map(|k| {
                if k == 0 {
                    b'@'
                } else {
                    b'!' + ((k + i) % 60) as u8
                }
            }));
            out.extend_from_slice(eol);
        }
        out
    }

    /// On long records, where the AVX2 pass jumps over qualities, the full scan agrees with the
    /// scalar walk in both modes on prefixes of the corpus and with one byte replaced, and both
    /// modes agree on valid prefixes.
    #[test]
    #[cfg_attr(miri, ignore = "slow under Miri")]
    fn simd_scan_matches_scalar_on_long_records() {
        let full = long_corpus(0x51ed, 24);
        for end in (0..=full.len()).step_by(29) {
            let buf: Box<[u8]> = full[..end].into();
            for eof in [false, true] {
                for qual in MODES {
                    assert_eq!(
                        full_scan(&buf, eof, qual),
                        scalar_scan(&buf, eof, qual),
                        "end={end} eof={eof} {qual:?}"
                    );
                }
                assert_eq!(
                    full_scan(&buf, eof, QualityLines::Skip),
                    full_scan(&buf, eof, QualityLines::Scan),
                    "end={end} eof={eof}"
                );
            }
        }
        for off in (0..full.len()).step_by(97) {
            for b in *b"\n\r@+A" {
                let mut buf = full.clone();
                buf[off] = b;
                for eof in [false, true] {
                    for qual in MODES {
                        assert_eq!(
                            full_scan(&buf, eof, qual),
                            scalar_scan(&buf, eof, qual),
                            "off={off} b={b} eof={eof} {qual:?}"
                        );
                    }
                }
            }
        }
    }

    /// Taking qualities by length accepts a quality that contains a line break when the bytes up
    /// to the sequence length are followed by a line end, and otherwise reports the defect of the
    /// 4-line scan.
    #[test]
    fn skip_accepts_line_breaks_inside_the_quality_only() {
        let split = b"@r\nACGTA\n+\nII\nII\n@s\nA\n+\nI\n";
        let mut spans = Vec::new();
        let consumed = scan_fastq_chunk(split, &mut spans, true, QualityLines::Skip).unwrap();
        assert_eq!(consumed, split.len());
        assert_eq!(spans.len(), 2);
        assert_eq!(spans[0].slice(split).quality_scores(), b"II\nII");
        assert_eq!(spans[1].slice(split).sequence(), b"A");
        let err = scan_fastq_chunk(split, &mut Vec::new(), true, QualityLines::Scan).unwrap_err();
        assert_eq!(
            err.kind,
            ParseErrorKind::LengthMismatch {
                sequence: 5,
                quality: 2
            }
        );

        let cases: [(&[u8], ParseErrorKind); 6] = [
            // The quality line is one byte too long.
            (
                b"@r\nACGT\n+\nIIIII\n",
                ParseErrorKind::LengthMismatch {
                    sequence: 4,
                    quality: 5,
                },
            ),
            // One byte too short, followed by the next record.
            (
                b"@r\nACGT\n+\nIII\n@s\nA\n+\nI\n",
                ParseErrorKind::LengthMismatch {
                    sequence: 4,
                    quality: 3,
                },
            ),
            // The `\r` before the newline belongs to the line end, so the quality is short.
            (
                b"@r\nACGT\n+\nIII\r\n",
                ParseErrorKind::LengthMismatch {
                    sequence: 4,
                    quality: 3,
                },
            ),
            // The same at the end of the input.
            (
                b"@r\nACGT\n+\nIII\r",
                ParseErrorKind::LengthMismatch {
                    sequence: 4,
                    quality: 3,
                },
            ),
            // Truncated quality.
            (
                b"@r\nACGT\n+\nII",
                ParseErrorKind::LengthMismatch {
                    sequence: 4,
                    quality: 2,
                },
            ),
            // `\r` after the quality that does not start a line end.
            (
                b"@r\nACGT\n+\nIIII\rI\n",
                ParseErrorKind::LengthMismatch {
                    sequence: 4,
                    quality: 6,
                },
            ),
        ];
        for (buf, kind) in cases {
            for qual in MODES {
                let err = scan_fastq_chunk(buf, &mut Vec::new(), true, qual).unwrap_err();
                assert_eq!(
                    err.kind,
                    kind,
                    "{:?} {qual:?}",
                    String::from_utf8_lossy(buf)
                );
            }
        }

        let ok: [&[u8]; 4] = [
            b"@r\r\nACGT\r\n+\r\nIIII\r\n",
            b"@r\r\nACGT\r\n+\r\nIIII\r",
            b"@r\nACGT\n+\nIIII",
            b"@r\n\n+\n\n@s\n\n+\n",
        ];
        for buf in ok {
            let mut skip = Vec::new();
            let mut scan = Vec::new();
            let n = scan_fastq_chunk(buf, &mut skip, true, QualityLines::Skip).unwrap();
            assert_eq!(n, buf.len());
            assert_eq!(
                scan_fastq_chunk(buf, &mut scan, true, QualityLines::Scan).unwrap(),
                n
            );
            assert_eq!(skip, scan, "{:?}", String::from_utf8_lossy(buf));
        }
    }

    /// `slice_unchecked` returns what the checked `slice` returns, for spans from the scalar walk
    /// and from the full scan, over exact-size buffers: empty headers and reads, CRLF headers,
    /// and a final record without a newline.
    #[test]
    fn simd_slice_unchecked_matches_slice_on_scalar_and_full_scan_spans() {
        let mut corpus = b"@\n\n+\n\n@\r\nA\r\n+\r\nI\r\n@h d\r\nAC\n+h\nII\n".to_vec();
        corpus.extend_from_slice(&tricky_corpus(3, PARITY_RECORDS));
        corpus.extend_from_slice(b"@last\nACGT\n+\nIIII");
        let buf: Box<[u8]> = corpus.into();
        let (_, scalar, err) = scalar_scan(&buf, true, QualityLines::Scan);
        assert!(err.is_none());
        let mut full = Vec::new();
        let consumed = scan_fastq_chunk(&buf, &mut full, true, QualityLines::Scan).unwrap();
        assert_eq!(consumed, buf.len());
        assert_eq!(full, scalar);
        assert_eq!(scalar[0].slice(&buf).head(), b"");
        assert_eq!(scalar[1].slice(&buf).head(), b"");
        assert_eq!(scalar[2].slice(&buf).head(), b"h d");
        assert_eq!(scalar.last().unwrap().slice(&buf).quality_scores(), b"IIII");
        for span in &scalar {
            // SAFETY: `span` was produced by scanning exactly `buf`.
            let unchecked = unsafe { span.slice_unchecked(&buf) };
            assert_eq!(unchecked, span.slice(&buf));
        }
    }

    #[test]
    fn sync_offset_accepts_any_sequence_alphabet() {
        let cases: [&[u8]; 3] = [
            b"IIII\n@a\nAC.N\n+\nIIII\n@b\nN..A\n+\nIIII\n@c\n",
            b"II\n@a\nT0123\n+\nIIIII\n@b\nG3210\n+a\nIIIII\n@c\n",
            b"\n@a\n\n+\n\n@b\nA\n+\nI\n@c\n",
        ];
        for (i, buf) in cases.into_iter().enumerate() {
            let off = find_fastq_sync_offset(buf).unwrap_or_else(|| panic!("case {i}"));
            assert_eq!(buf[off], b'@');
            assert_eq!(&buf[off..off + 3], b"@a\n", "case {i}");
        }
    }

    #[test]
    fn sync_offset_skips_quality_lines_starting_with_at() {
        let buf = b"x\n@III\n@a\nACGT\n+\n@III\n@b\nACGT\n+\nIIII\n@c\n";
        let off = find_fastq_sync_offset(buf).unwrap();
        assert_eq!(&buf[off..off + 3], b"@a\n");
    }

    #[test]
    fn sync_scanner_matches_full_scan_across_chunk_sizes() {
        let cases: [&[u8]; 4] = [
            b"x\n@III\n@a\nACGT\n+\n@III\n@b\nACGT\n+\nIIII\n@c\n",
            b"IIII\n@a\nAC.N\n+\nIIII\n@b\nN..A\n+\nIIII\n@c\n",
            b"\r\n@fake\r\n@a\r\nACGT\r\n+\r\nIIII\r\n@b\r\nTGCA\r\n+b\r\n!!!!\r\n@c\r\n",
            b"no_newline_prefix\n@bad_len\nACGT\n+\nII\n@a\nG\n+\nI\n@b\nC\n+\nI\n@c\n",
        ];
        for (i, full) in cases.into_iter().enumerate() {
            let expected = find_fastq_sync_offset(full);
            for step in [1, 2, 3, 7, 17] {
                let mut scanner = FastqSyncScanner::default();
                let mut acc = Vec::new();
                let mut found = None;
                for chunk in full.chunks(step) {
                    acc.extend_from_slice(chunk);
                    if let Some(off) = scanner.scan(&acc) {
                        found = Some(off);
                        break;
                    }
                }
                assert_eq!(found, expected, "case {i}, step {step}");
            }
        }
    }

    #[test]
    fn sync_scanner_matches_full_scan_when_the_front_is_discarded() {
        let cases: [&[u8]; 4] = [
            b"x\n@III\n@a\nACGT\n+\n@III\n@b\nACGT\n+\nIIII\n@c\n",
            b"IIII\n@a\nAC.N\n+\nIIII\n@b\nN..A\n+\nIIII\n@c\n",
            b"\r\n@fake\r\n@a\r\nACGT\r\n+\r\nIIII\r\n@b\r\nTGCA\r\n+b\r\n!!!!\r\n@c\r\n",
            b"no_newline_prefix\n@bad_len\nACGT\n+\nII\n@a\nG\n+\nI\n@b\nC\n+\nI\n@c\n",
        ];
        for (i, full) in cases.into_iter().enumerate() {
            let expected = find_fastq_sync_offset(full);
            for step in [1, 2, 3, 7, 17] {
                let mut scanner = FastqSyncScanner::default();
                let mut window = Vec::new();
                let mut base = 0usize;
                let mut found = None;
                for chunk in full.chunks(step) {
                    window.extend_from_slice(chunk);
                    if let Some(off) = scanner.scan(&window) {
                        found = Some(base + off);
                        break;
                    }
                    let keep_from = scanner.needed_from().min(window.len());
                    window.drain(..keep_from);
                    scanner.discard_front(keep_from);
                    base += keep_from;
                }
                assert_eq!(found, expected, "case {i}, step {step}");
            }
        }
    }

    #[test]
    fn sync_scanner_advances_cursor_on_ultra_long_lines() {
        let mut full = Vec::new();
        full.extend_from_slice(b"junk\n@long\n");
        full.extend(std::iter::repeat_n(b'A', 256 * 1024));
        full.extend_from_slice(b"\n+\n");
        full.extend(std::iter::repeat_n(b'I', 256 * 1024));
        full.extend_from_slice(b"\n@r2\nACGT\n+\nIIII\n@r3\n");

        let mut scanner = FastqSyncScanner::default();
        let mut acc = Vec::new();
        let mut found = None;
        for chunk in full.chunks(4096) {
            acc.extend_from_slice(chunk);
            if let Some(off) = scanner.scan(&acc) {
                found = Some(off);
                break;
            }
        }
        assert_eq!(found, Some(5));
        assert_eq!(&full[found.unwrap()..found.unwrap() + 6], b"@long\n");
    }

    /// Needs a buffer larger than 4 GiB.
    #[test]
    #[ignore]
    fn scan_never_wraps_span_offsets_past_4_gib() {
        let rec = b"@r\nACGTACGTAC\n+\nIIIIIIIIII\n";
        let n = (u32::MAX as usize) / rec.len() + 2;
        let mut buf = Vec::with_capacity(n * rec.len());
        for _ in 0..n {
            buf.extend_from_slice(rec);
        }
        let mut spans = Vec::new();
        let consumed = scan_fastq_chunk(&buf, &mut spans, true, QualityLines::Scan).unwrap();
        assert!(consumed <= u32::MAX as usize);
        assert!(consumed < buf.len());
        let last = spans.last().unwrap();
        assert_eq!(last.qual_end() + 1, consumed);
    }

    #[test]
    fn avx2_scanner_matches_scalar_and_slice_unchecked() {
        let mut buf = Vec::new();
        for (i, len) in [0usize, 1, 17, 63, 64, 65, 90, 128, 257].iter().enumerate() {
            let eol: &[u8] = if i % 3 == 0 { b"\r\n" } else { b"\n" };
            buf.extend_from_slice(format!("@r{i} desc={len}").as_bytes());
            buf.extend_from_slice(eol);
            for k in 0..*len {
                buf.push(b"ACGTN"[(k + i) % 5]);
            }
            buf.extend_from_slice(eol);
            if i % 4 == 0 {
                buf.extend_from_slice(format!("+r{i}").as_bytes());
            } else {
                buf.push(b'+');
            }
            buf.extend_from_slice(eol);
            for k in 0..*len {
                buf.push(33 + ((k + i) % 40) as u8);
            }
            buf.extend_from_slice(eol);
        }

        for qual in MODES {
            let mut spans = Vec::new();
            let consumed = scan_fastq_chunk(&buf, &mut spans, true, qual).unwrap();
            assert_eq!(consumed, buf.len());
            assert_eq!(spans.len(), 9);

            let mut pos = 0usize;
            for span in &spans {
                let (expected, next) = next_record(&buf, pos, true, qual).unwrap().unwrap();
                assert_eq!(*span, expected);
                // SAFETY: `span` was produced by `scan_fastq_chunk` over `buf`.
                let unchecked = unsafe { span.slice_unchecked(&buf) };
                assert_eq!(unchecked, span.slice(&buf));
                pos = next;
            }
            assert_eq!(pos, buf.len());
        }
    }
}
