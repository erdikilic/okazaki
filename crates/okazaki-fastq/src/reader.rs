//! Streaming FASTQ reading over any [`Read`]: [`Reader`], [`ReaderBuilder`], [`RecordBatch`], and
//! compression detection.

use std::fmt;
use std::fs::File;
use std::io::{self, BufReader, Cursor, Read};
use std::num::NonZeroUsize;
use std::path::Path;

use okazaki_bgzf::EofBlockStatus;

use crate::error::{ParseError, ParseErrorKind};
use crate::record::{FastqSpan, Record, RecordRef};
use crate::scan::{QualityLines, scan_fastq_chunk_partial};

/// Default capacity of a [`RecordBatch`].
const BATCH_BYTES: usize = 1 << 20;
/// Buffer between a compressed source and its decoder.
pub(crate) const COMPRESSED_INPUT_BUF: usize = 1 << 20;
/// Bytes read ahead to detect the compression format.
pub(crate) const MAGIC_LEN: usize = 64;

/// Compression format of FASTQ input or output.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Compression {
    /// Uncompressed plain text.
    Plain,
    /// BGZF: gzip members carrying a `BC` extra subfield. The stream is valid gzip and its blocks
    /// can be inflated independently.
    Bgzf,
    /// Standard single- or multi-member gzip (non-BGZF).
    Gzip,
    /// Zstandard: one or more frames, optionally with skippable frames. Reading and writing it
    /// requires the `zstd` feature; without it, the format is still detected but reading or
    /// writing fails with [`io::ErrorKind::Unsupported`].
    Zstd,
}

/// Opens a sequential Zstandard decoder over `inner`, accepting concatenated and skippable
/// frames.
#[cfg(feature = "zstd")]
pub(crate) fn zstd_decoder<R: Read + Send + 'static>(inner: R) -> io::Result<Box<dyn Read + Send>> {
    let buffered = BufReader::with_capacity(COMPRESSED_INPUT_BUF, inner);
    Ok(Box::new(zstd::stream::read::Decoder::with_buffer(
        buffered,
    )?))
}

/// Reports that Zstandard input needs the `zstd` feature.
#[cfg(not(feature = "zstd"))]
pub(crate) fn zstd_decoder<R: Read + Send + 'static>(
    _inner: R,
) -> io::Result<Box<dyn Read + Send>> {
    Err(io::Error::new(
        io::ErrorKind::Unsupported,
        "reading Zstandard input requires the `zstd` feature of okazaki-fastq",
    ))
}

/// Detects the compression format from the leading bytes of a file or stream.
///
/// Returns [`Compression::Zstd`] when `magic` starts with a Zstandard frame magic number
/// (`28 b5 2f fd`) or a skippable-frame magic number (`5? 2a 4d 18`), and
/// [`Compression::Plain`] unless it starts with the gzip magic `1f 8b`. A gzip header is reported
/// as [`Compression::Bgzf`] when it uses deflate (`CM = 8`), has `FEXTRA` set, and its extra
/// field contains a `BC` subfield of length 2 within the bytes given; otherwise it is
/// [`Compression::Gzip`]. BGZF detection therefore needs at least the first 18 bytes of the
/// stream.
///
/// The format of the first member applies to the whole input. BGZF input must consist of BGZF
/// blocks throughout: a BGZF file followed by plain gzip members (`cat a.fq.bgz b.fq.gz`),
/// although valid gzip, fails at the first plain member, as with htslib. BGZF input without the
/// BGZF end-of-file marker block is read by default and reported via `eof_block_missing()`
/// (`set_require_eof_block(true)` makes it an error). Gzip input may contain BGZF members, since
/// BGZF is a subset of gzip.
pub fn detect_compression(magic: &[u8]) -> Compression {
    if let Some(m) = magic.get(..4)
        && (m == [0x28, 0xb5, 0x2f, 0xfd] || (m[0] & 0xf0 == 0x50 && m[1..] == [0x2a, 0x4d, 0x18]))
    {
        return Compression::Zstd;
    }
    if magic.len() < 2 || magic[0] != 0x1f || magic[1] != 0x8b {
        return Compression::Plain;
    }
    if okazaki_bgzf::is_bgzf(magic) {
        return Compression::Bgzf;
    }
    Compression::Gzip
}

/// Reusable batch of FASTQ records stored in one contiguous byte buffer.
///
/// Filled by [`Reader::read_batch`]. Records are stored as byte ranges into the shared
/// buffer, so filling a batch does not allocate per record, and the buffers are reused across
/// calls.
#[derive(Debug)]
pub struct RecordBatch {
    data: Vec<u8>,
    /// Active prefix length in `data` holding the current batch's bytes.
    data_len: usize,
    spans: Vec<FastqSpan>,
}

impl Clone for RecordBatch {
    fn clone(&self) -> Self {
        Self {
            data: self.data[..self.data_len].to_vec(),
            data_len: self.data_len,
            spans: self.spans.clone(),
        }
    }
}

impl Default for RecordBatch {
    fn default() -> Self {
        Self::with_capacity(BATCH_BYTES, 1024)
    }
}

impl RecordBatch {
    /// Creates an empty batch with room for `byte_cap` bytes of record data and `record_cap`
    /// records before reallocating.
    pub fn with_capacity(byte_cap: usize, record_cap: usize) -> Self {
        Self {
            data: Vec::with_capacity(byte_cap),
            data_len: 0,
            spans: Vec::with_capacity(record_cap),
        }
    }

    /// Removes all records, keeping the allocated capacity and initialized backing storage.
    #[inline]
    pub fn clear(&mut self) {
        self.data_len = 0;
        self.spans.clear();
    }

    /// Number of records in the batch.
    #[inline]
    pub fn len(&self) -> usize {
        self.spans.len()
    }

    /// Bytes of record data the batch can hold before reallocating.
    #[inline]
    pub fn capacity(&self) -> usize {
        self.data.capacity()
    }

    /// Removes all records and frees record data storage beyond `byte_cap` bytes, as after a
    /// batch that held one very long record.
    pub fn clear_and_shrink_to(&mut self, byte_cap: usize) {
        self.clear();
        if self.data.capacity() > byte_cap {
            self.data = Vec::with_capacity(byte_cap);
        }
    }

    /// Returns `true` if the batch holds no records.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.spans.is_empty()
    }

    /// Returns the record at 0-based index `idx`, or `None` if `idx >= self.len()`.
    #[inline]
    pub fn get(&self, idx: usize) -> Option<RecordRef<'_>> {
        let data = &self.data[..self.data_len];
        self.spans.get(idx).map(|s| s.slice(data))
    }

    /// Iterates over the records in input order.
    #[inline]
    pub fn iter(&self) -> impl ExactSizeIterator<Item = RecordRef<'_>> {
        let data = &self.data[..self.data_len];
        self.spans.iter().map(move |s| s.slice(data))
    }

    /// Returns the span slice for `range` together with the backing byte buffer.
    #[inline]
    pub(crate) fn spans_and_data(&self, range: std::ops::Range<usize>) -> (&[FastqSpan], &[u8]) {
        (&self.spans[range], &self.data[..self.data_len])
    }
}

/// Streaming and batched FASTQ reader over any [`Read`].
///
/// Reads into an internal buffer that grows when a single record does not fit. Accepts `\n` and
/// `\r\n` line endings, an optional header after `+`, a final record without a trailing newline,
/// and blank lines at the end of the input. Sequence and quality lengths must match; quality
/// bytes are not range-checked (see [`RecordRef::validate_quality_scores`]).
///
/// On malformed input, every record preceding the defect is returned first; the error is
/// reported after them, carrying a [`ParseError`], and repeated by all later calls.
///
/// [`Reader::new`] reads uncompressed FASTQ; [`Reader::from_path`], [`Reader::from_compressed`]
/// and [`ReaderBuilder`] detect and decode compressed input, including non-seekable streams such
/// as `stdin`.
pub struct Reader<R> {
    inner: R,
    state: ScanState,
    /// Compression of the input, when built over compressed input.
    compression: Option<Compression>,
    /// Multi-line parser, used when multi-line mode is enabled.
    ml: Multiline,
    /// Whether BGZF input ended without the end-of-file marker block.
    eof_status: EofBlockStatus,
}

impl<R> fmt::Debug for Reader<R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Reader")
            .field("buffered", &(self.state.filled - self.state.pos))
            .field("eof", &self.state.eof)
            .field("error", &self.state.error)
            .finish_non_exhaustive()
    }
}

/// Buffer and scan state of a streaming FASTQ reader, shared by [`Reader`] and the
/// asynchronous reader. Only the step that reads more input differs between the two.
///
/// A refill runs [`start_refill`](Self::start_refill) once, then repeats
/// [`prepare_fill`](Self::prepare_fill), a read into [`spare`](Self::spare), and
/// [`finish_fill`](Self::finish_fill), until a complete record, EOF, or an error is reached.
pub(crate) struct ScanState {
    buf: Vec<u8>,
    initial_cap: usize,
    max_record_bytes: usize,
    filled: usize,
    pos: usize,
    eof: bool,
    /// Records found in `buf[..pos]` by the last scan.
    spans: Vec<FastqSpan>,
    span_idx: usize,
    /// Records handed out by earlier scans.
    records_scanned: u64,
    /// Parse or I/O error to report once the records before it have been consumed.
    error: Option<StoredError>,
    /// Whether `error` is a parse error of the 4-line scanner in the record at `buf[pos..]`,
    /// which the multi-line parser reads again from the same bytes.
    scan_error: bool,
    /// Bytes already inspected in the current incomplete single-record buffer.
    partial_scanned: usize,
    /// Newlines seen within `buf[..partial_scanned]` while awaiting a complete record.
    partial_nls: u8,
    /// How quality lines are parsed.
    qual: QualityLines,
}

/// Terminal error of a [`ScanState`], kept to be returned again by every later call.
#[derive(Debug)]
enum StoredError {
    Parse(ParseError),
    Io(io::ErrorKind, String),
}

impl StoredError {
    fn to_io(&self) -> io::Error {
        match self {
            Self::Parse(e) => e.clone().into(),
            Self::Io(kind, msg) => io::Error::new(*kind, msg.clone()),
        }
    }
}

impl ScanState {
    /// Creates the state with an initial buffer of `cap` bytes (at least 64 KiB, at most 4 GiB).
    pub(crate) fn with_capacity(cap: usize) -> Self {
        Self::with_bounds(cap.clamp(64 * 1024, u32::MAX as usize), u32::MAX as usize)
    }

    fn with_bounds(initial_cap: usize, max_record_bytes: usize) -> Self {
        let initial_cap = initial_cap.min(max_record_bytes);
        Self {
            buf: vec![0u8; initial_cap],
            initial_cap,
            max_record_bytes,
            filled: 0,
            pos: 0,
            eof: false,
            spans: Vec::with_capacity(256),
            span_idx: 0,
            records_scanned: 0,
            error: None,
            scan_error: false,
            partial_scanned: 0,
            partial_nls: 0,
            qual: QualityLines::Scan,
        }
    }

    /// Sets how quality lines are parsed from the next scan on.
    pub(crate) fn set_quality_lines(&mut self, qual: QualityLines) {
        self.qual = qual;
    }

    /// Returns how quality lines are parsed.
    pub(crate) fn quality_lines(&self) -> QualityLines {
        self.qual
    }

    /// Returns `true` if a scanned record has not been handed out yet.
    #[inline]
    pub(crate) fn has_pending(&self) -> bool {
        self.span_idx < self.spans.len()
    }

    /// Records the I/O error `e` as the terminal error of this reader and returns it.
    pub(crate) fn fail(&mut self, e: io::Error) -> io::Error {
        self.error = Some(StoredError::Io(e.kind(), e.to_string()));
        self.scan_error = false;
        e
    }

    /// Records the I/O error `e` as the terminal error of this reader. If buffered bytes already
    /// contain complete records, returns `Ok(true)` so they are yielded before `e` is reported on
    /// the next refill; otherwise returns `Err(e)`. A malformed record among the buffered bytes
    /// comes before `e` in the input, so its parse error is reported instead of `e`.
    pub(crate) fn fail_io(&mut self, e: io::Error) -> io::Result<bool> {
        let err = self.fail(e);
        if self.filled > self.pos {
            let (consumed, parse_err) = scan_fastq_chunk_partial(
                &self.buf[..self.filled],
                &mut self.spans,
                false,
                self.qual,
            );
            self.pos = consumed;
            if let Some(pe) = parse_err {
                let pe_io = self.fail_parse(pe.at(Some(self.records_scanned)));
                if self.spans.is_empty() {
                    return Err(pe_io);
                }
                return Ok(true);
            }
            if !self.spans.is_empty() {
                return Ok(true);
            }
        }
        Err(err)
    }

    /// Records the parse error `e` as the terminal error of this reader and returns it.
    fn fail_parse(&mut self, e: ParseError) -> io::Error {
        let io = e.clone().into();
        self.error = Some(StoredError::Parse(e));
        self.scan_error = false;
        io
    }

    /// Drops a parse error of the 4-line scanner, so that the bytes of the record it was found
    /// in are parsed again.
    fn clear_scan_error(&mut self) {
        if self.scan_error {
            self.error = None;
            self.scan_error = false;
        }
    }

    /// Scans the buffered bytes; keeps records preceding a parse error and defers the error.
    fn scan_buffered(&mut self) -> io::Result<()> {
        self.partial_scanned = 0;
        self.partial_nls = 0;
        let (consumed, err) = scan_fastq_chunk_partial(
            &self.buf[..self.filled],
            &mut self.spans,
            self.eof,
            self.qual,
        );
        self.pos = consumed;
        if let Some(e) = err {
            let e = self.fail_parse(e.at(Some(self.records_scanned)));
            self.scan_error = true;
            if self.spans.is_empty() {
                return Err(e);
            }
        }
        Ok(())
    }

    /// Drops the handed-out records and replays a recorded error.
    pub(crate) fn start_refill(&mut self) -> io::Result<()> {
        self.records_scanned += self.spans.len() as u64;
        self.spans.clear();
        self.span_idx = 0;
        self.partial_scanned = 0;
        self.partial_nls = 0;
        if let Some(e) = &self.error {
            return Err(e.to_io());
        }
        Ok(())
    }

    /// Moves unread bytes to the front of the buffer and grows it when it is full.
    ///
    /// Returns `Some(found)` when the refill is complete without reading: the input has ended,
    /// and `found` tells whether the remaining bytes held records.
    pub(crate) fn prepare_fill(&mut self) -> io::Result<Option<bool>> {
        let unread = self.filled - self.pos;
        if self.pos > 0 {
            if unread > 0 {
                self.buf.copy_within(self.pos..self.filled, 0);
            }
            self.filled = unread;
            self.pos = 0;
            self.partial_scanned = 0;
            self.partial_nls = 0;
        }

        if self.eof {
            if self.filled == 0 {
                return Ok(Some(false));
            }
            self.scan_buffered()?;
            return Ok(Some(!self.spans.is_empty()));
        }

        // Grow the buffer if a single record exceeds its current capacity, capped at the maximum
        // size addressable by 32-bit span offsets.
        if self.filled == self.buf.len() {
            if self.filled >= self.max_record_bytes {
                let record = self.records_scanned + 1;
                let e = ParseError::new(
                    ParseErrorKind::RecordTooLarge,
                    Some(record),
                    Some(4 * (record - 1) + 1),
                    None,
                );
                return Err(self.fail_parse(e));
            }
            let next_len = self.buf.len().saturating_mul(2).min(self.max_record_bytes);
            self.buf.resize(next_len, 0);
        }
        Ok(None)
    }

    /// Unfilled part of the buffer; empty once the buffer is full.
    #[inline]
    pub(crate) fn spare(&mut self) -> &mut [u8] {
        &mut self.buf[self.filled..]
    }

    /// Accounts for `n` bytes read into [`spare`](Self::spare); `0` marks the end of input.
    #[inline]
    pub(crate) fn advance(&mut self, n: usize) {
        if n == 0 {
            self.eof = true;
        }
        self.filled += n;
    }

    /// Scans the bytes read so far. Returns `Some(found)` when the refill is complete.
    pub(crate) fn finish_fill(&mut self) -> io::Result<Option<bool>> {
        if !self.eof && self.partial_scanned > 0 && self.partial_nls < 4 {
            let new_bytes = &self.buf[self.partial_scanned..self.filled];
            for _ in memchr::memchr_iter(b'\n', new_bytes) {
                self.partial_nls += 1;
                if self.partial_nls >= 4 {
                    break;
                }
            }
            self.partial_scanned = self.filled;
            if self.partial_nls < 4 {
                return Ok(None);
            }
        }
        self.scan_buffered()?;
        // The buffer never grows past `max_record_bytes`, so an oversized record is reported by
        // `prepare_fill` when the full buffer would have to grow again.
        if !self.spans.is_empty() {
            return Ok(Some(true));
        }
        if self.eof {
            return Ok(Some(false));
        }
        if self.pos == 0 && self.filled > 0 {
            let mut nls = 0u8;
            for _ in memchr::memchr_iter(b'\n', &self.buf[..self.filled]) {
                nls += 1;
                if nls >= 4 {
                    break;
                }
            }
            self.partial_scanned = self.filled;
            self.partial_nls = nls;
        }
        Ok(None)
    }

    /// Copies the next scanned record into `dst`. Requires [`has_pending`](Self::has_pending).
    pub(crate) fn take_record(&mut self, dst: &mut Record) {
        let span = self.spans[self.span_idx];
        self.span_idx += 1;
        let r = span.slice(&self.buf);
        dst.head.clear();
        dst.head.extend_from_slice(r.head());
        dst.sequence.clear();
        dst.sequence.extend_from_slice(r.sequence());
        dst.quality_scores.clear();
        dst.quality_scores.extend_from_slice(r.quality_scores());
    }

    /// Transfers all remaining scanned records into the cleared `batch` and returns their number.
    ///
    /// When no records have been partially consumed from the current scan and `batch` has enough
    /// buffer capacity, swaps the backing buffers and span tables in place, copying only the
    /// unread trailing bytes into the incoming buffer. Requires [`has_pending`](Self::has_pending).
    pub(crate) fn take_batch(&mut self, batch: &mut RecordBatch) -> usize {
        let base_start = self.spans[self.span_idx].head_start as usize - 1; // leading '@'
        let last = *self.spans.last().unwrap();
        let copy_end = last.qual_end();
        let unread = self.filled - self.pos;

        if self.span_idx == 0
            && base_start == 0
            && batch.data.capacity() >= unread.max(self.initial_cap)
        {
            let target_len = self
                .buf
                .len()
                .min(batch.data.capacity())
                .min(self.max_record_bytes);
            if batch.data.len() < target_len {
                batch.data.resize(target_len, 0);
            } else if batch.data.len() > target_len {
                batch.data.truncate(target_len);
            }
            if unread > 0 {
                batch.data[..unread].copy_from_slice(&self.buf[self.pos..self.filled]);
            }
            std::mem::swap(&mut self.buf, &mut batch.data);
            batch.data_len = copy_end;
            self.filled = unread;
            self.pos = 0;
            self.partial_scanned = 0;
            self.partial_nls = 0;
            self.records_scanned += self.spans.len() as u64;
            batch.spans.clear();
            std::mem::swap(&mut self.spans, &mut batch.spans);
            self.span_idx = 0;
            return batch.len();
        }

        batch.data.clear();
        batch
            .data
            .extend_from_slice(&self.buf[base_start..copy_end]);
        batch.data_len = batch.data.len();
        let shift = base_start as u32;
        if shift == 0 {
            batch.spans.extend_from_slice(&self.spans[self.span_idx..]);
        } else {
            batch.spans.reserve(self.spans.len() - self.span_idx);
            for &s in &self.spans[self.span_idx..] {
                batch.spans.push(FastqSpan {
                    head_start: s.head_start - shift,
                    seq_start: s.seq_start - shift,
                    qual_start: s.qual_start - shift,
                    seq_len: s.seq_len,
                });
            }
        }
        self.span_idx = self.spans.len();
        batch.len()
    }
}

/// Field of [`Multiline::rec`] a line is read into.
#[derive(Clone, Copy)]
enum Field {
    Head,
    Sequence,
    Quality,
}

/// Where the multi-line parser is in the record it is reading.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum MultilineStep {
    /// Between records.
    Start,
    /// Reading the header line.
    Head,
    /// Reading the blank lines that follow a blank line where a header was expected; `line` is
    /// the number of the first one.
    Blank { line: u64 },
    /// Reading sequence lines up to the `+` line.
    Sequence,
    /// Reading the quality line of an empty sequence.
    EmptyQuality,
    /// Reading quality lines, `lines` of which have been read.
    Quality { lines: u64 },
}

/// Multi-line FASTQ parser of a [`Reader`] or the asynchronous reader.
///
/// It reads lines from the buffer of a [`ScanState`] and keeps the record it is reading between
/// calls, so a record whose lines arrive over several reads is resumed where it stopped. Only
/// the step that reads more input differs between the two readers.
#[derive(Debug)]
pub(crate) struct Multiline {
    enabled: bool,
    /// Number of the last line read (1-based), counting the lines of the records read before
    /// multi-line mode was enabled.
    line: u64,
    /// Record deferred to the next batch when adding it to a batch would exceed `u32::MAX` bytes.
    pending: Option<Record>,
    /// The record being read.
    rec: Record,
    step: MultilineStep,
    /// Whether part of the current line has been read.
    in_line: bool,
    /// Length of the field being read into when the current line started.
    line_start: usize,
}

impl Multiline {
    pub(crate) fn new() -> Self {
        Self {
            enabled: false,
            line: 0,
            pending: None,
            rec: Record::default(),
            step: MultilineStep::Start,
            in_line: false,
            line_start: 0,
        }
    }

    /// Returns whether multi-line mode is enabled.
    #[inline]
    pub(crate) fn enabled(&self) -> bool {
        self.enabled
    }

    /// Returns whether batches are read by the multi-line parser: in multi-line mode, or while a
    /// record it deferred is waiting.
    #[inline]
    pub(crate) fn reads_batches(&self) -> bool {
        self.enabled || self.pending.is_some()
    }

    /// Enables or disables multi-line mode. Enabling it after records have been read continues
    /// the line count after them and parses again a record the 4-line parser rejected.
    pub(crate) fn set_enabled(&mut self, state: &mut ScanState, enabled: bool) {
        if enabled && !self.enabled {
            if self.line == 0 {
                self.line = (state.records_scanned + state.span_idx as u64) * 4;
            }
            state.clear_scan_error();
        }
        self.enabled = enabled;
    }

    /// Takes the record deferred from the last batch.
    #[inline]
    pub(crate) fn take_pending(&mut self) -> Option<Record> {
        self.pending.take()
    }

    /// Records the parse error `e` as the terminal error of the reader and returns it.
    fn fail(&mut self, state: &mut ScanState, e: ParseError) -> io::Error {
        self.step = MultilineStep::Start;
        self.in_line = false;
        state.fail_parse(e)
    }

    /// Records the I/O error `e` from reading more input as the terminal error of the reader and
    /// returns it.
    pub(crate) fn fail_io(&mut self, state: &mut ScanState, e: io::Error) -> io::Error {
        self.step = MultilineStep::Start;
        self.in_line = false;
        state.fail(e)
    }

    /// Reads the rest of the current line into `field` of the record, without its `\n` or
    /// `\r\n`. Returns `Some(true)` for a line, `Some(false)` at the end of the input, and `None`
    /// when the buffer has been used up and more input is needed.
    fn read_line(&mut self, state: &mut ScanState, field: Field) -> io::Result<Option<bool>> {
        let out = match field {
            Field::Head => &mut self.rec.head,
            Field::Sequence => &mut self.rec.sequence,
            Field::Quality => &mut self.rec.quality_scores,
        };
        if !self.in_line {
            self.in_line = true;
            self.line_start = out.len();
        }
        if state.pos < state.filled {
            let avail = &state.buf[state.pos..state.filled];
            if let Some(nl) = memchr::memchr(b'\n', avail) {
                out.extend_from_slice(&avail[..nl]);
                state.pos += nl + 1;
                if out.len() > self.line_start && out.last() == Some(&b'\r') {
                    out.pop();
                }
                self.line += 1;
                self.in_line = false;
                return Ok(Some(true));
            }
            out.extend_from_slice(avail);
            state.pos = 0;
            state.filled = 0;
            if out.len() > state.max_record_bytes {
                let e = ParseError::new(
                    ParseErrorKind::RecordTooLarge,
                    Some(state.records_scanned + 1),
                    Some(self.line + 1),
                    None,
                );
                return Err(self.fail(state, e));
            }
        }
        if state.eof {
            self.in_line = false;
            if out.len() > self.line_start {
                if out.last() == Some(&b'\r') {
                    out.pop();
                }
                self.line += 1;
                return Ok(Some(true));
            }
            return Ok(Some(false));
        }
        state.pos = 0;
        state.filled = 0;
        Ok(None)
    }

    /// Reads the next record into `dst`. Returns `Some(true)` for a record, `Some(false)` at the
    /// end of the input, and `None` when more input is needed: the caller then reads into
    /// [`ScanState::spare`], calls [`ScanState::advance`], and calls this again.
    pub(crate) fn read_record(
        &mut self,
        state: &mut ScanState,
        dst: &mut Record,
    ) -> io::Result<Option<bool>> {
        let read_name = |head: &[u8]| -> Option<Vec<u8>> {
            let end = memchr::memchr2(b' ', b'\t', head).unwrap_or(head.len());
            Some(head[..end].to_vec())
        };
        loop {
            let rec_no = state.records_scanned + 1;
            match self.step {
                MultilineStep::Start => {
                    if state.has_pending() {
                        state.take_record(dst);
                        self.line += 4;
                        return Ok(Some(true));
                    }
                    if let Some(e) = &state.error {
                        return Err(e.to_io());
                    }
                    state.records_scanned += state.spans.len() as u64;
                    state.spans.clear();
                    state.span_idx = 0;
                    self.rec.clear();
                    self.step = MultilineStep::Head;
                },
                // Line 1: header starting with `@` (trailing blank lines at EOF are allowed).
                MultilineStep::Head => {
                    let Some(got) = self.read_line(state, Field::Head)? else {
                        return Ok(None);
                    };
                    if !got {
                        self.step = MultilineStep::Start;
                        return Ok(Some(false));
                    }
                    let head = &mut self.rec.head;
                    if head.is_empty() {
                        self.step = MultilineStep::Blank { line: self.line };
                        continue;
                    }
                    if head[0] != b'@' {
                        let e = ParseError::new(
                            ParseErrorKind::InvalidRecordStart { found: head[0] },
                            Some(rec_no),
                            Some(self.line),
                            None,
                        );
                        return Err(self.fail(state, e));
                    }
                    head.copy_within(1.., 0);
                    head.pop();
                    self.step = MultilineStep::Sequence;
                },
                MultilineStep::Blank { line } => {
                    let Some(got) = self.read_line(state, Field::Head)? else {
                        return Ok(None);
                    };
                    if !got {
                        self.step = MultilineStep::Start;
                        return Ok(Some(false));
                    }
                    if !self.rec.head.is_empty() {
                        let e = ParseError::new(
                            ParseErrorKind::BlankLine,
                            Some(rec_no),
                            Some(line),
                            None,
                        );
                        return Err(self.fail(state, e));
                    }
                },
                // Sequence lines up to a separator line starting with `+`, which may come
                // straight after the header for an empty sequence, as in htslib.
                MultilineStep::Sequence => {
                    let Some(got) = self.read_line(state, Field::Sequence)? else {
                        return Ok(None);
                    };
                    if !got {
                        let e = ParseError::new(
                            ParseErrorKind::Truncated,
                            Some(rec_no),
                            Some(self.line + 1),
                            read_name(&self.rec.head),
                        );
                        return Err(self.fail(state, e));
                    }
                    let seq = &mut self.rec.sequence;
                    if seq.get(self.line_start) == Some(&b'+') {
                        seq.truncate(self.line_start);
                        self.step = if seq.is_empty() {
                            MultilineStep::EmptyQuality
                        } else {
                            MultilineStep::Quality { lines: 0 }
                        };
                        continue;
                    }
                    if self.rec.head.len().saturating_add(seq.len()) > state.max_record_bytes {
                        let e = ParseError::new(
                            ParseErrorKind::RecordTooLarge,
                            Some(rec_no),
                            Some(self.line),
                            read_name(&self.rec.head),
                        );
                        return Err(self.fail(state, e));
                    }
                },
                // An empty sequence still has its (empty) quality line.
                MultilineStep::EmptyQuality => {
                    let Some(got) = self.read_line(state, Field::Quality)? else {
                        return Ok(None);
                    };
                    let qual = self.rec.quality_scores.len();
                    if !got || qual > 0 {
                        let (kind, line) = if got {
                            (
                                ParseErrorKind::LengthMismatch {
                                    sequence: 0,
                                    quality: qual,
                                },
                                self.line,
                            )
                        } else {
                            (ParseErrorKind::Truncated, self.line + 1)
                        };
                        let e = ParseError::new(
                            kind,
                            Some(rec_no),
                            Some(line),
                            read_name(&self.rec.head),
                        );
                        return Err(self.fail(state, e));
                    }
                    return Ok(Some(self.finish(state, dst)));
                },
                // Quality lines until the quality is as long as the sequence, checked only
                // between lines since a line cut off by the end of a read is not yet complete.
                MultilineStep::Quality { lines } => {
                    let seq = self.rec.sequence.len();
                    if !self.in_line && self.rec.quality_scores.len() == seq {
                        return Ok(Some(self.finish(state, dst)));
                    }
                    let Some(got) = self.read_line(state, Field::Quality)? else {
                        return Ok(None);
                    };
                    let qual = self.rec.quality_scores.len();
                    if !got || qual > seq {
                        let (kind, line) = if !got && lines == 0 {
                            (ParseErrorKind::Truncated, self.line + 1)
                        } else {
                            (
                                ParseErrorKind::LengthMismatch {
                                    sequence: seq,
                                    quality: qual,
                                },
                                self.line,
                            )
                        };
                        let e = ParseError::new(
                            kind,
                            Some(rec_no),
                            Some(line),
                            read_name(&self.rec.head),
                        );
                        return Err(self.fail(state, e));
                    }
                    self.step = MultilineStep::Quality { lines: lines + 1 };
                },
            }
        }
    }

    /// Hands the record read to `dst`.
    fn finish(&mut self, state: &mut ScanState, dst: &mut Record) -> bool {
        state.records_scanned += 1;
        self.step = MultilineStep::Start;
        std::mem::swap(dst, &mut self.rec);
        true
    }

    /// Appends `rec` to `batch` as a 4-line record. Returns whether the batch can take more
    /// records; a record that would take the batch past `u32::MAX` bytes is kept for the next
    /// batch instead.
    ///
    /// # Errors
    ///
    /// Returns a [`ParseErrorKind::RecordTooLarge`] error for a record that cannot fit in any
    /// batch when `batch` is empty; otherwise records it and returns `Ok(false)`.
    pub(crate) fn push_to_batch(
        &mut self,
        state: &mut ScanState,
        batch: &mut RecordBatch,
        rec: &mut Record,
    ) -> io::Result<bool> {
        let extra_cr = usize::from(rec.head.last() == Some(&b'\r'));
        let normalized_len = rec
            .head
            .len()
            .saturating_add(extra_cr)
            .saturating_add(rec.sequence.len())
            .saturating_add(rec.quality_scores.len())
            .saturating_add(6);
        if normalized_len > u32::MAX as usize || rec.sequence.len() > u32::MAX as usize {
            let err = state.fail_parse(ParseError::new(
                ParseErrorKind::RecordTooLarge,
                Some(state.records_scanned),
                Some(self.line),
                None,
            ));
            if !batch.is_empty() {
                return Ok(false);
            }
            return Err(err);
        }
        if !batch.is_empty() && batch.data.len().saturating_add(normalized_len) > u32::MAX as usize
        {
            self.pending = Some(std::mem::take(rec));
            return Ok(false);
        }

        let head_start = (batch.data.len() + 1) as u32;
        batch.data.push(b'@');
        batch.data.extend_from_slice(&rec.head);
        if extra_cr != 0 {
            batch.data.push(b'\r');
        }
        batch.data.push(b'\n');
        let seq_start = batch.data.len() as u32;
        batch.data.extend_from_slice(&rec.sequence);
        batch.data.extend_from_slice(b"\n+\n");
        let qual_start = batch.data.len() as u32;
        batch.data.extend_from_slice(&rec.quality_scores);
        batch.data.push(b'\n');
        batch.spans.push(FastqSpan {
            head_start,
            seq_start,
            qual_start,
            seq_len: rec.sequence.len() as u32,
        });
        batch.data_len = batch.data.len();
        Ok(batch.data.len() < BATCH_BYTES)
    }
}

impl<R: Read> Reader<R> {
    /// Creates a reader over `inner` with a 256 KiB initial buffer.
    pub fn new(inner: R) -> Self {
        Self::with_capacity(inner, 256 * 1024)
    }

    /// Creates a reader over `inner` with an initial buffer of `cap` bytes (at least 64 KiB).
    ///
    /// The buffer doubles whenever one record does not fit, up to 4 GiB.
    pub fn with_capacity(inner: R, cap: usize) -> Self {
        Self {
            inner,
            state: ScanState::with_capacity(cap),
            compression: None,
            ml: Multiline::new(),
            eof_status: EofBlockStatus::default(),
        }
    }

    /// Enables or disables multi-line FASTQ parsing (default `false`).
    ///
    /// When `false`, records are parsed on the fast 4-line path. When `true`,
    /// [`read_record`](Self::read_record) and [`read_batch`](Self::read_batch) concatenate
    /// line-wrapped sequences up to the `+` separator line and line-wrapped qualities until their
    /// byte length matches the sequence length, so wrapped quality lines beginning with `@` are not
    /// mistaken for the next header.
    ///
    /// Multi-line mode can be enabled after records have been read. A record that the 4-line
    /// parser has already rejected is then parsed again in multi-line mode, even if its error has
    /// been returned.
    ///
    /// The asynchronous reader has the same mode; [`ParallelReader`](crate::ParallelReader),
    /// [`PairedReader`](crate::PairedReader) and [`MultiReader`](crate::MultiReader) read 4-line
    /// records only.
    pub fn set_multiline(&mut self, enabled: bool) {
        self.ml.set_enabled(&mut self.state, enabled);
    }

    /// Returns whether multi-line FASTQ parsing is enabled.
    #[inline]
    pub fn multiline(&self) -> bool {
        self.ml.enabled()
    }

    /// Sets whether every quality line is searched for its end (default `true`). Set it to
    /// `false` only for trusted input, before reading: records already buffered keep the mode
    /// they were parsed in.
    ///
    /// With `false`, the quality of a record is taken as the sequence-length bytes after its `+`
    /// line, and only the line end right after them is checked: `\n` or `\r\n`, or the end of
    /// the input. Long qualities are then skipped by length rather than searched, which makes
    /// long reads faster to parse. The AVX2 scanner still searches qualities that end within
    /// about 512 bytes, so short-read data parses at about the same speed in both modes.
    ///
    /// Every input that is valid with `true` is parsed into the same records with `false`.
    /// Malformed input is checked less:
    ///
    /// - A quality that contains line breaks is accepted when the sequence-length bytes are
    ///   followed by a line end. For example, a 5-base record whose quality is split into the lines
    ///   `II` and `II` is returned with the quality `II\nII`.
    /// - So a record whose quality line is cut short or missing can take in the lines that follow,
    ///   even whole records, when their bytes (line ends included) add up to the sequence length.
    ///   The records taken in are not returned.
    /// - Header, sequence and `+` lines are checked as in the default mode. For the quality, an
    ///   error is reported only when the sequence-length bytes are not followed by a line end, with
    ///   the kind the default mode reports for that record. Since earlier records may have taken in
    ///   lines, an error can lie later in the input than in the default mode, and its record and
    ///   line numbers count four lines per record read.
    ///
    /// Neither mode checks that quality bytes are Phred+33 characters; see
    /// [`simd::validate_phred33`](crate::simd::validate_phred33). Multi-line mode
    /// ([`set_multiline`](Self::set_multiline)) ignores this setting.
    pub fn set_scan_quality_lines(&mut self, scan: bool) {
        self.state.set_quality_lines(if scan {
            QualityLines::Scan
        } else {
            QualityLines::Skip
        });
    }

    /// Returns whether every quality line is searched for its end; see
    /// [`set_scan_quality_lines`](Self::set_scan_quality_lines).
    #[inline]
    pub fn scan_quality_lines(&self) -> bool {
        self.state.quality_lines() == QualityLines::Scan
    }

    /// Returns the inner reader. Data already read into the internal buffer is discarded.
    pub fn into_inner(self) -> R {
        self.inner
    }

    /// Records the compression the input was decoded from.
    pub(crate) fn with_detected(mut self, compression: Compression) -> Self {
        self.compression = Some(compression);
        self
    }

    /// Records the end-of-file marker status of the BGZF decoder of the input.
    pub(crate) fn with_eof_status(mut self, status: EofBlockStatus) -> Self {
        self.eof_status = status;
        self
    }

    /// Returns `true` if the input is BGZF, has been read to its end, and ended right after a
    /// block holding data, without the BGZF end-of-file marker block.
    ///
    /// The records read are complete, but the file may have been cut short at a block boundary;
    /// htslib reads such a file with the warning "EOF marker is absent". Such input is read by
    /// default; [`ReaderBuilder::set_require_eof_block`] makes it an error instead. Always
    /// `false` for other input and for a reader created with [`new`](Self::new).
    pub fn eof_block_missing(&self) -> bool {
        self.eof_status.eof_block_missing()
    }

    /// Returns a handle that reports what [`eof_block_missing`](Self::eof_block_missing) does,
    /// and stays valid after [`into_inner`](Self::into_inner).
    pub fn eof_block_status(&self) -> EofBlockStatus {
        self.eof_status.clone()
    }

    /// Returns the compression of the input for a reader built by [`ReaderBuilder`],
    /// [`Reader::from_compressed`] or [`Reader::from_path`], and `None` for a reader over
    /// uncompressed input created with [`new`](Self::new) or [`with_capacity`](Self::with_capacity).
    pub fn compression(&self) -> Option<Compression> {
        self.compression
    }

    fn refill_and_scan(&mut self, fill_full: bool) -> io::Result<bool> {
        self.state.start_refill()?;
        loop {
            if let Some(found) = self.state.prepare_fill()? {
                return Ok(found);
            }
            while !self.state.spare().is_empty() {
                match self.inner.read(self.state.spare()) {
                    Ok(n) => {
                        self.state.advance(n);
                        if n == 0 || !fill_full {
                            break;
                        }
                    },
                    Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {},
                    Err(e) => return self.state.fail_io(e),
                }
            }
            if let Some(found) = self.state.finish_fill()? {
                return Ok(found);
            }
        }
    }

    /// Returns an iterator over the remaining records as owned [`Record`]s.
    ///
    /// Each item allocates a record; [`read_record`](Self::read_record) with a reused
    /// [`Record`] avoids that. The iterator ends after the first error.
    pub fn records(&mut self) -> Records<'_, R> {
        Records {
            reader: self,
            done: false,
        }
    }

    /// Reads the next FASTQ record into `dst` (reusing its buffers).
    /// Returns `Ok(true)` if a record was read, or `Ok(false)` on clean EOF.
    ///
    /// # Errors
    ///
    /// A malformed record is reported as an error carrying a [`ParseError`] with its record
    /// number, line number and read name: of kind [`io::ErrorKind::InvalidData`] for a missing
    /// `@` or `+`, sequence and quality lengths that differ, blank lines followed by more data,
    /// or a record larger than 4 GiB, and [`io::ErrorKind::UnexpectedEof`] for a truncated final
    /// record. Any error from the inner reader is returned unchanged. The error is returned once
    /// all records preceding it have been read, and again by every later call.
    pub fn read_record(&mut self, dst: &mut Record) -> io::Result<bool> {
        if let Some(pending) = self.ml.take_pending() {
            *dst = pending;
            return Ok(true);
        }
        if self.ml.enabled() {
            return self.read_record_multiline(dst);
        }
        if !self.state.has_pending() && !self.refill_and_scan(false)? {
            return Ok(false);
        }
        self.state.take_record(dst);
        Ok(true)
    }

    fn read_record_multiline(&mut self, dst: &mut Record) -> io::Result<bool> {
        loop {
            if let Some(found) = self.ml.read_record(&mut self.state, dst)? {
                return Ok(found);
            }
            loop {
                match self.inner.read(self.state.spare()) {
                    Ok(n) => {
                        self.state.advance(n);
                        break;
                    },
                    Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {},
                    Err(e) => return Err(self.ml.fail_io(&mut self.state, e)),
                }
            }
        }
    }

    fn read_batch_multiline(&mut self, batch: &mut RecordBatch) -> io::Result<usize> {
        let mut rec = Record::default();
        loop {
            let got = match self.ml.take_pending() {
                Some(pending) => {
                    rec = pending;
                    true
                },
                None => match self.read_record_multiline(&mut rec) {
                    Ok(got) => got,
                    Err(_) if !batch.is_empty() => break,
                    Err(e) => return Err(e),
                },
            };
            if !got || !self.ml.push_to_batch(&mut self.state, batch, &mut rec)? {
                break;
            }
        }
        Ok(batch.len())
    }

    /// Fills `batch` with complete FASTQ records (clearing `batch` first).
    /// Returns the number of records loaded (`0` on EOF).
    ///
    /// One call loads all complete records currently held in the internal buffer, refilling it
    /// first if none remain. Records are copied into `batch` in input order as one contiguous
    /// block. When multi-line mode is enabled via [`set_multiline`](Self::set_multiline), wrapped
    /// records are normalized into 4-line records in `batch` up to the batch byte target.
    ///
    /// A refill reads until the internal buffer is full or the input ends, so on a pipe that
    /// stalls, records already received wait for more input; [`read_record`](Self::read_record)
    /// returns each record as soon as it is complete.
    ///
    /// # Errors
    ///
    /// Same as [`read_record`](Self::read_record).
    pub fn read_batch(&mut self, batch: &mut RecordBatch) -> io::Result<usize> {
        batch.clear();
        if self.ml.reads_batches() {
            return self.read_batch_multiline(batch);
        }
        if !self.state.has_pending() && !self.refill_and_scan(true)? {
            return Ok(0);
        }
        Ok(self.state.take_batch(batch))
    }
}

/// Iterator over the records of a [`Reader`], returned by [`Reader::records`].
#[derive(Debug)]
pub struct Records<'a, R> {
    reader: &'a mut Reader<R>,
    done: bool,
}

impl<R: Read> Iterator for Records<'_, R> {
    type Item = io::Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let mut record = Record::default();
        match self.reader.read_record(&mut record) {
            Ok(true) => Some(Ok(record)),
            Ok(false) => {
                self.done = true;
                None
            },
            Err(e) => {
                self.done = true;
                Some(Err(e))
            },
        }
    }
}

/// Reads up to [`MAGIC_LEN`] leading bytes of `inner` for [`detect_compression`]; fewer only at
/// the end of the input.
pub(crate) fn read_magic<R: Read>(inner: &mut R) -> io::Result<Vec<u8>> {
    let mut magic = vec![0u8; MAGIC_LEN];
    let mut n = 0;
    while n < MAGIC_LEN {
        match inner.read(&mut magic[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {},
            Err(e) => return Err(e),
        }
    }
    magic.truncate(n);
    Ok(magic)
}

/// Wraps `stream`, compressed as `compression`, in a sequential decoder. With `workers`, BGZF
/// blocks are inflated on that many threads and gzip on one dedicated thread. Also returns the
/// end-of-file marker status of a BGZF decoder, which never reports a missing marker for other
/// input.
pub(crate) fn decoder(
    stream: Box<dyn Read + Send>,
    compression: Compression,
    workers: Option<NonZeroUsize>,
    require_eof_block: bool,
    eof_status: Option<&EofBlockStatus>,
) -> io::Result<(Box<dyn Read + Send>, EofBlockStatus)> {
    let buffered = match compression {
        Compression::Plain => return Ok((stream, EofBlockStatus::default())),
        Compression::Zstd => return Ok((zstd_decoder(stream)?, EofBlockStatus::default())),
        Compression::Bgzf | Compression::Gzip => {
            BufReader::with_capacity(COMPRESSED_INPUT_BUF, stream)
        },
    };
    Ok(match (compression, workers) {
        (Compression::Bgzf, None) => {
            let mut reader = okazaki_bgzf::Reader::new(buffered);
            reader.set_require_eof_block(require_eof_block);
            if let Some(status) = eof_status {
                reader.set_eof_block_status(status.clone());
            }
            let status = reader.eof_block_status();
            (Box::new(reader), status)
        },
        (Compression::Bgzf, Some(n)) => {
            let mut builder = okazaki_bgzf::ReaderBuilder::new()
                .set_worker_count(n)
                .set_require_eof_block(require_eof_block);
            if let Some(status) = eof_status {
                builder = builder.set_eof_block_status(status.clone());
            }
            let reader = builder.build_from_reader(buffered)?;
            let status = reader.eof_block_status();
            (Box::new(reader), status)
        },
        (_, None) => (
            Box::new(okazaki_bgzf::gz::Reader::new(buffered)),
            EofBlockStatus::default(),
        ),
        (_, Some(_)) => (
            Box::new(okazaki_bgzf::gz::ThreadedReader::new(buffered)?),
            EofBlockStatus::default(),
        ),
    })
}

impl Reader<Box<dyn Read + Send>> {
    /// Opens a FASTQ file, detecting plain, BGZF, gzip and Zstandard input from its first
    /// bytes, and decodes it on the calling thread; see [`ReaderBuilder`] for decoding on other
    /// threads, and [`ParallelReader`](crate::ParallelReader) for parallel parsing.
    ///
    /// # Errors
    ///
    /// As for [`ReaderBuilder::build_from_path`].
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        ReaderBuilder::new().build_from_path(path)
    }

    /// Creates a reader over possibly compressed FASTQ `inner`, such as `stdin` or a pipe,
    /// detecting plain, BGZF, gzip and Zstandard input from its first bytes, and decodes it on
    /// the calling thread.
    ///
    /// The bytes read for detection are passed on to the decoder, so `inner` need not be
    /// seekable.
    ///
    /// # Errors
    ///
    /// As for [`ReaderBuilder::build_from_reader`].
    pub fn from_compressed<R: Read + Send + 'static>(inner: R) -> io::Result<Self> {
        ReaderBuilder::new().build_from_reader(inner)
    }
}

/// Builder for a [`Reader`] over compressed input.
///
/// By default the compression is detected from the first bytes of the input (see
/// [`detect_compression`]) and the input is decoded on the thread that reads records. With
/// [`set_worker_count`](Self::set_worker_count), decoding moves to other threads: BGZF blocks are
/// inflated on that many threads, and gzip is inflated on one dedicated thread ahead of the
/// parser. Plain and Zstandard input are always read on the calling thread.
///
/// Gzip input may consist of several members, plain gzip or BGZF; zero padding after the last
/// member is accepted. BGZF input that ends without the BGZF end-of-file marker block is read to
/// its end and reported by [`Reader::eof_block_missing`], as htslib reads it with a warning;
/// [`set_require_eof_block(true)`](Self::set_require_eof_block) makes it an error.
///
/// ```
/// use std::io::Write;
///
/// use okazaki_fastq::{Compression, ReaderBuilder, Record};
///
/// let mut bgzf = okazaki_bgzf::Writer::new(Vec::new());
/// bgzf.write_all(b"@r1\nACGT\n+\nIIII\n")?;
/// let data = bgzf.finish()?;
///
/// let mut reader = ReaderBuilder::new()
///     .set_worker_count(std::num::NonZeroUsize::new(2).unwrap())
///     .build_from_reader(std::io::Cursor::new(data))?;
/// assert_eq!(reader.compression(), Some(Compression::Bgzf));
/// let mut record = Record::default();
/// assert!(reader.read_record(&mut record)?);
/// assert_eq!(record.as_ref().sequence(), b"ACGT");
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone, Default)]
pub struct ReaderBuilder {
    compression: Option<Compression>,
    worker_count: Option<NonZeroUsize>,
    require_eof_block: bool,
    eof_status: Option<EofBlockStatus>,
    multiline: bool,
    skip_quality_lines: bool,
}

impl ReaderBuilder {
    /// Creates a builder that detects the compression and decodes on the calling thread.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the compression of the input instead of detecting it.
    #[must_use]
    pub fn set_compression(mut self, compression: Compression) -> Self {
        self.compression = Some(compression);
        self
    }

    /// Decodes on other threads: BGZF on `worker_count` inflating threads, gzip on one
    /// dedicated thread.
    #[must_use]
    pub fn set_worker_count(mut self, worker_count: NonZeroUsize) -> Self {
        self.worker_count = Some(worker_count);
        self
    }

    /// Sets whether BGZF input must end with the BGZF end-of-file marker block (default `false`).
    ///
    /// By default, input that ends right after a complete block is read to that point, as
    /// htslib does with a warning, and [`Reader::eof_block_missing`] reports it. With `true` it
    /// fails with [`io::ErrorKind::UnexpectedEof`] after the records before the end. Input cut
    /// inside a block is an error either way; see `okazaki_bgzf::Reader::set_require_eof_block`.
    #[must_use]
    pub fn set_require_eof_block(mut self, require: bool) -> Self {
        self.require_eof_block = require;
        self
    }

    /// Makes the built reader report a missing BGZF end-of-file marker block through `status`, a
    /// handle the caller already holds, instead of through a new one (none by default).
    ///
    /// [`Reader::eof_block_status`] then returns a clone of `status`, and `status` keeps
    /// reporting after the reader is consumed. Building a reader over BGZF input sets `status` to
    /// not missing; for other input `status` is left as it is. Clones of this builder share
    /// `status`.
    #[must_use]
    pub fn set_eof_block_status(mut self, status: EofBlockStatus) -> Self {
        self.eof_status = Some(status);
        self
    }

    /// Enables or disables multi-line FASTQ parsing (default `false`); see
    /// [`Reader::set_multiline`].
    #[must_use]
    pub fn set_multiline(mut self, enabled: bool) -> Self {
        self.multiline = enabled;
        self
    }

    /// Sets whether every quality line is searched for its end (default `true`); `false` is a
    /// faster mode for trusted input that checks malformed input less. See
    /// [`Reader::set_scan_quality_lines`].
    #[must_use]
    pub fn set_scan_quality_lines(mut self, scan: bool) -> Self {
        self.skip_quality_lines = !scan;
        self
    }

    /// Opens the file at `path` and builds a reader over it.
    ///
    /// # Errors
    ///
    /// Returns any error from opening the file, and the errors listed for
    /// [`build_from_reader`](Self::build_from_reader).
    pub fn build_from_path(
        self,
        path: impl AsRef<Path>,
    ) -> io::Result<Reader<Box<dyn Read + Send>>> {
        self.build_from_reader(File::open(path)?)
    }

    /// Builds a reader over `inner`.
    ///
    /// # Errors
    ///
    /// Returns any error from reading the first bytes of `inner` for detection or spawning a
    /// decoding thread, and [`io::ErrorKind::Unsupported`] for Zstandard input without the
    /// `zstd` feature. Errors in the compressed data are returned by the reader as it reads.
    pub fn build_from_reader<R: Read + Send + 'static>(
        self,
        mut inner: R,
    ) -> io::Result<Reader<Box<dyn Read + Send>>> {
        let (compression, stream): (Compression, Box<dyn Read + Send>) = match self.compression {
            Some(c) => (c, Box::new(inner)),
            None => {
                let magic = read_magic(&mut inner)?;
                (
                    detect_compression(&magic),
                    Box::new(Cursor::new(magic).chain(inner)),
                )
            },
        };
        let (stream, eof_status) = decoder(
            stream,
            compression,
            self.worker_count,
            self.require_eof_block,
            self.eof_status.as_ref(),
        )?;
        let mut reader = Reader::new(stream)
            .with_detected(compression)
            .with_eof_status(eof_status);
        reader.set_multiline(self.multiline);
        reader.set_scan_quality_lines(!self.skip_quality_lines);
        Ok(reader)
    }
}

#[cfg(test)]
mod tests {
    use std::io::{self, Read};

    use super::*;

    #[test]
    fn scan_state_caps_growth_and_reports_record_too_large() {
        // Initial buffer 40, max 60: doubling must cap at 60 rather than grow to 80.
        let mut state = ScanState::with_bounds(40, 60);
        let input = b"@r1\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n";
        assert!(input.len() > 60);

        state.start_refill().unwrap();
        assert_eq!(state.prepare_fill().unwrap(), None);
        let n1 = state.spare().len();
        assert_eq!(n1, 40);
        state.spare().copy_from_slice(&input[..n1]);
        state.advance(n1);
        assert_eq!(state.finish_fill().unwrap(), None);

        assert_eq!(state.prepare_fill().unwrap(), None);
        assert_eq!(state.buf.len(), 60);
        let n2 = state.spare().len();
        assert_eq!(n2, 20);
        state.spare().copy_from_slice(&input[n1..n1 + n2]);
        state.advance(n2);
        assert_eq!(state.finish_fill().unwrap(), None);

        let err = state.prepare_fill().unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        let pe = ParseError::from_io_error(&err).expect("ParseError payload");
        assert_eq!(pe.kind(), ParseErrorKind::RecordTooLarge);
        assert_eq!(pe.record(), Some(1));
    }

    #[test]
    fn fail_io_yields_buffered_records_before_error() {
        let mut state = ScanState::with_bounds(64, 64);
        let rec = b"@r1\nACGT\n+\nIIII\n";
        state.spare()[..rec.len()].copy_from_slice(rec);
        state.advance(rec.len());

        assert!(
            state
                .fail_io(io::Error::new(io::ErrorKind::BrokenPipe, "boom"))
                .unwrap()
        );
        let mut out = Record::default();
        state.take_record(&mut out);
        assert_eq!(out.as_ref().id(), b"r1");

        let err = state.start_refill().unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::BrokenPipe);
    }

    #[test]
    fn reader_yields_records_before_inner_io_error() {
        struct ChunkThenError {
            chunks: Vec<io::Result<Vec<u8>>>,
            idx: usize,
        }

        impl Read for ChunkThenError {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                if self.idx >= self.chunks.len() {
                    return Ok(0);
                }
                let item = std::mem::replace(&mut self.chunks[self.idx], Ok(Vec::new()));
                self.idx += 1;
                match item {
                    Ok(bytes) => {
                        buf[..bytes.len()].copy_from_slice(&bytes);
                        Ok(bytes.len())
                    },
                    Err(e) => Err(e),
                }
            }
        }

        let inner = ChunkThenError {
            chunks: vec![
                Ok(b"@r1\nACGT\n+\nIIII\n@r2\nGG\n+\nII\n".to_vec()),
                Err(io::Error::new(io::ErrorKind::BrokenPipe, "stream broken")),
            ],
            idx: 0,
        };
        let mut reader = Reader::new(inner);
        let mut rec = Record::default();

        assert!(reader.read_record(&mut rec).unwrap());
        assert_eq!(rec.as_ref().id(), b"r1");
        assert!(reader.read_record(&mut rec).unwrap());
        assert_eq!(rec.as_ref().id(), b"r2");

        let err = reader.read_record(&mut rec).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::BrokenPipe);
        let again = reader.read_record(&mut rec).unwrap_err();
        assert_eq!(again.kind(), io::ErrorKind::BrokenPipe);
    }

    #[test]
    fn reader_returns_complete_record_after_single_short_read() {
        struct OneShotReader {
            data: Option<Vec<u8>>,
        }

        impl Read for OneShotReader {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                let Some(bytes) = self.data.take() else {
                    panic!("reader polled a second time before returning the first record");
                };
                buf[..bytes.len()].copy_from_slice(&bytes);
                Ok(bytes.len())
            }
        }

        let mut reader = Reader::new(OneShotReader {
            data: Some(b"@r1\nACGT\n+\nIIII\n".to_vec()),
        });
        let mut rec = Record::default();
        assert!(reader.read_record(&mut rec).unwrap());
        assert_eq!(rec.as_ref().id(), b"r1");
        assert_eq!(rec.as_ref().sequence(), b"ACGT");
    }

    #[test]
    fn detect_compression_handles_bgzf_extra_subfield_beyond_18_bytes() {
        // Build a valid BGZF block whose extra field has a 12-byte custom subfield before BC,
        // placing BC at bytes 24..30 (past 18 bytes, within MAGIC_LEN = 64).
        let mut header = Vec::new();
        header.extend_from_slice(&[0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff]);
        // XLEN = 12 (custom: 4 + 8) + 6 (BC: 4 + 2) = 18.
        header.extend_from_slice(&18u16.to_le_bytes());
        // Custom subfield "XX" with 8 zero bytes.
        header.extend_from_slice(b"XX");
        header.extend_from_slice(&8u16.to_le_bytes());
        header.extend_from_slice(&[0u8; 8]);
        // BC subfield with valid BSIZE = 39 (total block size 40 >= 12 + 18 + 8 = 38).
        header.extend_from_slice(b"BC");
        header.extend_from_slice(&2u16.to_le_bytes());
        header.extend_from_slice(&39u16.to_le_bytes());
        // Empty raw deflate block + 8-byte trailer.
        header.extend_from_slice(&[0x03, 0x00]);
        header.extend_from_slice(&[0u8; 8]);
        assert_eq!(header.len(), 40);

        assert_eq!(detect_compression(&header), Compression::Bgzf);
        assert_eq!(detect_compression(&header[..18]), Compression::Gzip);

        // ReaderBuilder::build_from_reader reads up to MAGIC_LEN = 64 bytes and detects BGZF.
        let reader = ReaderBuilder::new()
            .build_from_reader(Cursor::new(header))
            .unwrap();
        assert_eq!(reader.compression(), Some(Compression::Bgzf));
    }

    #[test]
    fn take_batch_swaps_buffers_and_preserves_error_record_numbers() {
        let mut input = Vec::new();
        let total_good = 5000usize;
        for i in 0..total_good {
            input.extend_from_slice(format!("@r{i}\nACGTACGTACGT\n+\nIIIIIIIIIIII\n").as_bytes());
        }
        // Corrupt record immediately after the valid records.
        input.extend_from_slice(b"@bad\nACGT\n+\nII\n");

        let mut reader = Reader::with_capacity(Cursor::new(&input), 64 * 1024);
        let mut batch = RecordBatch::default();
        let mut seen = 0usize;
        loop {
            match reader.read_batch(&mut batch) {
                Ok(0) => panic!("expected parse error"),
                Ok(n) => {
                    for (j, rec) in batch.iter().enumerate() {
                        assert_eq!(rec.id(), format!("r{}", seen + j).as_bytes());
                    }
                    seen += n;
                },
                Err(e) => {
                    let pe = ParseError::from_io_error(&e).expect("ParseError");
                    assert_eq!(pe.record(), Some((total_good + 1) as u64));
                    assert_eq!(pe.name(), Some(&b"bad"[..]));
                    break;
                },
            }
        }
        assert_eq!(seen, total_good);

        // Mixing `read_record` and `read_batch` exercises the shifted fallback path.
        let mut reader = Reader::with_capacity(Cursor::new(&input[..200]), 64 * 1024);
        let mut rec = Record::default();
        assert!(reader.read_record(&mut rec).unwrap());
        assert_eq!(rec.as_ref().id(), b"r0");
        let n = reader.read_batch(&mut batch).unwrap();
        assert!(n > 0);
        assert_eq!(batch.get(0).unwrap().id(), b"r1");
    }

    #[test]
    fn multiline_reads_wrapped_sequences_and_at_prefixed_qualities() {
        let input = concat!(
            "@r1 wrapped seq and qual\n",
            "ACGT\n",
            "TGCA\n",
            "GG\n",
            "+r1 optional\n",
            "IIII\n",
            "@III\n",
            "+!\n",
            "@r2 crlf\r\n",
            "AA\r\n",
            "CC\r\n",
            "+\r\n",
            "@#\r\n",
            "II\r\n",
            "@r3 empty\n",
            "\n",
            "+\n",
            "\n",
            "@r4 no_trailing_nl\n",
            "AC\n",
            "GT\n",
            "+\n",
            "@@\n",
            "II"
        );

        let mut reader = ReaderBuilder::new()
            .set_multiline(true)
            .build_from_reader(Cursor::new(input.as_bytes().to_vec()))
            .unwrap();
        assert!(reader.multiline());
        let recs: Vec<Record> = reader.records().collect::<io::Result<_>>().unwrap();
        assert_eq!(recs.len(), 4);
        assert_eq!(recs[0].as_ref().head(), b"r1 wrapped seq and qual");
        assert_eq!(recs[0].as_ref().sequence(), b"ACGTTGCAGG");
        assert_eq!(recs[0].as_ref().quality_scores(), b"IIII@III+!");
        assert_eq!(recs[1].as_ref().id(), b"r2");
        assert_eq!(recs[1].as_ref().sequence(), b"AACC");
        assert_eq!(recs[1].as_ref().quality_scores(), b"@#II");
        assert_eq!(recs[2].as_ref().id(), b"r3");
        assert_eq!(recs[2].as_ref().sequence(), b"");
        assert_eq!(recs[2].as_ref().quality_scores(), b"");
        assert_eq!(recs[3].as_ref().id(), b"r4");
        assert_eq!(recs[3].as_ref().sequence(), b"ACGT");
        assert_eq!(recs[3].as_ref().quality_scores(), b"@@II");
    }

    #[test]
    fn multiline_rejects_malformed_records_with_parse_error() {
        // Missing `@`
        let mut r = Reader::new(&b"bad\nACGT\n+\nIIII\n"[..]);
        r.set_multiline(true);
        let mut rec = Record::default();
        let err = r.read_record(&mut rec).unwrap_err();
        let pe = ParseError::from_io_error(&err).expect("ParseError");
        assert_eq!(
            pe.kind(),
            ParseErrorKind::InvalidRecordStart { found: b'b' }
        );
        assert_eq!(pe.record(), Some(1));

        // Quality longer than sequence
        let mut r = Reader::new(&b"@r1\nAC\nGT\n+\nIII\nII\n"[..]);
        r.set_multiline(true);
        let err = r.read_record(&mut rec).unwrap_err();
        let pe = ParseError::from_io_error(&err).expect("ParseError");
        assert_eq!(
            pe.kind(),
            ParseErrorKind::LengthMismatch {
                sequence: 4,
                quality: 5
            }
        );
        assert_eq!(pe.name(), Some(&b"r1"[..]));

        // Quality shorter than sequence at EOF
        let mut r = Reader::new(&b"@r1\nAC\nGT\n+\nII\n"[..]);
        r.set_multiline(true);
        let err = r.read_record(&mut rec).unwrap_err();
        let pe = ParseError::from_io_error(&err).expect("ParseError");
        assert_eq!(
            pe.kind(),
            ParseErrorKind::LengthMismatch {
                sequence: 4,
                quality: 2
            }
        );

        // Truncated before `+`
        let mut r = Reader::new(&b"@r1\nACGT\n"[..]);
        r.set_multiline(true);
        let err = r.read_record(&mut rec).unwrap_err();
        let pe = ParseError::from_io_error(&err).expect("ParseError");
        assert_eq!(pe.kind(), ParseErrorKind::Truncated);
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);

        // Truncated immediately after `+` with non-empty sequence
        let mut r = Reader::new(&b"@r1\nACGT\n+\n"[..]);
        r.set_multiline(true);
        let err = r.read_record(&mut rec).unwrap_err();
        let pe = ParseError::from_io_error(&err).expect("ParseError");
        assert_eq!(pe.kind(), ParseErrorKind::Truncated);
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);

        // Blank line followed by more records
        let mut r = Reader::new(&b"@r1\nAC\n+\nII\n\n@r2\nGT\n+\nII\n"[..]);
        r.set_multiline(true);
        assert!(r.read_record(&mut rec).unwrap());
        let err = r.read_record(&mut rec).unwrap_err();
        let pe = ParseError::from_io_error(&err).expect("ParseError");
        assert_eq!(pe.kind(), ParseErrorKind::BlankLine);

        // A record that ends after its `+` line is truncated.
        let mut r = Reader::new(&b"@r1\n+\n"[..]);
        r.set_multiline(true);
        let err = r.read_record(&mut rec).unwrap_err();
        let pe = ParseError::from_io_error(&err).expect("ParseError");
        assert_eq!(pe.kind(), ParseErrorKind::Truncated);
        assert_eq!(pe.line(), Some(3));
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
        // A non-empty quality line after an empty sequence is too long.
        let mut r = Reader::new(&b"@r1\n+\n@r2\nAC\n+\nII\n"[..]);
        r.set_multiline(true);
        let err = r.read_record(&mut rec).unwrap_err();
        let pe = ParseError::from_io_error(&err).expect("ParseError");
        assert_eq!(
            pe.kind(),
            ParseErrorKind::LengthMismatch {
                sequence: 0,
                quality: 3,
            }
        );

        // Empty quality line at EOF with non-empty sequence reports LengthMismatch, not Truncated.
        let mut r = Reader::new(&b"@r1\nACGT\n+\n\n"[..]);
        r.set_multiline(true);
        let err = r.read_record(&mut rec).unwrap_err();
        let pe = ParseError::from_io_error(&err).expect("ParseError");
        assert_eq!(
            pe.kind(),
            ParseErrorKind::LengthMismatch {
                sequence: 4,
                quality: 0,
            }
        );
        assert_eq!(pe.line(), Some(4));
        assert_eq!(pe.name(), Some(&b"r1"[..]));
    }

    #[test]
    fn multiline_plus_after_header_is_an_empty_sequence() {
        // `samtools view` 1.24 reads r1 `ACGTTG`/`IIII@I`, r2 with no bases, and r3 `AC`/`II`.
        let input = b"@r1\nACGT\nTG\n+\nIIII\n@I\n@r2\n+\n\n@r3\nAC\n+\nII\n";
        let mut r = Reader::new(&input[..]);
        r.set_multiline(true);
        let recs: Vec<Record> = r.records().collect::<io::Result<_>>().unwrap();
        let got: Vec<(&[u8], &[u8], &[u8])> = recs
            .iter()
            .map(|r| {
                let r = r.as_ref();
                (r.head(), r.sequence(), r.quality_scores())
            })
            .collect();
        assert_eq!(
            got,
            [
                (&b"r1"[..], &b"ACGTTG"[..], &b"IIII@I"[..]),
                (b"r2", b"", b""),
                (b"r3", b"AC", b"II"),
            ]
        );
    }

    #[test]
    fn multiline_reads_records_split_across_short_reads() {
        struct Chunks<'a> {
            data: &'a [u8],
            size: usize,
        }
        impl Read for Chunks<'_> {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                let n = buf.len().min(self.size).min(self.data.len());
                buf[..n].copy_from_slice(&self.data[..n]);
                self.data = &self.data[n..];
                Ok(n)
            }
        }
        let input = b"@w d\nACGT\nTG\n+\nIIII\n@I\n@c\r\nAA\r\nCC\r\n+\r\n@#\r\nII\r\n@e\n+\n\n\
                      @s\nACGT\n+\nIIII";
        let expected: Vec<(&[u8], &[u8], &[u8])> = vec![
            (b"w d", b"ACGTTG", b"IIII@I"),
            (b"c", b"AACC", b"@#II"),
            (b"e", b"", b""),
            (b"s", b"ACGT", b"IIII"),
        ];
        for size in 1..=9 {
            let mut r = Reader::new(Chunks { data: input, size });
            r.set_multiline(true);
            let recs: Vec<Record> = r.records().collect::<io::Result<_>>().unwrap();
            let got: Vec<(&[u8], &[u8], &[u8])> = recs
                .iter()
                .map(|r| (&r.head[..], &r.sequence[..], &r.quality_scores[..]))
                .collect();
            assert_eq!(got, expected, "read size {size}");

            let mut r = Reader::new(Chunks { data: input, size });
            r.set_multiline(true);
            let mut batch = RecordBatch::default();
            let mut batched = Vec::new();
            while r.read_batch(&mut batch).unwrap() > 0 {
                batched.extend(batch.iter().map(|r| {
                    (
                        r.head().to_vec(),
                        r.sequence().to_vec(),
                        r.quality_scores().to_vec(),
                    )
                }));
            }
            let batched: Vec<(&[u8], &[u8], &[u8])> = batched
                .iter()
                .map(|(h, s, q)| (&h[..], &s[..], &q[..]))
                .collect();
            assert_eq!(batched, expected, "read size {size}");
        }
    }

    #[test]
    fn set_multiline_after_fast_path_error_parses_the_record_again() {
        let input = b"@r1\nACGT\n+\nIIII\n@r2\nAC\nGT\n+\nIIII\n";
        let mut rec = Record::default();

        // The 4-line scan of the single read stops at r2, which is valid in multi-line mode.
        let mut r = Reader::new(&input[..]);
        assert!(r.read_record(&mut rec).unwrap());
        assert_eq!(rec.as_ref().id(), b"r1");
        r.set_multiline(true);
        assert!(r.read_record(&mut rec).unwrap());
        assert_eq!(rec.as_ref().sequence(), b"ACGT");
        assert_eq!(rec.as_ref().quality_scores(), b"IIII");
        assert!(!r.read_record(&mut rec).unwrap());

        // The same after the 4-line parser has returned its error.
        let mut r = Reader::new(&input[4 * 4..]);
        assert!(r.read_record(&mut rec).is_err());
        r.set_multiline(true);
        let mut batch = RecordBatch::default();
        assert_eq!(r.read_batch(&mut batch).unwrap(), 1);
        assert_eq!(batch.get(0).unwrap().sequence(), b"ACGT");

        // An error found in multi-line mode stays.
        let mut r = Reader::new(&b"@r1\nAC\n+\nI\n@r2\nAC\n+\nII\n"[..]);
        r.set_multiline(true);
        assert!(r.read_record(&mut rec).is_err());
        r.set_multiline(false);
        r.set_multiline(true);
        assert!(r.read_record(&mut rec).is_err());
    }

    #[test]
    fn multiline_read_batch_matches_read_record() {
        let mut input = Vec::new();
        input.extend_from_slice(
            concat!(
                "@r1 wrapped desc\n",
                "ACGT\n",
                "TGCA\n",
                "GG\n",
                "+r1 optional\n",
                "@III\n",
                "+III\n",
                "@!\n",
                "@r2 crlf\r\n",
                "AA\r\n",
                "CC\r\n",
                "+\r\n",
                "+#\r\n",
                "@I\r\n",
                "@r3 empty\n",
                "\n",
                "+\n",
                "\n",
                "@\n",
                "AC\n",
                "GT\n",
                "+\n",
                "@+\n",
                "II\n",
            )
            .as_bytes(),
        );
        // Append enough wrapped records to exceed `BATCH_BYTES` and span multiple batches.
        let line_seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n";
        let line_qual_at = "@IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n";
        let line_qual_plus = "+IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n";
        for i in 0..8000usize {
            input.extend_from_slice(format!("@bulk_{i} tag\n").as_bytes());
            input.extend_from_slice(line_seq.as_bytes());
            input.extend_from_slice(line_seq.as_bytes());
            input.extend_from_slice(b"+\n");
            input.extend_from_slice(line_qual_at.as_bytes());
            input.extend_from_slice(line_qual_plus.as_bytes());
        }

        let mut rec_reader = Reader::new(Cursor::new(&input));
        rec_reader.set_multiline(true);
        let expected: Vec<Record> = rec_reader.records().collect::<io::Result<_>>().unwrap();

        let mut batch_reader = Reader::new(Cursor::new(&input));
        batch_reader.set_multiline(true);
        let mut batch = RecordBatch::default();
        let mut got = Vec::new();
        let mut batches = 0usize;
        loop {
            let n = batch_reader.read_batch(&mut batch).unwrap();
            if n == 0 {
                break;
            }
            batches += 1;
            assert_eq!(n, batch.len());
            for rec in batch.iter() {
                got.push(rec.to_owned());
            }
        }
        assert!(batches >= 2);
        assert_eq!(got, expected);

        // Preceding valid records are returned before a deferred parse error.
        let bad_input = b"@ok1\nAC\nGT\n+\n@I\n+I\n@bad\nACGT\n+\nII\n";
        let mut r = Reader::new(&bad_input[..]);
        r.set_multiline(true);
        let n = r.read_batch(&mut batch).unwrap();
        assert_eq!(n, 1);
        assert_eq!(batch.get(0).unwrap().id(), b"ok1");
        let err = r.read_batch(&mut batch).unwrap_err();
        let pe = ParseError::from_io_error(&err).expect("ParseError");
        assert_eq!(pe.record(), Some(2));
        assert_eq!(pe.name(), Some(&b"bad"[..]));
    }

    #[test]
    fn set_multiline_mid_stream_tracks_line_number_across_buffered_records() {
        struct TwoChunkReader {
            chunks: [Vec<u8>; 2],
            idx: usize,
        }

        impl Read for TwoChunkReader {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                if self.idx >= self.chunks.len() {
                    return Ok(0);
                }
                let src = &self.chunks[self.idx];
                let n = src.len().min(buf.len());
                buf[..n].copy_from_slice(&src[..n]);
                self.idx += 1;
                Ok(n)
            }
        }

        // Chunk 1 holds two 4-line records scanned together on the fast path; chunk 2 holds a
        // malformed multi-line record parsed only after switching to multi-line mode.
        let src = TwoChunkReader {
            chunks: [
                b"@r1\nACGT\n+\nIIII\n@r2\nTGCA\n+\nIIII\n".to_vec(),
                b"@r3\nAC\nGT\n+\nII\n".to_vec(),
            ],
            idx: 0,
        };
        let mut reader = Reader::new(src);
        let mut rec = Record::default();

        // Read the first record in single-line mode; `r2` stays buffered in `spans`.
        assert!(reader.read_record(&mut rec).unwrap());
        assert_eq!(rec.as_ref().id(), b"r1");

        // Enabling multiline mid-stream accounts for `r1` already consumed from the buffer.
        reader.set_multiline(true);
        assert!(reader.read_record(&mut rec).unwrap());
        assert_eq!(rec.as_ref().id(), b"r2");

        // Record 3 fails on line 13 (`@r3`=9, `AC`=10, `GT`=11, `+`=12, `II`=13).
        let err = reader.read_record(&mut rec).unwrap_err();
        let pe = ParseError::from_io_error(&err).expect("ParseError");
        assert_eq!(pe.record(), Some(3));
        assert_eq!(pe.line(), Some(13));
        assert_eq!(
            pe.kind(),
            ParseErrorKind::LengthMismatch {
                sequence: 4,
                quality: 2,
            }
        );
    }
}
