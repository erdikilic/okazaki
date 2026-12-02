//! Streaming FASTQ reading over any [`Read`]: [`Reader`], [`ReaderBuilder`], [`RecordBatch`], and
//! compression detection.

use std::fmt;
use std::fs::File;
use std::io::{self, BufReader, Cursor, Read};
use std::num::NonZeroUsize;
use std::path::Path;

use crate::error::{ParseError, ParseErrorKind};
use crate::record::{FastqSpan, Record, RecordRef};
use crate::scan::scan_fastq_chunk_partial;

/// Default capacity of a [`RecordBatch`].
const BATCH_BYTES: usize = 1 << 20;
/// Buffer between a compressed source and its decoder.
pub(crate) const COMPRESSED_INPUT_BUF: usize = 1 << 20;
/// Bytes read ahead to detect the compression format (a full BGZF header).
pub(crate) const MAGIC_LEN: usize = 18;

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
/// blocks throughout and end with the BGZF end-of-file marker block: a BGZF file followed by
/// plain gzip members (`cat a.fq.bgz b.fq.gz`), although valid gzip, fails at the first plain
/// member, as with htslib. Gzip input may contain BGZF members, since BGZF is a subset of gzip.
pub fn detect_compression(magic: &[u8]) -> Compression {
    if let Some(m) = magic.get(..4)
        && (m == [0x28, 0xb5, 0x2f, 0xfd] || (m[0] & 0xf0 == 0x50 && m[1..] == [0x2a, 0x4d, 0x18]))
    {
        return Compression::Zstd;
    }
    if magic.len() < 2 || magic[0] != 0x1f || magic[1] != 0x8b {
        return Compression::Plain;
    }
    // Check BGZF signature: CM=8, FLG.FEXTRA set, XLEN >= 6, and BC subfield present.
    if magic.len() >= 16 && magic[2] == 0x08 && (magic[3] & 0x04) != 0 {
        let xlen = usize::from(u16::from_le_bytes([magic[10], magic[11]]));
        let end = (12 + xlen).min(magic.len());
        let mut p = 12usize;
        while p + 4 <= end {
            let si1 = magic[p];
            let si2 = magic[p + 1];
            let slen = usize::from(u16::from_le_bytes([magic[p + 2], magic[p + 3]]));
            if si1 == b'B' && si2 == b'C' && slen == 2 && p + 6 <= end {
                return Compression::Bgzf;
            }
            p = p.saturating_add(4 + slen);
        }
    }
    Compression::Gzip
}

/// Reusable batch of FASTQ records stored in one contiguous byte buffer.
///
/// Filled by [`Reader::read_batch`]. Records are stored as byte ranges into the shared
/// buffer, so filling a batch does not allocate per record, and the buffers are reused across
/// calls.
#[derive(Debug, Clone)]
pub struct RecordBatch {
    data: Vec<u8>,
    spans: Vec<FastqSpan>,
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
            spans: Vec::with_capacity(record_cap),
        }
    }

    /// Removes all records, keeping the allocated capacity.
    #[inline]
    pub fn clear(&mut self) {
        self.data.clear();
        self.spans.clear();
    }

    /// Number of records in the batch.
    #[inline]
    pub fn len(&self) -> usize {
        self.spans.len()
    }

    /// Returns `true` if the batch holds no records.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.spans.is_empty()
    }

    /// Returns the record at 0-based index `idx`, or `None` if `idx >= self.len()`.
    #[inline]
    pub fn get(&self, idx: usize) -> Option<RecordRef<'_>> {
        self.spans.get(idx).map(|s| s.slice(&self.data))
    }

    /// Iterates over the records in input order.
    #[inline]
    pub fn iter(&self) -> impl ExactSizeIterator<Item = RecordRef<'_>> {
        let data = &self.data;
        self.spans.iter().map(move |s| s.slice(data))
    }

    /// Iterates over the records with indices in `range`.
    pub(crate) fn iter_range(
        &self,
        range: std::ops::Range<usize>,
    ) -> impl ExactSizeIterator<Item = RecordRef<'_>> {
        let data = &self.data;
        self.spans[range].iter().map(move |s| s.slice(data))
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
/// [`prepare_fill`](Self::prepare_fill), reading into [`spare`](Self::spare) until it is empty
/// or the input ends, and [`finish_fill`](Self::finish_fill), until either returns a result.
pub(crate) struct ScanState {
    buf: Vec<u8>,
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
    /// Creates the state with an initial buffer of `cap` bytes (at least 64 KiB).
    pub(crate) fn with_capacity(cap: usize) -> Self {
        Self {
            buf: vec![0u8; cap.max(64 * 1024)],
            filled: 0,
            pos: 0,
            eof: false,
            spans: Vec::with_capacity(256),
            span_idx: 0,
            records_scanned: 0,
            error: None,
        }
    }

    /// Returns `true` if a scanned record has not been handed out yet.
    #[inline]
    pub(crate) fn has_pending(&self) -> bool {
        self.span_idx < self.spans.len()
    }

    /// Records the I/O error `e` as the terminal error of this reader and returns it.
    pub(crate) fn fail(&mut self, e: io::Error) -> io::Error {
        self.error = Some(StoredError::Io(e.kind(), e.to_string()));
        e
    }

    /// Records the parse error `e` as the terminal error of this reader and returns it.
    fn fail_parse(&mut self, e: ParseError) -> io::Error {
        let io = e.clone().into();
        self.error = Some(StoredError::Parse(e));
        io
    }

    /// Scans the buffered bytes; keeps records preceding a parse error and defers the error.
    fn scan_buffered(&mut self) -> io::Result<()> {
        let (consumed, err) =
            scan_fastq_chunk_partial(&self.buf[..self.filled], &mut self.spans, self.eof);
        self.pos = consumed;
        if let Some(e) = err {
            let e = self.fail_parse(e.at(Some(self.records_scanned)));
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
        }

        if self.eof {
            if self.filled == 0 {
                return Ok(Some(false));
            }
            self.scan_buffered()?;
            return Ok(Some(!self.spans.is_empty()));
        }

        // Grow the buffer if a single record exceeds its current capacity.
        if self.filled == self.buf.len() {
            if self.filled >= u32::MAX as usize {
                let record = self.records_scanned + 1;
                let e = ParseError::new(
                    ParseErrorKind::RecordTooLarge,
                    Some(record),
                    Some(4 * (record - 1) + 1),
                    None,
                );
                return Err(self.fail_parse(e));
            }
            self.buf.resize(self.buf.len() * 2, 0);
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
        self.scan_buffered()?;
        if !self.spans.is_empty() {
            return Ok(Some(true));
        }
        if self.eof {
            return Ok(Some(false));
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

    /// Copies all remaining scanned records into the cleared `batch` and returns their number.
    /// Requires [`has_pending`](Self::has_pending).
    pub(crate) fn take_batch(&mut self, batch: &mut RecordBatch) -> usize {
        let base_start = self.spans[self.span_idx].head_start as usize - 1; // leading '@'
        let last = *self.spans.last().unwrap();
        let copy_end = last.qual_end as usize;
        batch
            .data
            .extend_from_slice(&self.buf[base_start..copy_end]);
        let shift = base_start as u32;
        for &s in &self.spans[self.span_idx..] {
            batch.spans.push(FastqSpan {
                head_start: s.head_start - shift,
                head_end: s.head_end - shift,
                seq_start: s.seq_start - shift,
                seq_end: s.seq_end - shift,
                qual_start: s.qual_start - shift,
                qual_end: s.qual_end - shift,
            });
        }
        self.span_idx = self.spans.len();
        batch.len()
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
        }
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

    /// Returns the compression of the input for a reader built by [`ReaderBuilder`],
    /// [`Reader::from_compressed`] or [`Reader::from_path`], and `None` for a reader over
    /// uncompressed input created with [`new`](Self::new) or [`with_capacity`](Self::with_capacity).
    pub fn compression(&self) -> Option<Compression> {
        self.compression
    }

    fn refill_and_scan(&mut self) -> io::Result<bool> {
        self.state.start_refill()?;
        loop {
            if let Some(found) = self.state.prepare_fill()? {
                return Ok(found);
            }
            // Fill the remaining buffer space.
            while !self.state.spare().is_empty() {
                match self.inner.read(self.state.spare()) {
                    Ok(n) => {
                        self.state.advance(n);
                        if n == 0 {
                            break;
                        }
                    },
                    Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {},
                    Err(e) => return Err(self.state.fail(e)),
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
        if !self.state.has_pending() && !self.refill_and_scan()? {
            return Ok(false);
        }
        self.state.take_record(dst);
        Ok(true)
    }

    /// Fills `batch` with complete FASTQ records (clearing `batch` first).
    /// Returns the number of records loaded (`0` on EOF).
    ///
    /// One call loads all complete records currently held in the internal buffer, refilling it
    /// first if none remain. Records are copied into `batch` in input order as one contiguous
    /// block.
    ///
    /// # Errors
    ///
    /// Same as [`read_record`](Self::read_record).
    pub fn read_batch(&mut self, batch: &mut RecordBatch) -> io::Result<usize> {
        batch.clear();
        if !self.state.has_pending() && !self.refill_and_scan()? {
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
/// blocks are inflated on that many threads and gzip on one dedicated thread.
pub(crate) fn decoder(
    stream: Box<dyn Read + Send>,
    compression: Compression,
    workers: Option<NonZeroUsize>,
    require_eof_block: bool,
) -> io::Result<Box<dyn Read + Send>> {
    let buffered = match compression {
        Compression::Plain => return Ok(stream),
        Compression::Zstd => return zstd_decoder(stream),
        Compression::Bgzf | Compression::Gzip => {
            BufReader::with_capacity(COMPRESSED_INPUT_BUF, stream)
        },
    };
    Ok(match (compression, workers) {
        (Compression::Bgzf, None) => {
            let mut reader = okazaki_bgzf::Reader::new(buffered);
            reader.set_require_eof_block(require_eof_block);
            Box::new(reader)
        },
        (Compression::Bgzf, Some(n)) => Box::new(
            okazaki_bgzf::ReaderBuilder::new()
                .set_worker_count(n)
                .set_require_eof_block(require_eof_block)
                .build_from_reader(buffered),
        ),
        (_, None) => Box::new(okazaki_bgzf::gz::Reader::new(buffered)),
        (_, Some(_)) => Box::new(okazaki_bgzf::gz::ThreadedReader::new(buffered)?),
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
/// member is accepted. BGZF input must end with the BGZF end-of-file marker block unless
/// [`set_require_eof_block`](Self::set_require_eof_block) is set to `false`.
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
    allow_missing_eof_block: bool,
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

    /// Sets whether BGZF input must end with the BGZF end-of-file marker block (default `true`).
    /// With `false`, input that ends after any complete block is read to that point, as htslib
    /// does with a warning; see `okazaki_bgzf::Reader::set_require_eof_block`.
    #[must_use]
    pub fn set_require_eof_block(mut self, require: bool) -> Self {
        self.allow_missing_eof_block = !require;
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
        Ok(Reader::new(decoder(
            stream,
            compression,
            self.worker_count,
            !self.allow_missing_eof_block,
        )?)
        .with_detected(compression))
    }
}
