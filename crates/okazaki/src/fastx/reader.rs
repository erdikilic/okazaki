//! Format-detecting FASTA / FASTQ / uBAM reader and its builder.

use std::collections::HashSet;
use std::fmt;
use std::fs::File;
use std::io::{self, BufReader, Cursor, Read};
use std::iter::FusedIterator;
use std::num::NonZeroUsize;
use std::path::Path;

use okazaki_fastq::{Compression, EofBlockStatus, RecordBatch};

use super::FastxFormat;
use super::record::{FastxRecord, FastxRef, normalize_read_id};

/// Raw bytes read to detect the compression.
const MAGIC_LEN: usize = 64;
/// Decoded bytes examined after the leading blank lines to detect the record format.
const HEAD_LEN: usize = 64;
/// Bytes read at a time while skipping leading blank lines.
const SKIP_CHUNK: usize = 64 << 10;
/// Buffer of the FASTA and BAM parsers over the decoded input.
const PARSER_BUF: usize = 256 << 10;
/// Sequence and header bytes after which [`FastxReader::read_batch`] ends a FASTA or BAM
/// batch.
pub(super) const BATCH_BYTES: usize = 1 << 20;
/// Record buffer bytes a batch keeps for reuse; see [`FastxBatch::recycle`].
pub(super) const RECYCLED_BATCH_BYTES: usize = 4 * BATCH_BYTES;
/// Records after which [`FastxReader::read_batch`] ends a FASTA or BAM batch.
const BATCH_RECORDS: usize = 4096;
/// UTF-8 byte order mark.
const UTF8_BOM: &[u8] = b"\xef\xbb\xbf";

/// Builder for [`FastxReader`] and for the paired, interleaved, multi-file and parallel
/// readers.
///
/// Every shortcut in [`fastx`](super) is this builder with its defaults:
///
/// | shortcut | builder call |
/// |---|---|
/// | [`open`](super::open) | [`build_from_path`](Self::build_from_path) |
/// | [`open_paired`](super::open_paired) | [`build_paired`](Self::build_paired) |
/// | [`open_interleaved`](super::open_interleaved) | [`build_interleaved`](Self::build_interleaved) |
/// | [`open_multi`](super::open_multi) | [`build_multi`](Self::build_multi) |
/// | [`par_map`](super::par_map) | [`par_map`](Self::par_map) |
/// | [`process_parallel`](super::process_parallel) | [`process_parallel`](Self::process_parallel) |
/// | [`stats`](super::stats) | [`stats`](Self::stats) |
/// | [`filter_by_names`](super::filter_by_names) | [`build_from_path`](Self::build_from_path), then [`FastxReader::filter_by_names`] |
///
/// ```no_run
/// use std::num::NonZeroUsize;
///
/// use okazaki::fastx::{FastxFormat, ReaderBuilder};
///
/// let pairs = ReaderBuilder::new()
///     .set_worker_count(NonZeroUsize::new(2).unwrap())
///     .set_check_names(false)
///     .build_paired("r1.fq.gz", "r2.fq.gz")?;
/// let reads = ReaderBuilder::new()
///     .set_format(FastxFormat::Fasta)
///     .build_from_path("-")?;
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone)]
pub struct ReaderBuilder {
    pub(super) format: Option<FastxFormat>,
    pub(super) compression: Option<Compression>,
    pub(super) worker_count: Option<NonZeroUsize>,
    pub(super) require_eof_block: bool,
    pub(super) eof_status: Option<EofBlockStatus>,
    pub(super) multiline: bool,
    pub(super) check_names: bool,
    pub(super) scan_quality_lines: bool,
}

impl Default for ReaderBuilder {
    fn default() -> Self {
        Self::new()
    }
}

impl ReaderBuilder {
    /// Creates a builder that detects compression and format, decodes on the calling thread,
    /// reads BGZF without the end-of-file marker (see
    /// [`set_require_eof_block`](Self::set_require_eof_block)), reads 4-line FASTQ searching every
    /// quality line for its end, and checks mate names.
    #[must_use]
    pub fn new() -> Self {
        Self {
            format: None,
            compression: None,
            worker_count: None,
            require_eof_block: false,
            eof_status: None,
            multiline: false,
            check_names: true,
            scan_quality_lines: true,
        }
    }

    /// Sets the record format instead of detecting it from the data.
    #[must_use]
    pub fn set_format(mut self, format: FastxFormat) -> Self {
        self.format = Some(format);
        self
    }

    /// Sets the compression instead of detecting it from the first bytes (see
    /// [`okazaki_fastq::detect_compression`]).
    #[must_use]
    pub fn set_compression(mut self, compression: Compression) -> Self {
        self.compression = Some(compression);
        self
    }

    /// Decodes on other threads: BGZF on `workers` inflating threads, gzip on one dedicated
    /// thread, as `okazaki_fastq::ReaderBuilder::set_worker_count` does.
    #[must_use]
    pub fn set_worker_count(mut self, workers: NonZeroUsize) -> Self {
        self.worker_count = Some(workers);
        self
    }

    /// Sets whether BGZF input must end with the BGZF end-of-file marker block (default
    /// `false`).
    ///
    /// By default, as htslib does, input that ends right after a complete block is read to that
    /// point and reported: by [`FastxReader::eof_block_missing`] and the readers built on it, by
    /// [`ParMap::eof_block_missing`](super::ParMap::eof_block_missing),
    /// [`FilterByNames::eof_block_missing`], the
    /// [`eof_block_missing`](okazaki_seq::FastxStats::eof_block_missing) field of
    /// [`stats`](Self::stats), and for [`process_parallel`](Self::process_parallel) through a
    /// status given with [`set_eof_block_status`](Self::set_eof_block_status). With `true` it
    /// fails with [`io::ErrorKind::UnexpectedEof`] after the records before the end. Input cut
    /// inside a block is an error either way.
    #[must_use]
    pub fn set_require_eof_block(mut self, require: bool) -> Self {
        self.require_eof_block = require;
        self
    }

    /// Makes every reader built by this builder report a missing BGZF end-of-file marker block
    /// through `status`, a handle the caller already holds (none by default).
    ///
    /// This is how [`process_parallel`](Self::process_parallel), which returns no reader to ask,
    /// reports a missing marker:
    ///
    /// ```no_run
    /// use okazaki::fastx::{EofBlockStatus, FastxRef, ParallelProcessor, ReaderBuilder};
    ///
    /// #[derive(Clone, Default)]
    /// struct Count(u64);
    ///
    /// impl ParallelProcessor for Count {
    ///     fn process_record(&mut self, _: FastxRef<'_>) -> std::io::Result<()> {
    ///         self.0 += 1;
    ///         Ok(())
    ///     }
    ///
    ///     fn merge(&mut self, other: Self) {
    ///         self.0 += other.0;
    ///     }
    /// }
    ///
    /// let status = EofBlockStatus::default();
    /// let count = ReaderBuilder::new()
    ///     .set_eof_block_status(status.clone())
    ///     .process_parallel("reads.fq.gz", 4, Count::default())?;
    /// if status.eof_block_missing() {
    ///     eprintln!("warning: the BGZF end-of-file marker is absent; the input may be truncated");
    /// }
    /// # Ok::<(), std::io::Error>(())
    /// ```
    ///
    /// Opening BGZF input sets `status` to not missing; reading it to its end without the marker
    /// sets it. Clones of this builder share `status`.
    #[must_use]
    pub fn set_eof_block_status(mut self, status: EofBlockStatus) -> Self {
        self.eof_status = Some(status);
        self
    }

    /// Enables multi-line FASTQ parsing (default `false`); see
    /// `okazaki_fastq::Reader::set_multiline`.
    #[must_use]
    pub fn set_multiline(mut self, enabled: bool) -> Self {
        self.multiline = enabled;
        self
    }

    /// Sets whether every FASTQ quality line is searched for its end (default `true`). `false` is
    /// a faster mode for trusted input: the quality is taken as the sequence-length bytes after
    /// the `+` line, and only the line end after them is checked. Valid input gives the same
    /// records either way; malformed input is checked less, as described for
    /// `okazaki_fastq::Reader::set_scan_quality_lines`. Applies to every reader this builder
    /// makes, including [`process_parallel`](Self::process_parallel); FASTA and BAM input
    /// ignore it, and so does multi-line FASTQ mode ([`set_multiline`](Self::set_multiline)).
    #[must_use]
    pub fn set_scan_quality_lines(mut self, scan: bool) -> Self {
        self.scan_quality_lines = scan;
        self
    }

    /// Sets whether the paired, interleaved and multi-file readers require matching read
    /// names (default `true`); see [`normalize_read_id`].
    #[must_use]
    pub fn set_check_names(mut self, check: bool) -> Self {
        self.check_names = check;
        self
    }

    /// Opens `path` (`"-"` reads standard input) and builds a reader over it; see
    /// [`build_from_reader`](Self::build_from_reader).
    ///
    /// The input is opened and read once, so pipes, FIFOs and `/dev/stdin` work.
    ///
    /// # Errors
    ///
    /// Returns any error from opening the file, and the errors listed for
    /// [`build_from_reader`](Self::build_from_reader).
    pub fn build_from_path(self, path: impl AsRef<Path>) -> io::Result<FastxReader> {
        let (input, _) = open_input(path.as_ref())?;
        self.build_from_reader(input)
    }

    /// Builds a reader over `inner`, detecting its compression and record format.
    ///
    /// Compression (plain, gzip, BGZF, Zstandard including skippable frames) is detected from
    /// the first bytes as [`okazaki_fastq::detect_compression`] does, and decoded by
    /// `okazaki-fastq`. A UTF-8 byte order mark and leading blank lines (spaces, tabs, `\r`
    /// and `\n`) are skipped. The first remaining byte decides the format: `>` is FASTA, `@`
    /// is FASTQ, and `BAM\x01` is BAM. The bytes read for detection are passed on to the
    /// parser, so `inner` need not be seekable.
    ///
    /// # Errors
    ///
    /// Returns any error from reading the first bytes or setting up decompression;
    /// [`io::ErrorKind::Unsupported`] for Zstandard input without the `zstd` feature or BAM
    /// input without the `bam` feature; and [`io::ErrorKind::InvalidData`] for SAM, CRAM, or
    /// input that starts with any other byte. Errors in the data are returned while reading.
    pub fn build_from_reader<R: Read + Send + 'static>(
        self,
        mut inner: R,
    ) -> io::Result<FastxReader> {
        let magic = read_up_to(&mut inner, MAGIC_LEN)?;
        if magic.is_empty() {
            return Ok(FastxReader::empty(self.format, Compression::Plain));
        }
        if self.format.is_none() && magic.starts_with(b"CRAM") {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "input is CRAM, not FASTA or FASTQ; open it with okazaki::alignment::open",
            ));
        }
        let compression = self
            .compression
            .unwrap_or_else(|| okazaki_fastq::detect_compression(&magic));
        let mut decoding = okazaki_fastq::ReaderBuilder::new()
            .set_compression(compression)
            .set_require_eof_block(self.require_eof_block);
        if let Some(status) = self.eof_status {
            decoding = decoding.set_eof_block_status(status);
        }
        if let Some(n) = self.worker_count {
            decoding = decoding.set_worker_count(n);
        }
        let decoding = decoding.build_from_reader(Cursor::new(magic).chain(inner))?;
        let eof_status = decoding.eof_block_status();
        let mut decoded = decoding.into_inner();

        let (head, stripped) = read_content_head(&mut decoded)?;
        if head.is_empty() {
            let mut reader = FastxReader::empty(self.format, compression);
            reader.eof_status = eof_status;
            return Ok(reader);
        }
        let format = match self.format {
            Some(format) => format,
            None => detect_format(&head)?,
        };
        let content: Box<dyn Read + Send> = Box::new(Cursor::new(head).chain(decoded));
        let inner = match format {
            FastxFormat::Fastq => {
                let mut reader = okazaki_fastq::Reader::new(content);
                reader.set_multiline(self.multiline);
                reader.set_scan_quality_lines(self.scan_quality_lines);
                Inner::Fastq(Box::new(FastqInner {
                    reader,
                    batch: RecordBatch::default(),
                    next: 0,
                    rec: okazaki_fastq::Record::default(),
                }))
            },
            FastxFormat::Fasta => Inner::Fasta(Box::new(FastaInner {
                reader: okazaki_fasta::Reader::new(BufReader::with_capacity(PARSER_BUF, content)),
                rec: okazaki_fasta::Record::default(),
            })),
            FastxFormat::Bam => bam_inner(content)?,
        };
        Ok(FastxReader {
            format,
            compression,
            inner,
            done: false,
            stripped,
            pending_error: None,
            eof_status,
        })
    }
}

/// Opens `path` for reading (`"-"` is standard input) and reports whether it is a regular
/// file, which can be opened again.
pub(super) fn open_input(path: &Path) -> io::Result<(Box<dyn Read + Send>, bool)> {
    if path == Path::new("-") {
        return Ok((Box::new(io::stdin()), false));
    }
    let file = File::open(path)?;
    let regular = file.metadata()?.file_type().is_file();
    Ok((Box::new(file), regular))
}

/// Reads up to `max` bytes, fewer only at the end of the input.
fn read_up_to<R: Read + ?Sized>(reader: &mut R, max: usize) -> io::Result<Vec<u8>> {
    let mut buf = vec![0u8; max];
    let mut len = 0;
    while len < max {
        match reader.read(&mut buf[len..]) {
            Ok(0) => break,
            Ok(n) => len += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {},
            Err(e) => return Err(e),
        }
    }
    buf.truncate(len);
    Ok(buf)
}

/// Returns `true` for the bytes skipped before the first record.
#[inline]
fn is_blank(b: u8) -> bool {
    matches!(b, b'\n' | b'\r' | b' ' | b'\t')
}

/// Skips a UTF-8 byte order mark and leading blank bytes, and returns up to [`HEAD_LEN`]
/// bytes from the first other byte (empty if the input holds nothing else), with whether
/// anything was skipped. Memory stays bounded however long the blank prefix is.
fn read_content_head(decoded: &mut (dyn Read + Send)) -> io::Result<(Vec<u8>, bool)> {
    let mut chunk = read_up_to(decoded, HEAD_LEN)?;
    let mut stripped = false;
    if chunk.starts_with(UTF8_BOM) {
        chunk.drain(..UTF8_BOM.len());
        stripped = true;
    }
    loop {
        if chunk.is_empty() {
            return Ok((chunk, stripped));
        }
        match chunk.iter().position(|&b| !is_blank(b)) {
            Some(p) => {
                if p > 0 {
                    chunk.drain(..p);
                    stripped = true;
                }
                break;
            },
            None => {
                stripped = true;
                chunk = read_up_to(decoded, SKIP_CHUNK)?;
            },
        }
    }
    if chunk.len() < HEAD_LEN {
        let more = read_up_to(decoded, HEAD_LEN - chunk.len())?;
        chunk.extend_from_slice(&more);
    }
    Ok((chunk, stripped))
}

/// Detects the record format from the first non-blank decoded bytes.
fn detect_format(head: &[u8]) -> io::Result<FastxFormat> {
    const SAM_HEADER_TAGS: [&[u8]; 5] = [b"@HD\t", b"@SQ\t", b"@RG\t", b"@PG\t", b"@CO\t"];
    match head.first() {
        Some(b'>') => Ok(FastxFormat::Fasta),
        Some(b'@') if SAM_HEADER_TAGS.iter().any(|t| head.starts_with(t)) => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "input is SAM text, not FASTQ; open it with okazaki::alignment::open",
        )),
        Some(b'@') => Ok(FastxFormat::Fastq),
        _ if head.starts_with(b"BAM\x01") => Ok(FastxFormat::Bam),
        Some(&other) => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "input is not FASTA, FASTQ or BAM: it starts with byte 0x{other:02x}, not '>' or '@'"
            ),
        )),
        None => Ok(FastxFormat::Fastq),
    }
}

/// Parser state of a [`FastxReader`].
enum Inner {
    Empty,
    Fastq(Box<FastqInner>),
    Fasta(Box<FastaInner>),
    #[cfg(feature = "bam")]
    Bam(Box<BamInner>),
}

struct FastqInner {
    reader: okazaki_fastq::Reader<Box<dyn Read + Send>>,
    /// Records for [`FastxReader::next_ref`]; `batch[next..]` are not yet returned.
    batch: RecordBatch,
    next: usize,
    /// Record read by [`read_into`](Self::read_into), whose buffers are swapped with the
    /// caller's.
    rec: okazaki_fastq::Record,
}

impl FastqInner {
    fn next_ref(&mut self) -> io::Result<Option<FastxRef<'_>>> {
        if self.next >= self.batch.len() {
            self.next = 0;
            if self.reader.read_batch(&mut self.batch)? == 0 {
                return Ok(None);
            }
        }
        let i = self.next;
        self.next += 1;
        Ok(self.batch.get(i).map(fastq_ref))
    }

    /// Calls `f` on every remaining record, a whole batch at a time.
    fn for_each<F>(&mut self, f: &mut F) -> Result<(), FastqStop>
    where
        F: FnMut(FastxRef<'_>) -> io::Result<()>,
    {
        loop {
            for (i, rec) in self.batch.iter().enumerate().skip(self.next) {
                if let Err(e) = f(fastq_ref(rec)) {
                    self.next = i + 1;
                    return Err(FastqStop::Callback(e));
                }
            }
            self.next = 0;
            match self.reader.read_batch(&mut self.batch) {
                Ok(0) => return Ok(()),
                Ok(_) => {},
                Err(e) => return Err(FastqStop::Read(e)),
            }
        }
    }

    #[inline]
    fn read_into(&mut self, dst: &mut FastxRecord) -> io::Result<bool> {
        if let Some(rec) = self.batch.get(self.next) {
            self.next += 1;
            assign(dst, fastq_ref(rec));
            return Ok(true);
        }
        if !self.reader.read_record(&mut self.rec)? {
            return Ok(false);
        }
        let (name, seq, qual) = dst.buffers_mut();
        std::mem::swap(name, &mut self.rec.head);
        std::mem::swap(seq, &mut self.rec.sequence);
        std::mem::swap(
            qual.get_or_insert_with(Vec::new),
            &mut self.rec.quality_scores,
        );
        Ok(true)
    }

    fn read_batch(&mut self, batch: &mut FastxBatch) -> io::Result<usize> {
        let dst = batch.fastq_mut();
        if self.next < self.batch.len() {
            std::mem::swap(dst, &mut self.batch);
            batch.start = self.next;
            self.batch.clear();
            self.next = 0;
            return Ok(batch.len());
        }
        self.reader.read_batch(dst)
    }
}

/// Why [`FastqInner::for_each`] stopped early.
enum FastqStop {
    /// The input failed; the reader ends.
    Read(io::Error),
    /// The callback failed; the reader can go on after the record it was given.
    Callback(io::Error),
}

impl FastqStop {
    fn into_error(self) -> io::Error {
        match self {
            Self::Read(e) | Self::Callback(e) => e,
        }
    }
}

struct FastaInner {
    reader: okazaki_fasta::Reader<BufReader<Box<dyn Read + Send>>>,
    rec: okazaki_fasta::Record,
}

impl FastaInner {
    fn read_into(&mut self, dst: &mut FastxRecord) -> io::Result<bool> {
        let (name, seq, qual) = dst.buffers_mut();
        let mut rec = okazaki_fasta::Record {
            head: std::mem::take(name),
            sequence: std::mem::take(seq),
        };
        let res = self.reader.read_record(&mut rec);
        *name = rec.head;
        *seq = rec.sequence;
        *qual = None;
        res
    }
}

#[cfg(feature = "bam")]
struct BamInner {
    reader: okazaki_bam::Reader<BufReader<Box<dyn Read + Send>>>,
    rec: okazaki_bam::Record,
    name: Vec<u8>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    has_qual: bool,
}

#[cfg(feature = "bam")]
impl BamInner {
    /// Reads the next primary record into the buffers, in the orientation it was sequenced
    /// in. As `samtools fastq` does by default: secondary (`0x100`) and supplementary
    /// (`0x800`) records are skipped; reverse-strand (`0x10`) records are reverse-complemented
    /// with reversed qualities; and `/1` or `/2` is appended to the name of a record with only
    /// `READ1` (`0x40`) or only `READ2` (`0x80`) set.
    fn advance(&mut self) -> io::Result<bool> {
        use okazaki_sam::Flags;
        loop {
            if !self.reader.read_record(&mut self.rec)? {
                return Ok(false);
            }
            let rec = self.rec.as_ref();
            let flags = rec.flags();
            if flags.intersects(Flags::SECONDARY | Flags::SUPPLEMENTARY) {
                continue;
            }
            self.name.clear();
            self.name.extend_from_slice(rec.name().unwrap_or(b"*"));
            match (flags.is_first_segment(), flags.is_last_segment()) {
                (true, false) => self.name.extend_from_slice(b"/1"),
                (false, true) => self.name.extend_from_slice(b"/2"),
                _ => {},
            }
            rec.unpack_sequence_into(&mut self.seq);
            let raw_qual = rec.quality_scores();
            self.has_qual = !raw_qual.is_empty() && !rec.quality_scores_absent();
            self.qual.clear();
            if self.has_qual {
                self.qual.extend(raw_qual.iter().map(|&q| q.min(93) + 33));
            }
            if flags.is_reverse_complemented() {
                if self.has_qual {
                    okazaki_seq::reverse_complement_with_qual_in_place(
                        &mut self.seq,
                        &mut self.qual,
                    );
                } else {
                    okazaki_seq::reverse_complement_in_place(&mut self.seq);
                }
            }
            return Ok(true);
        }
    }

    fn record(&self) -> FastxRef<'_> {
        FastxRef::new(
            &self.name,
            &self.seq,
            self.has_qual.then_some(&self.qual[..]),
        )
    }
}

#[cfg(feature = "bam")]
fn bam_inner(content: Box<dyn Read + Send>) -> io::Result<Inner> {
    let mut reader =
        okazaki_bam::Reader::from_decompressed(BufReader::with_capacity(PARSER_BUF, content));
    reader.read_header()?;
    Ok(Inner::Bam(Box::new(BamInner {
        reader,
        rec: okazaki_bam::Record::default(),
        name: Vec::new(),
        seq: Vec::new(),
        qual: Vec::new(),
        has_qual: false,
    })))
}

#[cfg(not(feature = "bam"))]
fn bam_inner(_content: Box<dyn Read + Send>) -> io::Result<Inner> {
    Err(io::Error::new(
        io::ErrorKind::Unsupported,
        "BAM input requires the `bam` feature of okazaki",
    ))
}

#[inline]
pub(super) fn fastq_ref(rec: okazaki_fastq::RecordRef<'_>) -> FastxRef<'_> {
    FastxRef::new(rec.head(), rec.sequence(), Some(rec.quality_scores()))
}

/// Copies `src` into `dst`, reusing its buffers.
fn assign(dst: &mut FastxRecord, src: FastxRef<'_>) {
    let (name, seq, qual) = dst.buffers_mut();
    name.clear();
    name.extend_from_slice(src.name());
    seq.clear();
    seq.extend_from_slice(src.seq());
    match src.qual() {
        Some(q) => {
            let buf = qual.get_or_insert_with(Vec::new);
            buf.clear();
            buf.extend_from_slice(q);
        },
        None => *qual = None,
    }
}

/// Unified FASTA / FASTQ / uBAM reader.
///
/// Three ways to read, from easiest to fastest:
///
/// - as an [`Iterator`] of owned [`FastxRecord`]s: `for rec in fastx::open(p)? { let rec = rec?;
///   }`;
/// - [`read_record`](Self::read_record) into one reused [`FastxRecord`];
/// - [`next_ref`](Self::next_ref), [`for_each_record`](Self::for_each_record) or
///   [`read_batch`](Self::read_batch), which lend [`FastxRef`] views of the parser's buffers
///   without copying. For FASTQ these read whole batches with `okazaki_fastq::Reader::read_batch`.
///
/// All of them end after the first error: the error is returned once, and every later call
/// returns the end of the input. FASTQ records are parsed by `okazaki_fastq::Reader`, FASTA by
/// `okazaki_fasta::Reader` and BAM by `okazaki_bam::Reader`; see
/// [`ReaderBuilder::build_from_reader`] for detection, and [`FastxFormat::Bam`] for how BAM
/// records are turned into reads.
pub struct FastxReader {
    format: FastxFormat,
    compression: Compression,
    inner: Inner,
    /// Set after the end of the input or the first error.
    done: bool,
    /// `true` if a byte order mark or blank lines were skipped before the first record.
    stripped: bool,
    /// An error met while filling a batch, returned by the next call.
    pending_error: Option<io::Error>,
    /// Whether BGZF input ended without the end-of-file marker block.
    eof_status: EofBlockStatus,
}

impl fmt::Debug for FastxReader {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("FastxReader")
            .field("format", &self.format)
            .field("compression", &self.compression)
            .field("done", &self.done)
            .finish_non_exhaustive()
    }
}

impl FastxReader {
    fn empty(format: Option<FastxFormat>, compression: Compression) -> Self {
        Self {
            format: format.unwrap_or(FastxFormat::Fastq),
            compression,
            inner: Inner::Empty,
            done: false,
            stripped: false,
            pending_error: None,
            eof_status: EofBlockStatus::default(),
        }
    }

    /// Returns the detected or configured record format. Empty input reports
    /// [`FastxFormat::Fastq`] unless a format was set.
    #[inline]
    #[must_use]
    pub const fn format(&self) -> FastxFormat {
        self.format
    }

    /// Returns the detected or configured compression of the input.
    #[inline]
    #[must_use]
    pub const fn compression(&self) -> Compression {
        self.compression
    }

    /// Returns `true` if the input is BGZF, has been read to its end, and ended right after a
    /// block holding data, without the BGZF end-of-file marker block.
    ///
    /// The records read are complete, but the file may have been cut short at a block boundary;
    /// htslib reads such a file with the warning "EOF marker is absent", and a program can do
    /// the same:
    ///
    /// ```no_run
    /// let mut reader = okazaki::fastx::open("reads.fq.gz")?;
    /// let mut n = 0;
    /// while let Some(rec) = reader.next_ref() {
    ///     rec?;
    ///     n += 1;
    /// }
    /// if reader.eof_block_missing() {
    ///     eprintln!("warning: the BGZF end-of-file marker is absent; the input may be truncated");
    /// }
    /// # Ok::<(), std::io::Error>(())
    /// ```
    ///
    /// [`ReaderBuilder::set_require_eof_block`] makes such input an error instead. Always
    /// `false` for other input.
    #[must_use]
    pub fn eof_block_missing(&self) -> bool {
        self.eof_status.eof_block_missing()
    }

    /// Returns a handle that reports what [`eof_block_missing`](Self::eof_block_missing) does,
    /// and stays valid after this reader is moved or consumed.
    #[must_use]
    pub fn eof_block_status(&self) -> EofBlockStatus {
        self.eof_status.clone()
    }

    /// Returns `true` if a byte order mark or blank lines were skipped before the first record,
    /// so the raw input does not start with a record.
    #[inline]
    pub(super) const fn skipped_prefix(&self) -> bool {
        self.stripped
    }

    /// Returns `true` if the input held no record bytes, so its format was not detected.
    pub(super) fn is_empty_input(&self) -> bool {
        matches!(self.inner, Inner::Empty)
    }

    /// Returns `true` if this is a FASTQ reader in multi-line mode.
    pub(super) fn multiline(&self) -> bool {
        matches!(&self.inner, Inner::Fastq(fq) if fq.reader.multiline())
    }

    /// Returns a view of the next record, or `None` at the end of the input or after an error.
    ///
    /// The view borrows the reader's buffers until the next call; nothing is copied for FASTQ
    /// and FASTA. This is the fastest way to read one record at a time:
    ///
    /// ```no_run
    /// let mut reader = okazaki::fastx::open("reads.fq.gz")?;
    /// let mut bases = 0;
    /// while let Some(rec) = reader.next_ref() {
    ///     bases += rec?.len();
    /// }
    /// # Ok::<(), std::io::Error>(())
    /// ```
    pub fn next_ref(&mut self) -> Option<io::Result<FastxRef<'_>>> {
        if self.done {
            return None;
        }
        if let Some(e) = self.pending_error.take() {
            self.done = true;
            return Some(Err(e));
        }
        let res = match &mut self.inner {
            Inner::Empty => Ok(None),
            Inner::Fastq(fq) => fq.next_ref(),
            Inner::Fasta(fa) => match fa.reader.read_record(&mut fa.rec) {
                Ok(true) => Ok(Some(FastxRef::new(&fa.rec.head, &fa.rec.sequence, None))),
                Ok(false) => Ok(None),
                Err(e) => Err(e),
            },
            #[cfg(feature = "bam")]
            Inner::Bam(bam) => match bam.advance() {
                Ok(true) => Ok(Some(bam.record())),
                Ok(false) => Ok(None),
                Err(e) => Err(e),
            },
        };
        match res {
            Ok(Some(rec)) => Some(Ok(rec)),
            Ok(None) => {
                self.done = true;
                None
            },
            Err(e) => {
                self.done = true;
                Some(Err(e))
            },
        }
    }

    /// Calls `f` on a view of every remaining record, stopping at the first error from reading
    /// or from `f`.
    ///
    /// FASTQ records are taken a whole batch at a time, as with
    /// [`read_batch`](Self::read_batch). After an error from `f`, the reader can go on with the
    /// record after the one `f` failed on; after an error from reading, it has ended.
    ///
    /// # Errors
    ///
    /// Returns the first error from reading or from `f`.
    pub fn for_each_record<F>(&mut self, mut f: F) -> io::Result<()>
    where
        F: FnMut(FastxRef<'_>) -> io::Result<()>,
    {
        if let (Inner::Fastq(fq), false, None) = (&mut self.inner, self.done, &self.pending_error) {
            let res = fq.for_each(&mut f);
            if !matches!(res, Err(FastqStop::Callback(_))) {
                self.done = true;
            }
            return res.map_err(FastqStop::into_error);
        }
        while let Some(rec) = self.next_ref() {
            f(rec?)?;
        }
        Ok(())
    }

    /// Reads the next record into `dst`, reusing its buffers, and returns `Ok(false)` at the end
    /// of the input or after an error.
    ///
    /// The record is copied once from the parser's buffer into `dst`. At the end of the input
    /// `dst` is cleared.
    ///
    /// # Errors
    ///
    /// Returns any error from reading, decompressing or parsing the input: of kind
    /// [`io::ErrorKind::InvalidData`] for malformed records and
    /// [`io::ErrorKind::UnexpectedEof`] for truncated input. The error is returned once; later
    /// calls return `Ok(false)`.
    #[inline]
    pub fn read_record(&mut self, dst: &mut FastxRecord) -> io::Result<bool> {
        if self.done {
            dst.clear();
            return Ok(false);
        }
        if let Some(e) = self.pending_error.take() {
            self.done = true;
            dst.clear();
            return Err(e);
        }
        match self.read_record_raw(dst) {
            Ok(true) => Ok(true),
            Ok(false) => {
                self.done = true;
                dst.clear();
                Ok(false)
            },
            Err(e) => {
                self.done = true;
                dst.clear();
                Err(e)
            },
        }
    }

    #[inline]
    fn read_record_raw(&mut self, dst: &mut FastxRecord) -> io::Result<bool> {
        match &mut self.inner {
            Inner::Empty => Ok(false),
            Inner::Fastq(fq) => fq.read_into(dst),
            Inner::Fasta(fa) => fa.read_into(dst),
            #[cfg(feature = "bam")]
            Inner::Bam(bam) => {
                if !bam.advance()? {
                    return Ok(false);
                }
                assign(dst, bam.record());
                Ok(true)
            },
        }
    }

    /// Fills `batch` with the next records (clearing it first) and returns their number, `0`
    /// at the end of the input or after an error.
    ///
    /// For FASTQ this is `okazaki_fastq::Reader::read_batch`: one call takes all complete
    /// records in the parser's buffer (about 1 MiB), without copying them one by one. FASTA and
    /// BAM batches hold up to 4096 records or about 1 MiB of sequence, reusing the record
    /// buffers of `batch`.
    ///
    /// # Errors
    ///
    /// As for [`read_record`](Self::read_record). An error after some records of a batch is
    /// returned by the next call, after those records.
    pub fn read_batch(&mut self, batch: &mut FastxBatch) -> io::Result<usize> {
        batch.clear();
        if self.done {
            return Ok(0);
        }
        if let Some(e) = self.pending_error.take() {
            self.done = true;
            return Err(e);
        }
        let res = match &mut self.inner {
            Inner::Empty => Ok(0),
            Inner::Fastq(fq) => fq.read_batch(batch),
            _ => self.fill_owned_batch(batch),
        };
        match res {
            Ok(0) => {
                self.done = true;
                Ok(0)
            },
            Ok(n) => Ok(n),
            Err(e) => {
                self.done = true;
                batch.clear();
                Err(e)
            },
        }
    }

    fn fill_owned_batch(&mut self, batch: &mut FastxBatch) -> io::Result<usize> {
        let mut bytes = 0usize;
        loop {
            let (recs, len) = batch.records_mut();
            if *len >= BATCH_RECORDS || bytes >= BATCH_BYTES {
                return Ok(*len);
            }
            if *len == recs.len() {
                recs.push(FastxRecord::default());
            }
            let i = *len;
            match self.read_record_raw(&mut recs[i]) {
                Ok(true) => {
                    bytes += recs[i].name().len() + 2 * recs[i].len();
                    *len += 1;
                },
                Ok(false) => return Ok(*len),
                Err(e) if *len > 0 => {
                    self.pending_error = Some(e);
                    return Ok(*len);
                },
                Err(e) => return Err(e),
            }
        }
    }

    /// Keeps only the records whose identifier is in `ids`, comparing identifiers without a
    /// trailing `/1` or `/2` and without the description (see [`normalize_read_id`]).
    pub fn filter_by_names<S: AsRef<[u8]>>(
        self,
        ids: impl IntoIterator<Item = S>,
    ) -> FilterByNames {
        FilterByNames {
            wanted: ids
                .into_iter()
                .map(|s| normalize_read_id(s.as_ref()).to_vec())
                .collect(),
            reader: self,
            buf: FastxRecord::default(),
        }
    }
}

impl Iterator for FastxReader {
    type Item = io::Result<FastxRecord>;

    /// Returns the next owned record. The record is copied once from the parser's buffer into
    /// newly allocated buffers; the iterator ends after the first error.
    fn next(&mut self) -> Option<Self::Item> {
        let mut rec = FastxRecord::default();
        match self.read_record(&mut rec) {
            Ok(true) => Some(Ok(rec)),
            Ok(false) => None,
            Err(e) => Some(Err(e)),
        }
    }
}

impl FusedIterator for FastxReader {}

/// Iterator returned by [`FastxReader::filter_by_names`] and [`filter_by_names`](super::filter_by_names).
///
/// Ends after the first error.
#[derive(Debug)]
pub struct FilterByNames {
    reader: FastxReader,
    wanted: HashSet<Vec<u8>>,
    buf: FastxRecord,
}

impl FilterByNames {
    /// Returns `true` if the input is BGZF, has been read to its end, and ended without the BGZF
    /// end-of-file marker block; see [`FastxReader::eof_block_missing`]. Valid once the iterator
    /// has returned `None`.
    #[must_use]
    pub fn eof_block_missing(&self) -> bool {
        self.reader.eof_block_missing()
    }
}

impl Iterator for FilterByNames {
    type Item = io::Result<FastxRecord>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            match self.reader.read_record(&mut self.buf) {
                Ok(true) if self.wanted.contains(normalize_read_id(self.buf.name())) => {
                    return Some(Ok(std::mem::take(&mut self.buf)));
                },
                Ok(true) => {},
                Ok(false) => return None,
                Err(e) => return Some(Err(e)),
            }
        }
    }
}

impl FusedIterator for FilterByNames {}

/// Reusable batch of records filled by [`FastxReader::read_batch`].
///
/// FASTQ batches keep the records in one buffer as `okazaki_fastq::RecordBatch` does; FASTA and
/// BAM batches keep reused [`FastxRecord`]s.
#[derive(Debug, Default)]
pub struct FastxBatch {
    data: BatchData,
    /// First record of a FASTQ batch taken over from [`FastxReader::next_ref`].
    start: usize,
    /// Number of records in use in a record batch.
    len: usize,
}

#[derive(Debug)]
enum BatchData {
    Fastq(RecordBatch),
    Records(Vec<FastxRecord>),
}

impl Default for BatchData {
    fn default() -> Self {
        Self::Records(Vec::new())
    }
}

impl FastxBatch {
    /// Creates an empty batch.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Number of records in the batch.
    #[must_use]
    pub fn len(&self) -> usize {
        match &self.data {
            BatchData::Fastq(b) => b.len() - self.start,
            BatchData::Records(_) => self.len,
        }
    }

    /// Returns `true` if the batch holds no records.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Returns the record at 0-based index `i`, or `None` if `i >= self.len()`.
    #[must_use]
    pub fn get(&self, i: usize) -> Option<FastxRef<'_>> {
        match &self.data {
            BatchData::Fastq(b) => b.get(self.start.checked_add(i)?).map(fastq_ref),
            BatchData::Records(recs) => recs[..self.len].get(i).map(FastxRecord::as_ref),
        }
    }

    /// Iterates over the records in input order.
    #[must_use]
    pub fn iter(&self) -> FastxBatchIter<'_> {
        FastxBatchIter {
            batch: self,
            next: 0,
            end: self.len(),
        }
    }

    /// Removes all records, keeping the buffers.
    pub fn clear(&mut self) {
        match &mut self.data {
            BatchData::Fastq(b) => b.clear(),
            BatchData::Records(_) => {},
        }
        self.start = 0;
        self.len = 0;
    }

    /// Moves every record out of the batch as an owned record (copying FASTQ records once).
    pub(super) fn drain_owned(&mut self, mut f: impl FnMut(FastxRecord) -> bool) {
        match &mut self.data {
            BatchData::Fastq(b) => {
                for rec in b.iter().skip(self.start) {
                    if !f(fastq_ref(rec).to_owned()) {
                        break;
                    }
                }
            },
            BatchData::Records(recs) => {
                for rec in &mut recs[..self.len] {
                    if !f(std::mem::take(rec)) {
                        break;
                    }
                }
            },
        }
        self.clear();
    }

    /// Bytes allocated by the batch for record data, used or not.
    pub(super) fn retained_bytes(&self) -> usize {
        match &self.data {
            BatchData::Fastq(b) => b.capacity(),
            BatchData::Records(recs) => recs.iter().map(FastxRecord::capacity).sum(),
        }
    }

    /// Bytes of the names, sequences and qualities of the records in the batch.
    pub(super) fn data_bytes(&self) -> usize {
        self.iter()
            .map(|r| r.name().len() + r.seq().len() + r.qual().map_or(0, <[u8]>::len))
            .sum()
    }

    /// Removes all records, keeping the buffers for reuse except those of records longer than a
    /// batch (such as chromosomes), and all of them if they add up to more than
    /// [`RECYCLED_BATCH_BYTES`], so that a batch kept for reuse stays small.
    pub(super) fn recycle(&mut self) {
        self.clear();
        if let BatchData::Records(recs) = &mut self.data {
            for rec in recs.iter_mut().filter(|r| r.capacity() > BATCH_BYTES) {
                *rec = FastxRecord::default();
            }
        }
        if self.retained_bytes() <= RECYCLED_BATCH_BYTES {
            return;
        }
        match &mut self.data {
            BatchData::Fastq(b) => b.clear_and_shrink_to(BATCH_BYTES),
            BatchData::Records(recs) => recs.clear(),
        }
    }

    fn fastq_mut(&mut self) -> &mut RecordBatch {
        if !matches!(self.data, BatchData::Fastq(_)) {
            self.data = BatchData::Fastq(RecordBatch::default());
        }
        self.start = 0;
        self.len = 0;
        match &mut self.data {
            BatchData::Fastq(b) => b,
            BatchData::Records(_) => unreachable!("batch was just made a FASTQ batch"),
        }
    }

    fn records_mut(&mut self) -> (&mut Vec<FastxRecord>, &mut usize) {
        if !matches!(self.data, BatchData::Records(_)) {
            self.data = BatchData::Records(Vec::new());
            self.start = 0;
            self.len = 0;
        }
        match &mut self.data {
            BatchData::Records(recs) => (recs, &mut self.len),
            BatchData::Fastq(_) => unreachable!("batch was just made a record batch"),
        }
    }
}

impl<'a> IntoIterator for &'a FastxBatch {
    type IntoIter = FastxBatchIter<'a>;
    type Item = FastxRef<'a>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

/// Iterator over the records of a [`FastxBatch`], returned by [`FastxBatch::iter`].
#[derive(Debug, Clone)]
pub struct FastxBatchIter<'a> {
    batch: &'a FastxBatch,
    next: usize,
    end: usize,
}

impl<'a> Iterator for FastxBatchIter<'a> {
    type Item = FastxRef<'a>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if self.next >= self.end {
            return None;
        }
        let rec = self.batch.get(self.next);
        self.next += 1;
        rec
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let n = self.end - self.next;
        (n, Some(n))
    }
}

impl ExactSizeIterator for FastxBatchIter<'_> {}

impl FusedIterator for FastxBatchIter<'_> {}
