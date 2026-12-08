//! FASTQ formatting and writing to plain, BGZF, gzip, and Zstandard outputs.
//!
//! The `append_*` functions render one record into a caller-owned byte buffer, so batches can be
//! formatted on worker threads. Raw Phred qualities are converted to Phred+33 ASCII with
//! [`simd::raw_to_phred33_clamped`] directly in the output buffer. [`Writer`] writes records to
//! any [`Write`], compressing them as configured with a [`WriterBuilder`].

use std::fmt;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::num::NonZeroUsize;
use std::path::Path;

use flate2::write::GzEncoder;
use okazaki_bgzf::{CompressionLevel, MultithreadedWriter, Writer as BgzfWriter};

use crate::reader::Compression;
use crate::record::RecordRef;
use crate::simd;

/// Buffer in front of an output file opened by [`WriterBuilder::build_from_path`].
const OUTPUT_BUF_BYTES: usize = 1 << 20;

/// Appends one FASTQ record whose qualities are already ASCII Phred+33 to `out`.
///
/// Writes `@{head}\n{seq}\n+\n{qual_ascii}\n`. The inputs are copied verbatim; their lengths
/// and contents are not validated.
#[inline]
pub fn append_fastq_ascii(out: &mut Vec<u8>, head: &[u8], seq: &[u8], qual_ascii: &[u8]) {
    let total = head.len() + seq.len() + qual_ascii.len() + 6;
    out.reserve(total);
    let start = out.len();
    let dst = out.spare_capacity_mut().as_mut_ptr().cast::<u8>();
    // SAFETY: `out.reserve(total)` guarantees at least `total` writable bytes starting at `dst`,
    // none of which overlap `head`, `seq`, or `qual_ascii`.
    unsafe {
        let mut p = 0usize;
        *dst.add(p) = b'@';
        p += 1;
        std::ptr::copy_nonoverlapping(head.as_ptr(), dst.add(p), head.len());
        p += head.len();
        *dst.add(p) = b'\n';
        p += 1;
        std::ptr::copy_nonoverlapping(seq.as_ptr(), dst.add(p), seq.len());
        p += seq.len();
        std::ptr::copy_nonoverlapping(b"\n+\n".as_ptr(), dst.add(p), 3);
        p += 3;
        std::ptr::copy_nonoverlapping(qual_ascii.as_ptr(), dst.add(p), qual_ascii.len());
        p += qual_ascii.len();
        *dst.add(p) = b'\n';
        p += 1;
        debug_assert_eq!(p, total);
        out.set_len(start + total);
    }
}

/// Appends one FASTQ record with raw Phred qualities to `out`.
///
/// Each raw score in `phred_raw` (`0..=255`) is clamped to `93` and offset by 33, so the
/// written quality characters are in `!..=~`. The conversion writes directly into `out`.
/// `head` and `seq` are copied verbatim.
#[inline]
pub fn append_fastq_phred(out: &mut Vec<u8>, head: &[u8], seq: &[u8], phred_raw: &[u8]) {
    let total = head.len() + seq.len() + phred_raw.len() + 6;
    out.reserve(total);
    let start = out.len();
    let spare = out.spare_capacity_mut();
    let dst = spare.as_mut_ptr().cast::<u8>();
    let mut p = 0usize;
    // SAFETY: `out.reserve(total)` guarantees at least `total` writable bytes starting at `dst`,
    // none of which overlap `head`, `seq`, or `phred_raw`.
    unsafe {
        *dst.add(p) = b'@';
        p += 1;
        std::ptr::copy_nonoverlapping(head.as_ptr(), dst.add(p), head.len());
        p += head.len();
        *dst.add(p) = b'\n';
        p += 1;
        std::ptr::copy_nonoverlapping(seq.as_ptr(), dst.add(p), seq.len());
        p += seq.len();
        std::ptr::copy_nonoverlapping(b"\n+\n".as_ptr(), dst.add(p), 3);
        p += 3;
    }
    simd::raw_to_phred33_clamped_uninit(phred_raw, &mut spare[p..p + phred_raw.len()]);
    p += phred_raw.len();
    spare[p].write(b'\n');
    p += 1;
    debug_assert_eq!(p, total);
    // SAFETY: all `total` bytes in `spare[..total]` have been initialized above.
    unsafe {
        out.set_len(start + total);
    }
}

/// Appends one FASTQ segment with raw Phred qualities, inserting `_segment_N` after the read ID
/// (before any space/tab description or SAM tags) when `total_segments > 1`.
///
/// `N` is `segment_idx + 1`, so `segment_idx` is 0-based and the written suffix is 1-based.
/// Qualities are clamped and converted as in [`append_fastq_phred`].
pub fn append_fastq_segment_phred(
    out: &mut Vec<u8>,
    head: &[u8],
    seq: &[u8],
    phred_raw: &[u8],
    total_segments: usize,
    segment_idx: usize,
) {
    if total_segments <= 1 {
        append_fastq_phred(out, head, seq, phred_raw);
        return;
    }

    let mut num_buf = [0u8; 20];
    let num_bytes = format_usize(segment_idx + 1, &mut num_buf);
    let split = memchr::memchr2(b' ', b'\t', head).unwrap_or(head.len());
    let (id, rest) = head.split_at(split);
    const SEG_PREFIX: &[u8] = b"_segment_";

    let total = head.len() + SEG_PREFIX.len() + num_bytes.len() + seq.len() + phred_raw.len() + 6;
    out.reserve(total);
    let start = out.len();
    let spare = out.spare_capacity_mut();
    let dst = spare.as_mut_ptr().cast::<u8>();
    let mut p = 0usize;
    // SAFETY: `out.reserve(total)` guarantees at least `total` writable bytes starting at `dst`,
    // none of which overlap any input slice.
    unsafe {
        *dst.add(p) = b'@';
        p += 1;
        std::ptr::copy_nonoverlapping(id.as_ptr(), dst.add(p), id.len());
        p += id.len();
        std::ptr::copy_nonoverlapping(SEG_PREFIX.as_ptr(), dst.add(p), SEG_PREFIX.len());
        p += SEG_PREFIX.len();
        std::ptr::copy_nonoverlapping(num_bytes.as_ptr(), dst.add(p), num_bytes.len());
        p += num_bytes.len();
        std::ptr::copy_nonoverlapping(rest.as_ptr(), dst.add(p), rest.len());
        p += rest.len();
        *dst.add(p) = b'\n';
        p += 1;
        std::ptr::copy_nonoverlapping(seq.as_ptr(), dst.add(p), seq.len());
        p += seq.len();
        std::ptr::copy_nonoverlapping(b"\n+\n".as_ptr(), dst.add(p), 3);
        p += 3;
    }
    simd::raw_to_phred33_clamped_uninit(phred_raw, &mut spare[p..p + phred_raw.len()]);
    p += phred_raw.len();
    spare[p].write(b'\n');
    p += 1;
    debug_assert_eq!(p, total);
    // SAFETY: all `total` bytes in `spare[..total]` have been initialized above.
    unsafe {
        out.set_len(start + total);
    }
}

#[inline]
fn format_usize(mut n: usize, buf: &mut [u8; 20]) -> &[u8] {
    let mut i = buf.len();
    loop {
        i -= 1;
        buf[i] = b'0' + (n % 10) as u8;
        n /= 10;
        if n == 0 {
            break;
        }
    }
    &buf[i..]
}

/// FASTQ writer over any [`Write`], with optional compression.
///
/// [`Writer::new`] writes plain text; a [`WriterBuilder`] sets the compression, applied on the
/// calling thread or, with a worker count, as BGZF on several threads.
/// [`finish`](Self::finish) must be called to end the compressed stream (the BGZF end-of-file
/// marker, the gzip trailer, or the end of the Zstandard frame) and to observe errors.
///
/// Each record is formatted into an internal buffer and passed on with one `write_all` call.
/// Uncompressed output is not buffered further; wrap unbuffered sinks such as [`File`] in a
/// [`BufWriter`] (as [`WriterBuilder::build_from_path`] does).
///
/// The writer also implements [`Write`]: bytes written that way, for example batches formatted
/// with [`append_fastq_ascii`] on worker threads, are compressed and written unchanged. With BGZF
/// output, batches can instead be compressed on the worker threads with
/// [`okazaki_bgzf::encode_blocks`] and passed to [`write_bgzf_blocks`](Self::write_bgzf_blocks).
///
/// # Example
///
/// ```
/// use std::io::Read;
///
/// use okazaki_fastq::{Compression, CompressionLevel, Record, RecordRef, WriterBuilder};
///
/// let mut writer = WriterBuilder::new()
///     .set_compression(Compression::Bgzf)
///     .set_compression_level(CompressionLevel::FAST)
///     .build_from_writer(Vec::new())?;
/// writer.write_record(RecordRef::new(b"r1", b"ACGT", b"IIII"))?;
/// let bgzf = writer.finish()?;
///
/// let mut reader = okazaki_fastq::Reader::from_compressed(std::io::Cursor::new(bgzf))?;
/// let mut record = Record::default();
/// assert!(reader.read_record(&mut record)?);
/// assert_eq!(record.as_ref().id(), b"r1");
/// # Ok::<(), std::io::Error>(())
/// ```
pub struct Writer<W: Write> {
    sink: Sink<W>,
    compression: Compression,
    level: CompressionLevel,
    scratch: Vec<u8>,
}

/// Output stream of a [`Writer`].
enum Sink<W: Write> {
    Plain(W),
    Bgzf(BgzfWriter<W>),
    MultithreadedBgzf(MultithreadedWriter<W>),
    Gzip(GzEncoder<W>),
    #[cfg(feature = "zstd")]
    Zstd(zstd::stream::write::Encoder<'static, W>),
}

impl<W: Write> fmt::Debug for Writer<W> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let sink = match self.sink {
            Sink::Plain(_) => "plain",
            Sink::Bgzf(_) => "bgzf",
            Sink::MultithreadedBgzf(_) => "multithreaded bgzf",
            Sink::Gzip(_) => "gzip",
            #[cfg(feature = "zstd")]
            Sink::Zstd(_) => "zstd",
        };
        f.debug_struct("Writer")
            .field("sink", &sink)
            .field("level", &self.level)
            .finish_non_exhaustive()
    }
}

impl<W: Write> Writer<W> {
    /// Creates a writer of plain FASTQ text over `inner`.
    pub fn new(inner: W) -> Self {
        Self::from_sink(
            Sink::Plain(inner),
            Compression::Plain,
            CompressionLevel::DEFAULT,
        )
    }

    /// Creates a writer over `inner` that compresses its output as `compression`, on the
    /// calling thread, at `level`; see [`WriterBuilder::set_compression_level`].
    fn compressed(inner: W, compression: Compression, level: CompressionLevel) -> io::Result<Self> {
        let sink = match compression {
            Compression::Plain => Sink::Plain(inner),
            Compression::Bgzf => Sink::Bgzf(BgzfWriter::with_level(inner, level)),
            Compression::Gzip => {
                let flate_level = flate2::Compression::new(u32::from(level.get().min(9)));
                Sink::Gzip(GzEncoder::new(inner, flate_level))
            },
            Compression::Zstd => zstd_sink(inner, level)?,
        };
        Ok(Self::from_sink(sink, compression, level))
    }

    fn from_sink(sink: Sink<W>, compression: Compression, level: CompressionLevel) -> Self {
        Self {
            sink,
            compression,
            level,
            scratch: Vec::with_capacity(64 * 1024),
        }
    }

    /// Returns the compression of the output. Gzip output compressed on several threads is
    /// reported as [`Compression::Bgzf`], the format written.
    pub fn compression(&self) -> Compression {
        self.compression
    }

    /// Returns the compression level of the output.
    pub fn compression_level(&self) -> CompressionLevel {
        self.level
    }

    /// Returns the BGZF compression level if the output is BGZF, that is if
    /// [`write_bgzf_blocks`](Self::write_bgzf_blocks) accepts pre-compressed blocks.
    pub(crate) fn bgzf_level(&self) -> Option<CompressionLevel> {
        matches!(self.sink, Sink::Bgzf(_) | Sink::MultithreadedBgzf(_)).then_some(self.level)
    }

    /// Writes one record whose qualities are already ASCII Phred+33 (see
    /// [`append_fastq_ascii`]).
    ///
    /// # Errors
    ///
    /// Returns any error from compressing or from the inner writer.
    pub fn write_record_ascii(
        &mut self,
        head: &[u8],
        seq: &[u8],
        qual_ascii: &[u8],
    ) -> io::Result<()> {
        self.scratch.clear();
        append_fastq_ascii(&mut self.scratch, head, seq, qual_ascii);
        self.sink.write_all(&self.scratch)
    }

    /// Writes one record as it was read.
    ///
    /// # Errors
    ///
    /// Returns any error from compressing or from the inner writer.
    pub fn write_record(&mut self, record: RecordRef<'_>) -> io::Result<()> {
        self.write_record_ascii(record.head(), record.sequence(), record.quality_scores())
    }

    /// Writes one record with raw Phred qualities, clamped to 93 and converted to Phred+33 (see
    /// [`append_fastq_phred`]).
    ///
    /// # Errors
    ///
    /// Returns any error from compressing or from the inner writer.
    pub fn write_record_phred(
        &mut self,
        head: &[u8],
        seq: &[u8],
        phred_raw: &[u8],
    ) -> io::Result<()> {
        self.scratch.clear();
        append_fastq_phred(&mut self.scratch, head, seq, phred_raw);
        self.sink.write_all(&self.scratch)
    }

    /// Writes complete BGZF blocks, compressed elsewhere with [`okazaki_bgzf::encode_blocks`]
    /// (for example on worker threads, at [`compression_level`](Self::compression_level)), after
    /// everything written so far.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the output is not BGZF (plain, single-threaded
    /// gzip, or Zstandard) or if `blocks` is not a sequence of complete BGZF blocks, and any
    /// error from compressing or writing.
    pub fn write_bgzf_blocks(&mut self, blocks: &[u8]) -> io::Result<()> {
        match &mut self.sink {
            Sink::Bgzf(w) => w.write_compressed_blocks(blocks),
            Sink::MultithreadedBgzf(w) => w.write_compressed_blocks(blocks),
            _ => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "pre-compressed BGZF blocks need a BGZF FASTQ writer",
            )),
        }
    }

    /// Ends the compressed stream (BGZF end-of-file marker, gzip trailer, or end of the
    /// Zstandard frame), flushes, and returns the inner writer.
    ///
    /// # Errors
    ///
    /// Returns any error from compressing the remaining data, writing, or flushing.
    pub fn finish(self) -> io::Result<W> {
        let mut inner = match self.sink {
            Sink::Plain(w) => w,
            Sink::Bgzf(w) => w.finish()?,
            Sink::MultithreadedBgzf(w) => w.finish()?,
            Sink::Gzip(w) => w.finish()?,
            #[cfg(feature = "zstd")]
            Sink::Zstd(w) => w.finish()?,
        };
        inner.flush()?;
        Ok(inner)
    }
}

impl Writer<BufWriter<File>> {
    /// Creates (or truncates) the FASTQ file at `path`, compressed as its extension says, at
    /// the default level, on the calling thread; see [`WriterBuilder::build_from_path`].
    ///
    /// # Errors
    ///
    /// As for [`WriterBuilder::build_from_path`].
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        WriterBuilder::new().build_from_path(path)
    }
}

impl<W: Write> Write for Writer<W> {
    /// Compresses and writes `buf`, which must be formatted FASTQ text, unchanged.
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.sink.write(buf)
    }

    fn write_all(&mut self, buf: &[u8]) -> io::Result<()> {
        self.sink.write_all(buf)
    }

    /// Flushes compressed data written so far to the inner writer and flushes it. For gzip and
    /// Zstandard output this ends the current compressed block early.
    fn flush(&mut self) -> io::Result<()> {
        self.sink.flush()
    }
}

impl<W: Write> Write for Sink<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            Self::Plain(w) => w.write(buf),
            Self::Bgzf(w) => w.write(buf),
            Self::MultithreadedBgzf(w) => w.write(buf),
            Self::Gzip(w) => w.write(buf),
            #[cfg(feature = "zstd")]
            Self::Zstd(w) => w.write(buf),
        }
    }

    fn write_all(&mut self, buf: &[u8]) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.write_all(buf),
            Self::Bgzf(w) => w.write_all(buf),
            Self::MultithreadedBgzf(w) => w.write_all(buf),
            Self::Gzip(w) => w.write_all(buf),
            #[cfg(feature = "zstd")]
            Self::Zstd(w) => w.write_all(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.flush(),
            Self::Bgzf(w) => w.flush(),
            Self::MultithreadedBgzf(w) => w.flush(),
            Self::Gzip(w) => w.flush(),
            #[cfg(feature = "zstd")]
            Self::Zstd(w) => w.flush(),
        }
    }
}

/// Starts a Zstandard frame with a content checksum, as the `zstd` command-line tool writes by
/// default, at `level` clamped to `1..=22`.
#[cfg(feature = "zstd")]
fn zstd_sink<W: Write>(inner: W, level: CompressionLevel) -> io::Result<Sink<W>> {
    let level = i32::from(level.get()).clamp(1, 22);
    let mut encoder = zstd::stream::write::Encoder::new(inner, level)?;
    encoder.include_checksum(true)?;
    Ok(Sink::Zstd(encoder))
}

/// Reports that Zstandard output needs the `zstd` feature.
#[cfg(not(feature = "zstd"))]
fn zstd_sink<W: Write>(_inner: W, _level: CompressionLevel) -> io::Result<Sink<W>> {
    Err(io::Error::new(
        io::ErrorKind::Unsupported,
        "writing Zstandard output requires the `zstd` feature of okazaki-fastq",
    ))
}

/// Builder for a [`Writer`] with compression chosen from a file name or set explicitly, and
/// optional multithreaded BGZF compression.
///
/// ```
/// use std::num::NonZeroUsize;
///
/// use okazaki_fastq::{Compression, RecordRef, WriterBuilder};
///
/// let mut writer = WriterBuilder::new()
///     .set_compression(Compression::Gzip)
///     .set_worker_count(NonZeroUsize::new(2).unwrap())
///     .build_from_writer(Vec::new())?;
/// // Gzip output compressed on several threads is BGZF, which is valid gzip.
/// assert_eq!(writer.compression(), Compression::Bgzf);
/// writer.write_record(RecordRef::new(b"r1", b"ACGT", b"IIII"))?;
/// let out = writer.finish()?;
/// assert!(okazaki_bgzf::is_bgzf(&out));
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone, Default)]
pub struct WriterBuilder {
    compression: Option<Compression>,
    level: Option<CompressionLevel>,
    worker_count: Option<NonZeroUsize>,
}

impl WriterBuilder {
    /// Creates a builder: compression from the file extension (or none for
    /// [`build_from_writer`](Self::build_from_writer)), the default level, one thread.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the compression of the output, overriding the file extension.
    #[must_use]
    pub fn set_compression(mut self, compression: Compression) -> Self {
        self.compression = Some(compression);
        self
    }

    /// Sets the compression level (default [`CompressionLevel::DEFAULT`]).
    ///
    /// The level is ignored for plain output and capped at 9 for gzip output; for Zstandard it is
    /// the Zstandard level, with level 0 mapped to 1, and the frame carries a content checksum.
    /// BGZF output is valid gzip as well, and can be decoded in parallel.
    #[must_use]
    pub fn set_compression_level(mut self, level: CompressionLevel) -> Self {
        self.level = Some(level);
        self
    }

    /// Compresses BGZF and gzip output on `worker_count` threads with an
    /// [`okazaki_bgzf::MultithreadedWriter`]. Gzip output is then written as BGZF, which is valid
    /// multi-member gzip. Plain and Zstandard output are written on the calling thread.
    #[must_use]
    pub fn set_worker_count(mut self, worker_count: NonZeroUsize) -> Self {
        self.worker_count = Some(worker_count);
        self
    }

    /// Creates (or truncates) the file at `path`, buffered with a 1 MiB [`BufWriter`], and
    /// builds a writer over it.
    ///
    /// Unless set with [`set_compression`](Self::set_compression), the compression follows the
    /// extension: `.gz`, `.bgz` and `.bgzf` are BGZF, which is valid gzip that readers can
    /// decode in parallel and index, as `bgzip` and `okazaki::fastx::create` write it; `.zst` is
    /// Zstandard, and anything else is plain text. Set [`Compression::Gzip`] for single-member
    /// gzip.
    ///
    /// # Errors
    ///
    /// Returns any error from [`File::create`], and the errors listed for
    /// [`build_from_writer`](Self::build_from_writer).
    pub fn build_from_path(self, path: impl AsRef<Path>) -> io::Result<Writer<BufWriter<File>>> {
        let path = path.as_ref();
        let compression = self
            .compression
            .unwrap_or_else(|| compression_from_extension(path));
        #[cfg(not(feature = "zstd"))]
        if compression == Compression::Zstd {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "writing Zstandard output requires the `zstd` feature of okazaki-fastq",
            ));
        }
        let file = BufWriter::with_capacity(OUTPUT_BUF_BYTES, File::create(path)?);
        self.set_compression(compression).build_from_writer(file)
    }

    /// Builds a writer over `inner`, uncompressed unless set with
    /// [`set_compression`](Self::set_compression).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::Unsupported`] for Zstandard output without the `zstd` feature,
    /// and any error from setting up the Zstandard encoder.
    pub fn build_from_writer<W: Write + Send + 'static>(self, inner: W) -> io::Result<Writer<W>> {
        let compression = self.compression.unwrap_or(Compression::Plain);
        let level = self.level.unwrap_or_default();
        match (compression, self.worker_count) {
            (Compression::Bgzf | Compression::Gzip, Some(workers)) => {
                let sink = okazaki_bgzf::WriterBuilder::new()
                    .set_worker_count(workers)
                    .set_compression_level(level)
                    .build_from_writer(inner)?;
                Ok(Writer::from_sink(
                    Sink::MultithreadedBgzf(sink),
                    Compression::Bgzf,
                    level,
                ))
            },
            _ => Writer::compressed(inner, compression, level),
        }
    }
}

/// The compression a FASTQ file name asks for.
fn compression_from_extension(path: &Path) -> Compression {
    match path.extension().and_then(|e| e.to_str()) {
        Some(ext)
            if ext.eq_ignore_ascii_case("gz")
                || ext.eq_ignore_ascii_case("bgz")
                || ext.eq_ignore_ascii_case("bgzf") =>
        {
            Compression::Bgzf
        },
        Some(ext) if ext.eq_ignore_ascii_case("zst") => Compression::Zstd,
        _ => Compression::Plain,
    }
}
