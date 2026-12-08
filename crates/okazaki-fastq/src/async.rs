//! Asynchronous FASTQ reading and writing on Tokio (feature `async`).
//!
//! [`Reader`] parses FASTQ from any Tokio [`AsyncRead`] with the same parser, buffering and
//! error behaviour as the blocking [`Reader`](crate::Reader): records are scanned
//! in the reader's buffer and copied into a [`Record`] or a [`RecordBatch`].
//!
//! [`Writer`] formats records like the blocking [`Writer`](crate::Writer) and writes
//! them as plain text, BGZF, gzip, or (with the `zstd` feature) Zstandard, as set with a
//! [`WriterBuilder`].
//!
//! Compressed input is decoded by a streaming asynchronous decoder placed in front of the
//! parser, chosen from the leading bytes of the input by [`ReaderBuilder`],
//! [`Reader::from_path`] and [`Reader::from_compressed`]:
//!
//! - BGZF: [`okazaki_bgzf::r#async::Reader`](BgzfReader), which checks the CRC-32 of every block.
//! - Other gzip: `async-compression`'s gzip decoder, accepting concatenated members. Unlike the
//!   blocking reader it does not accept zero padding after the last member.
//! - Zstandard: `async-compression`'s zstd decoder, with the `zstd` feature; without it the input
//!   fails with [`io::ErrorKind::Unsupported`].
//!
//! Decompression and parsing run on the task that polls the reader; nothing is moved to a
//! blocking thread pool. The parallel decoders of [`ParallelReader`](crate::ParallelReader)
//! are not used.
//!
//! # Example
//!
//! ```
//! # #[tokio::main(flavor = "current_thread")]
//! # async fn main() -> std::io::Result<()> {
//! use okazaki_fastq::Record;
//! use okazaki_fastq::r#async::Reader;
//!
//! let input = b"@r1\nACGT\n+\nIIII\n@r2\nGG\n+\n!!\n";
//! let mut reader = Reader::new(&input[..]);
//! let mut record = Record::default();
//! let mut ids = Vec::new();
//! while reader.read_record(&mut record).await? {
//!     ids.push(record.as_ref().id().to_vec());
//! }
//! assert_eq!(ids, [b"r1".to_vec(), b"r2".to_vec()]);
//! # Ok(())
//! # }
//! ```

use std::fmt;
use std::io::{self, Cursor};
use std::path::Path;
use std::pin::Pin;

use async_compression::tokio::bufread::GzipDecoder;
use okazaki_bgzf::EofBlockStatus;
use okazaki_bgzf::r#async::Reader as BgzfReader;
use tokio::io::{AsyncRead, AsyncReadExt, AsyncWrite, AsyncWriteExt, BufReader};

use crate::reader::{
    Compression, MAGIC_LEN, Multiline, RecordBatch, ScanState, detect_compression,
};
use crate::record::{Record, RecordRef};
use crate::scan::QualityLines;
use crate::writer::{append_fastq_ascii, append_fastq_phred};

/// Decoded input of [`Reader::from_path`] and [`Reader::from_compressed`].
pub type Decompressed = BufReader<Pin<Box<dyn AsyncRead + Send>>>;

/// Decoder of compressed input, before buffering.
type Decoder = Pin<Box<dyn AsyncRead + Send>>;

/// An asynchronous FASTQ reader.
///
/// Accepts the same input as [`Reader`](crate::Reader): `\n` and `\r\n` line
/// endings, an optional header after `+`, a final record without a trailing newline, and blank
/// lines at the end of the input, and with [`set_multiline`](Self::set_multiline) line-wrapped
/// records. On malformed input, every record preceding the defect is returned first; the error is
/// reported after them and repeated by all later calls.
pub struct Reader<R> {
    inner: R,
    state: ScanState,
    /// Multi-line parser, used when multi-line mode is enabled.
    ml: Multiline,
    /// Whether BGZF input ended without the end-of-file marker block.
    eof_status: EofBlockStatus,
}

impl<R> fmt::Debug for Reader<R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Reader").finish_non_exhaustive()
    }
}

impl<R: AsyncRead + Unpin> Reader<R> {
    /// Creates a reader over uncompressed FASTQ `inner` with a 256 KiB initial buffer.
    pub fn new(inner: R) -> Self {
        Self::with_capacity(inner, 256 * 1024)
    }

    /// Creates a reader over uncompressed FASTQ `inner` with an initial buffer of `cap` bytes
    /// (at least 64 KiB).
    ///
    /// The buffer doubles whenever one record does not fit, up to 4 GiB.
    pub fn with_capacity(inner: R, cap: usize) -> Self {
        Self {
            inner,
            state: ScanState::with_capacity(cap),
            ml: Multiline::new(),
            eof_status: EofBlockStatus::default(),
        }
    }

    /// Returns `true` if the input is BGZF, has been read to its end, and ended right after a
    /// block holding data, without the BGZF end-of-file marker block, as for the blocking
    /// [`Reader::eof_block_missing`](crate::Reader::eof_block_missing). Such input is read to
    /// its end. Always `false` for a reader created with [`new`](Self::new).
    pub fn eof_block_missing(&self) -> bool {
        self.eof_status.eof_block_missing()
    }

    /// Returns a handle that reports what [`eof_block_missing`](Self::eof_block_missing) does,
    /// and stays valid after [`into_inner`](Self::into_inner).
    pub fn eof_block_status(&self) -> EofBlockStatus {
        self.eof_status.clone()
    }

    /// Enables or disables multi-line FASTQ parsing (default `false`), as
    /// [`Reader::set_multiline`](crate::Reader::set_multiline) does for the blocking reader.
    ///
    /// When `true`, [`read_record`](Self::read_record) and [`read_batch`](Self::read_batch)
    /// concatenate line-wrapped sequences up to the `+` separator line and line-wrapped qualities
    /// until their length matches the sequence length. Multi-line mode can be enabled after
    /// records have been read; a record that the 4-line parser has already rejected is then
    /// parsed again in multi-line mode.
    pub fn set_multiline(&mut self, enabled: bool) {
        self.ml.set_enabled(&mut self.state, enabled);
    }

    /// Returns whether multi-line FASTQ parsing is enabled.
    #[inline]
    pub fn multiline(&self) -> bool {
        self.ml.enabled()
    }

    /// Sets whether every quality line is searched for its end (default `true`); `false` is a
    /// faster mode for trusted input that checks malformed input less. See
    /// [`Reader::set_scan_quality_lines`](crate::Reader::set_scan_quality_lines) for what it
    /// accepts.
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

    /// Refills the buffer and scans it. With `fill_full`, reads until the buffer is full or the
    /// input ends, as [`read_batch`](Self::read_batch) wants whole batches; otherwise one read
    /// is enough, so records are returned as soon as they arrive.
    async fn refill_and_scan(&mut self, fill_full: bool) -> io::Result<bool> {
        self.state.start_refill()?;
        loop {
            if let Some(found) = self.state.prepare_fill()? {
                return Ok(found);
            }
            while !self.state.spare().is_empty() {
                match self.inner.read(self.state.spare()).await {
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

    /// Reads the next FASTQ record into `dst` (reusing its buffers).
    /// Returns `Ok(true)` if a record was read, or `Ok(false)` on clean EOF.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for
    /// [`Reader::read_record`](crate::Reader::read_record).
    pub async fn read_record(&mut self, dst: &mut Record) -> io::Result<bool> {
        if let Some(pending) = self.ml.take_pending() {
            *dst = pending;
            return Ok(true);
        }
        if self.ml.enabled() {
            return self.read_record_multiline(dst).await;
        }
        if !self.state.has_pending() && !self.refill_and_scan(false).await? {
            return Ok(false);
        }
        self.state.take_record(dst);
        Ok(true)
    }

    /// Fills `batch` with the complete FASTQ records held in the internal buffer, refilling it
    /// first if none remain (clearing `batch` first). Returns the number of records loaded (`0`
    /// on EOF).
    ///
    /// A refill reads until the internal buffer is full or the input ends, so on a stream that
    /// stalls, records already received wait for more input; [`read_record`](Self::read_record)
    /// returns each record as soon as it is complete.
    ///
    /// In multi-line mode, records are parsed one at a time and normalized into 4-line records
    /// in `batch`, as by the blocking [`Reader::read_batch`](crate::Reader::read_batch). If the
    /// returned future is dropped before it completes, the records already moved into `batch`
    /// are not returned again.
    ///
    /// # Errors
    ///
    /// Same as [`read_record`](Self::read_record).
    pub async fn read_batch(&mut self, batch: &mut RecordBatch) -> io::Result<usize> {
        batch.clear();
        if self.ml.reads_batches() {
            return self.read_batch_multiline(batch).await;
        }
        if !self.state.has_pending() && !self.refill_and_scan(true).await? {
            return Ok(0);
        }
        Ok(self.state.take_batch(batch))
    }

    async fn read_record_multiline(&mut self, dst: &mut Record) -> io::Result<bool> {
        loop {
            if let Some(found) = self.ml.read_record(&mut self.state, dst)? {
                return Ok(found);
            }
            loop {
                match self.inner.read(self.state.spare()).await {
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

    async fn read_batch_multiline(&mut self, batch: &mut RecordBatch) -> io::Result<usize> {
        let mut rec = Record::default();
        loop {
            let got = match self.ml.take_pending() {
                Some(pending) => {
                    rec = pending;
                    true
                },
                None => match self.read_record_multiline(&mut rec).await {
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
}

impl Reader<Decompressed> {
    /// Opens a FASTQ file, detecting plain, BGZF, gzip and Zstandard input from its first
    /// bytes; see [`ReaderBuilder::build_from_path`].
    ///
    /// # Errors
    ///
    /// As for [`ReaderBuilder::build_from_path`].
    pub async fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        ReaderBuilder::new().build_from_path(path).await
    }

    /// Creates a reader over possibly compressed FASTQ `inner`, detecting the format from its
    /// first bytes; see [`ReaderBuilder::build_from_reader`].
    ///
    /// # Errors
    ///
    /// As for [`ReaderBuilder::build_from_reader`].
    pub async fn from_compressed<R>(inner: R) -> io::Result<Self>
    where
        R: AsyncRead + Send + Unpin + 'static,
    {
        ReaderBuilder::new().build_from_reader(inner).await
    }
}

/// Builder for an asynchronous [`Reader`] over compressed input, as
/// [`ReaderBuilder`](crate::ReaderBuilder) is for the blocking reader.
///
/// The compression is detected from the first bytes of the input (see [`detect_compression`]).
/// BGZF input that ends without the BGZF end-of-file marker block is read to its end and
/// reported by [`Reader::eof_block_missing`], as htslib reads it with a warning;
/// [`set_require_eof_block(true)`](Self::set_require_eof_block) makes it an error.
///
/// ```
/// # #[tokio::main(flavor = "current_thread")]
/// # async fn main() -> std::io::Result<()> {
/// use okazaki_fastq::r#async::ReaderBuilder;
///
/// let mut reader = ReaderBuilder::new()
///     .set_require_eof_block(true)
///     .build_from_reader(&b"@r1\nACGT\n+\nIIII\n"[..])
///     .await?;
/// let mut record = okazaki_fastq::Record::default();
/// assert!(reader.read_record(&mut record).await?);
/// # Ok(())
/// # }
/// ```
#[derive(Debug, Clone, Default)]
#[non_exhaustive]
pub struct ReaderBuilder {
    require_eof_block: bool,
    multiline: bool,
}

impl ReaderBuilder {
    /// Creates a builder that detects the compression and reads BGZF input without the
    /// end-of-file marker block.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets whether BGZF input must end with the BGZF end-of-file marker block (default
    /// `false`).
    ///
    /// By default, input that ends right after a complete block is read to that point, and
    /// [`Reader::eof_block_missing`] reports it. With `true` it fails with
    /// [`io::ErrorKind::UnexpectedEof`] after the records before the end. Input cut inside a
    /// block is an error either way.
    #[must_use]
    pub fn set_require_eof_block(mut self, require: bool) -> Self {
        self.require_eof_block = require;
        self
    }

    /// Enables or disables multi-line FASTQ parsing (default `false`); see
    /// [`Reader::set_multiline`].
    #[must_use]
    pub fn set_multiline(mut self, enabled: bool) -> Self {
        self.multiline = enabled;
        self
    }

    /// Opens the file at `path` and builds a reader over it.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened or read, and the errors listed for
    /// [`build_from_reader`](Self::build_from_reader).
    pub async fn build_from_path(self, path: impl AsRef<Path>) -> io::Result<Reader<Decompressed>> {
        let file = tokio::fs::File::open(path).await?;
        self.build_from_reader(file).await
    }

    /// Builds a reader over `inner`, detecting its compression from the first bytes, which are
    /// passed on to the decoder.
    ///
    /// # Errors
    ///
    /// Returns any error from reading the first bytes of `inner`, and
    /// [`io::ErrorKind::Unsupported`] for Zstandard input without the `zstd` feature. Errors in the
    /// compressed data are returned by the reader as it reads.
    pub async fn build_from_reader<R>(self, inner: R) -> io::Result<Reader<Decompressed>>
    where
        R: AsyncRead + Send + Unpin + 'static,
    {
        let (stream, eof_status) = decompress(inner, self.require_eof_block).await?;
        let mut reader = Reader::new(stream);
        reader.eof_status = eof_status;
        reader.set_multiline(self.multiline);
        Ok(reader)
    }
}

/// Detects the compression of `inner` from its first bytes and returns a stream of the
/// decompressed data, with the end-of-file marker status of a BGZF decoder.
async fn decompress<R>(
    mut inner: R,
    require_eof_block: bool,
) -> io::Result<(Decompressed, EofBlockStatus)>
where
    R: AsyncRead + Send + Unpin + 'static,
{
    let mut magic = Vec::with_capacity(MAGIC_LEN);
    while magic.len() < MAGIC_LEN {
        let mut chunk = [0u8; MAGIC_LEN];
        let n = inner.read(&mut chunk[..MAGIC_LEN - magic.len()]).await?;
        if n == 0 {
            break;
        }
        magic.extend_from_slice(&chunk[..n]);
    }
    let compression = detect_compression(&magic);
    let stream = Cursor::new(magic).chain(inner);
    let mut eof_status = EofBlockStatus::default();
    let decoded: Decoder = match compression {
        Compression::Plain => Box::pin(stream),
        Compression::Bgzf => {
            let mut reader = BgzfReader::new(stream);
            reader.set_require_eof_block(require_eof_block);
            eof_status = reader.eof_block_status();
            Box::pin(reader)
        },
        Compression::Gzip => {
            let mut decoder = GzipDecoder::new(BufReader::new(stream));
            decoder.multiple_members(true);
            Box::pin(decoder)
        },
        Compression::Zstd => zstd_decoder(stream)?,
    };
    Ok((BufReader::new(decoded), eof_status))
}

/// Opens an asynchronous Zstandard decoder accepting concatenated frames.
#[cfg(feature = "zstd")]
fn zstd_decoder<R: AsyncRead + Send + Unpin + 'static>(inner: R) -> io::Result<Decoder> {
    let mut decoder = async_compression::tokio::bufread::ZstdDecoder::new(BufReader::new(inner));
    decoder.multiple_members(true);
    Ok(Box::pin(decoder))
}

/// Reports that Zstandard input needs the `zstd` feature.
#[cfg(not(feature = "zstd"))]
fn zstd_decoder<R: AsyncRead + Send + Unpin + 'static>(_inner: R) -> io::Result<Decoder> {
    Err(io::Error::new(
        io::ErrorKind::Unsupported,
        "reading Zstandard input requires the `zstd` feature of okazaki-fastq",
    ))
}

/// Bytes formatted before they are handed to the output stream.
const WRITE_BUF_BYTES: usize = 1 << 16;

/// Compressed or plain output stream of a [`Writer`].
enum Output<W> {
    Plain(W),
    Bgzf(okazaki_bgzf::r#async::Writer<W>),
    Gzip(async_compression::tokio::write::GzipEncoder<W>),
    #[cfg(feature = "zstd")]
    Zstd(async_compression::tokio::write::ZstdEncoder<W>),
}

impl<W: AsyncWrite + Unpin> Output<W> {
    async fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        match self {
            Self::Plain(w) => w.write(bytes).await,
            Self::Bgzf(w) => w.write(bytes).await,
            Self::Gzip(w) => w.write(bytes).await,
            #[cfg(feature = "zstd")]
            Self::Zstd(w) => w.write(bytes).await,
        }
    }
}

/// An asynchronous FASTQ writer for plain, BGZF, gzip, and (with the `zstd` feature) Zstandard
/// output.
///
/// Records are formatted like those of the blocking [`Writer`](crate::Writer) and
/// buffered; compression runs on the polling task. Call [`Writer::finish`] to write the BGZF
/// end-of-file marker, the gzip trailer, or the end of the Zstandard frame.
///
/// # Example
///
/// ```
/// # #[tokio::main(flavor = "current_thread")]
/// # async fn main() -> std::io::Result<()> {
/// use okazaki_bgzf::CompressionLevel;
/// use okazaki_fastq::r#async::{Reader, WriterBuilder};
/// use okazaki_fastq::{Compression, Record};
///
/// let mut writer = WriterBuilder::new()
///     .set_compression(Compression::Gzip)
///     .set_compression_level(CompressionLevel::FAST)
///     .build_from_writer(Vec::new())?;
/// writer.write_record_ascii(b"r1", b"ACGT", b"IIII").await?;
/// let gz = writer.finish().await?;
///
/// let mut reader = Reader::from_compressed(std::io::Cursor::new(gz)).await?;
/// let mut record = Record::default();
/// assert!(reader.read_record(&mut record).await?);
/// assert_eq!(record.as_ref().sequence(), b"ACGT");
/// # Ok(())
/// # }
/// ```
pub struct Writer<W> {
    out: Output<W>,
    buf: Vec<u8>,
    written: usize,
}

impl<W> fmt::Debug for Writer<W> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let kind = match &self.out {
            Output::Plain(_) => "plain",
            Output::Bgzf(_) => "bgzf",
            Output::Gzip(_) => "gzip",
            #[cfg(feature = "zstd")]
            Output::Zstd(_) => "zstd",
        };
        f.debug_struct("Writer")
            .field("output", &kind)
            .field("buffered", &(self.buf.len() - self.written))
            .finish()
    }
}

/// Builder for an asynchronous FASTQ [`Writer`] with a compression and compression level.
///
/// The compression level is ignored for plain output and capped at 9 for gzip; for Zstandard it
/// is the Zstandard level, with 0 mapped to 1.
///
/// ```
/// # #[tokio::main(flavor = "current_thread")]
/// # async fn main() -> std::io::Result<()> {
/// use okazaki_fastq::Compression;
/// use okazaki_fastq::r#async::WriterBuilder;
///
/// let mut writer = WriterBuilder::new()
///     .set_compression(Compression::Bgzf)
///     .build_from_writer(Vec::new())?;
/// writer.write_record_ascii(b"r1", b"ACGT", b"IIII").await?;
/// assert!(okazaki_bgzf::is_bgzf(&writer.finish().await?));
/// # Ok(())
/// # }
/// ```
#[derive(Debug, Clone, Default)]
pub struct WriterBuilder {
    compression: Option<Compression>,
    level: okazaki_bgzf::CompressionLevel,
}

impl WriterBuilder {
    /// Creates a builder of uncompressed output at the default level.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the compression of the output (default [`Compression::Plain`]).
    #[must_use]
    pub fn set_compression(mut self, compression: Compression) -> Self {
        self.compression = Some(compression);
        self
    }

    /// Sets the compression level (default [`okazaki_bgzf::CompressionLevel::DEFAULT`]).
    #[must_use]
    pub fn set_compression_level(mut self, level: okazaki_bgzf::CompressionLevel) -> Self {
        self.level = level;
        self
    }

    /// Builds a writer over `writer`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::Unsupported`] for [`Compression::Zstd`] without the `zstd`
    /// feature.
    pub fn build_from_writer<W: AsyncWrite + Unpin>(self, writer: W) -> io::Result<Writer<W>> {
        Writer::compressed(
            writer,
            self.compression.unwrap_or(Compression::Plain),
            self.level,
        )
    }
}

impl<W: AsyncWrite + Unpin> Writer<W> {
    /// Creates a writer of uncompressed FASTQ; see [`WriterBuilder`] for compressed output.
    pub fn new(inner: W) -> Self {
        Self {
            out: Output::Plain(inner),
            buf: Vec::with_capacity(WRITE_BUF_BYTES),
            written: 0,
        }
    }

    /// Creates a writer that compresses its output as `compression` at `level`; see
    /// [`WriterBuilder`].
    fn compressed(
        inner: W,
        compression: Compression,
        level: okazaki_bgzf::CompressionLevel,
    ) -> io::Result<Self> {
        use async_compression::Level;
        let out = match compression {
            Compression::Plain => Output::Plain(inner),
            Compression::Bgzf => {
                Output::Bgzf(okazaki_bgzf::r#async::Writer::with_level(inner, level))
            },
            Compression::Gzip => {
                let q = Level::Precise(i32::from(level.get().min(9)));
                Output::Gzip(async_compression::tokio::write::GzipEncoder::with_quality(
                    inner, q,
                ))
            },
            #[cfg(feature = "zstd")]
            Compression::Zstd => {
                let q = Level::Precise(i32::from(level.get().max(1)));
                Output::Zstd(async_compression::tokio::write::ZstdEncoder::with_quality(
                    inner, q,
                ))
            },
            #[cfg(not(feature = "zstd"))]
            Compression::Zstd => {
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    "Zstandard output requires the `zstd` feature",
                ));
            },
        };
        Ok(Self {
            out,
            buf: Vec::with_capacity(WRITE_BUF_BYTES),
            written: 0,
        })
    }

    /// Drains `self.buf[self.written..]` to `self.out`, advancing `self.written` after each write
    /// so a cancelled or interrupted drain never duplicates bytes.
    async fn drain_buf(&mut self) -> io::Result<()> {
        while self.written < self.buf.len() {
            match self.out.write(&self.buf[self.written..]).await {
                Ok(0) => {
                    return Err(io::Error::new(
                        io::ErrorKind::WriteZero,
                        "failed to write whole buffer",
                    ));
                },
                Ok(n) => self.written += n,
                Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {},
                Err(e) => return Err(e),
            }
        }
        self.buf.clear();
        self.written = 0;
        Ok(())
    }

    async fn maybe_drain(&mut self) -> io::Result<()> {
        if self.buf.len() - self.written >= WRITE_BUF_BYTES || self.written > 0 {
            self.drain_buf().await?;
        }
        Ok(())
    }

    /// Writes one record with ASCII (Phred+33) qualities. `head` is the header line after `@`.
    ///
    /// # Errors
    ///
    /// Returns any error from compressing or from the inner writer.
    pub async fn write_record_ascii(
        &mut self,
        head: &[u8],
        seq: &[u8],
        qual_ascii: &[u8],
    ) -> io::Result<()> {
        append_fastq_ascii(&mut self.buf, head, seq, qual_ascii);
        self.maybe_drain().await
    }

    /// Writes one record with raw Phred scores, clamped to 93 and converted to Phred+33 (see
    /// [`append_fastq_phred`]).
    ///
    /// # Errors
    ///
    /// Returns any error from compressing or from the inner writer.
    pub async fn write_record_phred(
        &mut self,
        head: &[u8],
        seq: &[u8],
        phred_raw: &[u8],
    ) -> io::Result<()> {
        append_fastq_phred(&mut self.buf, head, seq, phred_raw);
        self.maybe_drain().await
    }

    /// Writes a record read by any FASTQ reader of this crate, with its full header line.
    ///
    /// # Errors
    ///
    /// Returns any error from compressing or from the inner writer.
    pub async fn write_record(&mut self, record: RecordRef<'_>) -> io::Result<()> {
        self.write_record_ascii(record.head(), record.sequence(), record.quality_scores())
            .await
    }

    /// Returns a shared reference to the inner writer, below any compressor. Records may still be
    /// buffered in the writer or the compressor.
    pub fn get_ref(&self) -> &W {
        match &self.out {
            Output::Plain(w) => w,
            Output::Bgzf(w) => w.get_ref(),
            Output::Gzip(w) => w.get_ref(),
            #[cfg(feature = "zstd")]
            Output::Zstd(w) => w.get_ref(),
        }
    }

    /// Returns a mutable reference to the inner writer, below any compressor. Writing to it
    /// directly corrupts compressed output.
    pub fn get_mut(&mut self) -> &mut W {
        match &mut self.out {
            Output::Plain(w) => w,
            Output::Bgzf(w) => w.get_mut(),
            Output::Gzip(w) => w.get_mut(),
            #[cfg(feature = "zstd")]
            Output::Zstd(w) => w.get_mut(),
        }
    }

    /// Writes buffered records, finishes the compressed stream, flushes, and returns the inner
    /// writer. For gzip and Zstandard output this also shuts down the inner writer, as their
    /// encoders require.
    ///
    /// # Errors
    ///
    /// Returns any error from compressing or from the inner writer.
    pub async fn finish(mut self) -> io::Result<W> {
        self.drain_buf().await?;
        match self.out {
            Output::Plain(mut w) => {
                w.flush().await?;
                Ok(w)
            },
            Output::Bgzf(w) => w.finish().await,
            Output::Gzip(mut w) => {
                w.shutdown().await?;
                Ok(w.into_inner())
            },
            #[cfg(feature = "zstd")]
            Output::Zstd(mut w) => {
                w.shutdown().await?;
                Ok(w.into_inner())
            },
        }
    }
}
