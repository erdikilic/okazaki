//! FASTA / FASTQ writer choosing its format and compression from the file name.

use std::fmt;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::num::NonZeroUsize;
use std::path::Path;

use okazaki_bgzf::CompressionLevel;
use okazaki_fastq::Compression;

use super::FastxFormat;
use super::record::FastxRef;

/// Buffer in front of an output file or standard output.
const OUTPUT_BUF: usize = 1 << 20;

/// File name extensions written as FASTA (after removing a compression extension).
const FASTA_EXTENSIONS: [&str; 10] = [
    "fa", "fasta", "fna", "faa", "fas", "ffn", "frn", "mfa", "fsa", "fsta",
];
/// File name extensions written as FASTQ (after removing a compression extension).
const FASTQ_EXTENSIONS: [&str; 2] = ["fq", "fastq"];

/// Builder for [`FastxWriter`].
///
/// [`create`](super::create) is `WriterBuilder::new().build_from_path(path)`.
///
/// ```
/// use okazaki::fastx::{FastxFormat, FastxRecord, WriterBuilder};
///
/// let mut writer = WriterBuilder::new()
///     .set_format(FastxFormat::Fasta)
///     .set_line_width(Some(4))
///     .build_from_writer(Vec::new())?;
/// writer.write_record(&FastxRecord::new_fasta("c1", "ACGTAC"))?;
/// assert_eq!(writer.finish()?, b">c1\nACGT\nAC\n");
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone)]
pub struct WriterBuilder {
    format: Option<FastxFormat>,
    compression: Option<Compression>,
    level: CompressionLevel,
    worker_count: Option<NonZeroUsize>,
    line_width: Option<usize>,
}

impl Default for WriterBuilder {
    fn default() -> Self {
        Self::new()
    }
}

impl WriterBuilder {
    /// Creates a builder: format and compression from the file name (or from the first record
    /// and uncompressed for [`build_from_writer`](Self::build_from_writer)), compression level
    /// [`CompressionLevel::FAST`], compression on the calling thread, and unwrapped FASTA
    /// sequence lines.
    #[must_use]
    pub fn new() -> Self {
        Self {
            format: None,
            compression: None,
            level: CompressionLevel::FAST,
            worker_count: None,
            line_width: None,
        }
    }

    /// Sets the output format ([`FastxFormat::Fasta`] or [`FastxFormat::Fastq`]).
    #[must_use]
    pub fn set_format(mut self, format: FastxFormat) -> Self {
        self.format = Some(format);
        self
    }

    /// Sets the output compression, overriding the file name.
    #[must_use]
    pub fn set_compression(mut self, compression: Compression) -> Self {
        self.compression = Some(compression);
        self
    }

    /// Sets the compression level (default [`CompressionLevel::FAST`]); see
    /// `okazaki_fastq::WriterBuilder::set_compression_level`.
    #[must_use]
    pub fn set_compression_level(mut self, level: CompressionLevel) -> Self {
        self.level = level;
        self
    }

    /// Compresses BGZF and gzip output on `workers` threads, as
    /// `okazaki_fastq::WriterBuilder::set_worker_count` does.
    #[must_use]
    pub fn set_worker_count(mut self, workers: NonZeroUsize) -> Self {
        self.worker_count = Some(workers);
        self
    }

    /// Wraps FASTA sequence lines at `width` bases (default `None`: one line per sequence).
    #[must_use]
    pub fn set_line_width(mut self, width: Option<usize>) -> Self {
        self.line_width = width;
        self
    }

    /// Creates (or truncates) `path`, or writes to standard output for `"-"`, through a 1 MiB
    /// buffer.
    ///
    /// Unless set on the builder, the file name decides the compression and format:
    ///
    /// - `.gz`, `.bgz` and `.bgzf` are BGZF, which is valid gzip and can be decoded in parallel, as
    ///   with `okazaki_fastq::WriterBuilder`; `.zst` is Zstandard and needs the `zstd` feature;
    ///   anything else is uncompressed;
    /// - before that, `.fa`, `.fasta`, `.fna`, `.faa`, `.fas`, `.ffn`, `.frn`, `.mfa`, `.fsa` and
    ///   `.fsta` are FASTA, and `.fq` and `.fastq` are FASTQ. For any other name, and for `"-"`,
    ///   the first record decides: FASTQ if it has qualities, FASTA otherwise.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::Unsupported`] for Zstandard output without the `zstd` feature
    /// or a BAM format (before creating the file), and any error from creating the file or
    /// starting compression threads.
    pub fn build_from_path(self, path: impl AsRef<Path>) -> io::Result<FastxWriter> {
        let path = path.as_ref();
        let (ext_format, ext_compression) = infer_from_name(path);
        let builder = Self {
            format: self.format.or(ext_format),
            compression: Some(self.compression.unwrap_or(ext_compression)),
            ..self
        };
        builder.check()?;
        let out: Box<dyn Write + Send> = if path == Path::new("-") {
            Box::new(BufWriter::with_capacity(OUTPUT_BUF, io::stdout()))
        } else {
            Box::new(BufWriter::with_capacity(OUTPUT_BUF, File::create(path)?))
        };
        builder.build_from_writer(out)
    }

    /// Builds a writer over `inner`: uncompressed unless set with
    /// [`set_compression`](Self::set_compression), and in the format of the first record
    /// unless set with [`set_format`](Self::set_format).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::Unsupported`] for Zstandard output without the `zstd` feature
    /// or a BAM format, and any error from starting compression threads.
    pub fn build_from_writer<W: Write + Send + 'static>(
        self,
        inner: W,
    ) -> io::Result<FastxWriter<W>> {
        self.check()?;
        let mut fastq = okazaki_fastq::WriterBuilder::new()
            .set_compression(self.compression.unwrap_or(Compression::Plain))
            .set_compression_level(self.level);
        if let Some(n) = self.worker_count {
            fastq = fastq.set_worker_count(n);
        }
        let sink = okazaki_fasta::WriterBuilder::new()
            .set_line_width(self.line_width)
            .build_from_writer(fastq.build_from_writer(inner)?);
        Ok(FastxWriter {
            format: self.format,
            sink: Some(sink),
        })
    }

    /// Rejects settings that cannot be written, before any output is created.
    fn check(&self) -> io::Result<()> {
        if self.format == Some(FastxFormat::Bam) {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "FastxWriter writes FASTA or FASTQ; write BAM with okazaki::bam::Writer",
            ));
        }
        if self.compression == Some(Compression::Zstd) && !cfg!(feature = "zstd") {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "writing Zstandard output requires the `zstd` feature of okazaki",
            ));
        }
        Ok(())
    }

    /// Creates two outputs written in step (R1 and R2) with the same settings.
    ///
    /// # Errors
    ///
    /// As for [`build_from_path`](Self::build_from_path), for either file.
    pub fn build_paired(
        self,
        r1: impl AsRef<Path>,
        r2: impl AsRef<Path>,
    ) -> io::Result<PairedFastxWriter> {
        Ok(PairedFastxWriter {
            r1: self.clone().build_from_path(r1)?,
            r2: self.build_from_path(r2)?,
        })
    }
}

/// Format and compression named by the extensions of `path`.
pub(super) fn infer_from_name(path: &Path) -> (Option<FastxFormat>, Compression) {
    let name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    let (stem, compression) = match name.rsplit_once('.') {
        Some((stem, "gz" | "bgz" | "bgzf")) => (stem, Compression::Bgzf),
        Some((stem, "zst")) => (stem, Compression::Zstd),
        _ => (name.as_str(), Compression::Plain),
    };
    let format = match stem.rsplit_once('.').map(|(_, ext)| ext) {
        Some(ext) if FASTA_EXTENSIONS.contains(&ext) => Some(FastxFormat::Fasta),
        Some(ext) if FASTQ_EXTENSIONS.contains(&ext) => Some(FastxFormat::Fastq),
        _ => None,
    };
    (format, compression)
}

/// FASTA / FASTQ writer over plain, BGZF, gzip or Zstandard output.
///
/// Records are formatted by `okazaki_fasta::Writer` and `okazaki-fastq`, and compressed by
/// `okazaki_fastq::Writer`. Call [`finish`](Self::finish) to end the compressed stream and get
/// any error. Dropping the writer without `finish` ends the stream on a best-effort basis,
/// ignoring errors; when the drop happens while a panic unwinds, the stream is not ended (no
/// BGZF end-of-file marker is written), so the truncated output is not mistaken for a complete
/// one. Single-threaded plain gzip output (`set_compression(Compression::Gzip)` without worker
/// threads) is the exception: its encoder, from `flate2`, writes the gzip trailer when dropped.
pub struct FastxWriter<W: Write = Box<dyn Write + Send>> {
    /// `None` until the first record when the format follows the first record.
    format: Option<FastxFormat>,
    /// `None` after [`finish`](Self::finish).
    sink: Option<okazaki_fasta::Writer<okazaki_fastq::Writer<W>>>,
}

impl<W: Write> fmt::Debug for FastxWriter<W> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("FastxWriter")
            .field("format", &self.format)
            .field(
                "compression",
                &self.sink.as_ref().map(|s| s.get_ref().compression()),
            )
            .finish_non_exhaustive()
    }
}

/// Returns `true` if `bytes` holds a line break.
#[inline]
fn has_line_break(bytes: &[u8]) -> bool {
    memchr::memchr2(b'\n', b'\r', bytes).is_some()
}

fn invalid(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, msg)
}

impl<W: Write> FastxWriter<W> {
    /// Returns the output format, or `None` before the first record when it follows the first
    /// record.
    #[must_use]
    pub fn format(&self) -> Option<FastxFormat> {
        self.format
    }

    /// Writes one record (a `&FastxRecord` or a [`FastxRef`]).
    ///
    /// FASTA output writes the name and the sequence only: the qualities of a FASTQ record are
    /// dropped without an error.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] for a name, sequence or quality string holding a
    /// line break, and, for FASTQ output, a record without qualities or with qualities of a
    /// different length than the sequence. Returns any error from compressing or writing.
    pub fn write_record<'a>(&mut self, rec: impl Into<FastxRef<'a>>) -> io::Result<()> {
        let rec = rec.into();
        let sink = self
            .sink
            .as_mut()
            .ok_or_else(|| io::Error::other("FastxWriter already finished"))?;
        if has_line_break(rec.name()) || has_line_break(rec.seq()) {
            return Err(invalid(format!(
                "record {} holds a line break in its name or sequence",
                rec.id_str()
            )));
        }
        let format = *self.format.get_or_insert(if rec.qual().is_some() {
            FastxFormat::Fastq
        } else {
            FastxFormat::Fasta
        });
        match format {
            FastxFormat::Fastq => {
                let qual = rec.qual().ok_or_else(|| {
                    invalid(format!(
                        "record {} has no qualities and cannot be written as FASTQ",
                        rec.id_str()
                    ))
                })?;
                if qual.len() != rec.len() {
                    return Err(invalid(format!(
                        "record {} has {} bases but {} qualities",
                        rec.id_str(),
                        rec.len(),
                        qual.len()
                    )));
                }
                if has_line_break(qual) {
                    return Err(invalid(format!(
                        "record {} holds a line break in its qualities",
                        rec.id_str()
                    )));
                }
                sink.get_mut()
                    .write_record_ascii(rec.name(), rec.seq(), qual)
            },
            _ => sink.write_record(okazaki_fasta::RecordRef::new(rec.name(), rec.seq())),
        }
    }

    /// Writes two records one after the other (interleaved paired-end output).
    ///
    /// # Errors
    ///
    /// As for [`write_record`](Self::write_record).
    pub fn write_pair<'a, 'b>(
        &mut self,
        r1: impl Into<FastxRef<'a>>,
        r2: impl Into<FastxRef<'b>>,
    ) -> io::Result<()> {
        self.write_record(r1)?;
        self.write_record(r2)
    }

    /// Flushes the output written so far; for gzip and Zstandard this ends the current
    /// compressed block early.
    ///
    /// # Errors
    ///
    /// Returns any error from compressing or flushing.
    pub fn flush(&mut self) -> io::Result<()> {
        match self.sink.as_mut() {
            Some(sink) => sink.get_mut().flush(),
            None => Ok(()),
        }
    }

    /// Ends the compressed stream (BGZF end-of-file marker, gzip trailer or end of the
    /// Zstandard frame), flushes, and returns the inner writer.
    ///
    /// # Errors
    ///
    /// Returns any error from compressing, writing or flushing.
    pub fn finish(mut self) -> io::Result<W> {
        let sink = self
            .sink
            .take()
            .ok_or_else(|| io::Error::other("FastxWriter already finished"))?;
        sink.into_inner().finish()
    }
}

impl<W: Write> Drop for FastxWriter<W> {
    fn drop(&mut self) {
        if let Some(sink) = self.sink.take() {
            if std::thread::panicking() {
                // The inner writers' own drop handlers leave a BGZF stream without its
                // end-of-file marker while a panic unwinds.
                drop(sink);
            } else {
                let _ = sink.into_inner().finish();
            }
        }
    }
}

/// Two outputs written in step (R1 and R2), created by [`create_paired`](super::create_paired)
/// or [`WriterBuilder::build_paired`].
#[derive(Debug)]
pub struct PairedFastxWriter {
    r1: FastxWriter,
    r2: FastxWriter,
}

impl PairedFastxWriter {
    /// Writes `r1` to the first output and `r2` to the second.
    ///
    /// # Errors
    ///
    /// As for [`FastxWriter::write_record`].
    pub fn write_pair<'a, 'b>(
        &mut self,
        r1: impl Into<FastxRef<'a>>,
        r2: impl Into<FastxRef<'b>>,
    ) -> io::Result<()> {
        self.r1.write_record(r1)?;
        self.r2.write_record(r2)
    }

    /// Finishes both outputs; see [`FastxWriter::finish`].
    ///
    /// # Errors
    ///
    /// Returns the first error from finishing either output; both are finished regardless.
    pub fn finish(self) -> io::Result<()> {
        let a = self.r1.finish();
        let b = self.r2.finish();
        a?;
        b?;
        Ok(())
    }
}
