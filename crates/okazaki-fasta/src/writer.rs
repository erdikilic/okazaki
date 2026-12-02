//! FASTA formatting and writing.

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::record::RecordRef;

/// Appends one FASTA record to `out`, wrapping sequence lines at `wrap_width` bases.
///
/// `None` or `Some(0)` writes the sequence on a single line. An empty sequence writes no
/// sequence line, only the header, as `samtools faidx` does.
pub fn append_record(out: &mut Vec<u8>, head: &[u8], seq: &[u8], wrap_width: Option<usize>) {
    out.push(b'>');
    out.extend_from_slice(head);
    out.push(b'\n');
    let width = match wrap_width {
        Some(w) if w > 0 => w,
        _ => seq.len().max(1),
    };
    for line in seq.chunks(width) {
        out.extend_from_slice(line);
        out.push(b'\n');
    }
}

/// Writes FASTA records to any [`Write`], wrapping sequence lines at a fixed width.
#[derive(Debug)]
pub struct Writer<W: Write> {
    inner: W,
    line_width: Option<usize>,
    buf: Vec<u8>,
}

/// Default number of bases per sequence line, as `samtools faidx` writes.
pub(crate) const DEFAULT_LINE_WIDTH: usize = 60;

impl Writer<BufWriter<File>> {
    /// Creates (or truncates) a FASTA file at `path`, buffered with a 1 MiB [`BufWriter`], that
    /// wraps sequences at 60 bases per line; see [`WriterBuilder`] for other widths.
    ///
    /// # Errors
    ///
    /// Returns any error from [`File::create`].
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        WriterBuilder::new().build_from_path(path)
    }
}

impl<W: Write> Writer<W> {
    /// Creates a writer that wraps sequences at 60 bases per line, like `samtools faidx`; see
    /// [`WriterBuilder`] for other widths.
    pub fn new(inner: W) -> Self {
        WriterBuilder::new().build_from_writer(inner)
    }

    /// Writes one record.
    ///
    /// # Errors
    ///
    /// Returns any error from the inner writer.
    pub fn write_record(&mut self, record: RecordRef<'_>) -> io::Result<()> {
        self.buf.clear();
        append_record(
            &mut self.buf,
            record.head(),
            record.sequence(),
            self.line_width,
        );
        self.inner.write_all(&self.buf)
    }

    /// Returns a reference to the inner writer.
    pub fn get_ref(&self) -> &W {
        &self.inner
    }

    /// Returns a mutable reference to the inner writer.
    pub fn get_mut(&mut self) -> &mut W {
        &mut self.inner
    }

    /// Returns the inner writer without flushing it.
    pub fn into_inner(self) -> W {
        self.inner
    }

    /// Flushes the inner writer and returns it.
    ///
    /// Records are passed to the inner writer as they are written, so finishing only flushes.
    /// When the inner writer is an `okazaki_bgzf::Writer`, call its `finish` as well to write the
    /// BGZF end-of-file marker.
    ///
    /// # Errors
    ///
    /// Returns any error from flushing the inner writer.
    pub fn finish(mut self) -> io::Result<W> {
        self.inner.flush()?;
        Ok(self.inner)
    }
}

/// Builder for a [`Writer`] with a sequence line width.
///
/// ```
/// use okazaki_fasta::{RecordRef, WriterBuilder};
///
/// let mut writer = WriterBuilder::new()
///     .set_line_width(Some(4))
///     .build_from_writer(Vec::new());
/// writer.write_record(RecordRef::new(b"chr1", b"ACGTACGTAC"))?;
/// assert_eq!(writer.finish()?, b">chr1\nACGT\nACGT\nAC\n");
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone)]
pub struct WriterBuilder {
    line_width: Option<usize>,
}

impl Default for WriterBuilder {
    fn default() -> Self {
        Self {
            line_width: Some(DEFAULT_LINE_WIDTH),
        }
    }
}

impl WriterBuilder {
    /// Creates a builder that wraps sequences at 60 bases per line.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the number of bases per sequence line (default 60); `None` or `Some(0)` writes every
    /// sequence on a single line.
    #[must_use]
    pub fn set_line_width(mut self, line_width: Option<usize>) -> Self {
        self.line_width = line_width;
        self
    }

    /// Creates (or truncates) the file at `path`, buffered with a 1 MiB [`BufWriter`], and builds
    /// a writer over it.
    ///
    /// # Errors
    ///
    /// Returns any error from [`File::create`].
    pub fn build_from_path(self, path: impl AsRef<Path>) -> io::Result<Writer<BufWriter<File>>> {
        let file = BufWriter::with_capacity(1 << 20, File::create(path)?);
        Ok(self.build_from_writer(file))
    }

    /// Builds a writer over `writer`.
    #[must_use]
    pub fn build_from_writer<W: Write>(self, writer: W) -> Writer<W> {
        Writer {
            inner: writer,
            line_width: self.line_width,
            buf: Vec::with_capacity(1 << 16),
        }
    }
}
