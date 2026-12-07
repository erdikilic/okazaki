//! FASTA formatting and writing.

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::record::RecordRef;

/// Target scratch chunk size for streaming long FASTA sequences to the underlying writer.
const WRITE_CHUNK_BYTES: usize = 64 * 1024;

/// Appends `seq` wrapped at a compile-time constant line width `W` directly into `out`'s spare
/// capacity.
#[inline]
fn append_wrapped_fixed<const W: usize>(out: &mut Vec<u8>, seq: &[u8]) {
    if seq.is_empty() {
        return;
    }
    let added = seq.len() + seq.len().div_ceil(W);
    out.reserve(added);
    let start = out.len();
    let dst = out.spare_capacity_mut().as_mut_ptr().cast::<u8>();
    let (chunks, rem) = seq.as_chunks::<W>();
    // SAFETY: `out.reserve(added)` guarantees at least `added` writable bytes at `dst`, matching
    // the exact number of bytes written below.
    unsafe {
        let mut p = 0usize;
        for line in chunks {
            std::ptr::copy_nonoverlapping(line.as_ptr(), dst.add(p), W);
            p += W;
            *dst.add(p) = b'\n';
            p += 1;
        }
        if !rem.is_empty() {
            std::ptr::copy_nonoverlapping(rem.as_ptr(), dst.add(p), rem.len());
            p += rem.len();
            *dst.add(p) = b'\n';
            p += 1;
        }
        debug_assert_eq!(p, added);
        out.set_len(start + added);
    }
}

/// Appends `seq` wrapped at `width` bases per line (`width > 0`) into `out`.
#[inline]
fn append_wrapped_seq(out: &mut Vec<u8>, seq: &[u8], width: usize) {
    match width {
        60 => append_wrapped_fixed::<60>(out, seq),
        80 => append_wrapped_fixed::<80>(out, seq),
        _ => {
            if seq.is_empty() {
                return;
            }
            let added = seq.len() + seq.len().div_ceil(width);
            out.reserve(added);
            let start = out.len();
            let dst = out.spare_capacity_mut().as_mut_ptr().cast::<u8>();
            // SAFETY: `out.reserve(added)` guarantees at least `added` writable bytes at `dst`,
            // matching the exact number of bytes written below.
            unsafe {
                let mut p = 0usize;
                for line in seq.chunks(width) {
                    std::ptr::copy_nonoverlapping(line.as_ptr(), dst.add(p), line.len());
                    p += line.len();
                    *dst.add(p) = b'\n';
                    p += 1;
                }
                debug_assert_eq!(p, added);
                out.set_len(start + added);
            }
        },
    }
}

/// Appends one FASTA record to `out`, wrapping sequence lines at `wrap_width` bases.
///
/// `None` or `Some(0)` writes the sequence on a single line. An empty sequence writes no
/// sequence line, only the header, as `samtools faidx` does.
pub fn append_record(out: &mut Vec<u8>, head: &[u8], seq: &[u8], wrap_width: Option<usize>) {
    let width = match wrap_width {
        Some(w) if w > 0 => w,
        _ => seq.len().max(1),
    };
    let seq_bytes = if seq.is_empty() {
        0
    } else {
        seq.len() + seq.len().div_ceil(width)
    };
    out.reserve(head.len() + 2 + seq_bytes);
    out.push(b'>');
    out.extend_from_slice(head);
    out.push(b'\n');
    append_wrapped_seq(out, seq, width);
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
    /// Long sequences are formatted and streamed in ~64 KiB chunks aligned to the configured line
    /// width so writing large chromosomes does not allocate a proportional scratch buffer.
    ///
    /// # Errors
    ///
    /// Returns any error from the inner writer.
    pub fn write_record(&mut self, record: RecordRef<'_>) -> io::Result<()> {
        let head = record.head();
        let seq = record.sequence();

        self.buf.clear();
        self.buf.reserve(head.len() + 2);
        self.buf.push(b'>');
        self.buf.extend_from_slice(head);
        self.buf.push(b'\n');

        if seq.is_empty() {
            return self.inner.write_all(&self.buf);
        }

        let Some(width) = self.line_width.filter(|&w| w > 0) else {
            if self.buf.len() + seq.len() < WRITE_CHUNK_BYTES {
                self.buf.reserve(seq.len() + 1);
                self.buf.extend_from_slice(seq);
                self.buf.push(b'\n');
                return self.inner.write_all(&self.buf);
            }
            self.inner.write_all(&self.buf)?;
            self.inner.write_all(seq)?;
            return self.inner.write_all(b"\n");
        };

        if width >= WRITE_CHUNK_BYTES {
            self.inner.write_all(&self.buf)?;
            for line in seq.chunks(width) {
                self.inner.write_all(line)?;
                self.inner.write_all(b"\n")?;
            }
            return Ok(());
        }

        let lines_per_chunk = (WRITE_CHUNK_BYTES / (width + 1)).max(1);
        let chunk_bases = lines_per_chunk * width;
        if self.buf.len() >= WRITE_CHUNK_BYTES {
            self.inner.write_all(&self.buf)?;
            self.buf.clear();
        }
        for chunk in seq.chunks(chunk_bases) {
            append_wrapped_seq(&mut self.buf, chunk, width);
            self.inner.write_all(&self.buf)?;
            self.buf.clear();
        }
        Ok(())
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
            buf: Vec::with_capacity(WRITE_CHUNK_BYTES),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn streaming_writer_matches_append_record_for_large_sequences() {
        let seq: Vec<u8> = (0..200_000).map(|i| b"ACGTN"[i % 5]).collect();
        let head = b"chr1 large";
        for width in [
            None,
            Some(0),
            Some(1),
            Some(59),
            Some(60),
            Some(80),
            Some(70_000),
        ] {
            let mut expected = Vec::new();
            append_record(&mut expected, head, &seq, width);

            let mut writer = WriterBuilder::new()
                .set_line_width(width)
                .build_from_writer(Vec::new());
            writer.write_record(RecordRef::new(head, &seq)).unwrap();
            let got = writer.finish().unwrap();
            assert_eq!(got, expected, "width {width:?}");
        }
    }
}
