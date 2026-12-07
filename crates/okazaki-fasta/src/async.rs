//! Asynchronous FASTA reading and writing on Tokio (feature `async`).
//!
//! [`Reader`] parses FASTA from any Tokio [`AsyncBufRead`] exactly like the blocking
//! [`crate::Reader`]. [`Reader::from_path`] and [`Reader::from_compressed`] detect plain, BGZF and
//! gzip input from its first bytes and decode it on the polling task. [`Writer`] writes records
//! with the same line wrapping as the blocking [`crate::Writer`] to any [`AsyncWrite`], for
//! example an `okazaki_bgzf::r#async::Writer`.
//!
//! # Example
//!
//! ```
//! # #[tokio::main(flavor = "current_thread")]
//! # async fn main() -> std::io::Result<()> {
//! use okazaki_fasta::r#async::{Reader, WriterBuilder};
//! use okazaki_fasta::{Record, RecordRef};
//!
//! let mut writer = WriterBuilder::new()
//!     .set_line_width(Some(4))
//!     .build_from_writer(Vec::new());
//! writer
//!     .write_record(RecordRef::new(b"chr1 first", b"ACGTACG"))
//!     .await?;
//! let text = writer.finish().await?;
//! assert_eq!(text, b">chr1 first\nACGT\nACG\n");
//!
//! let mut reader = Reader::new(text.as_slice());
//! let mut record = Record::default();
//! assert!(reader.read_record(&mut record).await?);
//! assert_eq!(record.sequence, b"ACGTACG");
//! # Ok(())
//! # }
//! ```

use std::io::{self, Cursor};
use std::path::Path;
use std::pin::Pin;

use async_compression::tokio::bufread::GzipDecoder;
use okazaki_bgzf::r#async::Reader as BgzfReader;
use okazaki_bgzf::is_bgzf;
use tokio::io::{
    AsyncBufRead, AsyncBufReadExt, AsyncRead, AsyncReadExt, AsyncWrite, AsyncWriteExt, BufReader,
};

use crate::record::{Record, RecordRef};
use crate::writer::{DEFAULT_LINE_WIDTH, append_record};

/// Decoded input of [`Reader::from_path`] and [`Reader::from_compressed`].
pub type Decompressed = BufReader<Pin<Box<dyn AsyncRead + Send>>>;

/// Bytes read ahead to detect the compression format.
const MAGIC_LEN: usize = 64;

/// An asynchronous FASTA reader. See the [module documentation](self).
#[derive(Debug)]
pub struct Reader<R> {
    inner: R,
    line: Vec<u8>,
    pending_header: Option<Vec<u8>>,
    eof: bool,
}

impl<R: AsyncBufRead + Unpin> Reader<R> {
    /// Creates a reader over `inner`.
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            line: Vec::with_capacity(256),
            pending_header: None,
            eof: false,
        }
    }

    /// Returns the inner reader. A header line already read for the following record is
    /// discarded.
    pub fn into_inner(self) -> R {
        self.inner
    }

    /// Reads one line into `self.line` without its terminator; returns `false` at end of input.
    async fn next_line(&mut self) -> io::Result<bool> {
        self.line.clear();
        if self.inner.read_until(b'\n', &mut self.line).await? == 0 {
            self.eof = true;
            return Ok(false);
        }
        if self.line.last() == Some(&b'\n') {
            self.line.pop();
        }
        if self.line.last() == Some(&b'\r') {
            self.line.pop();
        }
        Ok(true)
    }

    /// Reads the next record into `dst`, as [`crate::Reader::read_record`] does. Returns
    /// `Ok(false)` at the end of the input.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the first non-blank line of a record does not
    /// start with `>`, and any error from the inner reader.
    pub async fn read_record(&mut self, dst: &mut Record) -> io::Result<bool> {
        dst.clear();
        let head = if let Some(h) = self.pending_header.take() {
            h
        } else {
            loop {
                if self.eof || !self.next_line().await? {
                    return Ok(false);
                }
                if self.line.is_empty() {
                    continue;
                }
                if self.line[0] != b'>' {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "expected '>' at start of FASTA record, found 0x{:02x}",
                            self.line[0]
                        ),
                    ));
                }
                break self.line[1..].to_vec();
            }
        };
        dst.head.extend_from_slice(&head);
        while !self.eof && self.next_line().await? {
            if self.line.is_empty() {
                continue;
            }
            if self.line[0] == b'>' {
                self.pending_header = Some(self.line[1..].to_vec());
                break;
            }
            dst.sequence.extend_from_slice(&self.line);
        }
        Ok(true)
    }
}

impl Reader<Decompressed> {
    /// Opens a FASTA file, detecting plain, BGZF, and gzip input (see
    /// [`from_compressed`](Self::from_compressed)).
    ///
    /// # Errors
    ///
    /// Returns any error from opening or reading the file.
    pub async fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        Self::from_compressed(tokio::fs::File::open(path).await?).await
    }

    /// Wraps `inner` in a decoder chosen from its first bytes: BGZF, gzip (accepting
    /// concatenated members), or none for plain text.
    ///
    /// # Errors
    ///
    /// Returns any error from reading the first bytes.
    pub async fn from_compressed<R>(mut inner: R) -> io::Result<Self>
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
        let gzip = magic.starts_with(&[0x1f, 0x8b]);
        let bgzf = is_bgzf(&magic);
        let stream = Cursor::new(magic).chain(inner);
        let decoded: Pin<Box<dyn AsyncRead + Send>> = if bgzf {
            Box::pin(BgzfReader::new(stream))
        } else if gzip {
            let mut decoder = GzipDecoder::new(BufReader::new(stream));
            decoder.multiple_members(true);
            Box::pin(decoder)
        } else {
            Box::pin(stream)
        };
        Ok(Self::new(BufReader::with_capacity(1 << 16, decoded)))
    }
}

/// An asynchronous FASTA writer. Records are formatted into a buffer and written when it
/// fills; call [`Writer::finish`] to write the rest.
#[derive(Debug)]
pub struct Writer<W> {
    inner: W,
    line_width: Option<usize>,
    buf: Vec<u8>,
    written: usize,
}

/// Builder for an asynchronous FASTA [`Writer`] with a sequence line width.
///
/// ```
/// # #[tokio::main(flavor = "current_thread")]
/// # async fn main() -> std::io::Result<()> {
/// use okazaki_fasta::RecordRef;
/// use okazaki_fasta::r#async::WriterBuilder;
///
/// let mut writer = WriterBuilder::new()
///     .set_line_width(None)
///     .build_from_writer(Vec::new());
/// writer
///     .write_record(RecordRef::new(b"chr1", b"ACGTACGT"))
///     .await?;
/// assert_eq!(writer.finish().await?, b">chr1\nACGTACGT\n");
/// # Ok(())
/// # }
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

    /// Builds a writer over `writer`.
    #[must_use]
    pub fn build_from_writer<W: AsyncWrite + Unpin>(self, writer: W) -> Writer<W> {
        Writer {
            inner: writer,
            line_width: self.line_width,
            buf: Vec::with_capacity(1 << 16),
            written: 0,
        }
    }
}

impl<W: AsyncWrite + Unpin> Writer<W> {
    /// Creates a writer that wraps sequences at 60 bases per line; see [`WriterBuilder`] for
    /// other widths.
    pub fn new(inner: W) -> Self {
        WriterBuilder::new().build_from_writer(inner)
    }

    /// Drains `self.buf[self.written..]` to `self.inner`, advancing `self.written` after each
    /// write so a cancelled or interrupted drain never duplicates bytes.
    async fn drain_buf(&mut self) -> io::Result<()> {
        while self.written < self.buf.len() {
            match self.inner.write(&self.buf[self.written..]).await {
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

    /// Writes one record.
    ///
    /// # Errors
    ///
    /// Returns any error from the inner writer.
    pub async fn write_record(&mut self, record: RecordRef<'_>) -> io::Result<()> {
        append_record(
            &mut self.buf,
            record.head(),
            record.sequence(),
            self.line_width,
        );
        if self.buf.len() - self.written >= 1 << 16 || self.written > 0 {
            self.drain_buf().await?;
        }
        Ok(())
    }

    /// Writes buffered records, flushes, and returns the inner writer. A BGZF inner writer still
    /// needs its own `finish` to write the end-of-file marker.
    ///
    /// # Errors
    ///
    /// Returns any error from the inner writer.
    pub async fn finish(mut self) -> io::Result<W> {
        self.drain_buf().await?;
        self.inner.flush().await?;
        Ok(self.inner)
    }

    /// Returns a shared reference to the inner writer. Records written since the last 64 KiB
    /// may still be buffered in the writer.
    pub fn get_ref(&self) -> &W {
        &self.inner
    }

    /// Returns a mutable reference to the inner writer. Records written since the last 64 KiB
    /// may still be buffered in the writer.
    pub fn get_mut(&mut self) -> &mut W {
        &mut self.inner
    }
}
