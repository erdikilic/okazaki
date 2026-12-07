//! Asynchronous SAM v1 text reading on Tokio (feature `async`).
//!
//! [`Reader`] reads the SAM header and then alignment records one at a time from any Tokio
//! [`AsyncBufRead`] with the same parsing, line-ending handling, and blank-line skipping as the
//! blocking [`crate::Reader`].
//!
//! # Example
//!
//! ```
//! # #[tokio::main(flavor = "current_thread")]
//! # async fn main() -> std::io::Result<()> {
//! use okazaki_sam::Record;
//! use okazaki_sam::r#async::Reader;
//!
//! let sam = b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n\
//!             r1\t0\tchr1\t100\t60\t4M\t*\t0\t0\tACGT\tIIII\n";
//! let mut reader = Reader::new(&sam[..]);
//! let header = reader.read_header().await?;
//! assert_eq!(header.references()[0].name, b"chr1");
//!
//! let mut record = Record::new();
//! assert!(reader.read_record(&mut record).await?);
//! assert_eq!(record.name, b"r1");
//! assert_eq!(record.alignment_start, Some(100));
//! assert!(!reader.read_record(&mut record).await?);
//! # Ok(())
//! # }
//! ```

use std::path::Path;
use std::{fmt, io};

use tokio::fs::File;
use tokio::io::{AsyncBufRead, AsyncBufReadExt, BufReader};

use crate::header::Header;
use crate::record::{Record, RecordRef};

const IO_BUF_BYTES: usize = 1 << 20;

#[inline]
fn trim_line_end(buf: &mut Vec<u8>) {
    if buf.last() == Some(&b'\n') {
        buf.pop();
    }
    if buf.last() == Some(&b'\r') {
        buf.pop();
    }
}

/// Asynchronous streaming SAM v1 text reader.
///
/// Call [`read_header`](Self::read_header) once, then read records via
/// [`read_record`](Self::read_record), [`read_line_ref`](Self::read_line_ref), or
/// [`records`](Self::records). Lines may end in `\n` or `\r\n`; empty lines are skipped.
/// Headerless SAM streams are also supported, whether or not [`read_header`](Self::read_header)
/// is called first.
pub struct Reader<R> {
    inner: R,
    pending_line: Option<Vec<u8>>,
    scratch: Vec<u8>,
}

impl<R> fmt::Debug for Reader<R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Reader").finish_non_exhaustive()
    }
}

impl Reader<BufReader<File>> {
    /// Opens a plain-text SAM file at `path` with a 1 MiB Tokio buffer.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened.
    pub async fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let file = File::open(path).await?;
        Ok(Self::new(BufReader::with_capacity(IO_BUF_BYTES, file)))
    }
}

impl<R> Reader<R> {
    /// Creates an asynchronous SAM reader over plain-text input `inner`.
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            pending_line: None,
            scratch: Vec::with_capacity(4096),
        }
    }

    /// Returns a shared reference to the underlying reader.
    pub fn get_ref(&self) -> &R {
        &self.inner
    }

    /// Returns a mutable reference to the underlying reader.
    pub fn get_mut(&mut self) -> &mut R {
        &mut self.inner
    }

    /// Consumes the reader and returns the underlying stream.
    ///
    /// If the header was followed by an alignment line that has not been read yet, that buffered
    /// line is dropped.
    pub fn into_inner(self) -> R {
        self.inner
    }
}

impl<R: AsyncBufRead + Unpin> Reader<R> {
    /// Reads all leading `@` lines into a [`Header`].
    ///
    /// The header ends at the first non-empty line that does not start with `@`; that line is
    /// buffered and returned by the first record read call.
    ///
    /// # Errors
    ///
    /// Returns an error if reading fails or the header is invalid (see
    /// [`Header::parse_sam_text`]).
    pub async fn read_header(&mut self) -> io::Result<Header> {
        let mut header_raw = Vec::new();
        let mut line = Vec::with_capacity(256);

        loop {
            line.clear();
            let n = self.inner.read_until(b'\n', &mut line).await?;
            if n == 0 {
                break;
            }
            if line.starts_with(b"@") {
                header_raw.extend_from_slice(&line);
            } else {
                trim_line_end(&mut line);
                if !line.is_empty() {
                    self.pending_line = Some(line);
                    break;
                }
            }
        }

        Header::parse_sam_text(&header_raw)
    }

    /// Reads the next SAM alignment line into `buf` (clearing `buf` first) and returns a
    /// [`RecordRef`] borrowing `buf`, with the line terminator removed.
    ///
    /// Returns `Ok(None)` at end of input.
    ///
    /// # Errors
    ///
    /// Returns an error if reading fails or the line is not a valid SAM record (see
    /// [`RecordRef::parse_line`]).
    pub async fn read_line_ref<'a>(
        &mut self,
        buf: &'a mut Vec<u8>,
    ) -> io::Result<Option<RecordRef<'a>>> {
        buf.clear();
        if let Some(first) = self.pending_line.take() {
            buf.extend_from_slice(&first);
            return Ok(Some(RecordRef::parse_line(buf)?));
        }
        loop {
            buf.clear();
            let n = self.inner.read_until(b'\n', buf).await?;
            if n == 0 {
                return Ok(None);
            }
            trim_line_end(buf);
            if buf.is_empty() {
                continue;
            }
            return Ok(Some(RecordRef::parse_line(buf)?));
        }
    }

    /// Reads and decodes the next SAM alignment record into `dst`, reusing its allocations.
    ///
    /// Returns `Ok(true)` if a record was read, or `Ok(false)` at end of input.
    ///
    /// # Errors
    ///
    /// Returns an error if reading fails or the line is not a valid SAM record (see
    /// [`RecordRef::parse_line`] and [`RecordRef::decode_into`]). The failing line is
    /// consumed; the contents of `dst` are unspecified after an error.
    pub async fn read_record(&mut self, dst: &mut Record) -> io::Result<bool> {
        if let Some(first) = self.pending_line.take() {
            let rref = RecordRef::parse_line(&first)?;
            rref.decode_into(dst)?;
            return Ok(true);
        }
        loop {
            self.scratch.clear();
            let n = self.inner.read_until(b'\n', &mut self.scratch).await?;
            if n == 0 {
                return Ok(false);
            }
            trim_line_end(&mut self.scratch);
            if self.scratch.is_empty() {
                continue;
            }
            let rref = RecordRef::parse_line(&self.scratch)?;
            rref.decode_into(dst)?;
            return Ok(true);
        }
    }

    /// Returns an asynchronous cursor yielding the remaining records as owned [`Record`]s.
    ///
    /// Each call to [`Records::next`] allocates a new [`Record`]; call
    /// [`read_record`](Self::read_record) directly to reuse a single [`Record`].
    pub fn records(&mut self) -> Records<'_, R> {
        Records {
            reader: self,
            done: false,
        }
    }
}

/// Asynchronous cursor over the records of a [`Reader`], returned by [`Reader::records`].
#[derive(Debug)]
pub struct Records<'a, R> {
    reader: &'a mut Reader<R>,
    done: bool,
}

impl<R: AsyncBufRead + Unpin> Records<'_, R> {
    /// Reads and returns the next SAM record, `None` at end of stream, or an error after which
    /// subsequent calls return `None`.
    pub async fn next(&mut self) -> Option<io::Result<Record>> {
        if self.done {
            return None;
        }
        let mut record = Record::new();
        match self.reader.read_record(&mut record).await {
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
