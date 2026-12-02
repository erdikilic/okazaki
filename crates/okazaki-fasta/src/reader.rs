//! Streaming FASTA reader.

use std::fmt;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Cursor, Read};
use std::path::Path;

use okazaki_bgzf::{Reader as BgzfReader, gz, is_bgzf};

use crate::record::Record;

/// Streaming multi-line FASTA reader over any [`BufRead`].
///
/// Accepts `\n` and `\r\n` line endings and skips blank lines. Sequence lines are concatenated
/// without their line terminators and are not otherwise validated.
pub struct Reader<R> {
    inner: R,
    line: Vec<u8>,
    pending_header: Option<Vec<u8>>,
    eof: bool,
}

impl<R> fmt::Debug for Reader<R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Reader")
            .field("eof", &self.eof)
            .finish_non_exhaustive()
    }
}

impl<R: BufRead> Reader<R> {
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

    /// Reads the next FASTA record (joining wrapped sequence lines without newlines) into `dst`.
    /// Returns `Ok(true)` if a record was read, or `Ok(false)` on clean EOF.
    ///
    /// `dst` is cleared first and its buffers are reused.
    ///
    /// # Errors
    ///
    /// Returns an error of kind [`io::ErrorKind::InvalidData`] if the first non-blank line of a
    /// record does not start with `>`, and any error from the inner reader.
    pub fn read_record(&mut self, dst: &mut Record) -> io::Result<bool> {
        dst.clear();

        // Find the header line if we don't already have one pending from the previous record.
        let head = if let Some(h) = self.pending_header.take() {
            h
        } else {
            loop {
                if self.eof {
                    return Ok(false);
                }
                self.line.clear();
                let n = self.inner.read_until(b'\n', &mut self.line)?;
                if n == 0 {
                    self.eof = true;
                    return Ok(false);
                }
                trim_line_end(&mut self.line);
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

        // Read sequence lines until next '>' or EOF.
        loop {
            self.line.clear();
            let n = self.inner.read_until(b'\n', &mut self.line)?;
            if n == 0 {
                self.eof = true;
                break;
            }
            trim_line_end(&mut self.line);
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

#[inline]
fn trim_line_end(line: &mut Vec<u8>) {
    if line.last() == Some(&b'\n') {
        line.pop();
    }
    if line.last() == Some(&b'\r') {
        line.pop();
    }
}

impl Reader<Box<dyn BufRead + Send>> {
    /// Opens a FASTA file, detecting from its first bytes whether it is plain, BGZF-compressed,
    /// or gzip-compressed (including concatenated gzip members and zero padding after the last
    /// member).
    ///
    /// The format of the first member applies to the whole file. BGZF input must end with the
    /// BGZF end-of-file marker block, or reading fails with [`io::ErrorKind::UnexpectedEof`]
    /// (the file is most likely truncated; [`ReaderBuilder::set_require_eof_block`] relaxes this),
    /// and must consist of BGZF blocks throughout: a BGZF file followed by plain gzip members fails
    /// at the first plain member, as with htslib.
    ///
    /// # Errors
    ///
    /// Returns any error from opening or reading the file.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        ReaderBuilder::new().build_from_path(path)
    }
}

/// Bytes read from the start of the input to detect its compression.
const MAGIC_LEN: usize = 64;

/// Buffer size of the reader over the input and over the decoder.
const BUF_BYTES: usize = 1 << 16;

/// Builder for a [`Reader`] over plain, BGZF-compressed or gzip-compressed input, detected from
/// its first bytes; [`Reader::from_path`] uses the defaults.
///
/// ```
/// use std::io::Write;
///
/// use okazaki_fasta::ReaderBuilder;
///
/// let mut bgzf = okazaki_bgzf::Writer::new(Vec::new());
/// bgzf.write_all(b">chr1\nACGT\n")?;
/// let mut data = bgzf.finish()?;
/// // Drops the end-of-file marker block, as a writer that never finished would.
/// data.truncate(data.len() - okazaki_bgzf::EOF_BLOCK.len());
///
/// let mut reader = ReaderBuilder::new()
///     .set_require_eof_block(false)
///     .build_from_reader(std::io::Cursor::new(data))?;
/// let records = reader.records().collect::<std::io::Result<Vec<_>>>()?;
/// assert_eq!(records[0].sequence, b"ACGT");
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone)]
pub struct ReaderBuilder {
    require_eof_block: bool,
}

impl Default for ReaderBuilder {
    fn default() -> Self {
        Self {
            require_eof_block: true,
        }
    }
}

impl ReaderBuilder {
    /// Creates a builder with default settings.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets whether BGZF input must end with the BGZF end-of-file marker block (default `true`).
    /// With `false`, input that ends after any complete block is read to that point, as htslib
    /// does with a warning.
    #[must_use]
    pub fn set_require_eof_block(mut self, require: bool) -> Self {
        self.require_eof_block = require;
        self
    }

    /// Opens a FASTA file and builds a reader over it; see
    /// [`build_from_reader`](Self::build_from_reader).
    ///
    /// # Errors
    ///
    /// Returns any error from opening or reading the file.
    pub fn build_from_path(
        self,
        path: impl AsRef<Path>,
    ) -> io::Result<Reader<Box<dyn BufRead + Send>>> {
        self.build_from_reader(File::open(path)?)
    }

    /// Builds a reader over `reader`, such as a file, `stdin` or a pipe, detecting plain, BGZF
    /// and gzip input from up to the first 64 bytes as [`Reader::from_path`] does. The bytes
    /// read for detection are passed on to the decoder, so `reader` need not be seekable.
    ///
    /// # Errors
    ///
    /// Returns any error from reading the first bytes of `reader`.
    pub fn build_from_reader<R: Read + Send + 'static>(
        self,
        mut reader: R,
    ) -> io::Result<Reader<Box<dyn BufRead + Send>>> {
        let mut head = Vec::with_capacity(MAGIC_LEN);
        (&mut reader)
            .take(MAGIC_LEN as u64)
            .read_to_end(&mut head)?;
        let gzip = head.starts_with(&[0x1f, 0x8b]);
        let bgzf = is_bgzf(&head);
        let stream = BufReader::with_capacity(BUF_BYTES, Cursor::new(head).chain(reader));
        let inner: Box<dyn BufRead + Send> = if bgzf {
            let mut bgzf = BgzfReader::new(stream);
            bgzf.set_require_eof_block(self.require_eof_block);
            Box::new(BufReader::with_capacity(BUF_BYTES, bgzf))
        } else if gzip {
            Box::new(BufReader::with_capacity(BUF_BYTES, gz::Reader::new(stream)))
        } else {
            Box::new(stream)
        };
        Ok(Reader::new(inner))
    }
}

impl<R: BufRead> Iterator for Records<'_, R> {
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

/// Iterator over the records of a [`Reader`], returned by [`Reader::records`].
#[derive(Debug)]
pub struct Records<'a, R> {
    reader: &'a mut Reader<R>,
    done: bool,
}

impl<R: BufRead> Reader<R> {
    /// Returns an iterator over the remaining records as owned [`Record`]s. Reusing one
    /// [`Record`] with [`read_record`](Self::read_record) avoids an allocation per record. The
    /// iterator ends after the first error.
    pub fn records(&mut self) -> Records<'_, R> {
        Records {
            reader: self,
            done: false,
        }
    }
}

#[cfg(test)]
mod eof_block_tests {
    use std::io;

    use super::{Reader, ReaderBuilder};

    #[test]
    fn missing_eof_block_is_accepted_when_not_required() {
        let text = b">a\nACGT\n>b\nGGCC\n";
        let mut blocks = Vec::new();
        okazaki_bgzf::encode_blocks(okazaki_bgzf::CompressionLevel::FAST, text, &mut blocks)
            .unwrap();
        let path =
            std::env::temp_dir().join(format!("okazaki_fasta_no_eof_{}.fa.gz", std::process::id()));
        std::fs::write(&path, &blocks).unwrap();

        let strict = Reader::from_path(&path)
            .unwrap()
            .records()
            .collect::<io::Result<Vec<_>>>();
        assert_eq!(strict.unwrap_err().kind(), io::ErrorKind::UnexpectedEof);

        let lenient = ReaderBuilder::new()
            .set_require_eof_block(false)
            .build_from_path(&path)
            .unwrap()
            .records()
            .collect::<io::Result<Vec<_>>>()
            .unwrap();
        assert_eq!(lenient.len(), 2);
        let _ = std::fs::remove_file(&path);
    }
}
