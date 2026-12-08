//! VCF text reader for plain, BGZF-compressed and gzip-compressed input.

use std::io::{self, BufRead};
use std::path::Path;

use okazaki_bgzf::EofBlockStatus;

use crate::header::Header;
use crate::record::Record;

mod builder;
#[cfg(feature = "rayon")]
mod parallel;

pub use builder::ReaderBuilder;
#[cfg(feature = "rayon")]
pub use parallel::{ParallelReader, RecordBatch};

/// Reads a VCF header and then data lines from a [`BufRead`] stream.
///
/// For BGZF-compressed (`.vcf.gz`) input, wrap the stream in a [`okazaki_bgzf::Reader`], or use
/// [`Reader::from_path`] or a [`ReaderBuilder`], which detect the compression. BGZF input that
/// ends without the BGZF end-of-file marker block is read to its end, as htslib reads it with a
/// warning; [`eof_block_missing`](Reader::eof_block_missing) then reports it, and
/// [`ReaderBuilder::set_require_eof_block`] makes it an error.
///
/// ```
/// use okazaki_vcf::{Reader, Record};
///
/// let vcf = b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
///             chr1\t10\trs1\tA\tC,G\t50\tPASS\tDP=7\n";
/// let mut reader = Reader::new(&vcf[..]);
/// let header = reader.read_header()?;
/// assert_eq!(header.file_format(), "VCFv4.3");
///
/// let mut record = Record::default();
/// while reader.read_record(&mut record)? {
///     assert_eq!(record.position()?, 10);
///     assert_eq!(record.alternate_bases().collect::<Vec<_>>(), ["C", "G"]);
/// }
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug)]
pub struct Reader<R> {
    inner: R,
    /// Whether BGZF input decoded by a [`ReaderBuilder`] ended without the end-of-file marker
    /// block.
    eof_status: EofBlockStatus,
}

impl<R> Reader<R> {
    /// Creates a reader over uncompressed VCF text.
    pub fn new(inner: R) -> Self {
        Self::with_eof_status(inner, EofBlockStatus::default())
    }

    pub(crate) fn with_eof_status(inner: R, eof_status: EofBlockStatus) -> Self {
        Self { inner, eof_status }
    }

    /// Returns `true` if the input is BGZF decoded by [`Reader::from_path`] or a
    /// [`ReaderBuilder`], has been read to its end, and ended right after a block holding data,
    /// without the BGZF end-of-file marker block.
    ///
    /// The records read are complete, but the file may have been cut short at a block boundary;
    /// htslib reads such a file with the warning "EOF marker is absent". Such input is read by
    /// default; [`ReaderBuilder::set_require_eof_block`] makes it an error instead. Always
    /// `false` for other input and for a reader created with [`new`](Self::new); over an
    /// [`okazaki_bgzf::Reader`] of your own, ask that reader through [`get_ref`](Self::get_ref).
    pub fn eof_block_missing(&self) -> bool {
        self.eof_status.eof_block_missing()
    }

    /// Returns a handle that reports what [`eof_block_missing`](Self::eof_block_missing) does,
    /// and stays valid after this reader is moved or consumed.
    pub fn eof_block_status(&self) -> EofBlockStatus {
        self.eof_status.clone()
    }

    /// Returns a shared reference to the underlying stream.
    pub fn get_ref(&self) -> &R {
        &self.inner
    }

    /// Returns a mutable reference to the underlying stream.
    pub fn get_mut(&mut self) -> &mut R {
        &mut self.inner
    }

    /// Consumes the reader and returns the underlying stream.
    pub fn into_inner(self) -> R {
        self.inner
    }
}

impl Reader<Box<dyn BufRead + Send>> {
    /// Opens a VCF file, detecting BGZF, other gzip, and plain text from its first bytes, and
    /// decodes it on the calling thread; see [`ReaderBuilder`] for other settings. BGZF input
    /// without the end-of-file marker block is read to its end and reported by
    /// [`eof_block_missing`](Self::eof_block_missing).
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened or its first bytes cannot be read.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        ReaderBuilder::new().build_from_path(path)
    }
}

impl<R: BufRead> Reader<R> {
    /// Reads the header: the `##` meta lines and the `#CHROM` line.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the input does not start with
    /// `##fileformat=`, and the errors listed for [`Header::parse`].
    pub fn read_header(&mut self) -> io::Result<Header> {
        let mut text = Vec::new();
        loop {
            let start = text.len();
            if self.inner.read_until(b'\n', &mut text)? == 0 {
                break;
            }
            let line = &text[start..];
            if start == 0 && !line.starts_with(b"##fileformat=") {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "VCF header does not start with ##fileformat",
                ));
            }
            if line.starts_with(b"#") && !line.starts_with(b"##") {
                break;
            }
            if !line.starts_with(b"#") {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "VCF header has no #CHROM line",
                ));
            }
        }
        Header::parse(&text)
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

    /// Reads the next data line into `record`, skipping empty lines. Returns `Ok(false)` at end
    /// of input.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the line is not UTF-8 or has fewer than eight
    /// columns, and any error from the underlying stream.
    pub fn read_record(&mut self, record: &mut Record) -> io::Result<bool> {
        loop {
            let buf = record.buf_mut();
            if self.inner.read_line(buf)? == 0 {
                return Ok(false);
            }
            let len = buf.trim_end_matches(['\n', '\r']).len();
            buf.truncate(len);
            if !buf.is_empty() {
                record.index()?;
                return Ok(true);
            }
        }
    }
}

/// Iterator over the records of a [`Reader`], returned by [`Reader::records`].
#[derive(Debug)]
pub struct Records<'a, R> {
    reader: &'a mut Reader<R>,
    done: bool,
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
