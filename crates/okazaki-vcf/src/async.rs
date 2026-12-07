//! Asynchronous VCF reading and writing on Tokio (feature `async`).
//!
//! [`Reader`] reads the header and records from any Tokio [`AsyncBufRead`] with the same parsing
//! as the blocking [`crate::Reader`]; [`Reader::from_path`] and [`Reader::from_compressed`] detect
//! BGZF, other gzip, and plain text from the first bytes. [`Writer`] writes the header and
//! records to any [`AsyncWrite`], for example an `okazaki_bgzf::r#async::Writer` for `.vcf.gz`.
//! Decompression and parsing run on the polling task.
//!
//! # Example
//!
//! ```
//! # #[tokio::main(flavor = "current_thread")]
//! # async fn main() -> std::io::Result<()> {
//! use okazaki_vcf::Record;
//! use okazaki_vcf::r#async::{Reader, Writer};
//!
//! let text = b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
//!              chr1\t5\t.\tA\tG\t.\tPASS\t.\n";
//! let mut reader = Reader::new(&text[..]);
//! let header = reader.read_header().await?;
//! let mut record = Record::default();
//! assert!(reader.read_record(&mut record).await?);
//!
//! let mut writer = Writer::new(Vec::new());
//! writer.write_header(&header).await?;
//! writer.write_record(&record).await?;
//! assert_eq!(writer.finish().await?, text);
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

use crate::header::Header;
use crate::record::Record;

/// Decoded input of [`Reader::from_path`] and [`Reader::from_compressed`].
pub type Decompressed = BufReader<Pin<Box<dyn AsyncRead + Send>>>;

/// Bytes read ahead to detect the compression format (a BGZF header with optional subfields).
const MAGIC_LEN: usize = 64;

/// An asynchronous VCF reader. Call [`Reader::read_header`] once, then
/// [`Reader::read_record`] until it returns `Ok(false)`.
#[derive(Debug)]
pub struct Reader<R> {
    inner: R,
}

impl<R: AsyncBufRead + Unpin> Reader<R> {
    /// Creates a reader over uncompressed VCF text.
    pub fn new(inner: R) -> Self {
        Self { inner }
    }

    /// Returns the inner reader.
    pub fn into_inner(self) -> R {
        self.inner
    }

    /// Reads the header: the `##` meta lines and the `#CHROM` line.
    ///
    /// # Errors
    ///
    /// As for the blocking [`crate::Reader::read_header`].
    pub async fn read_header(&mut self) -> io::Result<Header> {
        let mut text = Vec::new();
        loop {
            let start = text.len();
            if self.inner.read_until(b'\n', &mut text).await? == 0 {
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

    /// Reads the next data line into `record`, skipping empty lines. Returns `Ok(false)` at the
    /// end of the input.
    ///
    /// # Errors
    ///
    /// As for the blocking [`crate::Reader::read_record`].
    pub async fn read_record(&mut self, record: &mut Record) -> io::Result<bool> {
        loop {
            let buf = record.buf_mut();
            if self.inner.read_line(buf).await? == 0 {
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

impl Reader<Decompressed> {
    /// Opens a VCF file, detecting BGZF, other gzip, and plain text from its first bytes.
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
        let (bgzf, gzip) = (is_bgzf(&magic), magic.starts_with(&[0x1f, 0x8b]));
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

/// An asynchronous VCF writer over a Tokio [`AsyncWrite`]; formats the header and records like
/// the blocking [`crate::Writer`].
#[derive(Debug)]
pub struct Writer<W> {
    inner: W,
}

impl<W: AsyncWrite + Unpin> Writer<W> {
    /// Creates a writer over `inner`.
    pub fn new(inner: W) -> Self {
        Self { inner }
    }

    /// Writes the header text (see [`Header::to_text`]).
    ///
    /// # Errors
    ///
    /// Returns any error from the inner writer.
    pub async fn write_header(&mut self, header: &Header) -> io::Result<()> {
        self.inner.write_all(header.to_text().as_bytes()).await
    }

    /// Writes one data line followed by a newline.
    ///
    /// # Errors
    ///
    /// Returns any error from the inner writer.
    pub async fn write_record(&mut self, record: &Record) -> io::Result<()> {
        self.inner.write_all(record.as_str().as_bytes()).await?;
        self.inner.write_all(b"\n").await
    }

    /// Flushes and returns the inner writer. A BGZF inner writer still needs its own `finish`
    /// to write the end-of-file marker.
    ///
    /// # Errors
    ///
    /// Returns any error from the inner writer.
    pub async fn finish(mut self) -> io::Result<W> {
        self.inner.flush().await?;
        Ok(self.inner)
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
}
