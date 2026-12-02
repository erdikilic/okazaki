//! VCF text writer.

use std::io::{self, Write};

use okazaki_bgzf::AnyWriter;

use crate::header::Header;
use crate::record::Record;

mod builder;

pub use builder::WriterBuilder;

/// Writes a VCF header and data lines to a [`Write`] sink.
///
/// For BGZF-compressed output, build the writer with a [`WriterBuilder`] and call
/// [`Writer::finish`], or write into a BGZF writer such as [`okazaki_bgzf::Writer`] and call its
/// `finish` method on [`Writer::into_inner`].
///
/// ```
/// use okazaki_vcf::{Header, Record, Writer};
///
/// let header =
///     Header::parse(b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")?;
/// let mut writer = Writer::new(okazaki_bgzf::Writer::new(Vec::new()));
/// writer.write_header(&header)?;
/// writer.write_record(&Record::parse("chr1\t10\t.\tA\tC\t.\t.\t.")?)?;
/// let compressed = writer.into_inner().finish()?;
/// assert!(okazaki_bgzf::is_bgzf(&compressed));
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug)]
pub struct Writer<W> {
    inner: W,
}

impl<W: Write> Writer<W> {
    /// Creates a writer over `inner`.
    pub fn new(inner: W) -> Self {
        Self { inner }
    }

    /// Writes the header text (see [`Header::to_text`]).
    ///
    /// # Errors
    ///
    /// Returns any error from the underlying sink.
    pub fn write_header(&mut self, header: &Header) -> io::Result<()> {
        self.inner.write_all(header.to_text().as_bytes())
    }

    /// Writes one data line followed by a newline.
    ///
    /// # Errors
    ///
    /// Returns any error from the underlying sink.
    pub fn write_record(&mut self, record: &Record) -> io::Result<()> {
        self.inner.write_all(record.as_str().as_bytes())?;
        self.inner.write_all(b"\n")
    }

    /// Flushes the underlying sink.
    ///
    /// # Errors
    ///
    /// Returns any error from the underlying sink.
    pub fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }

    /// Returns a shared reference to the underlying sink.
    pub fn get_ref(&self) -> &W {
        &self.inner
    }

    /// Returns a mutable reference to the underlying sink.
    pub fn get_mut(&mut self) -> &mut W {
        &mut self.inner
    }

    /// Consumes the writer and returns the underlying sink, without flushing it.
    pub fn into_inner(self) -> W {
        self.inner
    }
}

impl<W: Write> Writer<AnyWriter<W>> {
    /// Finishes the output, writing the BGZF end-of-file marker block for BGZF output, and
    /// returns the inner writer, flushed; see [`AnyWriter::finish`].
    ///
    /// # Errors
    ///
    /// Returns any error from compressing or writing the remaining data, or from flushing.
    ///
    /// # Panics
    ///
    /// Panics if the writer thread of a multithreaded BGZF writer panicked.
    pub fn finish(self) -> io::Result<W> {
        self.inner.finish()
    }
}
