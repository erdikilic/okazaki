//! [`ReaderBuilder`]: compression and BGZF decompression threads of a VCF [`Reader`].

use std::io::{self, BufRead, Read};
use std::num::NonZeroUsize;
use std::path::Path;

use super::Reader;
use crate::compression::{Compression, DecoderSettings};

/// Builder for a VCF [`Reader`] over plain, BGZF-compressed or gzip-compressed input.
///
/// By default the compression is detected from the first bytes of the input, BGZF is inflated on
/// the calling thread, and BGZF input that ends without the BGZF end-of-file marker block is
/// read to its end and reported by [`Reader::eof_block_missing`], as htslib reads it with a
/// warning. [`Reader::from_path`] uses these defaults.
///
/// ```
/// use std::io::Write;
/// use std::num::NonZeroUsize;
///
/// use okazaki_vcf::ReaderBuilder;
///
/// let mut bgzf = okazaki_bgzf::Writer::new(Vec::new());
/// bgzf.write_all(
///     b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
///       chr1\t10\t.\tA\tC\t.\t.\t.\n",
/// )?;
/// let data = bgzf.finish()?;
///
/// let mut reader = ReaderBuilder::new()
///     .set_worker_count(NonZeroUsize::new(2).unwrap())
///     .build_from_reader(std::io::Cursor::new(data))?;
/// reader.read_header()?;
/// assert_eq!(reader.records().count(), 1);
/// # Ok::<(), std::io::Error>(())
/// ```
///
/// A `.vcf.gz` without the end-of-file marker block is read and reported by default, and is an
/// error in strict mode:
///
/// ```
/// use std::io::{Cursor, ErrorKind, Write};
///
/// use okazaki_vcf::ReaderBuilder;
///
/// let mut bgzf = okazaki_bgzf::Writer::new(Vec::new());
/// bgzf.write_all(
///     b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
///       chr1\t10\t.\tA\tC\t.\t.\t.\n",
/// )?;
/// let mut data = bgzf.finish()?;
/// // Drops the end-of-file marker block, as a writer that never finished would.
/// data.truncate(data.len() - okazaki_bgzf::EOF_BLOCK.len());
///
/// let mut reader = ReaderBuilder::new().build_from_reader(Cursor::new(data.clone()))?;
/// reader.read_header()?;
/// assert_eq!(reader.records().count(), 1);
/// assert!(reader.eof_block_missing());
///
/// let mut strict = ReaderBuilder::new()
///     .set_require_eof_block(true)
///     .build_from_reader(Cursor::new(data))?;
/// strict.read_header()?;
/// let err = strict.records().last().unwrap().unwrap_err();
/// assert_eq!(err.kind(), ErrorKind::UnexpectedEof);
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone, Default)]
pub struct ReaderBuilder {
    settings: DecoderSettings,
}

impl ReaderBuilder {
    /// Creates a builder with default settings.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the compression of the input instead of detecting it from the first bytes. Gzip
    /// input other than BGZF is only detected.
    #[must_use]
    pub fn set_compression(mut self, compression: Compression) -> Self {
        self.settings.compression = Some(compression);
        self
    }

    /// Inflates BGZF input on `worker_count` background threads with an
    /// [`okazaki_bgzf::MultithreadedReader`]. Other input is read on the calling thread.
    #[must_use]
    pub fn set_worker_count(mut self, worker_count: NonZeroUsize) -> Self {
        self.settings.worker_count = Some(worker_count);
        self
    }

    /// Sets whether BGZF input must end with the BGZF end-of-file marker block (default `false`).
    ///
    /// By default, input that ends right after a complete block is read to that point, as
    /// htslib does with a warning, and [`Reader::eof_block_missing`] reports it. With `true` it
    /// fails with [`io::ErrorKind::UnexpectedEof`] after the records before the end. Input cut
    /// inside a block is an error either way.
    #[must_use]
    pub fn set_require_eof_block(mut self, require: bool) -> Self {
        self.settings.require_eof_block = require;
        self
    }

    /// Opens the file at `path` and builds a reader over it; see
    /// [`build_from_reader`](Self::build_from_reader).
    ///
    /// # Errors
    ///
    /// Returns any error from opening the file, and the errors listed for
    /// [`build_from_reader`](Self::build_from_reader).
    pub fn build_from_path(
        self,
        path: impl AsRef<Path>,
    ) -> io::Result<Reader<Box<dyn BufRead + Send>>> {
        let (stream, status) = self.settings.decoder_from_path(path.as_ref())?;
        Ok(Reader::with_eof_status(stream, status))
    }

    /// Builds a reader over `reader`, such as a file, `stdin` or a pipe. The bytes read to
    /// detect the compression are passed on to the decoder, so `reader` need not be seekable.
    ///
    /// # Errors
    ///
    /// Returns any error from reading the first bytes of `reader`. Errors in the compressed data
    /// are returned by the reader as it reads.
    pub fn build_from_reader<R: Read + Send + 'static>(
        self,
        reader: R,
    ) -> io::Result<Reader<Box<dyn BufRead + Send>>> {
        let (stream, status) = self.settings.decoder(reader)?;
        Ok(Reader::with_eof_status(stream, status))
    }
}
