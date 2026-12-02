//! [`WriterBuilder`]: compression, compression level and threads of a VCF [`Writer`].

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::num::NonZeroUsize;
use std::path::Path;

use okazaki_bgzf::{AnyWriter, CompressionLevel};

use super::Writer;
use crate::Compression;

/// Builder for a VCF [`Writer`], uncompressed or BGZF-compressed on the calling thread or on
/// worker threads.
///
/// The writer is built over an [`AnyWriter`]; call [`Writer::finish`] to write the BGZF
/// end-of-file marker block and observe write errors.
///
/// ```
/// use std::num::NonZeroUsize;
///
/// use okazaki_vcf::{Compression, Header, Reader, Record, WriterBuilder};
///
/// let header =
///     Header::parse(b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")?;
/// let mut writer = WriterBuilder::new()
///     .set_compression(Compression::Bgzf)
///     .set_worker_count(NonZeroUsize::new(2).unwrap())
///     .build_from_writer(Vec::new());
/// writer.write_header(&header)?;
/// writer.write_record(&Record::parse("chr1\t10\t.\tA\tC\t.\t.\t.")?)?;
/// let compressed = writer.finish()?;
/// assert!(okazaki_bgzf::is_bgzf(&compressed));
///
/// let mut reader = Reader::new(okazaki_bgzf::Reader::new(compressed.as_slice()));
/// reader.read_header()?;
/// assert_eq!(reader.records().count(), 1);
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone, Default)]
pub struct WriterBuilder {
    compression: Option<Compression>,
    compression_level: CompressionLevel,
    worker_count: Option<NonZeroUsize>,
}

impl WriterBuilder {
    /// Creates a builder: compression from the file extension (plain text for
    /// [`build_from_writer`](Self::build_from_writer)), compression level 6, on the calling
    /// thread.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the compression of the output, overriding the file extension.
    #[must_use]
    pub fn set_compression(mut self, compression: Compression) -> Self {
        self.compression = Some(compression);
        self
    }

    /// Sets the BGZF compression level (default [`CompressionLevel::DEFAULT`]).
    #[must_use]
    pub fn set_compression_level(mut self, level: CompressionLevel) -> Self {
        self.compression_level = level;
        self
    }

    /// Compresses BGZF output on `worker_count` background threads with an
    /// [`okazaki_bgzf::MultithreadedWriter`]. Plain output is written on the calling thread.
    #[must_use]
    pub fn set_worker_count(mut self, worker_count: NonZeroUsize) -> Self {
        self.worker_count = Some(worker_count);
        self
    }

    /// Creates (or truncates) the file at `path`, buffered with a 1 MiB [`BufWriter`], and
    /// builds a writer over it.
    ///
    /// Unless set with [`set_compression`](Self::set_compression), the compression follows the
    /// extension: `.gz`, `.bgz` and `.bgzf` are BGZF, and anything else is plain text.
    ///
    /// # Errors
    ///
    /// Returns any error from [`File::create`].
    pub fn build_from_path(
        mut self,
        path: impl AsRef<Path>,
    ) -> io::Result<Writer<AnyWriter<BufWriter<File>>>> {
        let path = path.as_ref();
        let compression = self
            .compression
            .unwrap_or_else(|| Compression::from_vcf_path(path));
        self.compression = Some(compression);
        let file = BufWriter::with_capacity(1 << 20, File::create(path)?);
        Ok(self.build_from_writer(file))
    }

    /// Builds a writer over `writer`, uncompressed unless set with
    /// [`set_compression`](Self::set_compression).
    #[must_use]
    pub fn build_from_writer<W: Write + Send + 'static>(self, writer: W) -> Writer<AnyWriter<W>> {
        let inner = match (self.compression, self.worker_count) {
            (Some(Compression::Bgzf), Some(worker_count)) => AnyWriter::Multithreaded(
                okazaki_bgzf::WriterBuilder::new()
                    .set_worker_count(worker_count)
                    .set_compression_level(self.compression_level)
                    .build_from_writer(writer),
            ),
            (Some(Compression::Bgzf), None) => AnyWriter::Single(okazaki_bgzf::Writer::with_level(
                writer,
                self.compression_level,
            )),
            (Some(Compression::Plain) | None, _) => AnyWriter::Uncompressed(writer),
        };
        Writer::new(inner)
    }
}
