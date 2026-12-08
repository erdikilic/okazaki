//! [`WriterBuilder`]: compression, compression level, threads, and tabix index building of a VCF
//! [`Writer`].

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::num::NonZeroUsize;
use std::path::Path;

use okazaki_bgzf::{AnyWriter, CompressionLevel, VirtualPosition};

use super::{TabixIndexing, Writer};
use crate::Compression;

/// Builder for a VCF [`Writer`], uncompressed or BGZF-compressed on the calling thread or on
/// worker threads, optionally building a tabix (`.tbi`) index while writing.
///
/// The writer is built over an [`AnyWriter`]; call [`Writer::finish`] (or
/// [`Writer::finish_with_index`]) to write the BGZF end-of-file marker block and observe write
/// errors.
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
///     .build_from_writer(Vec::new())?;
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
    index: bool,
}

impl WriterBuilder {
    /// Creates a builder: compression from the file extension (plain text for
    /// [`build_from_writer`](Self::build_from_writer) unless [`set_index`](Self::set_index) is
    /// enabled), compression level 6, on the calling thread, no index.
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
    /// Cannot be combined with [`set_index`](Self::set_index).
    #[must_use]
    pub fn set_worker_count(mut self, worker_count: NonZeroUsize) -> Self {
        self.worker_count = Some(worker_count);
        self
    }

    /// Sets whether a tabix (`.tbi`) index of the records written is built, returned by
    /// [`Writer::finish_with_index`] (default `false`).
    ///
    /// Records must be coordinate-sorted and within the tabix 2^29 coordinate limit. Requires
    /// single-threaded BGZF output: building the writer fails when it is combined with
    /// [`set_worker_count`](Self::set_worker_count) or [`Compression::Plain`].
    #[must_use]
    pub fn set_index(mut self, index: bool) -> Self {
        self.index = index;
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
    /// Returns [`io::ErrorKind::InvalidInput`] if [`set_index`](Self::set_index) is combined with
    /// plain output or a worker count (before creating the file), and any error from
    /// [`File::create`].
    pub fn build_from_path(
        mut self,
        path: impl AsRef<Path>,
    ) -> io::Result<Writer<AnyWriter<BufWriter<File>>>> {
        let path = path.as_ref();
        self.compression = Some(
            self.compression
                .unwrap_or_else(|| Compression::from_vcf_path(path)),
        );
        self.validate()?;
        let file = BufWriter::with_capacity(1 << 20, File::create(path)?);
        self.build_from_writer(file)
    }

    /// Builds a writer over `writer`.
    ///
    /// Output is uncompressed unless set with [`set_compression`](Self::set_compression), except
    /// when [`set_index`](Self::set_index) is enabled without an explicit compression, in which
    /// case single-threaded BGZF is chosen.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if [`set_index`](Self::set_index) is combined with
    /// plain output or a worker count.
    pub fn build_from_writer<W: Write + Send + 'static>(
        self,
        writer: W,
    ) -> io::Result<Writer<AnyWriter<W>>> {
        self.validate()?;
        let compression = self.compression();
        let inner = match (compression, self.worker_count) {
            (Compression::Bgzf, Some(worker_count)) => AnyWriter::Multithreaded(
                okazaki_bgzf::WriterBuilder::new()
                    .set_worker_count(worker_count)
                    .set_compression_level(self.compression_level)
                    .build_from_writer(writer)?,
            ),
            (Compression::Bgzf, None) => AnyWriter::Single(okazaki_bgzf::Writer::with_level(
                writer,
                self.compression_level,
            )),
            (Compression::Plain, _) => AnyWriter::Uncompressed(writer),
        };
        let mut out = Writer::new(inner);
        if self.index {
            out.indexing = Some(Box::new(TabixIndexing::new(virtual_position::<W>)));
        }
        Ok(out)
    }

    /// The compression of the output: as set, or BGZF when an index is built, or plain text.
    fn compression(&self) -> Compression {
        match self.compression {
            Some(c) => c,
            None if self.index => Compression::Bgzf,
            None => Compression::Plain,
        }
    }

    /// Rejects an index combined with output it cannot be built for.
    fn validate(&self) -> io::Result<()> {
        if self.index && (self.worker_count.is_some() || self.compression() != Compression::Bgzf) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "a VCF tabix index is built while writing only with BGZF compression on the \
                 calling thread; set either an index or a worker count or plain output",
            ));
        }
        Ok(())
    }
}

/// The virtual position of the next byte written to a single-threaded BGZF writer, the only kind
/// a [`WriterBuilder`] pairs with an index.
fn virtual_position<W: Write>(writer: &AnyWriter<W>) -> VirtualPosition {
    writer.virtual_position().unwrap_or_default()
}
