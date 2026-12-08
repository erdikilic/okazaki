//! [`WriterBuilder`]: compression, threads and index building of a BCF [`Writer`].

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::num::NonZeroUsize;
use std::path::Path;

use okazaki_bgzf::{AnyWriter, CompressionLevel, VirtualPosition};

use super::{Indexing, Writer, invalid_input};
use crate::indexing::SortCheck;
use crate::{Compression, csi};

/// Builder for a BCF [`Writer`], BGZF-compressed on the calling thread or on worker threads, or
/// uncompressed, optionally building a CSI index while writing.
///
/// The writer is built over an [`AnyWriter`]; call [`Writer::finish`] (or
/// [`Writer::finish_with_index`]) to write the BGZF end-of-file marker block and observe write
/// errors.
///
/// The index is built from the virtual position of every record, which only the single-threaded
/// BGZF writer reports as it writes: [`set_index`](Self::set_index) cannot be combined with
/// [`set_worker_count`](Self::set_worker_count) or with uncompressed output, and the build
/// methods fail with [`io::ErrorKind::InvalidInput`] for these combinations.
///
/// ```
/// use std::num::NonZeroUsize;
///
/// use okazaki_vcf::{Header, Record, Region, bcf};
///
/// let header = Header::parse(
///     b"##fileformat=VCFv4.3\n##contig=<ID=chr1>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
/// )?;
/// let record = Record::parse("chr1\t100\t.\tA\tG\t.\t.\t.")?;
///
/// // Compressed on two worker threads.
/// let mut writer = bcf::WriterBuilder::new()
///     .set_worker_count(NonZeroUsize::new(2).unwrap())
///     .build_from_writer(Vec::new())?;
/// writer.write_header(&header)?;
/// writer.write_record(&record)?;
/// assert!(okazaki_bgzf::is_bgzf(&writer.finish()?));
///
/// // Compressed on the calling thread, with a CSI index built while writing.
/// let mut writer = bcf::WriterBuilder::new()
///     .set_index(true)
///     .build_from_writer(Vec::new())?;
/// writer.write_header(&header)?;
/// writer.write_record(&record)?;
/// let (data, index) = writer.finish_with_index()?;
///
/// let mut reader = bcf::IndexedReader::new(std::io::Cursor::new(data), index)?;
/// reader.read_header()?;
/// let region: Region = "chr1:1-200".parse()?;
/// assert_eq!(reader.query(&region)?.count(), 1);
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
    /// Creates a builder: BGZF compression at level 6 on the calling thread, no index.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the compression of the output (default [`Compression::Bgzf`]).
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

    /// Compresses on `worker_count` background threads with an
    /// [`okazaki_bgzf::MultithreadedWriter`]. The output bytes are the same as with compression on
    /// the calling thread. Cannot be combined with [`set_index`](Self::set_index).
    #[must_use]
    pub fn set_worker_count(mut self, worker_count: NonZeroUsize) -> Self {
        self.worker_count = Some(worker_count);
        self
    }

    /// Sets whether a CSI index of the records written is built, returned by
    /// [`Writer::finish_with_index`] as [`csi::build_from_bcf`] would build it from the file
    /// (default `false`).
    ///
    /// The records must be sorted: the records of a contig contiguous and ordered by POS. Needs
    /// BGZF output compressed on the calling thread.
    #[must_use]
    pub fn set_index(mut self, index: bool) -> Self {
        self.index = index;
        self
    }

    /// Creates (or truncates) the BCF file at `path`, buffered with a 1 MiB [`BufWriter`], and
    /// builds a writer over it.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] for an index combined with a worker count or
    /// uncompressed output, before creating the file, and any error from [`File::create`].
    pub fn build_from_path(
        self,
        path: impl AsRef<Path>,
    ) -> io::Result<Writer<AnyWriter<BufWriter<File>>>> {
        self.validate()?;
        let file = BufWriter::with_capacity(1 << 20, File::create(path)?);
        self.build_from_writer(file)
    }

    /// Builds a writer that writes BCF to `writer`. Call [`Writer::write_header`] before
    /// writing records.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] for an index combined with a worker count or
    /// uncompressed output.
    pub fn build_from_writer<W: Write + Send + 'static>(
        self,
        writer: W,
    ) -> io::Result<Writer<AnyWriter<W>>> {
        self.validate()?;
        let inner = match (self.compression(), self.worker_count) {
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
        let mut writer = Writer::from_uncompressed(inner);
        if self.index {
            writer.indexing = Some(Box::new(Indexing {
                position: virtual_position::<W>,
                indexer: csi::indexer(),
                sort: SortCheck::default(),
                contigs: BTreeMap::new(),
                n_refs: 0,
                incomplete: false,
            }));
        }
        Ok(writer)
    }

    fn compression(&self) -> Compression {
        self.compression.unwrap_or(Compression::Bgzf)
    }

    fn validate(&self) -> io::Result<()> {
        if self.index && (self.worker_count.is_some() || self.compression() != Compression::Bgzf) {
            return Err(invalid_input(
                "a BCF index is built while writing only with BGZF compression on the calling \
                 thread; set either an index or a worker count or uncompressed output",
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
