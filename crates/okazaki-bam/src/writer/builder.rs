//! [`WriterBuilder`]: compression level, worker threads and index building of a BAM [`Writer`].

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::num::NonZeroUsize;
use std::path::Path;

use okazaki_bgzf::{
    AnyWriter, CompressionLevel, VirtualPosition, Writer as BgzfWriter,
    WriterBuilder as BgzfWriterBuilder,
};

use super::{FILE_BUF_CAPACITY, IndexFormat, Indexing, Writer};

/// Builder for a BAM [`Writer`] with a compression level, BGZF compression on worker threads,
/// or a BAI or CSI index built while writing.
///
/// The writer is built over an [`AnyWriter`]: a single-threaded BGZF writer by default, or an
/// [`okazaki_bgzf::MultithreadedWriter`] with [`set_worker_count`](Self::set_worker_count). Call
/// [`Writer::finish`] (or [`Writer::finish_with_index`]) to write the BGZF end-of-file marker
/// block.
///
/// An index is built from the virtual position of every record, which only the single-threaded
/// BGZF writer reports as it writes: [`set_index_format`](Self::set_index_format) and
/// [`set_worker_count`](Self::set_worker_count) cannot be combined, and the build methods fail
/// with [`io::ErrorKind::InvalidInput`] if both are set.
///
/// ```
/// use std::num::NonZeroUsize;
///
/// use okazaki_bam::{IndexFormat, Reader, RecordBuilder, WriterBuilder};
/// use okazaki_bgzf::CompressionLevel;
/// use okazaki_sam::{CigarKind, CigarOp, Flags, Header};
///
/// let mut header = Header::new();
/// header.add_reference("chr1", 1_000)?;
/// let record = RecordBuilder::new()
///     .set_name("r1")
///     .set_flags(Flags::empty())
///     .set_reference_id(Some(0))
///     .set_alignment_start(Some(10))
///     .set_cigar(vec![CigarOp::new(CigarKind::Match, 4)])
///     .set_sequence("ACGT")
///     .build()?;
///
/// // Compressed on two worker threads.
/// let mut writer = WriterBuilder::new()
///     .set_worker_count(NonZeroUsize::new(2).unwrap())
///     .set_compression_level(CompressionLevel::FAST)
///     .build_from_writer(Vec::new())?;
/// writer.write_header(&header)?;
/// writer.write_record(record.as_ref())?;
/// let bam = writer.finish()?;
/// let mut reader = Reader::new(bam.as_slice());
/// reader.read_header()?;
/// assert_eq!(reader.records().count(), 1);
///
/// // Compressed on the calling thread, with a BAI index built while writing.
/// let mut writer = WriterBuilder::new()
///     .set_index_format(IndexFormat::Bai)
///     .build_from_writer(Vec::new())?;
/// writer.write_header(&header)?;
/// writer.write_record(record.as_ref())?;
/// let (bam, index) = writer.finish_with_index()?;
/// assert!(okazaki_bgzf::is_bgzf(&bam));
/// let mut bai = Vec::new();
/// index.write(&mut bai)?;
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Clone, Debug, Default)]
pub struct WriterBuilder {
    compression_level: CompressionLevel,
    worker_count: Option<NonZeroUsize>,
    index_format: Option<IndexFormat>,
}

impl WriterBuilder {
    /// Creates a builder: compression level 6 on the calling thread, no index.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the BGZF compression level (default [`CompressionLevel::DEFAULT`]).
    #[must_use]
    pub fn set_compression_level(mut self, level: CompressionLevel) -> Self {
        self.compression_level = level;
        self
    }

    /// Compresses on `worker_count` background threads with an
    /// [`okazaki_bgzf::MultithreadedWriter`], instead of on the calling thread. The output is
    /// identical. Cannot be combined with [`set_index_format`](Self::set_index_format).
    #[must_use]
    pub fn set_worker_count(mut self, worker_count: NonZeroUsize) -> Self {
        self.worker_count = Some(worker_count);
        self
    }

    /// Builds an index of the records written, returned by [`Writer::finish_with_index`].
    ///
    /// The records must be coordinate-sorted, as for [`bai::Index::build_from_bgzf`]. Each
    /// record is validated and its reference span taken from its CIGAR as it is written. Cannot
    /// be combined with [`set_worker_count`](Self::set_worker_count).
    ///
    /// [`bai::Index::build_from_bgzf`]: crate::bai::Index::build_from_bgzf
    #[must_use]
    pub fn set_index_format(mut self, format: IndexFormat) -> Self {
        self.index_format = Some(format);
        self
    }

    /// Creates (or truncates) the BAM file at `path`, buffered with a 1 MiB [`BufWriter`], and
    /// builds a writer over it.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if both an index format and a worker count are
    /// set, before creating the file, and any error from [`File::create`].
    pub fn build_from_path(
        self,
        path: impl AsRef<Path>,
    ) -> io::Result<Writer<AnyWriter<BufWriter<File>>>> {
        self.validate()?;
        let file = BufWriter::with_capacity(FILE_BUF_CAPACITY, File::create(path)?);
        self.build_from_writer(file)
    }

    /// Builds a writer that writes BGZF-compressed BAM to `writer`. Call
    /// [`Writer::write_header`] before writing records.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if both an index format and a worker count are
    /// set.
    pub fn build_from_writer<W: Write + Send + 'static>(
        self,
        writer: W,
    ) -> io::Result<Writer<AnyWriter<W>>> {
        self.validate()?;
        let bgzf = match self.worker_count {
            Some(worker_count) => AnyWriter::Multithreaded(
                BgzfWriterBuilder::new()
                    .set_worker_count(worker_count)
                    .set_compression_level(self.compression_level)
                    .build_from_writer(writer)?,
            ),
            None => AnyWriter::Single(BgzfWriter::with_level(writer, self.compression_level)),
        };
        let mut writer = Writer::from_uncompressed(bgzf);
        writer.indexing = self.index_format.map(|format| {
            Box::new(Indexing {
                format,
                position: virtual_position::<W>,
                state: None,
                incomplete: false,
            })
        });
        Ok(writer)
    }

    fn validate(&self) -> io::Result<()> {
        if self.index_format.is_some() && self.worker_count.is_some() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "a BAM index is built while writing only with single-threaded compression; \
                 set either an index format or a worker count",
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
