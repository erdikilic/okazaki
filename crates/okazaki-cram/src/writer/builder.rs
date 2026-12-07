//! [`WriterBuilder`]: writer settings and the default block codecs of each format version.

use std::fmt;
use std::fs::File;
use std::io::{self, BufWriter, Write};
#[cfg(feature = "rayon")]
use std::num::NonZeroUsize;
use std::path::Path;
use std::sync::Arc;
#[cfg(feature = "rayon")]
use std::thread;

use super::{
    DEFAULT_BASES_PER_SLICE, DEFAULT_RECORDS_PER_SLICE, DEFAULT_SLICES_PER_CONTAINER,
    ReferenceMode, Version, Writer,
};
use crate::codecs::{Encoder, arith, rans_nx16, rans4x8};
#[cfg(feature = "rayon")]
use crate::mt_writer::MultithreadedWriter;
#[cfg(feature = "rayon")]
use crate::reference::MutexReference;
use crate::reference::{ReferenceSource, SyncReferenceSource};

/// Configures and creates a [`Writer`].
///
/// ```
/// use okazaki_cram::{Reader, Version, WriterBuilder};
/// use okazaki_sam::Header;
///
/// let mut writer = WriterBuilder::new()
///     .set_version(Version::V3_1)
///     .set_records_per_slice(1_000)
///     .build_from_writer(Vec::new())?;
/// writer.write_header(&Header::new())?;
/// let cram = writer.finish()?;
///
/// let mut reader = Reader::new(cram.as_slice());
/// reader.read_header()?;
/// # Ok::<(), std::io::Error>(())
/// ```
pub struct WriterBuilder {
    pub(crate) version: Version,
    pub(crate) records_per_slice: usize,
    pub(crate) bases_per_slice: usize,
    pub(crate) slices_per_container: usize,
    pub(crate) reference: Option<Box<dyn ReferenceSource>>,
    pub(crate) shared_reference: Option<Arc<dyn SyncReferenceSource>>,
    /// The mode set with [`WriterBuilder::set_reference_mode`], if any.
    pub(crate) reference_mode: Option<ReferenceMode>,
    pub(crate) read_names: bool,
    pub(crate) encoders: Option<Vec<Encoder>>,
    #[cfg(feature = "rayon")]
    pub(crate) worker_count: NonZeroUsize,
    #[cfg(feature = "rayon")]
    pub(crate) rayon_pool: Option<Arc<rayon::ThreadPool>>,
}

impl fmt::Debug for WriterBuilder {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut d = f.debug_struct("WriterBuilder");
        d.field("version", &self.version)
            .field("records_per_slice", &self.records_per_slice)
            .field("bases_per_slice", &self.bases_per_slice)
            .field("slices_per_container", &self.slices_per_container)
            .field(
                "has_reference",
                &(self.reference.is_some() || self.shared_reference.is_some()),
            )
            .field("reference_mode", &self.reference_mode)
            .field("read_names", &self.read_names)
            .field("encoders", &self.encoders);
        #[cfg(feature = "rayon")]
        d.field("worker_count", &self.worker_count)
            .field("has_rayon_pool", &self.rayon_pool.is_some());
        d.finish()
    }
}

impl Default for WriterBuilder {
    fn default() -> Self {
        Self {
            version: Version::default(),
            records_per_slice: DEFAULT_RECORDS_PER_SLICE,
            bases_per_slice: DEFAULT_BASES_PER_SLICE,
            slices_per_container: DEFAULT_SLICES_PER_CONTAINER,
            reference: None,
            shared_reference: None,
            reference_mode: None,
            read_names: true,
            encoders: None,
            #[cfg(feature = "rayon")]
            worker_count: thread::available_parallelism().unwrap_or(NonZeroUsize::MIN),
            #[cfg(feature = "rayon")]
            rayon_pool: None,
        }
    }
}

impl WriterBuilder {
    /// Creates a builder with default settings.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the format version (default [`Version::V3_0`]).
    #[must_use]
    pub fn set_version(mut self, version: Version) -> Self {
        self.version = version;
        self
    }

    /// Sets the largest number of records per slice (default 10,000; at least 1).
    #[must_use]
    pub fn set_records_per_slice(mut self, n: usize) -> Self {
        self.records_per_slice = n.max(1);
        self
    }

    /// Sets the number of read bases after which a slice ends (default 5,000,000; at least 1).
    #[must_use]
    pub fn set_bases_per_slice(mut self, n: usize) -> Self {
        self.bases_per_slice = n.max(1);
        self
    }

    /// Sets the number of slices per container (default 1; at least 1).
    #[must_use]
    pub fn set_slices_per_container(mut self, n: usize) -> Self {
        self.slices_per_container = n.max(1);
        self
    }

    /// Sets the source of reference bases, for example an
    /// [`IndexedReader`](okazaki_fasta::IndexedReader).
    #[must_use]
    pub fn set_reference(mut self, source: impl ReferenceSource + 'static) -> Self {
        self.reference = Some(Box::new(source));
        self.shared_reference = None;
        self
    }

    /// Sets a thread-safe shared source of reference bases, such as
    /// [`SharedReference`](okazaki_fasta::SharedReference),
    /// [`RefCacheReference`](crate::RefCacheReference) or
    /// [`MemoryReference`](crate::MemoryReference).
    #[must_use]
    pub fn set_shared_reference(mut self, source: Arc<dyn SyncReferenceSource>) -> Self {
        self.shared_reference = Some(source);
        self.reference = None;
        self
    }

    /// Sets how bases are stored (default [`ReferenceMode::External`], or
    /// [`ReferenceMode::None`] when no reference source is set).
    #[must_use]
    pub fn set_reference_mode(mut self, mode: ReferenceMode) -> Self {
        self.reference_mode = Some(mode);
        self
    }

    /// Sets whether read names are stored (default `true`). Without them, decoders generate
    /// names, and mates in the same slice share one.
    #[must_use]
    pub fn set_preserve_read_names(mut self, keep: bool) -> Self {
        self.read_names = keep;
        self
    }

    /// Sets the block codecs to try. Each block is compressed with every codec in the list (and
    /// stored raw if none helps), and the smallest output is kept; the choice is reused for the
    /// same block in the following slices and retried periodically.
    ///
    /// The default is gzip level 5 and rANS 4x8 orders 0 and 1 for CRAM 3.0, and gzip level 5,
    /// rANS Nx16 (orders 0 and 1, with and without PACK and RLE), adaptive arithmetic coding,
    /// fqzcomp (for quality blocks), and name tokenisation (for read name blocks) for CRAM 3.1.
    #[must_use]
    pub fn set_block_encoders(mut self, encoders: impl IntoIterator<Item = Encoder>) -> Self {
        self.encoders = Some(encoders.into_iter().collect());
        self
    }

    /// Sets the worker thread count for [`MultithreadedWriter`] (default: available CPU count).
    ///
    /// Ignored if a caller-supplied Rayon pool is set via [`set_rayon_pool`](Self::set_rayon_pool).
    #[cfg(feature = "rayon")]
    #[must_use]
    pub fn set_worker_count(mut self, worker_count: NonZeroUsize) -> Self {
        self.worker_count = worker_count;
        self
    }

    /// Runs [`MultithreadedWriter`] container encoding and block compression on `pool` instead of
    /// creating a private Rayon thread pool, and sets the worker count to the pool's thread count.
    #[cfg(feature = "rayon")]
    #[must_use]
    pub fn set_rayon_pool(mut self, pool: Arc<rayon::ThreadPool>) -> Self {
        self.worker_count =
            NonZeroUsize::new(pool.current_num_threads()).unwrap_or(NonZeroUsize::MIN);
        self.rayon_pool = Some(pool);
        self
    }

    /// Creates (or truncates) a CRAM file at `path`, buffered with a 1 MiB [`BufWriter`], and
    /// builds a [`MultithreadedWriter`] over it; see
    /// [`build_multithreaded_from_writer`](Self::build_multithreaded_from_writer).
    ///
    /// # Errors
    ///
    /// As for [`build_multithreaded_from_writer`](Self::build_multithreaded_from_writer), and any
    /// error creating the file.
    #[cfg(feature = "rayon")]
    pub fn build_multithreaded_from_path(
        self,
        path: impl AsRef<Path>,
    ) -> io::Result<MultithreadedWriter<BufWriter<File>>> {
        let file = BufWriter::with_capacity(1 << 20, File::create(path)?);
        self.build_multithreaded_from_writer(file)
    }

    /// Creates a [`MultithreadedWriter`] over `writer`; call
    /// [`MultithreadedWriter::write_header`] before writing records.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] for a CRAM 3.0 file with a CRAM 3.1 codec, and
    /// for [`ReferenceMode::External`] or [`ReferenceMode::Embedded`] given explicitly without
    /// a reference source.
    #[cfg(feature = "rayon")]
    pub fn build_multithreaded_from_writer<W: Write + Send + 'static>(
        self,
        writer: W,
    ) -> io::Result<MultithreadedWriter<W>> {
        let invalid = |msg: &str| io::Error::new(io::ErrorKind::InvalidInput, msg.to_owned());
        let reference: Option<Arc<dyn SyncReferenceSource>> =
            match (self.shared_reference, self.reference) {
                (Some(shared), _) => Some(shared),
                (None, Some(source)) => Some(Arc::new(MutexReference::new(source))),
                (None, None) => None,
            };
        let mode = match (self.reference_mode, &reference) {
            (Some(ReferenceMode::None), _) | (None, None) => ReferenceMode::None,
            (mode, Some(_)) => mode.unwrap_or_default(),
            (Some(ReferenceMode::External), None) => {
                return Err(invalid("external references need a reference source"));
            },
            (Some(ReferenceMode::Embedded), None) => {
                return Err(invalid("embedded references need a reference source"));
            },
        };
        let candidates = self
            .encoders
            .unwrap_or_else(|| default_encoders(self.version));
        if self.version == Version::V3_0 && candidates.iter().any(|e| !e.is_cram_3_0()) {
            return Err(invalid("CRAM 3.0 files cannot use CRAM 3.1 codecs"));
        }
        Ok(MultithreadedWriter::from_parts(
            writer,
            self.version,
            mode,
            self.read_names,
            reference,
            candidates,
            self.records_per_slice,
            self.bases_per_slice,
            self.slices_per_container,
            self.worker_count,
            self.rayon_pool,
        ))
    }

    /// Creates (or truncates) a CRAM file at `path`, buffered with a 1 MiB [`BufWriter`]; see
    /// [`build_from_writer`](Self::build_from_writer).
    ///
    /// # Errors
    ///
    /// As for [`build_from_writer`](Self::build_from_writer), and any error creating the file.
    pub fn build_from_path(self, path: impl AsRef<Path>) -> io::Result<Writer<BufWriter<File>>> {
        let file = BufWriter::with_capacity(1 << 20, File::create(path)?);
        self.build_from_writer(file)
    }

    /// Creates a writer over `writer`; call [`Writer::write_header`] before writing records.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] for a CRAM 3.0 file with a CRAM 3.1 codec, and
    /// for [`ReferenceMode::External`] or [`ReferenceMode::Embedded`] given explicitly without
    /// a reference source.
    pub fn build_from_writer<W: Write>(self, writer: W) -> io::Result<Writer<W>> {
        Writer::from_builder(self, writer)
    }
}

/// Default codec candidates for a format version.
pub(super) fn default_encoders(version: Version) -> Vec<Encoder> {
    match version {
        Version::V3_0 => vec![
            Encoder::Gzip(5),
            Encoder::Rans4x8(rans4x8::Order::Zero),
            Encoder::Rans4x8(rans4x8::Order::One),
        ],
        Version::V3_1 => {
            let (o1, pack, rle) = (rans_nx16::ORDER, rans_nx16::PACK, rans_nx16::RLE);
            vec![
                Encoder::Gzip(5),
                Encoder::RansNx16(0),
                Encoder::RansNx16(o1),
                Encoder::RansNx16(pack),
                Encoder::RansNx16(o1 | pack),
                Encoder::RansNx16(rle),
                Encoder::RansNx16(o1 | rle),
                Encoder::Arith(0),
                Encoder::Arith(arith::ORDER),
                Encoder::Arith(arith::RLE),
                Encoder::Fqzcomp,
                Encoder::NameTokeniser,
            ]
        },
    }
}
