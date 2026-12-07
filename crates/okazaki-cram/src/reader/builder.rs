//! [`ReaderBuilder`]: reference source, read name prefix and `MD`/`NM` generation of a CRAM
//! [`Reader`].

use std::fmt;
use std::fs::File;
#[cfg(feature = "rayon")]
use std::io::Read;
use std::io::{self, BufReader};
#[cfg(feature = "rayon")]
use std::num::NonZeroUsize;
use std::path::Path;
use std::sync::Arc;
#[cfg(feature = "rayon")]
use std::thread;

use super::Reader;
#[cfg(feature = "rayon")]
use crate::mt_reader::MultithreadedReader;
#[cfg(feature = "rayon")]
use crate::reference::MutexReference;
use crate::reference::{ReferenceSource, SyncReferenceSource};

/// Builder for a CRAM [`Reader`].
///
/// Defaults: no reference source, generated read names prefixed with the file name
/// ([`build_from_path`](Self::build_from_path)) or `cram`
/// ([`build_from_reader`](Self::build_from_reader)), and `MD` and `NM` computed for mapped
/// reads that do not store them. The settings can be changed on the reader with
/// [`Reader::set_reference`], [`Reader::set_name_prefix`] and [`Reader::set_generate_md_nm`].
///
/// ```
/// use std::io::Cursor;
///
/// use okazaki_cram::{ReaderBuilder, Writer};
/// use okazaki_fasta::{IndexedReader, fai};
/// use okazaki_sam::Header;
///
/// let fasta = b">chr1\nACGTACGTAAACCCGGGTTTACGTACGT\n".to_vec();
/// let index = fai::Index::build(fasta.as_slice())?;
/// let reference = IndexedReader::new(Cursor::new(fasta), index);
///
/// let mut writer = Writer::new(Vec::new());
/// writer.write_header(&Header::new())?;
/// let cram = writer.finish()?;
///
/// let mut reader = ReaderBuilder::new()
///     .set_reference(reference)
///     .set_generate_md_nm(false)
///     .build_from_reader(cram.as_slice());
/// reader.read_header()?;
/// # Ok::<(), std::io::Error>(())
/// ```
pub struct ReaderBuilder {
    pub(crate) reference: Option<Box<dyn ReferenceSource>>,
    pub(crate) shared_reference: Option<Arc<dyn SyncReferenceSource>>,
    pub(crate) name_prefix: Option<Vec<u8>>,
    pub(crate) generate_md_nm: bool,
    #[cfg(feature = "rayon")]
    pub(crate) worker_count: NonZeroUsize,
    #[cfg(feature = "rayon")]
    pub(crate) rayon_pool: Option<Arc<rayon::ThreadPool>>,
}

impl fmt::Debug for ReaderBuilder {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut d = f.debug_struct("ReaderBuilder");
        d.field(
            "has_reference",
            &(self.reference.is_some() || self.shared_reference.is_some()),
        )
        .field("name_prefix", &self.name_prefix)
        .field("generate_md_nm", &self.generate_md_nm);
        #[cfg(feature = "rayon")]
        d.field("worker_count", &self.worker_count)
            .field("has_rayon_pool", &self.rayon_pool.is_some());
        d.finish()
    }
}

impl Default for ReaderBuilder {
    fn default() -> Self {
        Self {
            reference: None,
            shared_reference: None,
            name_prefix: None,
            generate_md_nm: true,
            #[cfg(feature = "rayon")]
            worker_count: thread::available_parallelism().unwrap_or(NonZeroUsize::MIN),
            #[cfg(feature = "rayon")]
            rayon_pool: None,
        }
    }
}

impl ReaderBuilder {
    /// Creates a builder with default settings.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the source of reference bases; see [`Reader::set_reference`].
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

    /// Sets the prefix of generated read names; see [`Reader::set_name_prefix`].
    #[must_use]
    pub fn set_name_prefix(mut self, prefix: impl Into<Vec<u8>>) -> Self {
        self.name_prefix = Some(prefix.into());
        self
    }

    /// Sets whether `MD` and `NM` fields are computed for mapped reads that do not store them
    /// (default `true`); see [`Reader::set_generate_md_nm`].
    #[must_use]
    pub fn set_generate_md_nm(mut self, generate: bool) -> Self {
        self.generate_md_nm = generate;
        self
    }

    /// Sets the worker thread count for [`MultithreadedReader`] (default: available CPU count).
    ///
    /// Ignored if a caller-supplied Rayon pool is set via [`set_rayon_pool`](Self::set_rayon_pool).
    #[cfg(feature = "rayon")]
    #[must_use]
    pub fn set_worker_count(mut self, worker_count: NonZeroUsize) -> Self {
        self.worker_count = worker_count;
        self
    }

    /// Runs [`MultithreadedReader`] container decoding on `pool` instead of creating a private
    /// Rayon thread pool, and sets the worker count to the pool's thread count.
    #[cfg(feature = "rayon")]
    #[must_use]
    pub fn set_rayon_pool(mut self, pool: Arc<rayon::ThreadPool>) -> Self {
        self.worker_count =
            NonZeroUsize::new(pool.current_num_threads()).unwrap_or(NonZeroUsize::MIN);
        self.rayon_pool = Some(pool);
        self
    }

    /// Opens the CRAM file at `path`, buffered with a 1 MiB [`BufReader`], and builds a
    /// [`MultithreadedReader`] over it. Generated read names are prefixed with the file name
    /// unless a prefix is set.
    ///
    /// # Errors
    ///
    /// Returns any error from opening the file.
    #[cfg(feature = "rayon")]
    pub fn build_multithreaded_from_path(
        mut self,
        path: impl AsRef<Path>,
    ) -> io::Result<MultithreadedReader<BufReader<File>>> {
        let path = path.as_ref();
        let file = BufReader::with_capacity(1 << 20, File::open(path)?);
        if self.name_prefix.is_none()
            && let Some(name) = path.file_name()
        {
            self.name_prefix = Some(name.to_string_lossy().as_bytes().to_vec());
        }
        Ok(self.build_multithreaded_from_reader(file))
    }

    /// Builds a [`MultithreadedReader`] over CRAM input `reader`. Call
    /// [`MultithreadedReader::read_header`] before reading records.
    #[cfg(feature = "rayon")]
    #[must_use]
    pub fn build_multithreaded_from_reader<R: Read + Send + 'static>(
        self,
        reader: R,
    ) -> MultithreadedReader<R> {
        let reference: Option<Arc<dyn SyncReferenceSource>> =
            match (self.shared_reference, self.reference) {
                (Some(shared), _) => Some(shared),
                (None, Some(source)) => Some(Arc::new(MutexReference::new(source))),
                (None, None) => None,
            };
        let prefix = self.name_prefix.unwrap_or_else(|| b"cram".to_vec());
        MultithreadedReader::from_parts(
            reader,
            reference,
            prefix,
            self.generate_md_nm,
            self.worker_count,
            self.rayon_pool,
        )
    }

    /// Opens the CRAM file at `path`, buffered with a 1 MiB [`BufReader`], and builds a reader
    /// over it. Generated read names are prefixed with the file name unless a prefix is set.
    ///
    /// # Errors
    ///
    /// Returns any error from opening the file.
    pub fn build_from_path(
        mut self,
        path: impl AsRef<Path>,
    ) -> io::Result<Reader<BufReader<File>>> {
        let path = path.as_ref();
        let file = BufReader::with_capacity(1 << 20, File::open(path)?);
        if self.name_prefix.is_none()
            && let Some(name) = path.file_name()
        {
            self.name_prefix = Some(name.to_string_lossy().as_bytes().to_vec());
        }
        Ok(self.build_from_reader(file))
    }

    /// Builds a reader over CRAM input `reader`. Call [`Reader::read_header`] before reading
    /// records.
    #[must_use]
    pub fn build_from_reader<R>(self, reader: R) -> Reader<R> {
        let mut cram = Reader::new(reader);
        cram.reference = match (self.shared_reference, self.reference) {
            (Some(shared), _) => Some(Box::new(shared)),
            (None, reference) => reference,
        };
        if let Some(prefix) = self.name_prefix {
            cram.name_prefix = prefix;
        }
        cram.generate_md_nm = self.generate_md_nm;
        cram
    }
}
