//! [`ReaderBuilder`]: a BAM [`Reader`] over a multithreaded BGZF reader.

use std::fs::File;
use std::io::{self, Read};
use std::num::NonZeroUsize;
use std::path::Path;
use std::sync::Arc;

use okazaki_bgzf::MultithreadedReader as BgzfMtReader;
use okazaki_sam::Header;

use super::Reader;
use crate::open::{AnyReader, open_path, open_stream};

/// Builder for a BAM [`Reader`] that inflates BGZF blocks on several threads.
///
/// The reader is built over an [`okazaki_bgzf::MultithreadedReader`], which reads ahead on
/// background threads. It offers the sequential record API and the parallel methods that borrow
/// records from the inflated buffers ([`Reader::into_par_for_each_zero_copy`],
/// [`Reader::into_par_transform`]). [`Reader::new`] and [`Reader::from_path`] inflate on the
/// calling thread instead.
///
/// Defaults: one inflate thread per available CPU (as reported by
/// [`std::thread::available_parallelism`], 1 if unknown), dedicated threads rather than a Rayon
/// pool, and the BGZF end-of-file marker block not required (see
/// [`set_require_eof_block`](Self::set_require_eof_block)).
///
/// ```
/// use std::io::Cursor;
/// use std::num::NonZeroUsize;
///
/// use okazaki_bam::{ReaderBuilder, Record, RecordBuilder, Writer};
/// use okazaki_sam::{Flags, Header};
///
/// let mut writer = Writer::new(Vec::new());
/// writer.write_header(&Header::new())?;
/// for i in 0..10 {
///     let record = RecordBuilder::new()
///         .set_name(format!("read{i}"))
///         .set_flags(Flags::UNMAPPED)
///         .set_sequence("ACGT")
///         .build()?;
///     writer.write_record(record.as_ref())?;
/// }
/// let bam = writer.finish()?;
///
/// let mut reader = ReaderBuilder::new()
///     .set_worker_count(NonZeroUsize::new(2).unwrap())
///     .build_from_reader(Cursor::new(bam))?;
/// reader.read_header()?;
/// let mut record = Record::default();
/// let mut n = 0;
/// while reader.read_record(&mut record)? {
///     n += 1;
/// }
/// assert_eq!(n, 10);
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Clone, Debug, Default)]
pub struct ReaderBuilder {
    bgzf: okazaki_bgzf::ReaderBuilder,
}

impl ReaderBuilder {
    /// Creates a builder with default settings.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the number of BGZF inflate threads; see
    /// [`okazaki_bgzf::ReaderBuilder::set_worker_count`].
    #[must_use]
    pub fn set_worker_count(mut self, worker_count: NonZeroUsize) -> Self {
        self.bgzf = self.bgzf.set_worker_count(worker_count);
        self
    }

    /// Inflates BGZF blocks on `pool` instead of dedicated threads; see
    /// [`okazaki_bgzf::ReaderBuilder::set_rayon_pool`].
    ///
    /// The parallel methods called without a pool, such as
    /// [`Reader::into_par_for_each_zero_copy`], then run on the same pool, so decompression and
    /// record processing share its threads.
    #[must_use]
    pub fn set_rayon_pool(mut self, pool: Arc<rayon::ThreadPool>) -> Self {
        self.bgzf = self.bgzf.set_rayon_pool(pool);
        self
    }

    /// Sets whether the input must end with the BGZF end-of-file marker block (default `false`).
    ///
    /// By default, as htslib does with a warning, input that ends right after a complete block
    /// is read to that point, and [`Reader::eof_block_missing`] on the built reader reports it
    /// once the input has been read; with `true` it is an [`io::ErrorKind::UnexpectedEof`] error
    /// after the last record. See [`okazaki_bgzf::ReaderBuilder::set_require_eof_block`].
    #[must_use]
    pub fn set_require_eof_block(mut self, require: bool) -> Self {
        self.bgzf = self.bgzf.set_require_eof_block(require);
        self
    }

    /// Opens the BAM file at `path` and builds a reader over it; see
    /// [`build_from_reader`](Self::build_from_reader).
    ///
    /// # Errors
    ///
    /// Returns any error from opening the file or spawning the BGZF background threads.
    pub fn build_from_path(self, path: impl AsRef<Path>) -> io::Result<Reader<BgzfMtReader<File>>> {
        let file = File::open(path)?;
        self.build_from_reader(file)
    }

    /// Spawns the BGZF background threads and builds a reader over BGZF-compressed BAM input
    /// `reader`. Call [`Reader::read_header`] before reading records.
    ///
    /// # Errors
    ///
    /// Returns any error from spawning the BGZF background threads; see
    /// [`okazaki_bgzf::ReaderBuilder::build_from_reader`] for what happens to `reader` then.
    pub fn build_from_reader<R: Read + Send + 'static>(
        self,
        reader: R,
    ) -> io::Result<Reader<BgzfMtReader<R>>> {
        let bgzf = self.bgzf.build_from_reader(reader)?;
        let eof_status = bgzf.eof_block_status();
        Ok(Reader::with_eof_status(bgzf, eof_status))
    }

    /// Opens the BAM file at `path` (`"-"` for standard input), BGZF-compressed or uncompressed,
    /// and reads its header; [`open`](crate::open) calls this with the default settings.
    ///
    /// BGZF input is inflated with these settings on background threads; uncompressed BAM
    /// (starting with `BAM\1`) is read directly. A missing end-of-file marker block is reported
    /// by [`Reader::eof_block_missing`] once the input has been read, or is an error with
    /// [`set_require_eof_block(true)`](Self::set_require_eof_block).
    ///
    /// # Errors
    ///
    /// Returns any error from opening the file, spawning the inflate threads, or reading the
    /// header (see [`Reader::read_header`]).
    pub fn open(self, path: impl AsRef<Path>) -> io::Result<(AnyReader, Header)> {
        open_path(path.as_ref(), self)
    }

    /// Builds a reader over BGZF-compressed or uncompressed BAM input `reader` and reads its
    /// header, as [`open`](Self::open) does for a file.
    ///
    /// # Errors
    ///
    /// As for [`open`](Self::open).
    pub fn open_reader<R: Read + Send + 'static>(
        self,
        reader: R,
    ) -> io::Result<(AnyReader, Header)> {
        open_stream(Box::new(reader), self)
    }
}
