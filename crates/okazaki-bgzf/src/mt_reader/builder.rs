//! [`ReaderBuilder`]: configuration of [`BatchReader`] and [`MultithreadedReader`].

use std::fs::File;
use std::io::{self, Read};
use std::num::NonZeroUsize;
use std::path::Path;
use std::sync::{Arc, OnceLock};
use std::{fmt, thread};

use super::{BatchReader, BatchScanner, MultithreadedReader};

/// Default number of BGZF blocks grouped into one parallel work batch (8 blocks ≈ 512 KiB).
const DEFAULT_BLOCKS_PER_BATCH: usize = 8;
const MAX_BLOCKS_PER_BATCH: usize = 4096;

/// Builder for [`BatchReader`] and [`MultithreadedReader`].
///
/// [`build_from_reader`](Self::build_from_reader) and [`build_from_path`](Self::build_from_path)
/// build a streaming [`MultithreadedReader`];
/// [`build_batch_reader`](Self::build_batch_reader) and
/// [`build_batch_reader_from_path`](Self::build_batch_reader_from_path) build a [`BatchReader`].
///
/// ```
/// use std::io::{Read, Write};
/// use std::num::NonZeroUsize;
///
/// use okazaki_bgzf::{ReaderBuilder, Writer};
///
/// let mut writer = Writer::new(Vec::new());
/// writer.write_all(b"ACGT\n")?;
/// let compressed = writer.finish()?;
///
/// let mut reader = ReaderBuilder::new()
///     .set_worker_count(NonZeroUsize::new(2).unwrap())
///     .build_from_reader(std::io::Cursor::new(compressed));
/// let mut text = String::new();
/// reader.read_to_string(&mut text)?;
/// assert_eq!(text, "ACGT\n");
/// # Ok::<(), std::io::Error>(())
/// ```
///
/// Defaults: one inflate worker per available CPU (as reported by
/// [`std::thread::available_parallelism`], 1 if unknown), 8 blocks per batch, CRC-32 verification
/// enabled, the end-of-file marker block required, dedicated worker threads, and no batch scanner.
#[derive(Clone)]
pub struct ReaderBuilder {
    worker_count: NonZeroUsize,
    blocks_per_batch: usize,
    verify_crc: bool,
    require_eof_block: bool,
    #[cfg(feature = "rayon")]
    rayon_pool: Option<Arc<rayon::ThreadPool>>,
    batch_scanner: Option<BatchScanner>,
    positioned_reads: bool,
    #[cfg_attr(not(any(unix, windows)), allow(dead_code))]
    range_bytes: Option<u64>,
}

impl fmt::Debug for ReaderBuilder {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut d = f.debug_struct("ReaderBuilder");
        d.field("worker_count", &self.worker_count)
            .field("blocks_per_batch", &self.blocks_per_batch)
            .field("verify_crc", &self.verify_crc)
            .field("require_eof_block", &self.require_eof_block);
        #[cfg(feature = "rayon")]
        d.field("rayon_pool", &self.rayon_pool);
        d.field("batch_scanner", &self.batch_scanner.is_some())
            .field("positioned_reads", &self.positioned_reads)
            .finish_non_exhaustive()
    }
}

impl Default for ReaderBuilder {
    fn default() -> Self {
        Self {
            worker_count: thread::available_parallelism().unwrap_or(NonZeroUsize::MIN),
            blocks_per_batch: DEFAULT_BLOCKS_PER_BATCH,
            verify_crc: true,
            require_eof_block: true,
            #[cfg(feature = "rayon")]
            rayon_pool: None,
            batch_scanner: None,
            positioned_reads: true,
            range_bytes: None,
        }
    }
}

impl ReaderBuilder {
    /// Creates a builder with default settings.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the number of inflate worker threads.
    ///
    /// With a Rayon pool (see [`set_rayon_pool`](Self::set_rayon_pool)) inflation runs on the
    /// pool's threads and this value only sizes the number of batch buffers in flight. Streaming
    /// reads (see [`set_positioned_reads`](Self::set_positioned_reads)) run one more thread, which
    /// reads and frames the input. With positioned reads, the thread waiting for the next batch
    /// runs queued inflate jobs instead of sleeping when the inflate threads are fewer than
    /// [`std::thread::available_parallelism`], or when it is a thread of the Rayon pool.
    #[must_use]
    pub fn set_worker_count(mut self, worker_count: NonZeroUsize) -> Self {
        self.worker_count = worker_count;
        self
    }

    /// Sets the batch size in BGZF blocks (clamped to `1..=4096`, default 8).
    ///
    /// With streaming reads a batch holds at most `blocks` blocks, and fewer once about
    /// `blocks * 32 KiB` of compressed data is buffered and at end of input; each batch buffer
    /// reserves `blocks * 64 KiB` for inflated data. With positioned reads (see
    /// [`set_positioned_reads`](Self::set_positioned_reads)) a batch holds the blocks starting in
    /// a compressed byte range sized from the observed compression ratio for about
    /// `blocks * 64 KiB` of inflated data, at most `blocks * 96 KiB` and `4 * blocks` blocks; each
    /// batch buffer reserves `blocks * 96 KiB`.
    #[must_use]
    pub fn set_blocks_per_batch(mut self, blocks: usize) -> Self {
        self.blocks_per_batch = blocks.clamp(1, MAX_BLOCKS_PER_BATCH);
        self
    }

    /// Enables or disables verification of each block's CRC-32 against its trailer (enabled by
    /// default). The inflated length is checked against `ISIZE` in either case.
    #[must_use]
    pub fn set_verify_crc(mut self, verify: bool) -> Self {
        self.verify_crc = verify;
        self
    }

    /// Sets whether the input must end with an empty block such as the BGZF end-of-file marker
    /// (enabled by default).
    ///
    /// When enabled, input that ends right after a block holding data, most likely a stream cut
    /// short at a block boundary, fails with [`std::io::ErrorKind::UnexpectedEof`] after the
    /// batches before the end are delivered. Empty input is accepted. Disable it to read streams
    /// written without the marker.
    #[must_use]
    pub fn set_require_eof_block(mut self, require: bool) -> Self {
        self.require_eof_block = require;
        self
    }

    /// Runs inflate jobs on `pool` instead of dedicated worker threads, and sets the worker count
    /// to the pool's thread count.
    ///
    /// Streaming input is still framed on one dedicated I/O thread outside the pool, so it keeps
    /// one more thread busy than the pool has; positioned reads (see
    /// [`set_positioned_reads`](Self::set_positioned_reads)) run entirely on the pool. A consumer
    /// that waits for the next batch from inside one of the pool's threads executes other pending
    /// pool jobs while it waits, so consuming batches from pool tasks does not deadlock.
    #[cfg(feature = "rayon")]
    #[must_use]
    pub fn set_rayon_pool(mut self, pool: Arc<rayon::ThreadPool>) -> Self {
        self.worker_count =
            NonZeroUsize::new(pool.current_num_threads()).unwrap_or(NonZeroUsize::MIN);
        self.rayon_pool = Some(pool);
        self
    }

    /// Sets a scanner run on the inflated bytes of every non-empty batch (none by default).
    ///
    /// The thread that inflated a batch calls `scanner` right after inflating it, while the bytes
    /// are still in cache, with the batch's data and an empty mark buffer. The marks it pushes
    /// are returned with the batch by [`InflatedBatch::scan_marks`] and
    /// [`OwnedBatch::scan_marks`]. This moves per-batch preprocessing, such as locating
    /// candidate record boundaries, off the consuming thread. The reader never interprets the
    /// marks: they are hints whose meaning is defined by the scanner and its consumer.
    ///
    /// A panic in the scanner fails that batch with an error, reported in stream order like an
    /// inflate error. The scanner also runs for [`build_from_reader`](Self::build_from_reader),
    /// whose streaming reader does not expose the marks. [`BatchReader::set_batch_scanner`] sets a
    /// scanner on a reader built without one.
    ///
    /// [`InflatedBatch::scan_marks`]: crate::InflatedBatch::scan_marks
    /// [`OwnedBatch::scan_marks`]: crate::OwnedBatch::scan_marks
    #[must_use]
    pub fn set_batch_scanner(mut self, scanner: BatchScanner) -> Self {
        self.batch_scanner = Some(scanner);
        self
    }

    /// Sets whether a regular file is read with positioned reads (enabled by default).
    ///
    /// When enabled, a [`File`](std::fs::File) passed as `inner` to
    /// [`build_batch_reader`](Self::build_batch_reader) or
    /// [`build_from_reader`](Self::build_from_reader) that refers to a regular file supporting
    /// positioned reads is read without a dedicated I/O thread: every inflate job reads its own
    /// byte range of the file through a duplicate handle, so reading the compressed input scales
    /// with the number of inflate threads.
    ///
    /// - Unix reads with `pread` (`std::os::unix::fs::FileExt::read_at`), which leaves the position
    ///   of `inner` unchanged.
    /// - Windows reads with `std::os::windows::fs::FileExt::seek_read`. It moves the file position,
    ///   which a duplicate handle shares with `inner`; [`BatchReader::finish`] restores the
    ///   position before it returns `inner`. Windows serializes reads through handles duplicated
    ///   from one file, so only the copies from the file cache take turns; inflation runs in
    ///   parallel.
    /// - Other platforms read every input by streaming.
    ///
    /// Any other input, such as a pipe, a [`Cursor`](std::io::Cursor) or a `File` wrapped in
    /// another reader, is read by streaming. Disabling this reads every input by streaming.
    ///
    /// Positioned reads suit files in the page cache and on SSDs. Disable them for files on
    /// spinning disks, where the jobs' concurrent reads at different offsets cause seeks that
    /// one sequential reader avoids, and on network filesystems, where many small concurrent
    /// requests can be slower than one sequential stream with read-ahead.
    ///
    /// Batch boundaries differ between the two. The inflated bytes, the metadata of blocks
    /// holding data, and the error that ends reading are the same; on an error, positioned reads
    /// deliver every block before the failing one, while streaming reads can stop at the start
    /// of the batch holding it.
    #[must_use]
    pub fn set_positioned_reads(mut self, enabled: bool) -> Self {
        self.positioned_reads = enabled;
        self
    }

    /// Sets a fixed compressed range size, in bytes, for the jobs of positioned reads, instead of
    /// one sized from the observed compression ratio. Intended for tests (tiny ranges exercise
    /// block-start detection); the size is clamped to 1 byte to 1 MiB.
    #[doc(hidden)]
    #[must_use]
    pub fn set_range_bytes(mut self, bytes: u64) -> Self {
        self.range_bytes = Some(bytes.max(1));
        self
    }

    /// Spawns the background threads and returns a [`BatchReader`] over `inner`.
    ///
    /// Reading starts immediately from the current position of `inner`. Compressed offsets in
    /// [`BlockMeta`](crate::BlockMeta) and virtual positions are relative to that position.
    /// A regular [`File`](std::fs::File) is read with positioned reads; see
    /// [`set_positioned_reads`](Self::set_positioned_reads).
    ///
    /// # Panics
    ///
    /// Panics if the OS refuses to spawn the background threads.
    #[must_use]
    pub fn build_batch_reader<R: Read + Send + 'static>(self, inner: R) -> BatchReader<R> {
        let scanner = Arc::new(OnceLock::new());
        if let Some(s) = self.batch_scanner {
            let _ = scanner.set(s);
        }
        #[cfg(any(unix, windows))]
        if self.positioned_reads
            && let Some(file) = super::positioned::PositionedFile::probe(&inner)
        {
            let config = super::positioned::Config {
                workers: self.worker_count.get(),
                blocks_per_batch: self.blocks_per_batch,
                verify_crc: self.verify_crc,
                require_eof_block: self.require_eof_block,
                range_bytes: self.range_bytes,
                #[cfg(feature = "rayon")]
                pool: self.rayon_pool,
            };
            return BatchReader::start_positioned(inner, file, config, scanner);
        }
        #[cfg(feature = "rayon")]
        if let Some(pool) = self.rayon_pool {
            return BatchReader::start_on_rayon(
                inner,
                pool,
                self.worker_count.get(),
                self.blocks_per_batch,
                self.verify_crc,
                self.require_eof_block,
                scanner,
            );
        }
        BatchReader::start_dedicated(
            inner,
            self.worker_count.get(),
            self.blocks_per_batch,
            self.verify_crc,
            self.require_eof_block,
            scanner,
        )
    }

    /// Spawns the background threads and returns a streaming [`MultithreadedReader`] over
    /// `reader`. See [`build_batch_reader`](Self::build_batch_reader).
    ///
    /// # Panics
    ///
    /// Panics if the OS refuses to spawn the background threads.
    #[must_use]
    pub fn build_from_reader<R: Read + Send + 'static>(self, reader: R) -> MultithreadedReader<R> {
        MultithreadedReader::from_batch_reader(self.build_batch_reader(reader))
    }

    /// Opens the file at `path` and returns a streaming [`MultithreadedReader`] over it; see
    /// [`build_from_reader`](Self::build_from_reader).
    ///
    /// # Errors
    ///
    /// Returns any error from opening the file.
    ///
    /// # Panics
    ///
    /// Panics if the OS refuses to spawn the background threads.
    pub fn build_from_path(self, path: impl AsRef<Path>) -> io::Result<MultithreadedReader<File>> {
        File::open(path).map(|file| self.build_from_reader(file))
    }

    /// Opens the file at `path` and returns a [`BatchReader`] over it; see
    /// [`build_batch_reader`](Self::build_batch_reader).
    ///
    /// # Errors
    ///
    /// Returns any error from opening the file.
    ///
    /// # Panics
    ///
    /// Panics if the OS refuses to spawn the background threads.
    pub fn build_batch_reader_from_path(
        self,
        path: impl AsRef<Path>,
    ) -> io::Result<BatchReader<File>> {
        File::open(path).map(|file| self.build_batch_reader(file))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn blocks_per_batch_is_clamped() {
        assert_eq!(
            ReaderBuilder::new()
                .set_blocks_per_batch(0)
                .blocks_per_batch,
            1
        );
        assert_eq!(
            ReaderBuilder::new()
                .set_blocks_per_batch(usize::MAX)
                .blocks_per_batch,
            MAX_BLOCKS_PER_BATCH
        );
    }
}
