//! Parallel FASTQ reading: [`ParallelReader`] and the [`ZeroCopyBatch`]es it hands out.
//!
//! [`ParallelReader`] detects plain, BGZF (`.fastq.bgz` or BGZF `.fastq.gz`), plain gzip
//! (`.fastq.gz`), and Zstandard (`.fastq.zst`, with the `zstd` feature) input from the leading
//! bytes of a file or stream, and parses records in place inside recycled buffers
//! ([`OwnedBatch`] for BGZF, 1 MiB slabs for plain and gzip input) on a Rayon pool, without a heap
//! allocation per record.

use std::fmt;
use std::fs::File;
use std::io::{self, Read};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use crossbeam_channel::Sender;
use okazaki_bgzf::OwnedBatch;
use okazaki_bgzf::parallel_gz::ParallelGzConfig;

use crate::reader::{Compression, Reader, decoder, detect_compression, read_magic, zstd_decoder};
use crate::record::{FastqSpan, RecordRef};

mod dispatch;
mod gzip;
mod pool;
mod spec;
mod transform;

pub(crate) use pool::{CallbackPanic, default_pool, recv_while_helping};

/// Size of the slabs plain, gzip and Zstandard input is read into.
const PLAIN_CHUNK_BYTES: usize = 1 << 20;

/// Smallest pool for which plain gzip is inflated in parallel. A speculative decoding thread is
/// slower than a sequential one, so smaller pools inflate on one dedicated thread instead.
const PARALLEL_GZ_MIN_THREADS: usize = 3;

/// Smallest compressed file inflated in parallel by default: below it, filling the parallel
/// pipeline costs more than it saves.
const PARALLEL_GZ_MIN_BYTES: u64 = 64 << 20;

/// The parallel gzip settings of a [`ParallelReader`] unless replaced with
/// [`ParallelReader::set_parallel_gz_config`].
fn default_parallel_gz_config() -> ParallelGzConfig {
    ParallelGzConfig::default().set_min_parallel_bytes(PARALLEL_GZ_MIN_BYTES)
}

enum BatchBacking {
    /// An inflated BGZF batch and the records of its scan marks delivered with it, as a range for
    /// [`spec::chain_records`].
    Bgzf {
        batch: OwnedBatch,
        chain: Range<usize>,
    },
    Slab {
        buf: Vec<u8>,
        len: usize,
        recycle_tx: Sender<Vec<u8>>,
    },
    BorrowedCopy(Vec<u8>),
}

impl BatchBacking {
    #[inline]
    fn as_slice(&self) -> &[u8] {
        match self {
            BatchBacking::Bgzf { batch, .. } => batch.data(),
            BatchBacking::Slab { buf, len, .. } => &buf[..*len],
            BatchBacking::BorrowedCopy(buf) => buf.as_slice(),
        }
    }

    /// Spans of the records delivered from scan marks.
    #[inline]
    fn chain_spans(&self) -> &[[u32; spec::SPAN_WORDS]] {
        match self {
            BatchBacking::Bgzf { batch, chain } if !chain.is_empty() => {
                spec::chain_records(batch.scan_marks(), chain.clone())
            },
            _ => &[],
        }
    }

    /// Number of records delivered from scan marks.
    #[inline]
    fn chain_len(&self) -> usize {
        match self {
            BatchBacking::Bgzf { chain, .. } => chain.len(),
            _ => 0,
        }
    }
}

impl Drop for BatchBacking {
    fn drop(&mut self) {
        if let BatchBacking::Slab {
            buf, recycle_tx, ..
        } = self
        {
            let taken = std::mem::take(buf);
            if taken.capacity() > 0 {
                let _ = recycle_tx.send(taken);
            }
        }
    }
}

/// Batch of FASTQ records passed to the callback of [`ParallelReader::par_for_each_batch`].
///
/// Records are borrowed from the read or inflated buffer they were parsed from. A record that
/// straddles the boundary between two buffers is copied into a small separate seam buffer; all
/// other records are read in place. The batch, and every [`RecordRef`] obtained from it, is
/// only valid for the duration of the callback; the underlying buffer is recycled afterwards.
pub struct ZeroCopyBatch {
    seam_data: Vec<u8>,
    seam_spans: Vec<FastqSpan>,
    backing: Option<BatchBacking>,
    backing_spans: Vec<FastqSpan>,
}

impl fmt::Debug for ZeroCopyBatch {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ZeroCopyBatch")
            .field("records", &self.len())
            .finish_non_exhaustive()
    }
}

impl ZeroCopyBatch {
    /// Number of records in the batch.
    #[inline]
    pub fn len(&self) -> usize {
        let chained = self.backing.as_ref().map_or(0, BatchBacking::chain_len);
        self.seam_spans.len() + self.backing_spans.len() + chained
    }

    /// Returns `true` if the batch holds no records.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Iterates over the records of the batch in input order.
    #[inline]
    pub fn iter(&self) -> impl Iterator<Item = RecordRef<'_>> {
        let seam_data = &self.seam_data;
        let seam_iter = self.seam_spans.iter().map(move |s| s.slice(seam_data));
        let back_slice: &[u8] = self.backing.as_ref().map_or(&[], BatchBacking::as_slice);
        let back_iter = self.backing_spans.iter().map(move |s| s.slice(back_slice));
        let chain_spans = self
            .backing
            .as_ref()
            .map_or(&[][..], BatchBacking::chain_spans);
        let chain_iter = chain_spans
            .iter()
            .map(move |w| spec::span_at(w).slice(back_slice));
        seam_iter.chain(back_iter).chain(chain_iter)
    }
}

/// FASTQ reader with plain / BGZF / gzip / Zstandard detection and parallel batch processing
/// on a [`rayon::ThreadPool`].
///
/// Regular files are re-opened for every pass. Pipes, FIFOs, `/dev/stdin`, process
/// substitutions, and streams passed to [`from_reader`](Self::from_reader) are read once.
pub struct ParallelReader {
    /// `None` for a stream passed to `from_reader`.
    path: Option<PathBuf>,
    compression: Compression,
    /// `true` if `path` is a regular (seekable, re-openable) file.
    regular: bool,
    /// Bytes consumed from `stream` while detecting the format.
    magic: Vec<u8>,
    /// Input that cannot be re-opened; taken by the first pass.
    stream: Mutex<Option<Box<dyn Read + Send>>>,
    parallel_gz_config: ParallelGzConfig,
    require_eof_block: bool,
    /// Blocks per batch of the BGZF batch reader; its default if `None`.
    bgzf_blocks_per_batch: Option<usize>,
    /// Whether BGZF record boundaries are located on the inflate threads.
    /// `None`: scan on the inflate threads from [`dispatch::SCAN_MIN_THREADS`] pool threads.
    bgzf_record_scan: Option<bool>,
}

impl fmt::Debug for ParallelReader {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ParallelReader")
            .field("path", &self.path)
            .field("compression", &self.compression)
            .field("regular", &self.regular)
            .finish_non_exhaustive()
    }
}

impl ParallelReader {
    /// Opens `path` and detects its compression format from up to the first 64 bytes (see
    /// [`detect_compression`]). BGZF input that does not end with the BGZF end-of-file marker
    /// block, most likely a truncated file, fails with [`io::ErrorKind::UnexpectedEof`] when read.
    ///
    /// # Errors
    ///
    /// Returns any error from opening the file, querying its metadata, or reading its first
    /// bytes.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref().to_path_buf();
        let mut f = File::open(&path)?;
        let regular = f.metadata()?.file_type().is_file();
        let magic = read_magic(&mut f)?;
        let stream: Option<Box<dyn Read + Send>> = if regular { None } else { Some(Box::new(f)) };
        Ok(Self {
            path: Some(path),
            compression: detect_compression(&magic),
            regular,
            magic,
            stream: Mutex::new(stream),
            parallel_gz_config: default_parallel_gz_config(),
            require_eof_block: true,
            bgzf_blocks_per_batch: None,
            bgzf_record_scan: None,
        })
    }

    /// Creates a reader over the stream `inner`, such as `stdin` or a pipe, and detects its
    /// compression format from up to the first 64 bytes, which are passed on to the parser.
    ///
    /// The stream is read once; it is decoded as described for
    /// [`par_for_each_batch_on_pool`](Self::par_for_each_batch_on_pool) for non-seekable input.
    ///
    /// # Errors
    ///
    /// Returns any error from reading the first bytes of `inner`.
    pub fn from_reader<R: Read + Send + 'static>(mut inner: R) -> io::Result<Self> {
        let magic = read_magic(&mut inner)?;
        Ok(Self {
            path: None,
            compression: detect_compression(&magic),
            regular: false,
            magic,
            stream: Mutex::new(Some(Box::new(inner))),
            parallel_gz_config: default_parallel_gz_config(),
            require_eof_block: true,
            bgzf_blocks_per_batch: None,
            bgzf_record_scan: None,
        })
    }

    /// Sets the tuning of the parallel plain-gzip decoder. The default is
    /// [`ParallelGzConfig::default`] with a [`min_parallel_bytes`] of 64 MiB.
    ///
    /// The default [`DeliveryMode::Resolve`] decodes each chunk once and suits most input.
    /// [`DeliveryMode::Redecode`] (opt-in, set with [`ParallelGzConfig::set_delivery_mode`])
    /// decodes each chunk twice but lowers memory traffic, which helps on highly compressed FASTQ
    /// (such as long reads with binned qualities) read on many threads; see [`DeliveryMode`].
    ///
    /// [`min_parallel_bytes`]: ParallelGzConfig::min_parallel_bytes
    /// [`DeliveryMode`]: okazaki_bgzf::parallel_gz::DeliveryMode
    /// [`DeliveryMode::Resolve`]: okazaki_bgzf::parallel_gz::DeliveryMode::Resolve
    /// [`DeliveryMode::Redecode`]: okazaki_bgzf::parallel_gz::DeliveryMode::Redecode
    #[must_use]
    pub fn set_parallel_gz_config(mut self, config: ParallelGzConfig) -> Self {
        self.parallel_gz_config = config;
        self
    }

    /// Sets whether BGZF input must end with the BGZF end-of-file marker block (default `true`).
    /// With `false`, input that ends after any complete block is read to that point, as htslib
    /// does with a warning; see `okazaki_bgzf::Reader::set_require_eof_block`.
    #[must_use]
    pub fn set_require_eof_block(mut self, require: bool) -> Self {
        self.require_eof_block = require;
        self
    }

    /// Sets the number of BGZF blocks per inflated batch. Intended for tests: small batches make
    /// records straddle many batch boundaries.
    #[doc(hidden)]
    #[must_use]
    pub fn set_bgzf_blocks_per_batch(mut self, blocks: usize) -> Self {
        self.bgzf_blocks_per_batch = Some(blocks);
        self
    }

    /// Sets whether the BGZF inflate threads locate record boundaries ahead of the coordinating
    /// thread (by default only on pools of at least four threads, where the coordinating thread
    /// would otherwise limit throughput). Intended for tests: the records and errors are the same
    /// either way.
    #[doc(hidden)]
    #[must_use]
    pub fn set_bgzf_record_scan(mut self, enabled: bool) -> Self {
        self.bgzf_record_scan = Some(enabled);
        self
    }

    /// Returns the raw (still compressed) input from its first byte.
    fn raw_stream(&self) -> io::Result<Box<dyn Read + Send>> {
        if let (true, Some(path)) = (self.regular, &self.path) {
            return Ok(Box::new(File::open(path)?));
        }
        let stream = self
            .stream
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .take()
            .ok_or_else(|| io::Error::other("non-seekable FASTQ input can only be read once"))?;
        Ok(Box::new(io::Cursor::new(self.magic.clone()).chain(stream)))
    }

    /// Returns the detected [`Compression`] of the input.
    #[inline]
    pub fn compression(&self) -> Compression {
        self.compression
    }

    /// Parses every FASTQ record and calls `f` on batches of records, in parallel on a pool
    /// with one thread per available CPU created for this call; see
    /// [`par_for_each_batch_on_pool`](Self::par_for_each_batch_on_pool).
    ///
    /// # Errors
    ///
    /// As for [`par_for_each_batch_on_pool`](Self::par_for_each_batch_on_pool), and an error if
    /// the pool cannot be created.
    pub fn par_for_each_batch<F>(&self, f: F) -> io::Result<()>
    where
        F: Fn(&ZeroCopyBatch) -> io::Result<()> + Sync,
    {
        self.par_for_each_batch_on_pool(&default_pool()?, f)
    }

    /// Parses every FASTQ record and calls `f` on batches of records, in parallel on `pool`.
    ///
    /// The pool is shared through an [`Arc`]: BGZF inflate tasks and the coordinator of
    /// parallel gzip decoding keep a handle to it while they run.
    ///
    /// Records are parsed in place inside the read or inflated buffers; only records that span
    /// two buffers are copied. Per input format:
    ///
    /// - BGZF: a [`okazaki_bgzf::BatchReader`] inflates blocks on `pool` into [`OwnedBatch`]
    ///   buffers, and records are parsed in place. Regular files are read by the inflate tasks with
    ///   positioned reads; non-seekable input is read on a dedicated I/O thread.
    /// - Plain: a dedicated I/O thread reads recycled 1 MiB slabs, and records are parsed on
    ///   `pool`.
    /// - Gzip (regular files): speculative parallel inflate on `pool`
    ///   ([`okazaki_bgzf::parallel_gz`]), single- and multi-member. Pools of fewer than three
    ///   threads, files below 64 MiB, files without a split point near the start, and non-seekable
    ///   inputs are inflated sequentially on a dedicated thread, with parsing on `pool`.
    /// - Zstandard (`zstd` feature): decompressed sequentially on a dedicated thread, with parsing
    ///   on `pool`.
    ///
    /// `f` is called concurrently from threads of `pool`, with batches in no particular order;
    /// records within one batch are in input order. Each record is delivered exactly once. `f`
    /// may run while later parts of the input are still being decompressed; gzip CRC-32 and ISIZE
    /// checks happen as each member's trailer is reached.
    ///
    /// May be called from a worker thread of `pool` itself. If `f` panics, processing stops as
    /// after an error and the panic resumes on the calling thread once the batches in flight are
    /// done.
    ///
    /// # Errors
    ///
    /// Returns the first error from reading, decompression, FASTQ parsing, or `f`, and
    /// [`io::ErrorKind::Unsupported`] for Zstandard input without the `zstd` feature. Parse errors
    /// carry a [`ParseError`](crate::ParseError) as described for [`Reader::read_record`]; when
    /// plain gzip is inflated in parallel, its record and line numbers are not known. Processing
    /// stops after the first error. If this returns `Err`, every batch delivered so far must be
    /// discarded, since it may come from a stream that later failed its integrity checks. A
    /// non-regular input (pipe, FIFO, `stdin`, or a stream) can be read only once; a second pass
    /// returns an error.
    pub fn par_for_each_batch_on_pool<F>(
        &self,
        pool: &Arc<rayon::ThreadPool>,
        f: F,
    ) -> io::Result<()>
    where
        F: Fn(&ZeroCopyBatch) -> io::Result<()> + Sync,
    {
        let panic = CallbackPanic::default();
        let f = |_seq: u64, batch: &ZeroCopyBatch| panic.call(|| f(batch));
        let res = self.run(pool, f, |_| true, false);
        panic.resume();
        res
    }

    /// Dispatches every batch to `f` with its sequence number (0 on the parallel gzip path,
    /// whose batches are not numbered unless `ordered`). `admit(seq)` is called on the
    /// coordinating thread before batch `seq` is spawned; it may block, and returning `false`
    /// stops processing. With `ordered`, plain gzip is decoded into an ordered stream, so that
    /// sequence numbers follow the input order.
    fn run<F, A>(
        &self,
        pool: &Arc<rayon::ThreadPool>,
        f: F,
        admit: A,
        ordered: bool,
    ) -> io::Result<()>
    where
        F: Fn(u64, &ZeroCopyBatch) -> io::Result<()> + Sync,
        A: FnMut(u64) -> bool,
    {
        match self.compression {
            Compression::Bgzf => self.par_for_each_bgzf(pool, f, admit),
            Compression::Gzip if !ordered => self.par_for_each_gzip(pool, |b| f(0, b)),
            Compression::Gzip => {
                let parallel = pool.current_num_threads() >= PARALLEL_GZ_MIN_THREADS;
                let stream = self.decoded_stream(pool, parallel)?;
                self.par_for_each_slab_reader(stream, pool, f, admit)
            },
            Compression::Plain => self.par_for_each_slab_reader(self.raw_stream()?, pool, f, admit),
            Compression::Zstd => {
                let stream = zstd_decoder(self.raw_stream()?)?;
                self.par_for_each_slab_reader(stream, pool, f, admit)
            },
        }
    }

    /// Returns the decompressed bytes of the input as a stream in input order.
    ///
    /// With `parallel`, plain gzip in a regular file is read through
    /// [`okazaki_bgzf::parallel_gz::Reader`], which inflates on `pool` when the parallel decoder
    /// accepts the file; otherwise the input is decompressed sequentially by the reader of the
    /// stream, as in [`sequential_reader`](Self::sequential_reader).
    pub(crate) fn decoded_stream(
        &self,
        pool: &Arc<rayon::ThreadPool>,
        parallel: bool,
    ) -> io::Result<Box<dyn Read + Send>> {
        if let (true, true, Compression::Gzip, Some(path)) =
            (parallel, self.regular, self.compression, &self.path)
        {
            return Ok(Box::new(
                okazaki_bgzf::parallel_gz::Reader::from_path_with_config(
                    path,
                    pool,
                    &self.parallel_gz_config,
                )?,
            ));
        }
        decoder(
            self.raw_stream()?,
            self.compression,
            None,
            self.require_eof_block,
        )
    }

    /// Returns a [`Reader`] that decompresses and parses the input on the calling thread.
    ///
    /// BGZF input is read with [`okazaki_bgzf::Reader`]; gzip input with
    /// [`okazaki_bgzf::gz::Reader`], member by member, accepting zero padding after the last
    /// member and rejecting any other trailing bytes. Zstandard input (`zstd` feature) is decoded
    /// frame by frame, including concatenated and skippable frames.
    ///
    /// # Errors
    ///
    /// Returns any error from re-opening a regular file, an error if this is a non-regular input
    /// that has already been read, and [`io::ErrorKind::Unsupported`] for Zstandard input without
    /// the `zstd` feature.
    pub fn sequential_reader(&self) -> io::Result<Reader<Box<dyn Read + Send>>> {
        let stream = decoder(
            self.raw_stream()?,
            self.compression,
            None,
            self.require_eof_block,
        )?;
        Ok(Reader::new(stream).with_detected(self.compression))
    }
}
