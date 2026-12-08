//! Parallel FASTQ reading: [`ParallelReader`] and the [`ZeroCopyBatch`]es it hands out.
//!
//! [`ParallelReader`] detects plain, BGZF (`.fastq.bgz` or BGZF `.fastq.gz`), plain gzip
//! (`.fastq.gz`), and Zstandard (`.fastq.zst`, with the `zstd` feature) input from the leading
//! bytes of a file or stream, and parses records in place inside recycled buffers
//! ([`OwnedBatch`] for BGZF, per-thread read buffers for plain files, 1 MiB slabs for streams and
//! compressed input) on a Rayon pool, without a heap allocation per record.

use std::fmt;
use std::fs::File;
use std::io::{self, Read};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use crossbeam_channel::Sender;
use okazaki_bgzf::parallel_gz::ParallelGzConfig;
use okazaki_bgzf::{EofBlockStatus, OwnedBatch};

use crate::reader::{Compression, Reader, decoder, detect_compression, read_magic, zstd_decoder};
use crate::record::{FastqSpan, RecordRef};
use crate::scan::QualityLines;

mod dispatch;
mod gzip;
mod plain;
mod pool;
mod spec;
mod transform;

pub(crate) use dispatch::Splitter;
pub(crate) use pool::{CallbackPanic, default_pool, recv_while_helping};

/// Size of the slabs plain, gzip and Zstandard input is read into.
const PLAIN_CHUNK_BYTES: usize = 1 << 20;

/// Smallest pool for which plain gzip is inflated in parallel. A speculative decoding thread is
/// slower than a sequential one, but two of them already outrun one sequential decoder; a pool of
/// one thread inflates on one dedicated thread instead.
const PARALLEL_GZ_MIN_THREADS: usize = 2;

/// Smallest compressed file inflated in parallel by default: below it, filling the parallel
/// pipeline costs more than it saves.
const PARALLEL_GZ_MIN_BYTES: u64 = 64 << 20;

/// The parallel gzip settings of a [`ParallelReader`] unless replaced with
/// [`ParallelReader::set_parallel_gz_config`].
fn default_parallel_gz_config() -> ParallelGzConfig {
    ParallelGzConfig::default().set_min_parallel_bytes(PARALLEL_GZ_MIN_BYTES)
}

/// Non-owning read-only slice backing for a stack-scoped [`ZeroCopyBatch`].
///
/// Constructed only inside a synchronous callback scope and dropped before the borrowed slice
/// expires.
pub(super) struct BorrowedSlice {
    ptr: *const u8,
    len: usize,
}

impl BorrowedSlice {
    /// Creates a backing referencing `slice`.
    ///
    /// # Safety
    ///
    /// `slice` must remain valid and immutable for the entire lifetime of the returned
    /// `BorrowedSlice` (and any [`ZeroCopyBatch`] holding it).
    #[inline]
    pub(super) unsafe fn from_slice(slice: &[u8]) -> Self {
        Self {
            ptr: slice.as_ptr(),
            len: slice.len(),
        }
    }

    #[inline]
    fn as_slice(&self) -> &[u8] {
        // SAFETY: the constructor invariant guarantees `self.ptr` is valid for `self.len`
        // immutable bytes for the lifetime of `self`.
        unsafe { std::slice::from_raw_parts(self.ptr, self.len) }
    }
}

// SAFETY: `BorrowedSlice` grants only immutable `&[u8]` access to bytes that outlive it.
unsafe impl Send for BorrowedSlice {}
// SAFETY: `BorrowedSlice` grants only immutable `&[u8]` access to bytes that outlive it.
unsafe impl Sync for BorrowedSlice {}

pub(crate) enum BatchBacking {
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
    BorrowedSlice(BorrowedSlice),
    #[cfg(test)]
    BorrowedCopy(Vec<u8>),
}

impl BatchBacking {
    #[inline]
    fn as_slice(&self) -> &[u8] {
        match self {
            BatchBacking::Bgzf { batch, .. } => batch.data(),
            BatchBacking::Slab { buf, len, .. } => &buf[..*len],
            BatchBacking::BorrowedSlice(slice) => slice.as_slice(),
            #[cfg(test)]
            BatchBacking::BorrowedCopy(buf) => buf.as_slice(),
        }
    }

    /// Spans of the records delivered from scan marks. They come from another crate's buffer, so
    /// they are sliced with bounds checks.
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

    /// Approximate byte length of the FASTQ text backing the records in this batch.
    #[inline]
    pub(super) fn byte_len(&self) -> usize {
        let seam = if self.seam_spans.is_empty() {
            0
        } else {
            self.seam_data.len()
        };
        let has_backing = !self.backing_spans.is_empty()
            || self.backing.as_ref().is_some_and(|b| b.chain_len() > 0);
        let back = if has_backing {
            self.backing.as_ref().map_or(0, |b| b.as_slice().len())
        } else {
            0
        };
        seam + back
    }

    /// Iterates over the records of the batch in input order.
    #[inline]
    pub fn iter(&self) -> impl Iterator<Item = RecordRef<'_>> {
        self.iter_range(0..self.len())
    }

    /// Iterates over the subslice `range` of records in this batch in input order.
    #[inline]
    pub(crate) fn iter_range(&self, range: Range<usize>) -> ZeroCopyRangeIter<'_> {
        let seam_len = self.seam_spans.len();
        let back_len = self.backing_spans.len();
        let chain_all = self
            .backing
            .as_ref()
            .map_or(&[][..], BatchBacking::chain_spans);

        let seam_start = range.start.min(seam_len);
        let seam_end = range.end.min(seam_len);

        let back_start = range.start.saturating_sub(seam_len).min(back_len);
        let back_end = range.end.saturating_sub(seam_len).min(back_len);

        let chain_offset = seam_len + back_len;
        let chain_start = range
            .start
            .saturating_sub(chain_offset)
            .min(chain_all.len());
        let chain_end = range.end.saturating_sub(chain_offset).min(chain_all.len());

        let back_slice: &[u8] = self.backing.as_ref().map_or(&[], BatchBacking::as_slice);
        ZeroCopyRangeIter {
            seam_data: &self.seam_data,
            seam_spans: self.seam_spans[seam_start..seam_end].iter(),
            back_data: back_slice,
            back_spans: self.backing_spans[back_start..back_end].iter(),
            chain_spans: chain_all[chain_start..chain_end].iter(),
        }
    }
}

/// Iterator over a subrange of records in a [`ZeroCopyBatch`].
pub(crate) struct ZeroCopyRangeIter<'a> {
    seam_data: &'a [u8],
    seam_spans: std::slice::Iter<'a, FastqSpan>,
    back_data: &'a [u8],
    back_spans: std::slice::Iter<'a, FastqSpan>,
    chain_spans: std::slice::Iter<'a, [u32; spec::SPAN_WORDS]>,
}

impl<'a> Iterator for ZeroCopyRangeIter<'a> {
    type Item = RecordRef<'a>;

    #[inline(always)]
    fn next(&mut self) -> Option<Self::Item> {
        if let Some(s) = self.seam_spans.next() {
            // SAFETY: `seam_spans` were produced by scanning exactly `seam_data`.
            return Some(unsafe { s.slice_unchecked(self.seam_data) });
        }
        if let Some(s) = self.back_spans.next() {
            // SAFETY: `back_spans` were produced by scanning exactly `back_data`.
            return Some(unsafe { s.slice_unchecked(self.back_data) });
        }
        self.chain_spans
            .next()
            .map(|w| spec::span_at(w).slice(self.back_data))
    }

    #[inline]
    fn fold<B, F>(self, mut acc: B, mut f: F) -> B
    where
        F: FnMut(B, Self::Item) -> B,
    {
        for s in self.seam_spans {
            // SAFETY: `seam_spans` were produced by scanning exactly `seam_data`.
            acc = f(acc, unsafe { s.slice_unchecked(self.seam_data) });
        }
        for s in self.back_spans {
            // SAFETY: `back_spans` were produced by scanning exactly `back_data`.
            acc = f(acc, unsafe { s.slice_unchecked(self.back_data) });
        }
        for w in self.chain_spans {
            // The marks were written by `spec::scan_batch` in `okazaki-bgzf`'s inflate tasks;
            // they are checked against `back_data` rather than trusted across the crate boundary.
            acc = f(acc, spec::span_at(w).slice(self.back_data));
        }
        acc
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let len = self.seam_spans.len() + self.back_spans.len() + self.chain_spans.len();
        (len, Some(len))
    }
}

impl ExactSizeIterator for ZeroCopyRangeIter<'_> {}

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
    /// End-of-file marker status of the BGZF decoder opened last.
    eof_status: Mutex<EofBlockStatus>,
    /// Status given with [`set_eof_block_status`](Self::set_eof_block_status), which every
    /// BGZF decoder opened reports through.
    eof_status_out: Option<EofBlockStatus>,
    /// Blocks per batch of the BGZF batch reader; its default if `None`.
    bgzf_blocks_per_batch: Option<usize>,
    /// Whether BGZF record boundaries are located on the inflate threads.
    /// `None`: scan on the inflate threads from [`dispatch::SCAN_MIN_THREADS`] pool threads.
    bgzf_record_scan: Option<bool>,
    /// How quality lines are parsed.
    qual: QualityLines,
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
    /// block is read to its end and reported by [`eof_block_missing`](Self::eof_block_missing);
    /// see [`set_require_eof_block`](Self::set_require_eof_block).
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
            require_eof_block: false,
            eof_status: Mutex::default(),
            eof_status_out: None,
            bgzf_blocks_per_batch: None,
            bgzf_record_scan: None,
            qual: QualityLines::Scan,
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
            require_eof_block: false,
            eof_status: Mutex::default(),
            eof_status_out: None,
            bgzf_blocks_per_batch: None,
            bgzf_record_scan: None,
            qual: QualityLines::Scan,
        })
    }

    /// Sets the tuning of the parallel plain-gzip decoder. The default is
    /// [`ParallelGzConfig::default`] with a [`min_parallel_bytes`] of 64 MiB.
    ///
    /// The default [`DeliveryMode::Auto`] picks, once per file, between
    /// [`DeliveryMode::Resolve`], which decodes each chunk once and suits most input, and
    /// [`DeliveryMode::Redecode`], which decodes each chunk twice but lowers memory traffic and
    /// helps on highly compressed FASTQ (such as long reads with binned qualities) read on many
    /// threads. It decides from the compression ratio of the first 64 KiB of compressed data and
    /// the thread count. Set a fixed mode with [`ParallelGzConfig::set_delivery_mode`]; see
    /// [`DeliveryMode`].
    ///
    /// [`min_parallel_bytes`]: ParallelGzConfig::min_parallel_bytes
    /// [`DeliveryMode`]: okazaki_bgzf::parallel_gz::DeliveryMode
    /// [`DeliveryMode::Auto`]: okazaki_bgzf::parallel_gz::DeliveryMode::Auto
    /// [`DeliveryMode::Resolve`]: okazaki_bgzf::parallel_gz::DeliveryMode::Resolve
    /// [`DeliveryMode::Redecode`]: okazaki_bgzf::parallel_gz::DeliveryMode::Redecode
    #[must_use]
    pub fn set_parallel_gz_config(mut self, config: ParallelGzConfig) -> Self {
        self.parallel_gz_config = config;
        self
    }

    /// Sets whether BGZF input must end with the BGZF end-of-file marker block (default `false`).
    ///
    /// By default, input that ends right after a complete block is read to that point, as
    /// htslib does with a warning, and [`eof_block_missing`](Self::eof_block_missing) reports it
    /// after the pass. With `true` the pass fails with [`io::ErrorKind::UnexpectedEof`] after the
    /// records before the end. Input cut inside a block is an error either way; see
    /// `okazaki_bgzf::Reader::set_require_eof_block`.
    #[must_use]
    pub fn set_require_eof_block(mut self, require: bool) -> Self {
        self.require_eof_block = require;
        self
    }

    /// Returns `true` if the input is BGZF, the last pass over it (or the reader returned by the
    /// last [`sequential_reader`](Self::sequential_reader) call) has read it to its end, and it
    /// ended right after a block holding data, without the BGZF end-of-file marker block.
    ///
    /// The records read are complete, but the file may have been cut short at a block boundary;
    /// htslib reads such a file with the warning "EOF marker is absent". Always `false` for
    /// other input and before the end of the input is reached.
    pub fn eof_block_missing(&self) -> bool {
        self.eof_status
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .eof_block_missing()
    }

    /// Makes every pass report a missing BGZF end-of-file marker block through `status`, a handle
    /// the caller already holds (none by default), so that it can be read after a pass that
    /// consumes or drops this reader.
    ///
    /// Each pass over BGZF input sets `status` to not missing when it starts, and
    /// [`eof_block_missing`](Self::eof_block_missing) reports through it.
    #[must_use]
    pub fn set_eof_block_status(mut self, status: EofBlockStatus) -> Self {
        *self
            .eof_status
            .get_mut()
            .unwrap_or_else(std::sync::PoisonError::into_inner) = status.clone();
        self.eof_status_out = Some(status);
        self
    }

    /// Applies the status given with [`set_eof_block_status`](Self::set_eof_block_status) to a
    /// BGZF reader builder.
    pub(crate) fn with_eof_status_out(
        &self,
        builder: okazaki_bgzf::ReaderBuilder,
    ) -> okazaki_bgzf::ReaderBuilder {
        match &self.eof_status_out {
            Some(status) => builder.set_eof_block_status(status.clone()),
            None => builder,
        }
    }

    /// Records the end-of-file marker status of a BGZF decoder opened for a pass.
    pub(crate) fn track_eof_status(&self, status: EofBlockStatus) {
        *self
            .eof_status
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner) = status;
    }

    /// Sets whether every quality line is searched for its end (default `true`); `false` is a
    /// faster mode for trusted input that checks malformed input less. See
    /// [`Reader::set_scan_quality_lines`] for what it accepts.
    ///
    /// The setting applies to every read of this reader, including
    /// [`sequential_reader`](Self::sequential_reader). With `false`, a pass that returns `Ok` has
    /// delivered the records that the sequential reader returns in the same mode; on malformed
    /// input that the sequential reader accepts in this mode, a parallel pass may return an error
    /// instead, as it may when it reads records from the middle of the input in parallel.
    #[must_use]
    pub fn set_scan_quality_lines(mut self, scan: bool) -> Self {
        self.qual = if scan {
            QualityLines::Scan
        } else {
            QualityLines::Skip
        };
        self
    }

    /// Returns whether every quality line is searched for its end; see
    /// [`set_scan_quality_lines`](Self::set_scan_quality_lines).
    #[inline]
    pub fn scan_quality_lines(&self) -> bool {
        self.qual == QualityLines::Scan
    }

    /// How quality lines are parsed.
    #[inline]
    pub(crate) fn quality_lines(&self) -> QualityLines {
        self.qual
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
    /// - Plain: regular files are read by the pool threads themselves with positioned reads, in
    ///   partitions of up to 64 MiB (a single partition on a pool of one thread), and parsed in
    ///   place; the bytes between the records of two partitions are read again and parsed
    ///   afterwards. On pools of two or more threads this applies to files of at least 4 MiB.
    ///   Smaller files and non-seekable streams are read on a dedicated I/O thread into recycled 1
    ///   MiB slabs.
    /// - Gzip (regular files): speculative parallel inflate on `pool`
    ///   ([`okazaki_bgzf::parallel_gz`]), single- and multi-member. Pools of one thread, files
    ///   below 64 MiB, files without a split point near the start, and non-seekable inputs are
    ///   inflated sequentially on a dedicated thread, with parsing on `pool`.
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
    /// Returns the first error recorded from reading, decompression, FASTQ parsing, or `f`, and
    /// [`io::ErrorKind::Unsupported`] for Zstandard input without the `zstd` feature. Since parts
    /// of the input are parsed at the same time, the error recorded first is not necessarily the
    /// one closest to the start of the input. Parse errors carry a
    /// [`ParseError`](crate::ParseError) as described for [`Reader::read_record`]; its record and
    /// line numbers are not known when plain gzip is inflated in parallel, nor for a plain file
    /// read with positioned reads unless the defect lies in its first partition or right after
    /// it. Processing stops after the first error: every pool thread checks for it before each
    /// read or batch. If this returns `Err`, every batch delivered so far must be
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
                let stream = self.decoded_stream(pool, parallel, 1)?;
                self.par_for_each_slab_reader(stream, pool, f, admit)
            },
            Compression::Plain if !ordered => self.par_for_each_plain(pool, |b| f(0, b)),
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
    ///
    /// `streams` is the number of inputs decoded on `pool` at the same time (the mates of a
    /// paired or multi-file read). Each gets that share of the configured symbol memory, so
    /// reading several files together stays within one file's memory budget.
    pub(crate) fn decoded_stream(
        &self,
        pool: &Arc<rayon::ThreadPool>,
        parallel: bool,
        streams: usize,
    ) -> io::Result<Box<dyn Read + Send>> {
        if let (true, true, Compression::Gzip, Some(path)) =
            (parallel, self.regular, self.compression, &self.path)
        {
            let streams = streams.max(1);
            let config = if streams > 1 {
                let share = self.parallel_gz_config.symbol_memory_bytes() / streams;
                self.parallel_gz_config
                    .clone()
                    .set_symbol_memory_bytes(share)
            } else {
                self.parallel_gz_config.clone()
            };
            return Ok(Box::new(
                okazaki_bgzf::parallel_gz::Reader::from_path_with_config(path, pool, &config)?,
            ));
        }
        let (stream, status) = decoder(
            self.raw_stream()?,
            self.compression,
            None,
            self.require_eof_block,
            self.eof_status_out.as_ref(),
        )?;
        self.track_eof_status(status);
        Ok(stream)
    }

    /// Opens a BGZF batch reader inflating and speculatively scanning records on `pool`.
    pub(crate) fn bgzf_batch_reader_on_pool(
        &self,
        pool: &Arc<rayon::ThreadPool>,
    ) -> io::Result<BgzfBatchReader> {
        let mut builder = self.with_eof_status_out(
            okazaki_bgzf::ReaderBuilder::new()
                .set_rayon_pool(Arc::clone(pool))
                .set_batch_scanner(spec::batch_scanner(self.qual))
                .set_require_eof_block(self.require_eof_block),
        );
        if let Some(blocks) = self.bgzf_blocks_per_batch {
            builder = builder.set_blocks_per_batch(blocks);
        }
        if let (true, Some(path)) = (self.regular, &self.path) {
            let file = File::open(path)?;
            let reader = builder.build_batch_reader(file)?;
            self.track_eof_status(reader.eof_block_status());
            return Ok(BgzfBatchReader::File(reader));
        }
        let reader = builder.build_batch_reader(self.raw_stream()?)?;
        self.track_eof_status(reader.eof_block_status());
        Ok(BgzfBatchReader::Stream(reader))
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
        let (stream, status) = decoder(
            self.raw_stream()?,
            self.compression,
            None,
            self.require_eof_block,
            self.eof_status_out.as_ref(),
        )?;
        self.track_eof_status(status.clone());
        let mut reader = Reader::new(stream)
            .with_detected(self.compression)
            .with_eof_status(status);
        reader.set_scan_quality_lines(self.qual == QualityLines::Scan);
        Ok(reader)
    }
}

/// Type-erased [`okazaki_bgzf::BatchReader`] preserving the `File` positioned-read fast path.
pub(crate) enum BgzfBatchReader {
    File(okazaki_bgzf::BatchReader<File>),
    Stream(okazaki_bgzf::BatchReader<Box<dyn Read + Send>>),
}

impl BgzfBatchReader {
    pub(crate) fn next_owned_batch(&mut self) -> io::Result<Option<OwnedBatch>> {
        match self {
            Self::File(r) => r.next_owned_batch(),
            Self::Stream(r) => r.next_owned_batch(),
        }
    }
}
