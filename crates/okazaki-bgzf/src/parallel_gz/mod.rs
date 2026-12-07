//! Multi-core speculative decompressor for plain (non-BGZF) gzip files.
//!
//! A plain `.gz` member is one continuous DEFLATE bitstream: each block may copy from the 32 KiB
//! of output before it, so a sequential decoder can use only one core. This module decodes
//! chunks of the stream speculatively in parallel, without knowing the output before each
//! chunk, and resolves the references into that unknown history once it is known.
//!
//! The file is cut into chunks of compressed bytes, sized from the compression ratio observed
//! so far, and processed as a pipeline:
//! 1. Speculative decoding (parallel): each chunk locates a verified RFC 1951 Dynamic-Huffman
//!    (`BTYPE=10`) block boundary near its planned start (Kraft-equality pre-filter plus trial
//!    decode), or else a symbol boundary inside a fixed-Huffman block (`BTYPE=01`), and decodes
//!    from there with a table-driven 16-bit marker decoder: literals are `0..=255`, and bytes
//!    copied from the unknown 32 KiB history before the chunk are markers `0x8000 | win_idx`. The
//!    chunk ends exactly where the next chunk's sync point is, so that consecutive chunks meet at
//!    the same block boundary.
//! 2. Confirmation (in stream order, on the calling thread): a chunk is accepted only if it starts
//!    exactly where the confirmed stream before it ends. A chunk whose sync point is not on the
//!    stream is replaced by a sequential decode from the confirmed position, and a gap before a
//!    sync point is filled the same way. Decoding is therefore exact for every input; a bad sync
//!    point costs time only. Confirming a chunk also yields the 32 KiB window after it from its
//!    last 32 Ki symbols.
//! 3. Delivery (parallel): in [`DeliveryMode::Resolve`], each confirmed chunk resolves its markers
//!    against the window before it, computes CRC-32 per gzip member segment, and streams its bytes
//!    to the sink. The calling thread combines the CRC-32 values with
//!    `zlib_rs::crc32::crc32_combine` and verifies every member's CRC-32 and ISIZE in stream order.
//!
//! In [`DeliveryMode::Redecode`], speculative decoding keeps only the last symbols of a chunk in
//! a small sliding buffer that stays in cache (enough for the window after the chunk), and
//! delivery decodes the chunk a second time from its start, with the window known by then, directly
//! into bytes. This trades a second decode of every chunk for far less memory traffic: the
//! 16-bit symbols of a whole chunk are neither written to nor read back from main memory. The
//! memory budget then bounds the decompressed output that delivered chunks hold. The second
//! decode must end where the first did, with the same output length; anything else is an
//! error.
//!
//! [`DeliveryMode::Resolve`] decodes every chunk once and suits most inputs, particularly at low
//! thread counts and on data with a low compression ratio. [`DeliveryMode::Redecode`] lowers
//! memory traffic, which helps when decoding is limited by memory bandwidth rather than by the
//! cores, as with highly compressed data (such as long-read FASTQ with binned qualities) decoded
//! on many threads; on data with a low compression ratio at low thread counts the second decode
//! makes it slower. The default, [`DeliveryMode::Auto`], chooses one of the two once per file
//! from the compression ratio of the start of the stream and the thread count (see
//! [`DeliveryMode::Auto`]). All modes produce the same output and report the same errors.
//!
//! Chunks cross gzip member boundaries on their own (trailer, next header, empty history), so
//! concatenated `.gz` files stay on the parallel path. Regions without sync points (such as
//! stored blocks) are decoded sequentially by the confirmation step, after which parallel
//! decoding resumes.
//!
//! The functions return `Ok(false)` (caller should decode sequentially) only before any
//! output has been delivered; after that, every outcome is either a fully verified
//! `Ok(true)` or an `Err`. [`Reader`] wraps them in [`std::io::Read`] and falls back to the
//! sequential [`gz::Reader`](crate::gz::Reader) when the parallel decoder declines.

use std::io;
use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

mod bits;
mod chunk;
mod deliver;
mod header;
mod huffman;
mod inflate;
mod palette;
mod pipeline;
mod reader;
mod stats;
mod sync;
#[cfg(test)]
mod tests;

use header::parse_gzip_header;
pub use reader::Reader;
#[doc(hidden)]
pub use stats::ParallelGzStats;

/// Minimum file size (4 MiB) before engaging parallel speculative decompression.
const MIN_PARALLEL_BYTES: u64 = 4 << 20;

/// Size of the DEFLATE LZ77 sliding window (32 KiB).
const WINDOW_SIZE: usize = 32_768;

/// Default `threads * sample_ratio` threshold at which [`DeliveryMode::Auto`] selects
/// [`DeliveryMode::Redecode`] instead of [`DeliveryMode::Resolve`].
const DEFAULT_REDECODE_THRESHOLD: f64 = 110.0;

/// Tuning parameters of the parallel decoder.
///
/// Start from [`ParallelGzConfig::default`] and change settings with the `set_*` methods. The
/// defaults suit files of any size; the settings trade memory for parallelism and are mainly
/// useful for testing the decoder on small inputs.
///
/// ```
/// use okazaki_bgzf::parallel_gz::ParallelGzConfig;
///
/// let config = ParallelGzConfig::default()
///     .set_min_parallel_bytes(64 << 20)
///     .set_chunk_output_bytes(8 << 20);
/// assert_eq!(config.min_parallel_bytes(), 64 << 20);
/// ```
#[derive(Debug, Clone)]
pub struct ParallelGzConfig {
    min_parallel_bytes: u64,
    chunk_compressed_bytes: usize,
    min_chunk_bytes: usize,
    chunk_output_bytes: usize,
    max_marker_symbols: usize,
    chunks_in_flight: usize,
    symbol_memory_bytes: usize,
    ratio_sample_bytes: u64,
    tail_chunks_per_thread: u64,
    delivery_mode: DeliveryMode,
    redecode_threshold: f64,
    /// Pipeline counters attached with `set_stats`.
    stats: Option<Arc<ParallelGzStats>>,
    /// Split points (absolute bit offsets) used instead of the sync-point finder's results.
    #[cfg(test)]
    split_points: Option<Vec<u64>>,
}

impl Default for ParallelGzConfig {
    fn default() -> Self {
        Self {
            min_parallel_bytes: MIN_PARALLEL_BYTES,
            chunk_compressed_bytes: 32 << 20,
            min_chunk_bytes: 256 << 10,
            chunk_output_bytes: 16 << 20,
            max_marker_symbols: 64 << 20,
            chunks_in_flight: 0,
            symbol_memory_bytes: 1 << 30,
            ratio_sample_bytes: 64 << 10,
            tail_chunks_per_thread: 1,
            delivery_mode: DeliveryMode::Auto,
            redecode_threshold: DEFAULT_REDECODE_THRESHOLD,
            stats: None,
            #[cfg(test)]
            split_points: None,
        }
    }
}

impl ParallelGzConfig {
    /// Smallest compressed file decoded in parallel (default 4 MiB). Smaller files are
    /// declined (`Ok(false)` before any output), since filling the pipeline would cost more than
    /// it saves.
    pub fn min_parallel_bytes(&self) -> u64 {
        self.min_parallel_bytes
    }

    /// Sets [`min_parallel_bytes`](Self::min_parallel_bytes).
    #[must_use]
    pub fn set_min_parallel_bytes(mut self, bytes: u64) -> Self {
        self.min_parallel_bytes = bytes;
        self
    }

    /// Upper bound on the compressed bytes of one chunk (default 32 MiB). Chunks are sized from
    /// the compression ratio observed so far so that each yields about
    /// [`chunk_output_bytes`](Self::chunk_output_bytes) of output, within
    /// [`min_chunk_bytes`](Self::min_chunk_bytes) and this bound.
    pub fn chunk_compressed_bytes(&self) -> usize {
        self.chunk_compressed_bytes
    }

    /// Sets [`chunk_compressed_bytes`](Self::chunk_compressed_bytes).
    #[must_use]
    pub fn set_chunk_compressed_bytes(mut self, bytes: usize) -> Self {
        self.chunk_compressed_bytes = bytes;
        self
    }

    /// Lower bound on the compressed bytes of one chunk (default 256 KiB; values below 4 KiB are
    /// raised to 4 KiB).
    pub fn min_chunk_bytes(&self) -> usize {
        self.min_chunk_bytes
    }

    /// Sets [`min_chunk_bytes`](Self::min_chunk_bytes).
    #[must_use]
    pub fn set_min_chunk_bytes(mut self, bytes: usize) -> Self {
        self.min_chunk_bytes = bytes;
        self
    }

    /// Decompressed bytes each chunk aims for (default 16 MiB; values below 1 MiB are raised to
    /// 1 MiB, and [`symbol_memory_bytes`](Self::symbol_memory_bytes) may lower it).
    pub fn chunk_output_bytes(&self) -> usize {
        self.chunk_output_bytes
    }

    /// Sets [`chunk_output_bytes`](Self::chunk_output_bytes).
    #[must_use]
    pub fn set_chunk_output_bytes(mut self, bytes: usize) -> Self {
        self.chunk_output_bytes = bytes;
        self
    }

    /// Upper bound on the 16-bit symbols (2 bytes each) one chunk buffers before its output is
    /// resolved (default 64 Mi symbols).
    ///
    /// A chunk that reaches the bound ends there (inside a Dynamic-Huffman block, up to 64 Ki
    /// symbols later), and the rest of its range is decoded once the preceding output is known.
    /// This bounds memory on run-heavy data, where a few compressed bytes expand to many output
    /// bytes, even within a single DEFLATE block.
    pub fn max_marker_symbols(&self) -> usize {
        self.max_marker_symbols
    }

    /// Sets [`max_marker_symbols`](Self::max_marker_symbols).
    #[must_use]
    pub fn set_max_marker_symbols(mut self, symbols: usize) -> Self {
        self.max_marker_symbols = symbols;
        self
    }

    /// Chunks decoded or delivered at the same time (default 0: the pool size plus four; other
    /// values below 2 are raised to 2).
    pub fn chunks_in_flight(&self) -> usize {
        self.chunks_in_flight
    }

    /// Sets [`chunks_in_flight`](Self::chunks_in_flight).
    #[must_use]
    pub fn set_chunks_in_flight(mut self, chunks: usize) -> Self {
        self.chunks_in_flight = chunks;
        self
    }

    /// Memory budget of the chunks in flight (default 1 GiB). With
    /// [`DeliveryMode::Resolve`] it bounds their speculative symbols (counted as 2 bytes per
    /// decompressed byte); with [`DeliveryMode::Redecode`], whose chunks keep only a small
    /// symbol buffer, it bounds the decompressed output that delivered chunks hold until it is
    /// passed on in stream order. Smaller chunks are planned when
    /// [`chunk_output_bytes`](Self::chunk_output_bytes) times the chunks in flight would exceed
    /// it, so that memory use and cache pressure stay constant as threads are added (chunks
    /// are not planned below 1 MiB of output). A chunk of run-heavy data may yield more output
    /// than planned, up to [`max_marker_symbols`](Self::max_marker_symbols).
    pub fn symbol_memory_bytes(&self) -> usize {
        self.symbol_memory_bytes
    }

    /// Sets [`symbol_memory_bytes`](Self::symbol_memory_bytes).
    #[must_use]
    pub fn set_symbol_memory_bytes(mut self, bytes: usize) -> Self {
        self.symbol_memory_bytes = bytes;
        self
    }

    /// How delivery turns a chunk's speculative output into bytes (default
    /// [`DeliveryMode::Auto`]; see [`DeliveryMode`]).
    pub fn delivery_mode(&self) -> DeliveryMode {
        self.delivery_mode
    }

    /// Sets [`delivery_mode`](Self::delivery_mode).
    #[must_use]
    pub fn set_delivery_mode(mut self, mode: DeliveryMode) -> Self {
        self.delivery_mode = mode;
        self
    }

    /// Threshold (default `110.0`) on the thread count times the sampled compression ratio at or
    /// above which [`DeliveryMode::Auto`] selects [`DeliveryMode::Redecode`] instead of
    /// [`DeliveryMode::Resolve`].
    pub fn redecode_threshold(&self) -> f64 {
        self.redecode_threshold
    }

    /// Sets [`redecode_threshold`](Self::redecode_threshold).
    #[must_use]
    pub fn set_redecode_threshold(mut self, threshold: f64) -> Self {
        self.redecode_threshold = threshold;
        self
    }

    /// Compressed bytes at the start of the stream decoded to sample the compression ratio
    /// before the first chunks are planned (default 64 KiB; 0 plans the first chunks from a fixed
    /// size instead).
    #[doc(hidden)]
    #[must_use]
    pub fn set_ratio_sample_bytes(mut self, bytes: u64) -> Self {
        self.ratio_sample_bytes = bytes;
        self
    }

    /// Chunks per thread that the compressed bytes not yet planned are divided into, at most
    /// (default 1; 0 keeps chunk sizes up to the end of the file). Chunks shrink near the end of
    /// the file so that workers finish together.
    #[doc(hidden)]
    #[must_use]
    pub fn set_tail_chunks_per_thread(mut self, chunks: u64) -> Self {
        self.tail_chunks_per_thread = chunks;
        self
    }

    /// Attaches pipeline counters that decodes with this configuration add to (for profiling).
    #[doc(hidden)]
    #[must_use]
    pub fn set_stats(mut self, stats: Arc<ParallelGzStats>) -> Self {
        self.stats = Some(stats);
        self
    }
}

/// How delivery turns a speculatively decoded chunk into bytes once the 32 KiB window before it
/// is known. All modes produce the same output and report the same errors; they differ in speed
/// and memory use only.
///
/// [`Resolve`](Self::Resolve) decodes every chunk once into a compact L2-tiled palette buffer and
/// suits most inputs, particularly at low thread counts and low compression ratios.
/// [`Redecode`](Self::Redecode) decodes speculative chunks a second time once the window is known
/// to minimize memory traffic on highly compressed data at high thread counts.
/// [`Auto`](Self::Auto), the default, selects one of the two once per file. Set
/// [`Resolve`](Self::Resolve) or [`Redecode`](Self::Redecode) to fix the choice.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum DeliveryMode {
    /// Speculative decoding stores symbols in an L2-tiled palette buffer (1 byte per ASCII
    /// symbol or active marker, falling back per tile to 16-bit symbols on dense binary data),
    /// and delivery resolves the window markers into bytes. Each chunk is decoded once.
    Resolve,
    /// Speculative decoding keeps only the chunk's last 32 Ki symbols, and delivery decodes the
    /// chunk a second time with the known window, directly into bytes. Twice the decoding work
    /// with minimal memory traffic, for decodes limited by memory bandwidth: high compression
    /// ratios on many threads.
    Redecode,
    /// Selects [`Resolve`](Self::Resolve) or [`Redecode`](Self::Redecode) once per file. The
    /// default.
    ///
    /// Before the first chunks are planned, the start of the first member is decoded
    /// sequentially up to the first block boundary at or after 64 KiB of compressed data. The
    /// sample also ends at the end of the stream, and on data that expands a lot once about the
    /// smaller of [`chunk_output_bytes`](ParallelGzConfig::chunk_output_bytes) and
    /// [`max_marker_symbols`](ParallelGzConfig::max_marker_symbols) bytes have been decoded. It
    /// gives the compression ratio, decompressed bytes per compressed byte. [`Redecode`](Self::Redecode) is selected when the pool's thread count times
    /// that ratio is at least [`redecode_threshold`](ParallelGzConfig::redecode_threshold)
    /// (default `110.0`), for example at a ratio of 3.5 on 32 threads, and
    /// [`Resolve`](Self::Resolve) otherwise. If the sample cannot be decoded (corrupt data at the
    /// start of the stream) or sampling is turned off (`set_ratio_sample_bytes(0)`),
    /// [`Resolve`](Self::Resolve) is selected.
    /// The sample's output is discarded; the decision applies to the whole file.
    #[default]
    Auto,
}

/// Streaming callback interface for parallel plain-gzip decompression.
///
/// Each chunk gets its own `State` from `init_chunk` on a worker thread, receives its
/// decompressed bytes in stream order through `on_slab` (slabs of at most 1 MiB), and is handed
/// back in chunk order through the `on_seams` callback of [`decompress_file_parallel_streaming`].
pub trait ParallelGzSink<S: Send>: Sync {
    /// Initializes per-chunk state. `starts_at_file_origin` is `true` only for the chunk that
    /// starts at the first byte of decompressed output.
    fn init_chunk(&self, chunk_idx: usize, starts_at_file_origin: bool) -> S;
    /// Processes one slab of decompressed bytes belonging to the chunk owning `state`.
    fn on_slab(&self, state: &mut S, concrete_bytes: &[u8]) -> io::Result<()>;
}

/// Multi-core speculative decompression of a seekable plain `.gz` file into ordered
/// `Vec<u8>` pieces. Uses [`ParallelGzConfig::default`].
///
/// See [`decompress_file_parallel_with_config`].
pub fn decompress_file_parallel<F>(
    path: impl AsRef<Path>,
    pool: &rayon::ThreadPool,
    on_chunk: F,
) -> io::Result<bool>
where
    F: FnMut(Vec<u8>) -> io::Result<()>,
{
    decompress_file_parallel_with_config(path, pool, &ParallelGzConfig::default(), on_chunk)
}

/// Multi-core speculative decompression of a seekable plain `.gz` file, invoking
/// `on_chunk(bytes)` in strict stream order. Single- and multi-member files (including
/// zero padding after the last member) are supported.
///
/// Each piece is handed to `on_chunk` once every gzip member that ended inside it matched its
/// CRC-32 / ISIZE trailer. Bytes of a member that continues into a later piece are delivered
/// before that member's trailer is checked.
///
/// Returns:
/// - `Ok(true)` if the whole file was decompressed and every member trailer verified.
/// - `Ok(false)` if the pool has fewer than two threads, the file is too small, its header does not
///   fit the probe buffer, or no split point is found near the start of the file. `on_chunk` has
///   not been called in this case, so the caller can decode the file sequentially instead.
/// - `Err(e)` on I/O errors, corrupt data, CRC-32 / ISIZE mismatch, or an error returned by
///   `on_chunk` (propagated unchanged). Data already passed to `on_chunk` must then be discarded.
pub fn decompress_file_parallel_with_config<F>(
    path: impl AsRef<Path>,
    pool: &rayon::ThreadPool,
    config: &ParallelGzConfig,
    on_chunk: F,
) -> io::Result<bool>
where
    F: FnMut(Vec<u8>) -> io::Result<()>,
{
    let file = std::fs::File::open(path)?;
    decompress_opened_file_parallel_with_config(&file, pool, config, on_chunk)
}

pub(super) fn decompress_opened_file_parallel_with_config<F>(
    file: &std::fs::File,
    pool: &rayon::ThreadPool,
    config: &ParallelGzConfig,
    on_chunk: F,
) -> io::Result<bool>
where
    F: FnMut(Vec<u8>) -> io::Result<()>,
{
    decompress_opened_file_parallel_with_recycle(file, pool, config, None, on_chunk)
}

pub(super) fn decompress_opened_file_parallel_with_recycle<F>(
    file: &std::fs::File,
    pool: &rayon::ThreadPool,
    config: &ParallelGzConfig,
    recycle: Option<crossbeam_channel::Receiver<Vec<u8>>>,
    mut on_chunk: F,
) -> io::Result<bool>
where
    F: FnMut(Vec<u8>) -> io::Result<()>,
{
    struct Collect {
        /// Capacity of a new chunk buffer, set once the delivery mode is decided.
        reserve: AtomicUsize,
        recycle: Option<crossbeam_channel::Receiver<Vec<u8>>>,
    }
    impl ParallelGzSink<Vec<u8>> for Collect {
        fn init_chunk(&self, _chunk_idx: usize, _origin: bool) -> Vec<u8> {
            if let Some(rx) = &self.recycle
                && let Ok(mut buf) = rx.try_recv()
            {
                buf.clear();
                return buf;
            }
            Vec::with_capacity(self.reserve.load(Ordering::Relaxed))
        }

        fn on_slab(&self, state: &mut Vec<u8>, bytes: &[u8]) -> io::Result<()> {
            state.extend_from_slice(bytes);
            Ok(())
        }
    }
    let collect = Collect {
        reserve: AtomicUsize::new(0),
        recycle,
    };
    // Chunk sizes depend on the delivery mode, which `DeliveryMode::Auto` decides from the
    // stream: the reserve is set once the pipeline has decided it.
    let set_reserve = |chunk_output: usize| {
        let reserve = chunk_output
            .saturating_add(chunk_output >> 3)
            .min(config.chunk_compressed_bytes.saturating_mul(8))
            .min(config.max_marker_symbols.max(64 << 10))
            .min(32 << 20);
        collect.reserve.store(reserve, Ordering::Relaxed);
    };
    pipeline::run_file(file, pool, config, &collect, set_reserve, |results, _| {
        for state in results {
            if !state.is_empty() {
                on_chunk(state)?;
            }
        }
        Ok(())
    })
}

/// Streaming parallel plain-gzip decompressor. Uses [`ParallelGzConfig::default`].
///
/// See [`decompress_file_parallel_streaming_with_config`].
pub fn decompress_file_parallel_streaming<S, Sink, SeamFn>(
    path: impl AsRef<Path>,
    pool: &rayon::ThreadPool,
    sink: &Sink,
    on_seams: SeamFn,
) -> io::Result<bool>
where
    S: Send + Sync,
    Sink: ParallelGzSink<S>,
    SeamFn: FnMut(Vec<S>, bool) -> io::Result<()>,
{
    decompress_file_parallel_streaming_with_config(
        path,
        pool,
        &ParallelGzConfig::default(),
        sink,
        on_seams,
    )
}

/// Streaming parallel plain-gzip decompressor for seekable `.gz` files.
///
/// The file is cut into chunks of compressed bytes that are decoded concurrently on `pool`,
/// each from a verified DEFLATE block boundary near its planned start. Every chunk streams its
/// decompressed bytes to `sink.on_slab` on a worker thread, in stream order within the chunk,
/// once its start has been confirmed and the 32 KiB of output preceding it are known.
/// `on_seams(states, is_last)` then receives the states of finished chunks, in chunk order; the
/// decompressed stream is the concatenation, in chunk order, of the bytes passed to `on_slab`
/// for each chunk. The call with `is_last == true` is the final one.
///
/// Concatenated (multi-member) gzip files are decoded in parallel as well; every member's
/// CRC-32 and ISIZE are verified, and zero padding after the last member is accepted.
/// Regions without usable split points (such as stored blocks) are decoded sequentially, and
/// parallel decoding resumes afterwards.
///
/// Verification timing: slabs reach `on_slab` before the CRC-32 / ISIZE of their member has
/// been checked (the check happens in stream order when the member's trailer is reached). If
/// this function returns `Err`, everything the sink and `on_seams` received must be discarded.
///
/// Returns:
/// - `Ok(true)` once the whole file was decompressed and every member trailer verified.
/// - `Ok(false)` only if neither `sink` nor `on_seams` has been called: the pool has fewer than two
///   threads, the file is too small, its header does not fit the probe buffer, or no split point is
///   found near the start of the file. The caller may then fall back to a sequential decoder.
/// - `Err(e)` otherwise: I/O errors, corrupt data, CRC-32 / ISIZE mismatch, or an error returned by
///   `sink.on_slab` / `on_seams` (propagated unchanged).
///
/// # Panics
///
/// A panic in `sink` or `on_seams` is propagated after all workers have stopped.
pub fn decompress_file_parallel_streaming_with_config<S, Sink, SeamFn>(
    path: impl AsRef<Path>,
    pool: &rayon::ThreadPool,
    config: &ParallelGzConfig,
    sink: &Sink,
    on_seams: SeamFn,
) -> io::Result<bool>
where
    S: Send + Sync,
    Sink: ParallelGzSink<S>,
    SeamFn: FnMut(Vec<S>, bool) -> io::Result<()>,
{
    pipeline::run(path, pool, config, sink, on_seams)
}
