//! Positioned reads for regular files: inflate jobs read their own byte ranges of the file and
//! locate the BGZF blocks in them; the consumer thread confirms the block boundaries in stream
//! order.
//!
//! The input is split into consecutive ranges `[start, end)`. A range owns the blocks whose
//! header starts inside it; the last range ends at `u64::MAX`. A job reads its range and a few
//! KiB more with positioned reads into a per-thread buffer, and reads the rest of its last block,
//! at most 64 KiB past the range, once that block's header gives its size. The first range
//! starts at a known block boundary. A job for any other range claims the first position whose
//! header and `BSIZE` chain through the following blocks look like BGZF, then frames and inflates
//! the blocks from there.
//!
//! The coordinator ([`Positioned::next_slot`], run on the consumer thread) takes the jobs' results
//! in range order and keeps `confirmed_end`, the end of the last block delivered. Framing from a
//! true block boundary is deterministic, so a result whose claimed start equals `confirmed_end`
//! holds exactly the blocks sequential framing yields, and is accepted. Otherwise the range is
//! discarded if `confirmed_end` lies at or past its end (it owns no block), or read again from the
//! known start `confirmed_end`. Errors, the end of the input, and the end-of-file marker policy
//! are taken only from accepted results, so they are reported at the same stream position and
//! after the same blocks as by sequential reading.
//!
//! A job stops before the end of its range when the next block would not fit in the batch buffer
//! or the batch holds the maximum number of blocks. The rest of the range is read by a
//! continuation job from the reported position, dispatched as soon as the result arrives.
//!
//! Every job sends exactly one result, which carries its batch buffer back, so the coordinator
//! always knows where every buffer is. Jobs started after the reader stopped return at once.
//!
//! Jobs wait in one FIFO queue, so whichever thread takes a job takes the one closest to the
//! head of the stream. Dedicated workers pull from the queue; with a Rayon pool every queued
//! job is paired with a pool task that runs the oldest queued job. The coordinator runs queued
//! jobs itself while it waits for the head's result, when it is on a thread of the pool or
//! when the workers leave a CPU free; see [`Positioned::wait`].
//!
//! Unix reads with `pread`. Windows reads with `seek_read`, which moves the position of the file
//! object shared by every handle duplicated from the caller's; reads go through a gate that
//! [`Source::close`] shuts before [`Positioned::take_inner`] restores the caller's position.

use std::any::Any;
use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, Seek};
use std::num::NonZeroUsize;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::thread::JoinHandle;

use crossbeam_channel::{Receiver, Sender};

use super::batch::{BatchSlot, BlockMeta, ScannerCell};
use super::batch_reader::{BatchReader, Engine};
use super::framer::{Frame, frame_block, truncated_block};
use crate::codec::Decoder;
use crate::format::{
    BGZF_HEADER_SIZE, BGZF_MAX_BLOCK_SIZE, BGZF_MAX_ISIZE, BGZF_TRAILER_SIZE, missing_eof_block,
    parse_trailer,
};
use crate::try_spawn_named;

/// Bytes past the end of a job's owned range that can belong to the last block it owns.
const LOOKAHEAD: usize = BGZF_MAX_BLOCK_SIZE;
/// Startup probe size read once from the start of the file to estimate compression ratio and
/// average compressed block size without inflating.
const PROBE_BYTES: usize = 128 << 10;
/// Fallback average compressed block size when the startup probe contains no complete data block.
const INITIAL_AVG_BLOCK_CSIZE: usize = BGZF_MAX_BLOCK_SIZE / 2;
/// Alignment, and smallest size, of range sizes chosen from the compression ratio.
const RANGE_ALIGN: u64 = 4 << 10;
/// Largest compressed range size.
const MAX_RANGE: u64 = 1 << 20;
/// Assumed inflated-to-compressed ratio before the first batch is confirmed.
const INITIAL_RATIO: f64 = 3.0;
/// Number of consecutive well-formed blocks that make a candidate block start plausible.
const CHAIN_BLOCKS: usize = 3;
/// Gzip magic and DEFLATE method, the first bytes of every BGZF block.
const BLOCK_MAGIC: [u8; 3] = [0x1f, 0x8b, 0x08];

/// The file the jobs read: a duplicate handle of the caller's file.
struct Source {
    file: File,
    /// Cleared by [`Source::close`]; reads hold the read lock.
    #[cfg(windows)]
    open: std::sync::RwLock<bool>,
}

impl Source {
    fn new(file: File) -> Self {
        Self {
            file,
            #[cfg(windows)]
            open: std::sync::RwLock::new(true),
        }
    }

    /// Reads from the file at `offset`, leaving the position of the caller's handle unchanged.
    #[cfg(unix)]
    fn read_at(&self, buf: &mut [u8], offset: u64) -> io::Result<usize> {
        std::os::unix::fs::FileExt::read_at(&self.file, buf, offset)
    }

    /// Reads from the file at `offset`. This moves the position shared with the caller's handle,
    /// which [`Positioned::take_inner`] restores; reads fail once [`Source::close`] was called.
    #[cfg(windows)]
    fn read_at(&self, buf: &mut [u8], offset: u64) -> io::Result<usize> {
        let open = self
            .open
            .read()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if !*open {
            return Err(io::Error::other("BGZF reader stopped"));
        }
        std::os::windows::fs::FileExt::seek_read(&self.file, buf, offset)
    }

    /// Waits for reads in progress to end and makes later reads fail without touching the file.
    #[cfg(windows)]
    fn close(&self) {
        *self
            .open
            .write()
            .unwrap_or_else(std::sync::PoisonError::into_inner) = false;
    }
}

/// A regular file opened for positioned reads, found by [`PositionedFile::probe`].
pub(super) struct PositionedFile {
    source: Source,
    /// Position of the caller's file when the reader was built; offsets are relative to it.
    base: u64,
    /// Length of the file past `base` when the reader was built.
    len: u64,
    /// Estimated inflated-to-compressed ratio from the startup probe.
    initial_ratio: f64,
    /// Estimated average compressed block size in bytes from the startup probe.
    initial_avg_block_csize: usize,
}

/// Walks complete BGZF headers and trailers in `buf` without inflating to estimate the initial
/// compression ratio and average compressed block size.
fn sample_bgzf_probe(buf: &[u8]) -> (f64, usize) {
    let mut pos = 0usize;
    let mut total_csize = 0u64;
    let mut total_isize = 0u64;
    let mut data_blocks = 0usize;
    while pos < buf.len() {
        match frame_block(&buf[pos..]) {
            Ok(Frame::Complete { len, .. }) => {
                let Ok((_, isize)) = parse_trailer(&buf[pos..pos + len]) else {
                    break;
                };
                if isize > 0 {
                    total_csize += len as u64;
                    total_isize += isize as u64;
                    data_blocks += 1;
                }
                pos += len;
            },
            Ok(Frame::NeedMore(_)) | Err(_) => break,
        }
    }
    if data_blocks == 0 || total_csize == 0 {
        return (INITIAL_RATIO, INITIAL_AVG_BLOCK_CSIZE);
    }
    let ratio = (total_isize as f64 / total_csize as f64).clamp(0.01, 1024.0);
    let avg_csize = ((total_csize as usize) / data_blocks).clamp(1, BGZF_MAX_BLOCK_SIZE);
    (ratio, avg_csize)
}

impl PositionedFile {
    /// Returns the file behind `inner` if `inner` is a [`File`] referring to a regular file that
    /// reports its position and supports positioned reads.
    pub(super) fn probe<R: 'static>(inner: &R) -> Option<Self> {
        let file = (inner as &dyn Any).downcast_ref::<File>()?;
        let meta = file.metadata().ok()?;
        if !meta.is_file() {
            return None;
        }
        let mut handle = file;
        let base = handle.stream_position().ok()?;
        let len = meta.len().saturating_sub(base);
        let source = Source::new(file.try_clone().ok()?);
        let probe_len = (PROBE_BYTES as u64).min(len.max(1)) as usize;
        let mut probe_buf = vec![0u8; probe_len];
        let probed = source.read_at(&mut probe_buf, base);
        #[cfg(windows)]
        handle.seek(io::SeekFrom::Start(base)).ok()?;
        let n = probed.ok()?;
        let (initial_ratio, initial_avg_block_csize) = sample_bgzf_probe(&probe_buf[..n]);
        Some(Self {
            source,
            base,
            len,
            initial_ratio,
            initial_avg_block_csize,
        })
    }
}

/// Settings of a positioned reader, taken from the builder.
pub(super) struct Config {
    pub(super) workers: usize,
    pub(super) blocks_per_batch: usize,
    pub(super) verify_crc: bool,
    pub(super) require_eof_block: bool,
    pub(super) range_bytes: Option<u64>,
    #[cfg(feature = "rayon")]
    pub(super) pool: Option<Arc<rayon::ThreadPool>>,
}

/// State shared by the coordinator and the jobs.
struct Shared {
    source: Source,
    base: u64,
    verify_crc: bool,
    /// Maximum number of blocks in one batch.
    frame_cap: usize,
    /// Set when the reader stops or fails; later jobs return without reading.
    aborted: AtomicBool,
}

/// A request to frame and inflate blocks from `start`.
struct Job {
    id: u64,
    slot: BatchSlot,
    /// Known block boundary if `known`, else the range start from which to search for one.
    start: u64,
    known: bool,
    /// The job frames blocks starting before `own_end` (at most `end`).
    own_end: u64,
    /// End of the range the job belongs to.
    end: u64,
    /// Bytes past `own_end` fetched in the initial positioned read to cover the trailing block.
    initial_lookahead: usize,
}

/// How a job's framing ended.
enum Next {
    /// The next block starts at or past the end of the range.
    RangeEnd,
    /// The batch is full or the job's share of the range is done; the next block starts here.
    Continue(u64),
    /// The input ends right after the batch's last block.
    Eof,
    /// The block after the batch's last block failed.
    Error(io::Error),
}

/// A job's result.
struct Outcome {
    id: u64,
    slot: BatchSlot,
    /// The block boundary the job started from; `None` if it found no plausible start.
    claimed: Option<u64>,
    /// Offset after the batch's last block.
    end_pos: u64,
    next: Next,
}

/// Per-thread buffers of a job: the compressed window and the inflater.
struct Scratch {
    buf: Vec<u8>,
    decoder: Decoder,
}

impl Scratch {
    fn new() -> Self {
        Self {
            buf: Vec::new(),
            decoder: Decoder::new(),
        }
    }
}

#[cfg(feature = "rayon")]
thread_local! {
    static SCRATCH: std::cell::Cell<Option<Scratch>> = const { std::cell::Cell::new(None) };
}

/// Runs `f` with this thread's scratch buffers. The buffers are taken out of the thread-local
/// slot for the duration of `f`, so a job started by `f` on the same thread (a scanner that waits
/// on the pool) uses its own.
#[cfg(feature = "rayon")]
fn with_scratch<T>(f: impl FnOnce(&mut Scratch) -> T) -> T {
    let mut scratch = SCRATCH.take().unwrap_or_else(Scratch::new);
    let out = f(&mut scratch);
    SCRATCH.set(Some(scratch));
    out
}

/// Reads `buf[from..want]` from the file at `offset + from`; returns the end of the bytes read
/// and whether the file ended before `want`.
fn read_window(
    source: &Source,
    offset: u64,
    from: usize,
    want: usize,
    buf: &mut Vec<u8>,
) -> io::Result<(usize, bool)> {
    if buf.len() < want {
        buf.resize(want, 0);
    }
    let mut filled = from;
    while filled < want {
        match source.read_at(&mut buf[filled..want], offset + filled as u64) {
            Ok(0) => return Ok((filled, true)),
            Ok(n) => filled += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {},
            Err(e) => return Err(e),
        }
    }
    Ok((filled, false))
}

/// Returns `true` if `CHAIN_BLOCKS` well-formed blocks follow each other from `data[q]`, or the
/// chain of well-formed blocks reaches the end of `data`: the end of the file after at least one
/// complete block, or the end of the bytes read so far.
fn plausible_chain(data: &[u8], eof: bool, mut q: usize) -> bool {
    for i in 0..CHAIN_BLOCKS {
        if q == data.len() {
            return i > 0;
        }
        match frame_block(&data[q..]) {
            Ok(Frame::Complete { len, .. }) => {
                if parse_trailer(&data[q..q + len]).is_err() {
                    return false;
                }
                q += len;
            },
            Ok(Frame::NeedMore(_)) => return !eof,
            Err(_) => return false,
        }
    }
    true
}

/// Returns the first plausible block start before `owned` in a window that does not start at a
/// known block boundary. A window holding no bytes before the end of the file starts at the end
/// of the input.
fn find_block_start(data: &[u8], eof: bool, owned: usize) -> Option<usize> {
    if data.is_empty() {
        return eof.then_some(0);
    }
    let search_end = owned.saturating_add(BLOCK_MAGIC.len() - 1).min(data.len());
    memchr::memmem::find_iter(&data[..search_end], &BLOCK_MAGIC)
        .find(|&p| plausible_chain(data, eof, p))
}

/// Frames and inflates the blocks of one job into `slot`; returns the claimed start, the offset
/// after the last block, and how framing ended.
fn read_range(
    shared: &Shared,
    slot: &mut BatchSlot,
    job: &JobSpec,
    scratch: &mut Scratch,
) -> (Option<u64>, u64, Next) {
    let JobSpec {
        start,
        known,
        own_end,
        end,
        initial_lookahead,
    } = *job;
    let Scratch { buf, decoder } = scratch;
    let owned = usize::try_from(own_end - start).unwrap_or(usize::MAX);
    let max_want = owned.saturating_add(LOOKAHEAD);
    let offset = shared.base + start;
    let want = owned.saturating_add(initial_lookahead).min(max_want);
    let (mut filled, mut eof) = match read_window(&shared.source, offset, 0, want, buf) {
        Ok(r) => r,
        Err(e) => return (known.then_some(start), start, Next::Error(e)),
    };
    let first = if known {
        0
    } else {
        match find_block_start(&buf[..filled], eof, owned) {
            Some(p) => p,
            None => return (None, start, Next::RangeEnd),
        }
    };
    let claimed = start + first as u64;

    let inflated = &mut slot.inflated;
    let cap = inflated.data.len();
    let mut pos = first;
    let mut out = 0usize;
    let next = loop {
        if pos == filled && eof {
            break Next::Eof;
        }
        let abs = start + pos as u64;
        if abs >= own_end {
            break if own_end >= end {
                Next::RangeEnd
            } else {
                Next::Continue(abs)
            };
        }
        if inflated.blocks.len() >= shared.frame_cap {
            break Next::Continue(abs);
        }
        let data = &buf[..filled];
        match frame_block(&data[pos..]) {
            Err(e) => break Next::Error(e),
            Ok(Frame::NeedMore(_)) if eof => break Next::Error(truncated_block()),
            Ok(Frame::NeedMore(need)) => {
                // When the header itself is incomplete, expand to a full block so the header and
                // its body arrive together in one follow-up read.
                let expand = if need <= BGZF_HEADER_SIZE {
                    BGZF_MAX_BLOCK_SIZE
                } else {
                    need
                };
                // A block starting before `own_end` ends within `max_want`.
                let want = pos.saturating_add(expand).min(max_want);
                if want <= filled {
                    break Next::Continue(abs);
                }
                match read_window(&shared.source, offset, filled, want, buf) {
                    Ok(r) => (filled, eof) = r,
                    Err(e) => break Next::Error(e),
                }
            },
            Ok(Frame::Complete { len, cdata_offset }) => {
                let block = &data[pos..pos + len];
                let (crc32, isize) = match parse_trailer(block) {
                    Ok(t) => t,
                    Err(e) => break Next::Error(e),
                };
                if out + isize > cap {
                    break Next::Continue(abs);
                }
                let cdata = &block[cdata_offset..len - BGZF_TRAILER_SIZE];
                if let Err(e) = decoder.inflate_block(
                    cdata,
                    &mut inflated.data[out..out + isize],
                    crc32,
                    shared.verify_crc,
                ) {
                    break Next::Error(e);
                }
                inflated.blocks.push(BlockMeta {
                    compressed_offset: abs,
                    compressed_size: len as u32,
                    data_start: out as u32,
                    data_len: isize as u32,
                });
                out += isize;
                pos += len;
            },
        }
    };
    inflated.data_len = out;
    if let Err(e) = slot.run_scanner() {
        clear_batch(slot);
        return (Some(claimed), claimed, Next::Error(e));
    }
    (Some(claimed), start + pos as u64, next)
}

/// The position fields of a [`Job`].
#[derive(Clone, Copy)]
struct JobSpec {
    start: u64,
    known: bool,
    own_end: u64,
    end: u64,
    initial_lookahead: usize,
}

fn clear_batch(slot: &mut BatchSlot) {
    slot.inflated.blocks.clear();
    slot.inflated.data_len = 0;
    slot.inflated.marks.clear();
}

/// Runs `job` and returns its result; panics are caught and reported as an error.
fn execute(shared: &Shared, job: Job, scratch: &mut Scratch) -> Outcome {
    let Job {
        id,
        mut slot,
        start,
        known,
        own_end,
        end,
        initial_lookahead,
    } = job;
    clear_batch(&mut slot);
    if shared.aborted.load(Ordering::Relaxed) {
        return Outcome {
            id,
            slot,
            claimed: None,
            end_pos: start,
            next: Next::Error(io::Error::other("BGZF reader stopped")),
        };
    }
    let spec = JobSpec {
        start,
        known,
        own_end,
        end,
        initial_lookahead,
    };
    let res = catch_unwind(AssertUnwindSafe(|| {
        read_range(shared, &mut slot, &spec, scratch)
    }));
    let (claimed, end_pos, next) = res.unwrap_or_else(|_| {
        clear_batch(&mut slot);
        (
            known.then_some(start),
            start,
            Next::Error(io::Error::other("BGZF inflate job panicked")),
        )
    });
    Outcome {
        id,
        slot,
        claimed,
        end_pos,
        next,
    }
}

/// Where the queued jobs run, besides the coordinator.
enum Exec {
    /// Worker threads pulling jobs from the queue.
    Dedicated(Vec<JoinHandle<()>>),
    /// One pool task per queued job, each running the oldest queued job.
    #[cfg(feature = "rayon")]
    Rayon(Arc<rayon::ThreadPool>),
}

/// A range, or the rest of one, waiting to be confirmed.
struct Entry {
    start: u64,
    end: u64,
    /// `start` is a block boundary (the stream start, `confirmed_end`, or a continuation).
    known: bool,
    /// A continuation created from the result of the entry before it.
    derived: bool,
    /// The job currently reading the entry, if dispatched.
    job: Option<u64>,
    outcome: Option<Outcome>,
}

/// An event the coordinator waited for.
enum Event {
    Done(Outcome),
    Slot(BatchSlot),
    Closed,
}

/// Coordinator of positioned reads; see the module documentation.
pub(super) struct Positioned<R> {
    /// The reader passed by the caller, returned by `finish`.
    inner: Option<R>,
    shared: Arc<Shared>,
    exec: Exec,
    /// The job queue; `None` once the reader stopped.
    job_tx: Option<Sender<Job>>,
    job_rx: Receiver<Job>,
    /// Whether the coordinator runs queued jobs while it waits on a thread outside the pool.
    help: bool,
    /// Number of dedicated workers or pool threads executing queued jobs.
    runners: usize,
    /// Buffers of the jobs the coordinator runs.
    scratch: Option<Scratch>,
    /// Result channel of the pool tasks.
    #[cfg(feature = "rayon")]
    done_tx: Sender<Outcome>,
    done_rx: Receiver<Outcome>,
    recycle_rx: Receiver<BatchSlot>,
    free: Vec<BatchSlot>,
    /// Total batch slots allocated so far, capped at `max_slots`.
    created_slots: usize,
    max_slots: usize,
    slot_capacity: usize,
    slot_blocks_per_batch: usize,
    scanner: ScannerCell,
    entries: VecDeque<Entry>,
    next_id: u64,
    /// Start of the next range to create.
    next_range: u64,
    /// The range ending at `u64::MAX` was created, or the stream ended.
    ranges_done: bool,
    file_len: u64,
    confirmed_end: u64,
    /// The last confirmed block holds data (`ISIZE > 0`).
    last_has_data: bool,
    /// End of input or error, returned after the batch that reached it.
    terminal: Option<io::Result<()>>,
    /// Maximum number of entries created ahead of the consumer.
    window: usize,
    range_bytes: Option<u64>,
    target_inflated: f64,
    /// Moving average of inflated bytes per compressed byte.
    ratio: f64,
    /// Moving average of compressed bytes per data block.
    avg_block_csize: f64,
    require_eof_block: bool,
    #[cfg(feature = "rayon")]
    help_pool: Option<Arc<rayon::ThreadPool>>,
}

impl<R> BatchReader<R> {
    pub(super) fn start_positioned(
        inner: R,
        file: PositionedFile,
        config: Config,
        scanner: ScannerCell,
    ) -> io::Result<Self> {
        let threads = config.workers.max(1);
        let blocks_per_batch = config.blocks_per_batch.max(1);
        // Enough entries ahead of the consumer to keep every thread busy while results wait in
        // stream order, without multiplying memory footprint at high thread counts.
        let window = (threads + threads / 2 + 4).max(8);
        #[cfg(feature = "rayon")]
        let pool = config.pool;
        #[cfg(feature = "rayon")]
        let held_by_pool = if pool.is_some() { threads } else { 0 };
        #[cfg(not(feature = "rayon"))]
        let held_by_pool = 0;
        // One buffer per entry in the window, a spare kept for the head of the window, one for
        // the batch the consumer holds, and one for a continuation; with a pool, one more per
        // thread for consumers holding `OwnedBatch`es on the pool.
        let slots = window + 3 + held_by_pool;
        // Ranges are sized for `target` inflated bytes, plus two full blocks of headroom so
        // slight ratio overshoot fits without spawning a continuation job.
        let target = blocks_per_batch * BGZF_MAX_ISIZE;
        let capacity = target + 2 * BGZF_MAX_ISIZE;
        let free = Vec::with_capacity(slots);
        let (recycle_tx, recycle_rx) = crossbeam_channel::bounded::<BatchSlot>(slots);
        let (done_tx, done_rx) = crossbeam_channel::bounded::<Outcome>(slots);

        let shared = Arc::new(Shared {
            source: file.source,
            base: file.base,
            verify_crc: config.verify_crc,
            frame_cap: 4 * blocks_per_batch,
            aborted: AtomicBool::new(false),
        });

        let (job_tx, job_rx) = crossbeam_channel::bounded::<Job>(slots);
        #[cfg(feature = "rayon")]
        let (exec, runners) = match &pool {
            Some(pool) => (Exec::Rayon(Arc::clone(pool)), pool.current_num_threads()),
            None => match spawn_workers(threads, &shared, &job_rx, &done_tx) {
                Ok(exec) => (exec, threads),
                Err((e, handles)) => {
                    drop(job_tx);
                    for h in handles {
                        let _ = h.join();
                    }
                    return Err(e);
                },
            },
        };
        #[cfg(not(feature = "rayon"))]
        let (exec, runners) = match spawn_workers(threads, &shared, &job_rx, &done_tx) {
            Ok(exec) => (exec, threads),
            Err((e, handles)) => {
                drop(job_tx);
                for h in handles {
                    let _ = h.join();
                }
                return Err(e);
            },
        };
        // A coordinator outside the pool helps run queued jobs only when workers leave CPUs free
        // and the machine is not at high SMT saturation.
        let avail_cpus = std::thread::available_parallelism().map_or(1, NonZeroUsize::get);
        let help = runners < avail_cpus && !(avail_cpus >= 16 && runners >= avail_cpus / 2);

        let mut engine = Positioned {
            inner: Some(inner),
            shared,
            exec,
            job_tx: Some(job_tx),
            job_rx,
            help,
            runners,
            scratch: None,
            #[cfg(feature = "rayon")]
            done_tx,
            done_rx,
            recycle_rx,
            free,
            created_slots: 0,
            max_slots: slots,
            slot_capacity: capacity,
            slot_blocks_per_batch: blocks_per_batch,
            scanner: Arc::clone(&scanner),
            entries: VecDeque::with_capacity(window + 1),
            next_id: 0,
            next_range: 0,
            ranges_done: false,
            file_len: file.len,
            confirmed_end: 0,
            last_has_data: false,
            terminal: None,
            window,
            range_bytes: config.range_bytes.map(|b| b.clamp(1, MAX_RANGE)),
            target_inflated: target as f64,
            ratio: file.initial_ratio,
            avg_block_csize: file.initial_avg_block_csize as f64,
            require_eof_block: config.require_eof_block,
            #[cfg(feature = "rayon")]
            help_pool: pool.clone(),
        };
        engine.extend_ranges();
        engine.dispatch();

        Ok(Self {
            engine: Engine::Positioned(Box::new(engine)),
            recycle_tx: Some(recycle_tx),
            current: None,
            #[cfg(feature = "rayon")]
            help_pool: pool,
            eof: false,
            eof_status: crate::reader::EofBlockStatus::default(),
            failed: None,
            scanner,
        })
    }
}

fn spawn_workers(
    threads: usize,
    shared: &Arc<Shared>,
    job_rx: &Receiver<Job>,
    done_tx: &Sender<Outcome>,
) -> Result<Exec, (io::Error, Vec<JoinHandle<()>>)> {
    let mut handles = Vec::with_capacity(threads);
    for i in 0..threads {
        let w_job_rx = job_rx.clone();
        let w_done_tx = done_tx.clone();
        let w_shared = Arc::clone(shared);
        match try_spawn_named(format!("okazaki-bgzf-w{i}"), move || {
            let mut scratch = Scratch::new();
            while let Ok(job) = w_job_rx.recv() {
                if w_done_tx
                    .send(execute(&w_shared, job, &mut scratch))
                    .is_err()
                {
                    break;
                }
            }
        }) {
            Ok(handle) => handles.push(handle),
            Err(e) => {
                shared.aborted.store(true, Ordering::Relaxed);
                return Err((e, handles));
            },
        }
    }
    Ok(Exec::Dedicated(handles))
}

impl<R> Positioned<R> {
    /// Returns a batch buffer directly to the coordinator's free list on the consumer thread.
    #[inline]
    pub(super) fn recycle_slot(&mut self, slot: BatchSlot) {
        self.free.push(slot);
    }

    #[inline]
    fn available_slots(&self) -> usize {
        self.free.len() + (self.max_slots - self.created_slots)
    }

    fn take_slot(&mut self) -> BatchSlot {
        if let Some(slot) = self.free.pop() {
            return slot;
        }
        debug_assert!(self.created_slots < self.max_slots);
        self.created_slots += 1;
        BatchSlot::without_raw(
            self.slot_capacity,
            self.slot_blocks_per_batch,
            &self.scanner,
        )
    }

    /// Returns the next batch in stream order, which can be empty, `Ok(None)` at the end of the
    /// input, or the first error in stream order.
    pub(super) fn next_slot(&mut self) -> io::Result<Option<BatchSlot>> {
        loop {
            if let Some(t) = self.terminal.take() {
                return t.map(|()| None);
            }
            self.poll();
            self.extend_ranges();
            self.dispatch();
            let confirmed_end = self.confirmed_end;
            let Some(head) = self.entries.front_mut() else {
                // The last range ends at `u64::MAX`, so its results end the stream before the
                // entries run out.
                return Err(io::Error::other("BGZF reader lost its position"));
            };
            let Some(outcome) = head.outcome.take() else {
                self.wait();
                continue;
            };
            if outcome.claimed == Some(confirmed_end) {
                return Ok(Some(self.accept(outcome)));
            }
            // The job did not start at the confirmed block boundary.
            let head_end = head.end;
            self.free.push(outcome.slot);
            self.drop_continuations_after(0);
            if confirmed_end >= head_end {
                self.entries.pop_front();
            } else {
                let head = &mut self.entries[0];
                head.start = confirmed_end;
                head.known = true;
                head.job = None;
            }
        }
    }

    /// Delivers the head's result, whose start is `confirmed_end`, and advances past it.
    fn accept(&mut self, outcome: Outcome) -> BatchSlot {
        let Outcome {
            slot,
            claimed,
            end_pos,
            next,
            ..
        } = outcome;
        let head = self
            .entries
            .pop_front()
            .expect("accepted result has an entry");
        self.confirmed_end = end_pos;
        if let Some(last) = slot.inflated.blocks.last() {
            self.last_has_data = last.data_len != 0;
        }
        if let Some(claimed) = claimed {
            self.observe_ratio(end_pos - claimed, slot.inflated.data_len);
        }
        let mut data_blocks = 0usize;
        let mut csum = 0usize;
        for b in &slot.inflated.blocks {
            if b.data_len > 0 {
                data_blocks += 1;
                csum += b.compressed_size as usize;
            }
        }
        if data_blocks > 0 {
            let avg = (csum as f64 / data_blocks as f64).clamp(1.0, BGZF_MAX_BLOCK_SIZE as f64);
            self.avg_block_csize += 0.25 * (avg - self.avg_block_csize);
        }
        match next {
            Next::RangeEnd => {},
            Next::Continue(p) => {
                let queued = self
                    .entries
                    .front()
                    .is_some_and(|e| e.derived && e.start == p);
                if !queued {
                    self.entries.push_front(Entry::continuation(p, head.end));
                }
            },
            Next::Eof => {
                self.terminal = Some(if self.require_eof_block && self.last_has_data {
                    Err(missing_eof_block())
                } else {
                    Ok(())
                });
                self.end_stream();
            },
            Next::Error(e) => {
                self.terminal = Some(Err(e));
                self.end_stream();
            },
        }
        slot
    }

    /// Whether the input, once it has ended without an error, ended right after a block holding
    /// data.
    pub(super) fn eof_block_missing(&self) -> bool {
        self.last_has_data
    }

    /// Stops creating ranges and releases every entry after the end of the stream.
    fn end_stream(&mut self) {
        self.ranges_done = true;
        self.shared.aborted.store(true, Ordering::Relaxed);
        for e in self.entries.drain(..) {
            if let Some(o) = e.outcome {
                self.free.push(o.slot);
            }
        }
    }

    /// Removes the continuations queued after entry `i`; they were derived from a result that
    /// was not accepted.
    fn drop_continuations_after(&mut self, i: usize) {
        while self.entries.get(i + 1).is_some_and(|e| e.derived) {
            if let Some(o) = self.entries.remove(i + 1).and_then(|e| e.outcome) {
                self.free.push(o.slot);
            }
        }
    }

    fn observe_ratio(&mut self, compressed: u64, inflated: usize) {
        if compressed >= 4096 {
            let r = (inflated as f64 / compressed as f64).clamp(0.01, 1024.0);
            self.ratio += 0.25 * (r - self.ratio);
        }
    }

    /// Compressed size of the next range.
    ///
    /// The range is sized to inflate to a full batch at the observed compression ratio, rounded
    /// up to 4 KiB and at most 1 MiB.
    fn range_size(&self) -> u64 {
        if let Some(r) = self.range_bytes {
            return r;
        }
        let raw = (self.target_inflated / self.ratio) as u64;
        raw.div_ceil(RANGE_ALIGN)
            .saturating_mul(RANGE_ALIGN)
            .clamp(RANGE_ALIGN, MAX_RANGE)
    }

    /// Creates ranges up to the window size.
    fn extend_ranges(&mut self) {
        while !self.ranges_done && self.entries.len() < self.window {
            let start = self.next_range;
            let end = match start.checked_add(self.range_size()) {
                Some(end) if end < self.file_len => end,
                _ => {
                    self.ranges_done = true;
                    u64::MAX
                },
            };
            self.entries.push_back(Entry {
                start,
                end,
                known: start == 0,
                derived: false,
                job: None,
                outcome: None,
            });
            self.next_range = end;
        }
    }

    /// Reclaims a batch buffer from the furthest completed non-head entry so the head entry can
    /// make progress when all other buffers are held by speculative entries or the consumer.
    fn reclaim_slot_for_head(&mut self) {
        for idx in (1..self.entries.len()).rev() {
            if let Some(outcome) = self.entries[idx].outcome.take() {
                self.free.push(outcome.slot);
                self.entries[idx].job = None;
                self.drop_continuations_after(idx);
                return;
            }
        }
    }

    fn initial_lookahead(&self) -> usize {
        let raw = ((self.avg_block_csize as usize) * 5) / 4;
        let aligned = raw.div_ceil(4096).saturating_mul(4096);
        aligned.clamp(4096, BGZF_MAX_BLOCK_SIZE)
    }

    /// Starts jobs for entries in order while batch buffers are free, keeping one spare buffer
    /// for the head entry.
    fn dispatch(&mut self) {
        if self.entries.front().is_some_and(|e| e.job.is_none())
            && self.free.is_empty()
            && self.created_slots == self.max_slots
        {
            self.reclaim_slot_for_head();
        }
        let lookahead = self.initial_lookahead();
        for i in 0..self.entries.len() {
            if self.entries[i].job.is_some() {
                continue;
            }
            let reserve = usize::from(i > 0);
            if self.available_slots() <= reserve {
                break;
            }
            let slot = self.take_slot();
            let id = self.next_id;
            self.next_id += 1;
            let range = self.range_size();
            let e = &mut self.entries[i];
            e.job = Some(id);
            let own_end = if e.end == u64::MAX {
                e.start.saturating_add(range)
            } else {
                e.end
            };
            let job = Job {
                id,
                slot,
                start: e.start,
                known: e.known,
                own_end,
                end: e.end,
                initial_lookahead: lookahead,
            };
            self.spawn(job);
        }
    }

    /// Queues `job`. The queue stays open while `self.job_rx` exists, so the job is run by a
    /// worker, a pool task, or the coordinator.
    fn spawn(&self, job: Job) {
        let Some(tx) = &self.job_tx else { return };
        let _ = tx.send(job);
        #[cfg(feature = "rayon")]
        if let Exec::Rayon(pool) = &self.exec {
            let shared = Arc::clone(&self.shared);
            let jobs = self.job_rx.clone();
            let done_tx = self.done_tx.clone();
            // There is one task per queued job; a task finds the queue empty only when the
            // coordinator ran a job itself.
            pool.spawn(move || {
                if let Ok(job) = jobs.try_recv() {
                    let outcome = with_scratch(|scratch| execute(&shared, job, scratch));
                    let _ = done_tx.send(outcome);
                }
            });
        }
    }

    /// Stores a job's result with its entry, and queues the continuation it asks for; results
    /// of superseded jobs only return their buffer.
    fn attach(&mut self, outcome: Outcome) {
        let Some(i) = self.entries.iter().position(|e| e.job == Some(outcome.id)) else {
            self.free.push(outcome.slot);
            return;
        };
        if let (Next::Continue(p), Some(_)) = (&outcome.next, outcome.claimed)
            && (i == 0 || self.entries.len() < self.window)
        {
            let end = self.entries[i].end;
            self.entries.insert(i + 1, Entry::continuation(*p, end));
        }
        self.entries[i].outcome = Some(outcome);
    }

    fn handle(&mut self, ev: Event) {
        match ev {
            Event::Done(o) => self.attach(o),
            Event::Slot(s) => self.free.push(s),
            Event::Closed => {},
        }
    }

    /// Takes every result and returned buffer available without blocking; returns whether
    /// there was any.
    fn poll(&mut self) -> bool {
        let mut any = false;
        while let Ok(o) = self.done_rx.try_recv() {
            self.attach(o);
            any = true;
        }
        while let Ok(s) = self.recycle_rx.try_recv() {
            self.free.push(s);
            any = true;
        }
        any
    }

    /// Runs the oldest queued job on this thread, if any; returns whether it ran one.
    fn run_queued(&mut self) -> bool {
        let Ok(job) = self.job_rx.try_recv() else {
            return false;
        };
        let scratch = self.scratch.get_or_insert_with(Scratch::new);
        let outcome = execute(&self.shared, job, scratch);
        self.attach(outcome);
        true
    }

    /// Blocks until a job result or a returned buffer arrives.
    ///
    /// Instead of blocking, the coordinator runs the oldest queued job when it is on a thread of
    /// the pool running the jobs, or when the workers leave a CPU free (`help`). The thread
    /// waiting for the head would otherwise sleep, so the reader keeps `workers + 1` threads
    /// busy only while the consumer has nothing else to do. On a pool thread, other pending pool
    /// tasks also run while waiting.
    fn wait(&mut self) {
        #[cfg(feature = "rayon")]
        if let Some(pool) = &self.help_pool
            && pool.current_thread_index().is_some()
        {
            loop {
                if self.run_queued() || self.poll() {
                    return;
                }
                if rayon::yield_now() != Some(rayon::Yield::Executed) {
                    let ev = crossbeam_channel::select! {
                        recv(self.done_rx) -> m => m.map_or(Event::Closed, Event::Done),
                        recv(self.recycle_rx) -> s => s.map_or(Event::Closed, Event::Slot),
                        default(std::time::Duration::from_micros(200)) => continue,
                    };
                    self.handle(ev);
                    return;
                }
            }
        }
        if self.help
            && (self.runners <= 2 || self.job_rx.len() > self.runners / 2)
            && self.run_queued()
        {
            return;
        }
        // When spare buffers exist or every queued entry already has a running job, only `done_rx`
        // can advance the head, avoiding the overhead of a two-channel `select!`.
        let ev = if self.free.len() > 1
            || self.created_slots < self.max_slots
            || self.entries.iter().all(|e| e.job.is_some())
        {
            self.done_rx.recv().map_or(Event::Closed, Event::Done)
        } else {
            crossbeam_channel::select! {
                recv(self.done_rx) -> m => m.map_or(Event::Closed, Event::Done),
                recv(self.recycle_rx) -> s => s.map_or(Event::Closed, Event::Slot),
            }
        };
        self.handle(ev);
    }

    /// Makes jobs that have not started yet return without reading.
    pub(super) fn abort(&self) {
        self.shared.aborted.store(true, Ordering::Relaxed);
    }

    /// Stops the jobs and joins the dedicated workers. Workers finish the job they are running;
    /// queued jobs return at once. Pool jobs still queued run later and only return their
    /// buffer.
    pub(super) fn stop(&mut self) {
        self.abort();
        self.job_tx.take();
        match &mut self.exec {
            Exec::Dedicated(handles) => {
                for h in handles.drain(..) {
                    let _ = h.join();
                }
            },
            #[cfg(feature = "rayon")]
            Exec::Rayon(_) => {},
        }
        self.entries.clear();
        self.free.clear();
        while self.done_rx.try_recv().is_ok() {}
        while self.recycle_rx.try_recv().is_ok() {}
    }

    /// Returns the caller's reader, at the position it had when the reader was built.
    ///
    /// On Windows the jobs' reads move the position of the caller's file; it is restored after
    /// the last read. Seeking a regular file to an offset it was at does not fail in practice;
    /// if it does, the position is left unspecified, as for streaming reads.
    pub(super) fn take_inner(&mut self) -> R
    where
        R: 'static,
    {
        #[cfg_attr(not(windows), allow(unused_mut))]
        let mut inner = self.inner.take().expect("inner reader taken once");
        #[cfg(windows)]
        {
            self.shared.source.close();
            if let Some(file) = (&mut inner as &mut dyn Any).downcast_mut::<File>() {
                let _ = file.seek(io::SeekFrom::Start(self.shared.base));
            }
        }
        inner
    }
}

impl Entry {
    fn continuation(start: u64, end: u64) -> Self {
        Self {
            start,
            end,
            known: true,
            derived: true,
            job: None,
            outcome: None,
        }
    }
}
