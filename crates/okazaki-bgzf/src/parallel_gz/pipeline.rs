//! Coordinating pipeline: plans chunks, dispatches speculative decoding and delivery to the
//! pool, confirms chunks in stream order, and verifies member trailers.

use std::collections::BTreeMap;
use std::fs::File;
use std::io;
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex, mpsc};
use std::time::Instant;

use super::chunk::{
    BufPool, ByteBufPool, ChunkInput, Decoded, DecodedData, End, Pos, Speculation, Stop,
    decode_direct_u8, read_at, speculate,
};
use super::deliver::{Delivered, MemberCheck, deliver, deliver_reinflated, window_after};
use super::stats::{self, ParallelGzStats};
use super::sync::SyncCell;
use super::{DeliveryMode, ParallelGzConfig, ParallelGzSink, WINDOW_SIZE, parse_gzip_header};

/// Compressed bytes of the first chunks if the compression ratio could not be sampled.
const INITIAL_CHUNK_COMPRESSED: u64 = 2 << 20;

/// Target uncompressed output of Chunk 0 so the first bytes become available quickly while
/// workers speculate on later chunks in parallel.
const CHUNK0_OUTPUT_BYTES: usize = 1 << 20;

/// Compressed bytes of Chunk 0 when the compression ratio could not be sampled.
const INITIAL_CHUNK0_COMPRESSED: u64 = 256 << 10;

/// Smallest pool decoded in parallel.
const MIN_THREADS: usize = 2;

/// Minimum compressed bytes per chunk accepted from a configuration.
const MIN_CHUNK_FLOOR: usize = 4 << 10;

/// One planned chunk: the compressed byte offset its decoder runs up to. Its sync point is
/// searched from the end of the previous plan.
struct Plan {
    to_byte: u64,
}

/// A confirmed chunk ready for delivery: the window before it, how many of the window's bytes
/// belong to the current member, and the `BFINAL` bit of the block it starts in, if known.
struct Confirmed {
    d: Decoded,
    window: Box<[u8; WINDOW_SIZE]>,
    valid: usize,
    start_bfinal: Option<bool>,
}

/// Messages from workers to the coordinating thread.
enum Msg<S> {
    Speculated(usize, Speculation),
    Delivered(usize, io::Result<Delivered<S>>),
    Panicked(Box<dyn std::any::Any + Send>),
}

/// Runs `f`, turning a panic into a [`Msg::Panicked`] for the coordinating thread.
fn guarded<S>(tx: &mpsc::Sender<Msg<S>>, f: impl FnOnce() -> Msg<S>) {
    let msg = match std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)) {
        Ok(m) => m,
        Err(payload) => Msg::Panicked(payload),
    };
    let _ = tx.send(msg);
}

/// Coordinator state of one decode.
struct Pipeline<'a, S, K> {
    file: &'a File,
    file_len: u64,
    sink: &'a K,
    abort: &'a AtomicBool,
    bufs: &'a BufPool,
    byte_bufs: &'a ByteBufPool,
    /// End of the stream decoded so far, in stream order.
    prev_end: End,
    /// The 32 KiB before `prev_end` and how many of its bytes belong to the current member.
    window: Box<[u8; WINDOW_SIZE]>,
    valid: usize,
    /// Chunks handed to workers for delivery, and chunks whose delivery has been collected.
    issued: usize,
    collected: usize,
    /// Chunks held back until the first speculative chunk is confirmed (see `commit`).
    held: Vec<Confirmed>,
    committed: bool,
    stats: Option<&'a ParallelGzStats>,
    t_run: Instant,
    _state: std::marker::PhantomData<fn() -> S>,
}

impl<'a, S: Send, K: ParallelGzSink<S>> Pipeline<'a, S, K> {
    /// Appends `d`, which starts at `prev_end`, to the stream and schedules its delivery.
    fn push<'s>(&mut self, scope: &rayon::Scope<'s>, tx: &mpsc::Sender<Msg<S>>, d: Decoded)
    where
        'a: 's,
        S: 's,
    {
        let (next, valid) = window_after(&d, &self.window, self.valid);
        let window = std::mem::replace(&mut self.window, next);
        let before = self.valid;
        self.valid = valid;
        let start_bfinal = match self.prev_end {
            End::At { bfinal, .. } => bfinal,
            End::FileEnd => None,
        };
        // A chunk that started inside a fixed-Huffman block and ends in the same block has not
        // seen its header; the `BFINAL` bit carries over from the confirmed stream.
        self.prev_end = match (d.end, self.prev_end) {
            (
                End::At {
                    pos: pos @ Pos::InFixed(_),
                    bfinal: None,
                },
                End::At { bfinal, .. },
            ) => End::At { pos, bfinal },
            (end, _) => end,
        };
        if d.is_empty() {
            d.recycle(self.bufs, self.byte_bufs);
            return;
        }
        let c = Confirmed {
            d,
            window,
            valid: before,
            start_bfinal,
        };
        if self.committed {
            self.spawn_delivery(scope, tx, c);
        } else {
            self.held.push(c);
        }
    }

    /// Starts delivering held chunks; output reaches the sink from this point on.
    fn commit<'s>(&mut self, scope: &rayon::Scope<'s>, tx: &mpsc::Sender<Msg<S>>)
    where
        'a: 's,
        S: 's,
    {
        self.committed = true;
        for c in std::mem::take(&mut self.held) {
            self.spawn_delivery(scope, tx, c);
        }
    }

    fn spawn_delivery<'s>(
        &mut self,
        scope: &rayon::Scope<'s>,
        tx: &mpsc::Sender<Msg<S>>,
        c: Confirmed,
    ) where
        'a: 's,
        S: 's,
    {
        let seq = self.issued;
        self.issued += 1;
        let (sink, abort, bufs, byte_bufs, tx) =
            (self.sink, self.abort, self.bufs, self.byte_bufs, tx.clone());
        let (file, file_len) = (self.file, self.file_len);
        let (stats, t_run, t_spawn) = (self.stats, self.t_run, stats::start(self.stats));
        scope.spawn(move |_| {
            if let Some(s) = stats {
                stats::add_time(stats, t_spawn, |s| &s.deliver_queue_ns);
                stats::add(&s.deliver_jobs, 1);
            }
            guarded(&tx, || {
                let Confirmed {
                    d,
                    window,
                    valid,
                    start_bfinal,
                } = c;
                let r = if d.is_reinflate() {
                    deliver_reinflated(
                        sink,
                        seq,
                        &d,
                        start_bfinal,
                        &window,
                        valid,
                        file,
                        file_len,
                        abort,
                        stats,
                    )
                } else {
                    deliver(sink, seq, &d, &window, valid, abort, stats)
                };
                d.recycle(bufs, byte_bufs);
                if let Some(s) = stats {
                    let _ = s.t_first_delivered_ns.compare_exchange(
                        0,
                        stats::ns_since(t_run),
                        Ordering::Relaxed,
                        Ordering::Relaxed,
                    );
                }
                Msg::Delivered(seq, r)
            });
        });
    }

    /// Compressed and decompressed bytes of a direct-`u8` decode of about `compressed` bytes from
    /// the first block at `header_len`, or `None` if that decode fails.
    fn sample_ratio(&self, header_len: u64, compressed: u64, cap: usize) -> Option<(u64, u64)> {
        let start = Pos::Block(header_len << 3);
        let stop = Stop::AtOrAfter(header_len.saturating_add(compressed).saturating_mul(8));
        let mut input = ChunkInput::new(self.file, self.file_len, header_len);
        let d = decode_direct_u8(
            &mut input,
            start,
            None,
            true,
            None,
            stop,
            cap,
            0,
            self.abort,
            self.byte_bufs,
            &mut None,
            None,
        )
        .ok()?;
        let end = match d.end {
            End::At { pos, .. } => pos.bit() >> 3,
            End::FileEnd => self.file_len,
        };
        let sample = (end.saturating_sub(header_len), d.len() as u64);
        d.recycle(self.bufs, self.byte_bufs);
        Some(sample)
    }

    /// Decodes sequentially from `prev_end` directly into `u8` with the known history until `stop`.
    fn decode_from_prev_end(
        &self,
        stop: Stop<'_>,
        cap: usize,
        runs: fn(&ParallelGzStats) -> &std::sync::atomic::AtomicU64,
        symbols: fn(&ParallelGzStats) -> &std::sync::atomic::AtomicU64,
        ns: fn(&ParallelGzStats) -> &std::sync::atomic::AtomicU64,
    ) -> io::Result<Decoded> {
        let End::At { pos, bfinal } = self.prev_end else {
            return Err(io::Error::other(
                "parallel gzip decode continued past the stream end",
            ));
        };
        let t0 = stats::start(self.stats);
        let mut input = ChunkInput::new(self.file, self.file_len, pos.bit() >> 3);
        let r = decode_direct_u8(
            &mut input,
            pos,
            bfinal,
            false,
            Some((&self.window, self.valid)),
            stop,
            cap,
            0,
            self.abort,
            self.byte_bufs,
            &mut None,
            self.stats,
        );
        if let Some(s) = self.stats {
            stats::add_time(self.stats, t0, ns);
            stats::add(runs(s), 1);
            if let Ok(d) = &r {
                stats::add(symbols(s), d.len() as u64);
            }
        }
        r
    }
}

/// Implements [`super::decompress_file_parallel_streaming_with_config`].
pub(super) fn run<S, Sink, SeamFn>(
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
    let file = File::open(path)?;
    run_file(&file, pool, config, sink, |_| {}, on_seams)
}

/// Selects `Redecode` (`true`) vs `Resolve` (`false`) once per file from `mode`, thread count,
/// sampled compression ratio, and `threshold`.
#[allow(clippy::cast_precision_loss)]
pub(super) fn select_redecode(
    mode: DeliveryMode,
    threads: usize,
    ratio_in: u64,
    ratio_out: u64,
    threshold: f64,
) -> bool {
    match mode {
        DeliveryMode::Resolve => false,
        DeliveryMode::Redecode => true,
        DeliveryMode::Auto => {
            if ratio_in == 0 || ratio_out == 0 {
                false
            } else {
                let sample_ratio = ratio_out as f64 / ratio_in as f64;
                (threads as f64) * sample_ratio >= threshold
            }
        },
    }
}

/// Computes pipeline concurrency and chunk-size limits from `config`, worker count `threads`,
/// and whether speculative chunks use sliding re-decode (`sliding`).
///
/// Returns `(max_active, max_mem_chunks, max_delivered, chunk_output, tail_cap)`.
pub(super) fn pipeline_limits(
    config: &ParallelGzConfig,
    threads: usize,
    sliding: bool,
) -> (usize, usize, usize, usize, usize) {
    let (max_active, mem_target) = if config.chunks_in_flight > 0 {
        let cap = config.chunks_in_flight.max(2);
        (cap, cap)
    } else {
        let active = threads.saturating_add((threads / 4).max(4));
        (active, active.saturating_add(active / 2))
    };
    let mem_target_x2 = mem_target.saturating_mul(2);
    let reorder_cap = threads.saturating_mul(3).saturating_add(8);
    // Output per chunk such that what memory-holding chunks keep fits the memory budget. Chunks
    // in resolve mode keep 2 bytes per symbol. Chunks in redecode mode keep only their last
    // symbols in a small sliding buffer, but each holds its decompressed output (1 byte per byte)
    // from delivery until it is collected, and every memory-holding chunk may do so.
    let chunk_output = if sliding {
        let out_target = if config.chunks_in_flight > 0 {
            max_active
        } else {
            reorder_cap
        };
        config
            .chunk_output_bytes
            .min(config.symbol_memory_bytes / out_target)
            .max(1 << 20)
    } else {
        config
            .chunk_output_bytes
            .min(config.symbol_memory_bytes / mem_target_x2)
            .max(1 << 20)
    };
    let max_mem_chunks = if config.chunks_in_flight > 0 {
        max_active
    } else if sliding {
        reorder_cap
    } else {
        let budget_chunks = config.symbol_memory_bytes / chunk_output.saturating_mul(2);
        budget_chunks.min(reorder_cap).max(2)
    };
    let max_delivered = if config.chunks_in_flight > 0 {
        max_active
    } else {
        max_mem_chunks.max(max_active).saturating_mul(2)
    };
    // Symbols per sequentially decoded piece (tail or gap-fill), bounded by the memory budget and
    // symbol cap with a 64 KiB floor so tiny marker caps still make bounded-overhead progress.
    let tail_cap = config
        .max_marker_symbols
        .max(64 << 10)
        .min((config.symbol_memory_bytes / mem_target_x2).max(1 << 20));
    (
        max_active,
        max_mem_chunks,
        max_delivered,
        chunk_output,
        tail_cap,
    )
}

/// Rounds a symbol buffer reservation up to a coarse step so recycled buffers match across minor
/// compression-ratio changes without reallocating.
fn quantize_reserve(reserve: usize, max_reserve: usize) -> usize {
    if reserve == 0 {
        return 0;
    }
    let step = if reserve >= (4 << 20) {
        4 << 20
    } else if reserve >= (1 << 20) {
        1 << 20
    } else {
        256 << 10
    };
    let rounded = reserve.div_ceil(step).saturating_mul(step);
    rounded.min(max_reserve)
}

/// Runs the parallel pipeline on an already-opened [`File`], declining non-regular files early.
///
/// `on_chunk_output` receives the decompressed bytes each chunk aims for, once the delivery mode
/// is decided and before any chunk reaches `sink`.
pub(super) fn run_file<S, Sink, SeamFn>(
    file: &File,
    pool: &rayon::ThreadPool,
    config: &ParallelGzConfig,
    sink: &Sink,
    on_chunk_output: impl FnOnce(usize),
    mut on_seams: SeamFn,
) -> io::Result<bool>
where
    S: Send + Sync,
    Sink: ParallelGzSink<S>,
    SeamFn: FnMut(Vec<S>, bool) -> io::Result<()>,
{
    let meta = file.metadata()?;
    if !meta.is_file() {
        return Ok(false);
    }
    // After the metadata check: `Instant::now` panics on targets without a clock, which have no
    // files either.
    let t_run = Instant::now();
    let file_len = meta.len();
    let threads = pool.current_num_threads().max(1);

    // Smallest possible gzip member: 10-byte header + 2-byte empty DEFLATE + 8-byte trailer.
    if threads < MIN_THREADS || file_len < config.min_parallel_bytes.max(20) {
        return Ok(false);
    }
    let mut head = vec![0u8; (64usize << 10).min(file_len as usize)];
    read_at(file, &mut head, 0)?;
    let header_len = match parse_gzip_header(&head) {
        Ok(h) => h as u64,
        Err(e) if e.kind() == io::ErrorKind::UnexpectedEof && (head.len() as u64) < file_len => {
            return Ok(false);
        },
        Err(e) => return Err(e),
    };

    let max_chunk = (config.chunk_compressed_bytes.max(MIN_CHUNK_FLOOR)) as u64;
    let min_chunk = (config.min_chunk_bytes.max(MIN_CHUNK_FLOOR) as u64).min(max_chunk);
    let cap = config.max_marker_symbols;
    let max_reserve = cap.saturating_add(128 << 10);
    let in_pool = pool.current_thread_index().is_some();
    let stats_arc = config.stats.clone();
    let stats = stats_arc.as_deref();
    if let Some(s) = stats {
        for t in [
            &s.t_first_confirm_ns,
            &s.t_first_delivered_ns,
            &s.t_last_spec_ns,
            &s.t_planning_done_ns,
        ] {
            t.store(0, Ordering::Relaxed);
        }
    }

    let abort = AtomicBool::new(false);
    let stop_speculation = AtomicBool::new(false);
    let bufs: BufPool = Mutex::new(Vec::new());
    let byte_bufs: ByteBufPool = Mutex::new(Vec::new());
    let panic_payload: Mutex<Option<Box<dyn std::any::Any + Send>>> = Mutex::new(None);
    let (tx, rx) = mpsc::channel::<Msg<S>>();

    let mut p = Pipeline {
        file,
        file_len,
        sink,
        abort: &abort,
        bufs: &bufs,
        byte_bufs: &byte_bufs,
        prev_end: End::At {
            pos: Pos::Block(header_len << 3),
            bfinal: None,
        },
        window: Box::new([0u8; WINDOW_SIZE]),
        valid: 0,
        issued: 0,
        collected: 0,
        held: Vec::new(),
        committed: false,
        stats,
        t_run,
        _state: std::marker::PhantomData,
    };

    // Sample the compression ratio once from the stream start to size initial chunks and make
    // a one-shot static Resolve/Redecode decision for `DeliveryMode::Auto`.
    let sample_cap = config
        .chunk_output_bytes
        .max(1 << 20)
        .min(config.max_marker_symbols.max(64 << 10));
    let (mut ratio_in, mut ratio_out) = if config.ratio_sample_bytes > 0 {
        p.sample_ratio(header_len, config.ratio_sample_bytes, sample_cap)
    } else {
        None
    }
    .unwrap_or((0, 0));
    // Speculative chunks keep only their last symbols when delivery decodes them again.
    let sliding = select_redecode(
        config.delivery_mode,
        threads,
        ratio_in,
        ratio_out,
        config.redecode_threshold,
    );
    let (max_active, max_mem_chunks, max_delivered, chunk_output, tail_cap) =
        pipeline_limits(config, threads, sliding);
    on_chunk_output(chunk_output);

    struct AbortOnDrop<'a> {
        abort: &'a AtomicBool,
        stop_speculation: &'a AtomicBool,
        armed: bool,
    }

    impl Drop for AbortOnDrop<'_> {
        fn drop(&mut self) {
            if self.armed {
                self.abort.store(true, Ordering::Relaxed);
                self.stop_speculation.store(true, Ordering::Relaxed);
            }
        }
    }

    let result = pool.in_place_scope(|scope| -> io::Result<bool> {
        let mut guard = AbortOnDrop {
            abort: &abort,
            stop_speculation: &stop_speculation,
            armed: true,
        };
        let r = (|| -> io::Result<bool> {
            let (stop_speculation, bufs, byte_bufs) = (&stop_speculation, &bufs, &byte_bufs);
            let stats_arc = &stats_arc;
            let mut plans: Vec<Plan> = Vec::new();
            let mut next_from = header_len;
            let mut next_cell: Option<Arc<SyncCell>> = None;
            let mut planning_done = false;
            let mut speculated: BTreeMap<usize, Speculation> = BTreeMap::new();
            let mut delivered: BTreeMap<usize, io::Result<Delivered<S>>> = BTreeMap::new();
            let mut next_plan = 0usize;
            let mut member = MemberCheck::default();
            let mut stream_done = false;
            #[cfg(test)]
            let forced: Option<Vec<u64>> = config.split_points.as_ref().map(|points| {
                let mut kept: Vec<u64> = Vec::new();
                for &b in points {
                    let last = kept.last().copied().unwrap_or(header_len << 3);
                    if b > last + 512 && b + 512 < file_len << 3 {
                        kept.push(b);
                    }
                }
                kept
            });

            // Dispatch gate: keeps workers fed while bounding active jobs, memory-holding chunks
            // (unconfirmed speculations, active deliveries, held chunks), and reordered deliveries.
            // In resolve mode, delivered chunks have recycled their symbol buffers and do not count
            // as memory-holding; in redecode mode the memory is the delivered output, so they do.
            let can_dispatch = |plans_len: usize,
                                next_plan: usize,
                                speculated_len: usize,
                                issued: usize,
                                collected: usize,
                                delivered_len: usize,
                                held_len: usize|
             -> bool {
                let spec_unconfirmed = plans_len - next_plan;
                let spec_active = spec_unconfirmed - speculated_len;
                let deliver_active = (issued - collected) - delivered_len;
                let active_jobs = spec_active + deliver_active;
                let mem_holding = spec_unconfirmed
                    + deliver_active
                    + held_len
                    + if sliding { delivered_len } else { 0 };
                active_jobs < max_active
                    && mem_holding < max_mem_chunks
                    && delivered_len < max_delivered
            };

            loop {
                // Plan and dispatch chunks while the pipeline has room.
                while !planning_done
                    && !stream_done
                    && can_dispatch(
                        plans.len(),
                        next_plan,
                        speculated.len(),
                        p.issued,
                        p.collected,
                        delivered.len(),
                        p.held.len(),
                    )
                {
                    let i = plans.len();
                    let from_byte = next_from;
                    let ratio_known = ratio_in > 0 && ratio_out > 0;
                    let target_out = if i == 0 {
                        chunk_output.min(CHUNK0_OUTPUT_BYTES)
                    } else {
                        chunk_output
                    };
                    let size = if ratio_known {
                        let ratio = ratio_out as f64 / ratio_in as f64;
                        ((target_out as f64 / ratio) as u64).clamp(min_chunk, max_chunk)
                    } else if i == 0 {
                        INITIAL_CHUNK0_COMPRESSED.clamp(min_chunk, max_chunk)
                    } else {
                        INITIAL_CHUNK_COMPRESSED.clamp(min_chunk, max_chunk)
                    };
                    // Near the end of the file, chunks shrink to an even share of the bytes not
                    // yet planned, so that the last chunks finish at about the same time.
                    let share = match config.tail_chunks_per_thread {
                        0 => u64::MAX,
                        k => (file_len - from_byte) / k.saturating_mul(threads as u64),
                    };
                    let size = size.min(share).max(min_chunk);
                    if let Some(s) = stats {
                        stats::add(&s.chunks_planned, 1);
                        stats::add(&s.chunks_initial, u64::from(!ratio_known));
                    }
                    let mut to_byte = from_byte.saturating_add(size);
                    #[cfg(test)]
                    if let Some(f) = &forced {
                        to_byte = f.get(i).map_or(file_len, |&b| b >> 3);
                    }
                    if to_byte.saturating_add(min_chunk) >= file_len {
                        to_byte = file_len;
                        planning_done = true;
                        if let Some(s) = stats {
                            s.t_planning_done_ns
                                .store(stats::ns_since(t_run), Ordering::Relaxed);
                        }
                    }
                    next_from = to_byte;
                    plans.push(Plan { to_byte });
                    // Symbol buffer for the expected output plus the decoder's slack, quantized to
                    // coarse steps so pooled buffers are reused without reallocating on small
                    // compression-ratio drift.
                    let reserve = if ratio_known {
                        let expected =
                            (to_byte - from_byte) as f64 * ratio_out as f64 / ratio_in as f64;
                        let raw = ((expected * 1.125) as usize)
                            .saturating_add(128 << 10)
                            .min(max_reserve);
                        quantize_reserve(raw, max_reserve)
                    } else {
                        0
                    };
                    let own = next_cell
                        .take()
                        .unwrap_or_else(|| Arc::new(SyncCell::new(from_byte, stats_arc.clone())));
                    let successor = (!planning_done).then(|| {
                        let cell = SyncCell::new(to_byte, stats_arc.clone());
                        #[cfg(test)]
                        if let Some(f) = &forced {
                            let _ = cell.cell.set(f.get(i).copied().map(Pos::Block));
                        }
                        Arc::new(cell)
                    });
                    next_cell.clone_from(&successor);
                    let known = (i == 0).then_some(header_len << 3);
                    let tx = tx.clone();
                    let t_spawn = stats::start(stats);
                    scope.spawn(move |_| {
                        stats::add_time(stats, t_spawn, |s| &s.spec_queue_ns);
                        let t0 = stats::start(stats);
                        guarded(&tx, || {
                            let s = speculate(
                                file,
                                file_len,
                                from_byte,
                                known,
                                &own,
                                successor.as_deref(),
                                to_byte,
                                cap,
                                reserve,
                                sliding,
                                stop_speculation,
                                bufs,
                                byte_bufs,
                                stats,
                            );
                            if let Some(st) = stats {
                                stats::add_time(stats, t0, |s| &s.spec_ns);
                                st.t_last_spec_ns
                                    .fetch_max(stats::ns_since(t_run), Ordering::Relaxed);
                                match &s {
                                    Speculation::Decoded(d) => {
                                        stats::add(&st.spec_decoded, 1);
                                        stats::add(&st.spec_symbols, d.len() as u64);
                                        match &d.data {
                                            DecodedData::Direct { .. } => {
                                                stats::add(&st.marker_free_symbols, d.len() as u64);
                                            },
                                            DecodedData::Palette(pb) => {
                                                stats::add(
                                                    &st.marker_free_symbols,
                                                    pb.marker_free_symbols() as u64,
                                                );
                                            },
                                            DecodedData::Sliding { .. } => {},
                                        }
                                    },
                                    Speculation::Failed { .. } => stats::add(&st.spec_failed, 1),
                                    Speculation::NoStart => stats::add(&st.spec_no_start, 1),
                                }
                            }
                            Msg::Speculated(i, s)
                        });
                    });
                }

                // Confirm chunks in stream order.
                let mut gap_blocked = false;
                'confirm: while !stream_done && let Some(mut spec) = speculated.remove(&next_plan) {
                    let to_byte = plans[next_plan].to_byte;
                    let mut from_worker = true;
                    while let End::At {
                        pos: pe,
                        bfinal: pe_bfinal,
                    } = p.prev_end
                    {
                        let start = spec.start();
                        // A chunk that started inside a fixed-Huffman block may have guessed
                        // that block's `BFINAL` bit; a wrong guess invalidates what follows.
                        let guess_holds = match &spec {
                            Speculation::Decoded(d) => d
                                .assumed_bfinal
                                .zip(pe_bfinal)
                                .is_none_or(|(guess, actual)| guess == actual),
                            Speculation::Failed { guessed, .. } => !guessed,
                            Speculation::NoStart => true,
                        };
                        let confirmed = start == Some(pe) && guess_holds;
                        if next_plan > 0 && !p.committed {
                            if start.is_none()
                                || (!confirmed && matches!(start, Some(Pos::InFixed(_))))
                            {
                                // No usable split point near the start of the file, and no
                                // output has reached the sink yet: let the caller decode
                                // sequentially.
                                return Ok(false);
                            }
                            p.commit(scope, &tx);
                        }
                        if confirmed {
                            if let Some(s) = stats
                                && from_worker
                            {
                                stats::add(&s.chunks_confirmed, 1);
                                if let Speculation::Decoded(d) = &spec {
                                    stats::add(&s.confirmed_symbols, d.len() as u64);
                                }
                                if next_plan == 0 {
                                    s.t_first_confirm_ns
                                        .store(stats::ns_since(t_run), Ordering::Relaxed);
                                }
                            }
                            break;
                        }
                        // Each sequentially decoded piece is delivered on its own. Like the tail,
                        // pieces wait until the deliveries in flight leave room, so that memory
                        // stays bounded on run-heavy data where every chunk reaches the symbol
                        // cap; the chunk is confirmed again once deliveries have been collected.
                        if !can_dispatch(
                            next_plan,
                            next_plan,
                            0,
                            p.issued,
                            p.collected,
                            delivered.len(),
                            p.held.len(),
                        ) {
                            speculated.insert(next_plan, spec);
                            gap_blocked = true;
                            break 'confirm;
                        }
                        if let Some(s) = stats
                            && from_worker
                        {
                            stats::add(&s.spec_rejected, 1);
                        }
                        // The chunk does not start where the stream is: decode the gap up to
                        // its sync point, or its whole range if that point is not ahead.
                        let stop = match start {
                            Some(s) if s.bit() > pe.bit() => Stop::Exact(s.bit()),
                            _ => Stop::AtOrAfter(to_byte << 3),
                        };
                        let r = p.decode_from_prev_end(
                            stop,
                            tail_cap,
                            |s| &s.redecode_runs,
                            |s| &s.redecode_symbols,
                            |s| &s.redecode_ns,
                        )?;
                        let fills_gap = matches!(stop, Stop::Exact(_))
                            && matches!(r.end, End::At { pos, .. } if Some(pos) == start);
                        let partial_gap = matches!(
                            (stop, r.end),
                            (Stop::Exact(target), End::At { pos, .. })
                                if pos.bit() < target && pos.bit() > pe.bit()
                        );
                        if fills_gap || partial_gap || r.end == End::FileEnd {
                            p.push(scope, &tx, r);
                            continue;
                        }
                        if let Speculation::Decoded(old) =
                            std::mem::replace(&mut spec, Speculation::Decoded(r))
                        {
                            old.recycle(p.bufs, p.byte_bufs);
                        }
                        from_worker = false;
                    }
                    if p.prev_end == End::FileEnd {
                        if let Speculation::Decoded(old) = spec {
                            old.recycle(p.bufs, p.byte_bufs);
                        }
                        stream_done = true;
                        break;
                    }
                    let d = match spec {
                        Speculation::Decoded(d) => d,
                        Speculation::Failed { error, .. } => return Err(error),
                        Speculation::NoStart => unreachable!("a chunk without start never matches"),
                    };
                    if let End::At { pos, .. } = d.end {
                        ratio_in += (pos.bit() - d.start.bit()) >> 3;
                        ratio_out += d.len() as u64;
                    }
                    p.push(scope, &tx, d);
                    next_plan += 1;
                    if p.prev_end == End::FileEnd {
                        stream_done = true;
                    }
                }

                // The last chunk ends at the end of the stream unless the symbol cap ended it
                // early; the rest is decoded sequentially, one capped piece per pass while
                // deliveries in flight leave room, so that memory stays bounded.
                let tail = !stream_done && planning_done && next_plan == plans.len();
                if tail {
                    // Chunk 0 is confirmed, so output may reach the sink from here on.
                    if !p.committed {
                        p.commit(scope, &tx);
                    }
                    if can_dispatch(
                        plans.len(),
                        next_plan,
                        speculated.len(),
                        p.issued,
                        p.collected,
                        delivered.len(),
                        p.held.len(),
                    ) {
                        let r = p.decode_from_prev_end(
                            Stop::AtOrAfter(u64::MAX),
                            tail_cap,
                            |s| &s.tail_runs,
                            |s| &s.tail_symbols,
                            |s| &s.tail_ns,
                        )?;
                        p.push(scope, &tx, r);
                        if p.prev_end == End::FileEnd {
                            stream_done = true;
                        }
                    }
                }
                if stream_done {
                    stop_speculation.store(true, Ordering::Relaxed);
                    if !p.committed {
                        p.commit(scope, &tx);
                    }
                }

                // Hand delivered chunks to the caller in stream order.
                while let Some(r) = delivered.remove(&p.collected) {
                    let r = r?;
                    for seg in &r.segments {
                        member.add(seg.crc, seg.len);
                        if let Some(t) = seg.end {
                            member.finish(t)?;
                        }
                    }
                    p.collected += 1;
                    let last = stream_done && p.collected == p.issued;
                    if last && member.len != 0 {
                        return Err(io::Error::new(
                            io::ErrorKind::UnexpectedEof,
                            "gzip stream ended without a member trailer",
                        ));
                    }
                    let t0 = stats::start(stats);
                    on_seams(vec![r.state], last)?;
                    stats::add_time(stats, t0, |s| &s.on_seams_ns);
                }
                if stream_done && p.collected == p.issued {
                    if p.issued == 0 {
                        on_seams(Vec::new(), true)?;
                    }
                    return Ok(true);
                }

                // A gap fill that waited for room among the deliveries resumes once collecting
                // them has made room; deliveries collected above may have been all that was in
                // flight, so waiting for a message could then block for ever.
                let resume_gap = gap_blocked
                    && can_dispatch(
                        next_plan,
                        next_plan,
                        0,
                        p.issued,
                        p.collected,
                        delivered.len(),
                        p.held.len(),
                    );
                let room = can_dispatch(
                    plans.len(),
                    next_plan,
                    speculated.len(),
                    p.issued,
                    p.collected,
                    delivered.len(),
                    p.held.len(),
                );
                if resume_gap || (room && !stream_done && (!planning_done || tail)) {
                    continue;
                }
                let t_wait = stats::start(stats);
                let msg = if in_pool {
                    // The coordinating thread is a worker of `pool`: run pending jobs while
                    // waiting, so that a small pool cannot deadlock.
                    loop {
                        match rx.try_recv() {
                            Ok(m) => break m,
                            Err(mpsc::TryRecvError::Empty) => {
                                if pool.yield_now() != Some(rayon::Yield::Executed) {
                                    // No pending job: wait briefly for a message instead of
                                    // spinning.
                                    if let Ok(m) =
                                        rx.recv_timeout(std::time::Duration::from_micros(200))
                                    {
                                        break m;
                                    }
                                }
                            },
                            Err(mpsc::TryRecvError::Disconnected) => unreachable!(),
                        }
                    }
                } else {
                    rx.recv().expect("the coordinator holds a sender")
                };
                if let (Some(s), Some(t_wait)) = (stats, t_wait) {
                    // Time-weighted occupancy of the in-flight window while waiting.
                    let ns = stats::ns_since(t_wait);
                    let spec_done = speculated.len() as u64;
                    let spec_running = (plans.len() - next_plan) as u64 - spec_done;
                    let delivered_waiting = delivered.len() as u64;
                    let delivering = (p.issued - p.collected) as u64 - delivered_waiting;
                    stats::add(&s.coord_wait_ns, ns);
                    if !room {
                        stats::add(&s.coord_full_wait_ns, ns);
                    }
                    stats::add(&s.occ_spec_running, ns * spec_running);
                    stats::add(&s.occ_spec_done, ns * spec_done);
                    stats::add(&s.occ_held, ns * p.held.len() as u64);
                    stats::add(&s.occ_delivering, ns * delivering);
                    stats::add(&s.occ_delivered, ns * delivered_waiting);
                    stats::add(&s.coord_msgs, 1);
                    if matches!(msg, Msg::Speculated(i, _) if i > next_plan) {
                        stats::add(&s.hol_chunks, 1);
                    }
                }
                match msg {
                    Msg::Speculated(i, s) => {
                        speculated.insert(i, s);
                    },
                    Msg::Delivered(i, r) => {
                        delivered.insert(i, r);
                    },
                    Msg::Panicked(payload) => {
                        if let Ok(mut slot) = panic_payload.lock() {
                            slot.get_or_insert(payload);
                        }
                        return Err(io::Error::other("parallel gzip worker panicked"));
                    },
                }
            }
        })();
        if matches!(r, Ok(true)) {
            guard.armed = false;
        }
        drop(guard);
        r
    });
    if let Some(payload) = panic_payload.into_inner().ok().flatten() {
        std::panic::resume_unwind(payload);
    }
    if let Some(s) = stats {
        stats::finish_run(s, threads, t_run.elapsed());
    }
    result
}
