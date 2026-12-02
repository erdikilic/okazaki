//! Pipeline counters for profiling: chunk outcomes, sequential decoding on the coordinating
//! thread, and where workers and the coordinating thread spend their time.
//!
//! Counters are collected only when a [`ParallelGzStats`] is attached to the configuration
//! (see `ParallelGzConfig::set_stats`); without one, no clock is read and no counter is touched.

use std::fmt::Write as _;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Duration, Instant};

/// Counters of one or more parallel gzip decodes. Times are in nanoseconds; `t_*` fields are
/// offsets from the start of the most recent decode.
#[doc(hidden)]
#[derive(Debug, Default)]
pub struct ParallelGzStats {
    /// Decodes run with these counters attached.
    pub runs: AtomicU64,
    /// Pool threads of the most recent decode.
    pub threads: AtomicU64,
    /// Wall time of all decodes.
    pub wall_ns: AtomicU64,
    /// Chunks planned.
    pub chunks_planned: AtomicU64,
    /// Chunks planned before the compression ratio was known.
    pub chunks_initial: AtomicU64,
    /// Speculative chunks accepted by the confirmation step.
    pub chunks_confirmed: AtomicU64,
    /// Symbols of the accepted speculative chunks.
    pub confirmed_symbols: AtomicU64,
    /// Speculative decodes that ended without error.
    pub spec_decoded: AtomicU64,
    /// Speculative decodes that ended with an error.
    pub spec_failed: AtomicU64,
    /// Chunks for which no sync point was found.
    pub spec_no_start: AtomicU64,
    /// Speculative chunks whose start did not match the confirmed stream, or whose `BFINAL`
    /// guess was wrong.
    pub spec_rejected: AtomicU64,
    /// Sequential decodes on the coordinating thread that fill gaps or replace rejected chunks.
    pub redecode_runs: AtomicU64,
    /// Symbols of those sequential decodes.
    pub redecode_symbols: AtomicU64,
    /// Time of those sequential decodes.
    pub redecode_ns: AtomicU64,
    /// Sequential decodes of the stream tail after the last planned chunk.
    pub tail_runs: AtomicU64,
    /// Symbols of the tail decodes.
    pub tail_symbols: AtomicU64,
    /// Time of the tail decodes.
    pub tail_ns: AtomicU64,
    /// Worker time in speculative decoding, sync-point search included.
    pub spec_ns: AtomicU64,
    /// Symbols produced by speculative decoding.
    pub spec_symbols: AtomicU64,
    /// Worker time searching sync points.
    pub sync_find_ns: AtomicU64,
    /// Worker time blocked on a sync-point search running on another thread.
    pub sync_wait_ns: AtomicU64,
    /// Symbols of speculative chunks that follow 32 KiB without window markers: output that
    /// needs no history to resolve. Counted for chunks that kept all their symbols.
    pub marker_free_symbols: AtomicU64,
    /// Bytes of symbol buffer capacity allocated or grown (2 bytes per symbol).
    pub sym_alloc_bytes: AtomicU64,
    /// Largest number of symbols of one chunk.
    pub max_chunk_symbols: AtomicU64,
    /// Worker time delivering chunks.
    pub deliver_ns: AtomicU64,
    /// Delivery time resolving symbols into bytes.
    pub resolve_ns: AtomicU64,
    /// Chunks delivered by decoding them again with their window
    /// ([`DeliveryMode::Redecode`](super::DeliveryMode::Redecode)).
    pub reinflate_chunks: AtomicU64,
    /// Delivery time decoding chunks again, CRC-32 and sink excluded.
    pub reinflate_ns: AtomicU64,
    /// Bytes of the chunks decoded again.
    pub reinflated_bytes: AtomicU64,
    /// 64-symbol blocks resolved.
    pub resolve_blocks: AtomicU64,
    /// 64-symbol blocks resolved that contain window markers.
    pub resolve_marker_blocks: AtomicU64,
    /// Window markers resolved.
    pub marker_symbols: AtomicU64,
    /// Delivery time computing CRC-32 values.
    pub crc_ns: AtomicU64,
    /// Delivery time in the sink.
    pub sink_ns: AtomicU64,
    /// Bytes delivered.
    pub delivered_bytes: AtomicU64,
    /// Time speculative jobs waited in the pool between being spawned and starting.
    pub spec_queue_ns: AtomicU64,
    /// Time delivery jobs waited in the pool between being spawned and starting.
    pub deliver_queue_ns: AtomicU64,
    /// Delivery jobs run.
    pub deliver_jobs: AtomicU64,
    /// Time the coordinating thread waited for worker messages.
    pub coord_wait_ns: AtomicU64,
    /// Time the coordinating thread waited with the in-flight window full.
    pub coord_full_wait_ns: AtomicU64,
    /// Chunks planned and not yet finished speculating (queued or running), times wait time.
    pub occ_spec_running: AtomicU64,
    /// Chunks finished speculating and waiting for an earlier chunk, times wait time.
    pub occ_spec_done: AtomicU64,
    /// Confirmed chunks held until the first speculative chunk is confirmed, times wait time.
    pub occ_held: AtomicU64,
    /// Chunks handed to delivery and not yet delivered, times wait time.
    pub occ_delivering: AtomicU64,
    /// Delivered chunks waiting for an earlier delivery, times wait time.
    pub occ_delivered: AtomicU64,
    /// Worker messages the coordinating thread received.
    pub coord_msgs: AtomicU64,
    /// Time in the caller's `on_seams` callback.
    pub on_seams_ns: AtomicU64,
    /// Speculative chunks that finished while an earlier chunk was still being decoded.
    pub hol_chunks: AtomicU64,
    /// Offset at which chunk 0 was confirmed, in the most recent decode.
    pub t_first_confirm_ns: AtomicU64,
    /// Offset at which the first delivery finished, in the most recent decode.
    pub t_first_delivered_ns: AtomicU64,
    /// Offset at which the last speculative decode finished, in the most recent decode.
    pub t_last_spec_ns: AtomicU64,
    /// Offset at which planning finished, in the most recent decode.
    pub t_planning_done_ns: AtomicU64,
}

/// Time since `t0`, in nanoseconds.
pub(super) fn ns_since(t0: Instant) -> u64 {
    u64::try_from(t0.elapsed().as_nanos()).unwrap_or(u64::MAX)
}

/// Adds `v` to `c`.
pub(super) fn add(c: &AtomicU64, v: u64) {
    c.fetch_add(v, Ordering::Relaxed);
}

/// The current time if counters are attached.
pub(super) fn start(stats: Option<&ParallelGzStats>) -> Option<Instant> {
    stats.map(|_| Instant::now())
}

/// Adds the time since `t0` to the counter `field` selects, if counters are attached.
pub(super) fn add_time(
    stats: Option<&ParallelGzStats>,
    t0: Option<Instant>,
    field: fn(&ParallelGzStats) -> &AtomicU64,
) {
    if let (Some(s), Some(t0)) = (stats, t0) {
        add(field(s), ns_since(t0));
    }
}

impl ParallelGzStats {
    /// Multi-line summary of the counters, averaged per decode where they accumulate.
    #[allow(clippy::cast_precision_loss)]
    pub fn summary(&self) -> String {
        let g = |c: &AtomicU64| c.load(Ordering::Relaxed);
        let runs = g(&self.runs).max(1) as f64;
        let wall = g(&self.wall_ns).max(1) as f64;
        let threads = g(&self.threads) as f64;
        let ms = |ns: u64| ns as f64 / 1e6 / runs;
        let cores = |ns: u64| ns as f64 / wall;
        let mib = |n: u64| n as f64 / 1_048_576.0 / runs;
        let spec_ns = g(&self.spec_ns);
        let deliver_ns = g(&self.deliver_ns);
        let mut out = String::new();
        let _ = writeln!(
            out,
            "wall {:.1} ms/run, {} threads: chunks planned {:.1} (initial {:.1}), confirmed {:.1}, \
             spec decoded {:.1} failed {:.1} no-start {:.1} rejected {:.1}, max chunk {:.1} MiB",
            ms(g(&self.wall_ns)),
            threads,
            g(&self.chunks_planned) as f64 / runs,
            g(&self.chunks_initial) as f64 / runs,
            g(&self.chunks_confirmed) as f64 / runs,
            g(&self.spec_decoded) as f64 / runs,
            g(&self.spec_failed) as f64 / runs,
            g(&self.spec_no_start) as f64 / runs,
            g(&self.spec_rejected) as f64 / runs,
            g(&self.max_chunk_symbols) as f64 / 1_048_576.0,
        );
        let _ = writeln!(
            out,
            "coordinator: busy {:.1}% (wait {:.1} ms, window full {:.1} ms, {:.0} msgs, \
             on_seams {:.1} ms), \
             re-decode {:.1}x {:.1} MiB {:.1} ms, tail {:.1}x {:.1} MiB {:.1} ms, \
             head-of-line holds {:.1}",
            100.0 * (1.0 - g(&self.coord_wait_ns) as f64 / wall),
            ms(g(&self.coord_wait_ns)),
            ms(g(&self.coord_full_wait_ns)),
            g(&self.coord_msgs) as f64 / runs,
            ms(g(&self.on_seams_ns)),
            g(&self.redecode_runs) as f64 / runs,
            mib(g(&self.redecode_symbols)),
            ms(g(&self.redecode_ns)),
            g(&self.tail_runs) as f64 / runs,
            mib(g(&self.tail_symbols)),
            ms(g(&self.tail_ns)),
            g(&self.hol_chunks) as f64 / runs,
        );
        let wait = g(&self.coord_wait_ns).max(1) as f64;
        let occ = |c: &AtomicU64| g(c) as f64 / wait;
        let _ = writeln!(
            out,
            "in-flight window while waiting (avg chunks): speculating {:.1}, speculated and \
             waiting {:.1}, held {:.1}, delivering {:.1}, delivered and waiting {:.1}",
            occ(&self.occ_spec_running),
            occ(&self.occ_spec_done),
            occ(&self.occ_held),
            occ(&self.occ_delivering),
            occ(&self.occ_delivered),
        );
        let busy = cores(spec_ns + deliver_ns);
        let _ = writeln!(
            out,
            "workers (cores of {threads}): spec {:.2} (sync find {:.2}, sync wait {:.2}), \
             deliver {:.2} (re-inflate {:.2} for {:.1} chunks, \
             resolve {:.2} with {:.1}% marker blocks, {:.2}% markers, crc {:.2}, \
             sink {:.2}), idle {:.2}; \
             queue wait spec {:.2} ms/job, deliver {:.2} ms/job",
            cores(spec_ns),
            cores(g(&self.sync_find_ns)),
            cores(g(&self.sync_wait_ns)),
            cores(deliver_ns),
            cores(g(&self.reinflate_ns)),
            g(&self.reinflate_chunks) as f64 / runs,
            cores(g(&self.resolve_ns)),
            100.0 * g(&self.resolve_marker_blocks) as f64 / g(&self.resolve_blocks).max(1) as f64,
            100.0 * g(&self.marker_symbols) as f64 / g(&self.delivered_bytes).max(1) as f64,
            cores(g(&self.crc_ns)),
            cores(g(&self.sink_ns)),
            threads - busy,
            g(&self.spec_queue_ns) as f64
                / 1e6
                / (g(&self.spec_decoded) + g(&self.spec_failed) + g(&self.spec_no_start)).max(1)
                    as f64,
            g(&self.deliver_queue_ns) as f64 / 1e6 / g(&self.deliver_jobs).max(1) as f64,
        );
        let _ = write!(
            out,
            "speed: spec {:.0} MiB/s/thread, deliver {:.0} MiB/s/thread, \
             re-inflate {:.0} MiB/s/thread; marker-free {:.1}%; \
             sym alloc {:.0} MiB; \
             last run: first confirm {:.1} ms, first delivered {:.1} ms, planning done {:.1} ms, \
             last spec {:.1} ms",
            g(&self.spec_symbols) as f64 / 1_048_576.0 / (spec_ns.max(1) as f64 / 1e9),
            g(&self.delivered_bytes) as f64 / 1_048_576.0 / (deliver_ns.max(1) as f64 / 1e9),
            g(&self.reinflated_bytes) as f64
                / 1_048_576.0
                / (g(&self.reinflate_ns).max(1) as f64 / 1e9),
            100.0 * g(&self.marker_free_symbols) as f64 / g(&self.spec_symbols).max(1) as f64,
            mib(g(&self.sym_alloc_bytes)),
            g(&self.t_first_confirm_ns) as f64 / 1e6,
            g(&self.t_first_delivered_ns) as f64 / 1e6,
            g(&self.t_planning_done_ns) as f64 / 1e6,
            g(&self.t_last_spec_ns) as f64 / 1e6,
        );
        out
    }
}

/// Records one finished decode: its run count, thread count and wall time.
pub(super) fn finish_run(stats: &ParallelGzStats, threads: usize, wall: Duration) {
    add(&stats.runs, 1);
    stats.threads.store(threads as u64, Ordering::Relaxed);
    add(
        &stats.wall_ns,
        u64::try_from(wall.as_nanos()).unwrap_or(u64::MAX),
    );
}
