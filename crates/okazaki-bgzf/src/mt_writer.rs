//! Batch-parallel BGZF writer ([`MultithreadedWriter`]).
//!
//! A bounded pool of `WriteSlot { plain, compressed }` buffers circulates in one direction:
//! producer -> deflate workers -> ordered writer thread -> recycle channel. Workers therefore never
//! wait on a second buffer channel, which rules out deadlock between the stages.

use std::fmt;
use std::fs::File;
use std::io::{self, Write};
use std::num::NonZeroUsize;
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex, PoisonError};
use std::thread::{self, JoinHandle};

use crossbeam_channel::{Receiver, Sender};

use crate::codec::{CompressionLevel, Encoder};
use crate::format::{EOF_BLOCK, MAX_BLOCK_PAYLOAD, check_block_framing};
use crate::try_spawn_named;
use crate::writer::encode_block_into;

const DEFAULT_BLOCKS_PER_BATCH: usize = 8;
const MAX_BLOCKS_PER_BATCH: usize = 4096;

/// Builder for [`MultithreadedWriter`].
///
/// Defaults: one deflate worker per available CPU (as reported by
/// [`std::thread::available_parallelism`], 1 if unknown), compression level 6, and 8 blocks per
/// batch.
///
/// ```
/// use std::io::Write;
/// use std::num::NonZeroUsize;
///
/// use okazaki_bgzf::{CompressionLevel, WriterBuilder};
///
/// let mut writer = WriterBuilder::new()
///     .set_worker_count(NonZeroUsize::new(2).unwrap())
///     .set_compression_level(CompressionLevel::FAST)
///     .build_from_writer(Vec::new())?;
/// writer.write_all(b"ACGT\n")?;
/// let compressed = writer.finish()?;
/// assert!(okazaki_bgzf::is_bgzf(&compressed));
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone)]
pub struct WriterBuilder {
    worker_count: NonZeroUsize,
    compression_level: CompressionLevel,
    blocks_per_batch: usize,
}

impl Default for WriterBuilder {
    fn default() -> Self {
        Self {
            worker_count: default_worker_count(),
            compression_level: CompressionLevel::DEFAULT,
            blocks_per_batch: DEFAULT_BLOCKS_PER_BATCH,
        }
    }
}

impl WriterBuilder {
    /// Creates a builder with default settings.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the number of deflate worker threads.
    #[must_use]
    pub fn set_worker_count(mut self, worker_count: NonZeroUsize) -> Self {
        self.worker_count = worker_count;
        self
    }

    /// Sets the BGZF DEFLATE compression level.
    #[must_use]
    pub fn set_compression_level(mut self, level: CompressionLevel) -> Self {
        self.compression_level = level;
        self
    }

    /// Sets how many 65,280-byte BGZF blocks are grouped per worker job (clamped to `1..=4096`,
    /// default 8). Each batch in flight buffers up to about `blocks * 128 KiB` of plain and
    /// compressed data; buffers are allocated as batches fill.
    #[must_use]
    pub fn set_blocks_per_batch(mut self, blocks: usize) -> Self {
        self.blocks_per_batch = blocks.clamp(1, MAX_BLOCKS_PER_BATCH);
        self
    }

    /// Spawns the worker threads and returns a [`MultithreadedWriter`] over `writer`.
    ///
    /// # Errors
    ///
    /// Returns any error from spawning the background threads, with the name of the thread that
    /// could not be started. The deflate threads start before the thread that owns `writer`, so
    /// on an error nothing has been written to `writer`; `writer` is dropped and any threads
    /// already started are stopped and joined before this returns.
    pub fn build_from_writer<W: Write + Send + 'static>(
        self,
        writer: W,
    ) -> io::Result<MultithreadedWriter<W>> {
        MultithreadedWriter::start(
            writer,
            self.worker_count.get(),
            self.compression_level,
            self.blocks_per_batch,
        )
    }

    /// Creates (or truncates) the file at `path` and returns a [`MultithreadedWriter`] over it.
    ///
    /// The file is not wrapped in a [`BufWriter`](std::io::BufWriter): the writer thread writes
    /// whole batches of compressed blocks.
    ///
    /// # Errors
    ///
    /// Returns any error from creating the file or spawning the background threads. The file is
    /// created before the threads are spawned, so a spawn error leaves it empty: an existing file
    /// at `path` has already been truncated.
    pub fn build_from_path(self, path: impl AsRef<Path>) -> io::Result<MultithreadedWriter<File>> {
        let file = File::create(path)?;
        self.build_from_writer(file)
    }
}

/// Failure state shared by the writer handle, the deflate workers and the writer thread.
#[derive(Default)]
struct Failure {
    aborted: AtomicBool,
    /// Kind and message of the first compression or write error.
    error: Mutex<Option<(io::ErrorKind, String)>>,
}

impl Failure {
    /// Stops the writer without an error to report, as when it is dropped while panicking.
    fn abort(&self) {
        self.aborted.store(true, Ordering::Relaxed);
    }

    /// Stops the writer and keeps `e` if it is the first error.
    fn fail(&self, e: &io::Error) {
        self.error
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .get_or_insert_with(|| (e.kind(), e.to_string()));
        self.abort();
    }

    fn is_aborted(&self) -> bool {
        self.aborted.load(Ordering::Relaxed)
    }

    /// The first error, rebuilt with its kind and message, for every call after a failure.
    fn error(&self) -> io::Error {
        match &*self.error.lock().unwrap_or_else(PoisonError::into_inner) {
            Some((kind, msg)) => io::Error::new(*kind, msg.clone()),
            None => io::Error::other("BGZF writer failed"),
        }
    }
}

struct WriteSlot {
    seq: u64,
    /// Flush barrier: carries no data; the writer thread flushes `W` when it reaches it in
    /// sequence order and acknowledges on the flush channel.
    flush: bool,
    /// `compressed[..compressed_len]` holds pre-compressed BGZF blocks from the caller.
    precompressed: bool,
    /// Compression failure for this batch, reported by the writer thread in sequence order.
    err: Option<io::Error>,
    plain: Vec<u8>,
    /// Pre-zeroed output buffer whose `len()` stays at its high-water mark so blocks encode
    /// directly without per-block zero-filling. Active bytes occupy `..compressed_len`.
    compressed: Vec<u8>,
    compressed_len: usize,
}

impl WriteSlot {
    /// An empty slot. Its buffers grow on first use and keep their capacity when recycled, so
    /// slots that are never filled cost no batch-sized allocation.
    fn new() -> Self {
        Self {
            seq: 0,
            flush: false,
            precompressed: false,
            err: None,
            plain: Vec::new(),
            compressed: Vec::new(),
            compressed_len: 0,
        }
    }
}

/// A multithreaded streaming BGZF writer.
///
/// Written bytes are staged into batches of `blocks_per_batch` blocks of up to
/// [`MAX_BLOCK_PAYLOAD`] bytes each. Batches are compressed on dedicated worker threads and
/// written to `W` in order by a separate writer thread, so the output is identical to sequential
/// encoding at the same level and block size.
///
/// Call [`finish`](Self::finish) to flush remaining data, write the 28-byte BGZF EOF marker, and
/// observe I/O errors. A writer dropped without `finish` still compresses staged data and writes
/// the EOF marker, ignoring any error, unless the thread is panicking: then staged data is
/// dropped and no EOF marker is written, so that the incomplete output reads as truncated. After
/// a compression or write error, later writes and flushes return an error with the kind and
/// message of the first one, and the EOF marker is never written.
pub struct MultithreadedWriter<W> {
    work_tx: Option<Sender<WriteSlot>>,
    /// Direct channel to the writer thread for flush barriers and pre-compressed blocks.
    done_tx: Option<Sender<WriteSlot>>,
    recycle_rx: Receiver<WriteSlot>,
    staged: WriteSlot,
    batch_capacity: usize,
    created_slots: usize,
    max_slots: usize,
    next_seq: u64,
    failure: Arc<Failure>,
    worker_handles: Vec<JoinHandle<()>>,
    writer_handle: Option<JoinHandle<io::Result<W>>>,
    flush_ack_rx: Receiver<io::Result<()>>,
    finished: bool,
}

impl<W> fmt::Debug for MultithreadedWriter<W> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("MultithreadedWriter")
            .field("staged", &self.staged.plain.len())
            .field("batch_capacity", &self.batch_capacity)
            .field("next_seq", &self.next_seq)
            .field("workers", &self.worker_handles.len())
            .field("finished", &self.finished)
            .finish_non_exhaustive()
    }
}

impl<W> MultithreadedWriter<W> {
    /// Returns a recycled slot if available, lazily allocates a new one up to `max_slots`,
    /// or blocks until the writer thread recycles one.
    fn take_slot(&mut self) -> io::Result<WriteSlot> {
        if let Ok(slot) = self.recycle_rx.try_recv() {
            return Ok(slot);
        }
        if self.created_slots < self.max_slots {
            self.created_slots += 1;
            return Ok(WriteSlot::new());
        }
        self.recycle_rx
            .recv()
            .map_err(|_| io::Error::other("BGZF writer workers stopped unexpectedly"))
    }

    fn dispatch_staged(&mut self) -> io::Result<()> {
        if self.staged.plain.is_empty() {
            return Ok(());
        }
        if self.failure.is_aborted() {
            return Err(self.failure.error());
        }
        let replacement = self.take_slot()?;
        let mut to_send = std::mem::replace(&mut self.staged, replacement);
        to_send.seq = self.next_seq;
        self.next_seq += 1;
        if let Some(ref tx) = self.work_tx {
            tx.send(to_send)
                .map_err(|_| io::Error::other("BGZF writer workers stopped unexpectedly"))?;
        }
        Ok(())
    }

    /// Takes a free slot, fills it with `fill`, and sends it directly to the writer thread in
    /// sequence order, bypassing the deflate workers.
    fn send_direct(&mut self, fill: impl FnOnce(&mut WriteSlot)) -> io::Result<()> {
        if self.failure.is_aborted() {
            return Err(self.failure.error());
        }
        let mut slot = self.take_slot()?;
        slot.plain.clear();
        slot.compressed_len = 0;
        slot.flush = false;
        slot.precompressed = false;
        slot.err = None;
        fill(&mut slot);
        slot.seq = self.next_seq;
        self.next_seq += 1;
        if let Some(ref tx) = self.done_tx {
            tx.send(slot)
                .map_err(|_| io::Error::other("BGZF writer stopped unexpectedly"))?;
        }
        Ok(())
    }

    /// Writes complete BGZF blocks compressed elsewhere, for example by
    /// [`encode_blocks`](crate::encode_blocks) on worker threads, after the bytes written so far.
    ///
    /// Staged bytes are first sent for compression, so the output stays in write order; the
    /// blocks are copied into a batch that goes directly to the writer thread. `blocks` must not
    /// contain the EOF marker if more data follows; [`finish`](Self::finish) writes it. Only the
    /// block framing is checked; the blocks are not inflated.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `blocks` is not a sequence of complete BGZF
    /// blocks (nothing is written then), and an error if an earlier compression or write failed.
    pub fn write_compressed_blocks(&mut self, blocks: &[u8]) -> io::Result<()> {
        check_block_framing(blocks)?;
        if self.failure.is_aborted() {
            return Err(self.failure.error());
        }
        if blocks.is_empty() {
            return Ok(());
        }
        self.dispatch_staged()?;
        self.send_direct(|slot| {
            if slot.compressed.len() < blocks.len() {
                slot.compressed.resize(blocks.len(), 0);
            }
            slot.compressed[..blocks.len()].copy_from_slice(blocks);
            slot.compressed_len = blocks.len();
            slot.precompressed = true;
        })
    }

    /// Flushes remaining staged data, joins all workers, writes the BGZF EOF block,
    /// flushes `W`, and returns it.
    ///
    /// # Errors
    ///
    /// Returns the first compression or write error encountered by any stage. The EOF block is
    /// not written in that case.
    ///
    /// # Panics
    ///
    /// Panics if the writer thread panicked.
    pub fn finish(mut self) -> io::Result<W> {
        let dispatch_res = self.dispatch_staged();
        self.work_tx.take();
        self.done_tx.take();
        let mut worker_panicked = false;
        for h in self.worker_handles.drain(..) {
            if h.join().is_err() {
                worker_panicked = true;
            }
        }
        if worker_panicked {
            self.failure.abort();
        }
        self.finished = true;
        let writer_res = self
            .writer_handle
            .take()
            .expect("writer handle present")
            .join()
            .expect("BGZF writer thread panicked");
        match (writer_res, dispatch_res, worker_panicked) {
            (Err(e), _, _) => Err(e),
            (_, Err(e), _) => Err(e),
            (_, _, true) => Err(io::Error::other("BGZF deflate worker panicked")),
            (Ok(w), Ok(()), false) => Ok(w),
        }
    }
}

/// One worker per available CPU, as reported by [`thread::available_parallelism`] (1 if
/// unknown).
fn default_worker_count() -> NonZeroUsize {
    thread::available_parallelism().unwrap_or(NonZeroUsize::MIN)
}

impl<W: Write + Send + 'static> MultithreadedWriter<W> {
    /// Creates a multithreaded BGZF writer at the default compression level (6) with one
    /// worker thread per available CPU.
    ///
    /// # Errors
    ///
    /// As for [`WriterBuilder::build_from_writer`].
    pub fn new(inner: W) -> io::Result<Self> {
        WriterBuilder::new().build_from_writer(inner)
    }

    /// Creates a multithreaded BGZF writer at the default compression level (6) with
    /// `worker_count` worker threads.
    ///
    /// # Errors
    ///
    /// As for [`WriterBuilder::build_from_writer`].
    pub fn with_worker_count(worker_count: NonZeroUsize, inner: W) -> io::Result<Self> {
        WriterBuilder::new()
            .set_worker_count(worker_count)
            .build_from_writer(inner)
    }

    fn start(
        inner: W,
        worker_count: usize,
        level: CompressionLevel,
        blocks_per_batch: usize,
    ) -> io::Result<Self> {
        let batch_capacity = blocks_per_batch * MAX_BLOCK_PAYLOAD;
        let nominal_compressed_cap = batch_capacity + blocks_per_batch * 64;
        let inflight = (worker_count + worker_count / 2 + 4).max(4);

        let (work_tx, work_rx) = crossbeam_channel::bounded::<WriteSlot>(inflight);
        let (recycle_tx, recycle_rx) = crossbeam_channel::bounded::<WriteSlot>(inflight);
        let (done_tx, done_rx) = crossbeam_channel::bounded::<WriteSlot>(inflight);

        let (flush_ack_tx, flush_ack_rx) = crossbeam_channel::bounded::<io::Result<()>>(1);
        let failure = Arc::new(Failure::default());

        // Deflate workers: each owns one persistent `Encoder` and writes directly into
        // `slot.compressed` without per-block zero-filling.
        let mut worker_handles = Vec::with_capacity(worker_count);
        for i in 0..worker_count {
            let w_work_rx = work_rx.clone();
            let w_done_tx = done_tx.clone();
            let worker_failure = Arc::clone(&failure);

            match try_spawn_named(format!("okazaki-bgzf-d{i}"), move || {
                let mut encoder = Encoder::new(level);
                while let Ok(mut slot) = w_work_rx.recv() {
                    slot.compressed_len = 0;
                    let mut err = None;
                    // After a failure batches are passed through uncompressed so that every
                    // sequence number still reaches the writer thread.
                    if !worker_failure.is_aborted() {
                        let expected = slot.plain.len()
                            + slot.plain.len().div_ceil(MAX_BLOCK_PAYLOAD).max(1) * 64;
                        if slot.compressed.len() < expected {
                            slot.compressed.resize(expected, 0);
                        }
                        match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                            for chunk in slot.plain.chunks(MAX_BLOCK_PAYLOAD) {
                                encode_block_into(
                                    &mut encoder,
                                    chunk,
                                    &mut slot.compressed,
                                    &mut slot.compressed_len,
                                )?;
                            }
                            Ok::<(), io::Error>(())
                        })) {
                            Ok(Ok(())) => {},
                            Ok(Err(e)) => err = Some(e),
                            Err(_) => {
                                let e = io::Error::other("BGZF deflate worker panicked");
                                worker_failure.fail(&e);
                                err = Some(e);
                            },
                        }
                    }
                    slot.plain.clear();
                    slot.err = err;
                    if w_done_tx.send(slot).is_err() {
                        break;
                    }
                }
            }) {
                Ok(handle) => worker_handles.push(handle),
                Err(e) => {
                    failure.abort();
                    drop(work_tx);
                    drop(done_tx);
                    for h in worker_handles {
                        let _ = h.join();
                    }
                    return Err(e);
                },
            }
        }

        // Writer thread: reorders completed slots in an O(1) power-of-2 ring buffer and writes
        // them sequentially to `W`.
        let writer_failure = Arc::clone(&failure);
        let ring_len = inflight.next_power_of_two();
        let ring_mask = ring_len - 1;
        let writer_handle =
            match try_spawn_named("okazaki-bgzf-wr".into(), move || -> io::Result<W> {
                let mut inner = inner;
                let mut next_seq: u64 = 0;
                let mut pending: Vec<Option<WriteSlot>> = (0..ring_len).map(|_| None).collect();
                let mut pending_count = 0usize;
                let mut first_err: Option<io::Error> = None;

                // Writes one in-order slot (or performs a flush barrier) and recycles it.
                let emit = |inner: &mut W,
                            mut slot: WriteSlot,
                            first_err: &mut Option<io::Error>| {
                    if let Some(e) = slot.err.take() {
                        writer_failure.fail(&e);
                        if first_err.is_none() {
                            *first_err = Some(e);
                        }
                    }
                    if slot.flush {
                        let res = match first_err {
                            Some(e) => Err(io::Error::new(e.kind(), e.to_string())),
                            None => match inner.flush() {
                                Ok(()) => Ok(()),
                                Err(e) => {
                                    writer_failure.fail(&e);
                                    let copy = io::Error::new(e.kind(), e.to_string());
                                    *first_err = Some(e);
                                    Err(copy)
                                },
                            },
                        };
                        let _ = flush_ack_tx.send(res);
                        slot.flush = false;
                    } else if first_err.is_none()
                        && slot.compressed_len > 0
                        && let Err(e) = inner.write_all(&slot.compressed[..slot.compressed_len])
                    {
                        writer_failure.fail(&e);
                        *first_err = Some(e);
                    }
                    if slot.precompressed {
                        slot.precompressed = false;
                        if slot.compressed.capacity() > nominal_compressed_cap.saturating_mul(2) {
                            slot.compressed.truncate(nominal_compressed_cap);
                            slot.compressed.shrink_to(nominal_compressed_cap);
                        }
                    }
                    slot.compressed_len = 0;
                    let _ = recycle_tx.send(slot);
                };

                for slot in &done_rx {
                    if slot.seq == next_seq {
                        emit(&mut inner, slot, &mut first_err);
                        next_seq += 1;
                        while let Some(next_slot) = pending[(next_seq as usize) & ring_mask].take()
                        {
                            debug_assert_eq!(next_slot.seq, next_seq);
                            pending_count -= 1;
                            emit(&mut inner, next_slot, &mut first_err);
                            next_seq += 1;
                        }
                    } else {
                        let idx = (slot.seq as usize) & ring_mask;
                        debug_assert!(pending[idx].is_none());
                        pending[idx] = Some(slot);
                        pending_count += 1;
                    }
                }

                if let Some(e) = first_err {
                    return Err(e);
                }
                if writer_failure.is_aborted() {
                    return Err(io::Error::other("BGZF writer abandoned"));
                }
                if pending_count != 0 {
                    return Err(io::Error::other("BGZF deflate worker stopped unexpectedly"));
                }
                inner.write_all(&EOF_BLOCK)?;
                inner.flush()?;
                Ok(inner)
            }) {
                Ok(handle) => handle,
                Err(e) => {
                    failure.abort();
                    drop(work_tx);
                    drop(done_tx);
                    for h in worker_handles {
                        let _ = h.join();
                    }
                    return Err(e);
                },
            };

        Ok(Self {
            work_tx: Some(work_tx),
            done_tx: Some(done_tx),
            recycle_rx,
            staged: WriteSlot::new(),
            batch_capacity,
            created_slots: 0,
            max_slots: inflight,
            next_seq: 0,
            failure,
            worker_handles,
            writer_handle: Some(writer_handle),
            flush_ack_rx,
            finished: false,
        })
    }
}

impl<W> Write for MultithreadedWriter<W> {
    fn write(&mut self, mut buf: &[u8]) -> io::Result<usize> {
        if self.failure.is_aborted() {
            return Err(self.failure.error());
        }
        let total = buf.len();
        while !buf.is_empty() {
            let room = self.batch_capacity - self.staged.plain.len();
            let n = buf.len().min(room);
            self.staged.plain.extend_from_slice(&buf[..n]);
            buf = &buf[n..];
            if self.staged.plain.len() == self.batch_capacity {
                self.dispatch_staged()?;
            }
        }
        Ok(total)
    }

    /// Dispatches staged data, waits until every dispatched block has been written to `W`,
    /// then flushes `W`.
    fn flush(&mut self) -> io::Result<()> {
        self.dispatch_staged()?;
        self.send_direct(|barrier| barrier.flush = true)?;
        match self.flush_ack_rx.recv() {
            Ok(res) => res,
            Err(_) => Err(self.failure.error()),
        }
    }
}

impl<W> Drop for MultithreadedWriter<W> {
    fn drop(&mut self) {
        if !self.finished {
            if thread::panicking() {
                // Leave the output without the EOF marker; workers skip the remaining batches.
                self.failure.abort();
            } else {
                let _ = self.dispatch_staged();
            }
            self.work_tx.take();
            self.done_tx.take();
            for h in self.worker_handles.drain(..) {
                let _ = h.join();
            }
            if let Some(h) = self.writer_handle.take() {
                let _ = h.join();
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn blocks_per_batch_is_clamped() {
        assert_eq!(
            WriterBuilder::new()
                .set_blocks_per_batch(0)
                .blocks_per_batch,
            1
        );
        assert_eq!(
            WriterBuilder::new()
                .set_blocks_per_batch(usize::MAX)
                .blocks_per_batch,
            MAX_BLOCKS_PER_BATCH
        );
    }

    /// Records whether the writer was written to and whether it was dropped.
    struct Probe {
        written: Arc<AtomicBool>,
        dropped: Arc<AtomicBool>,
    }

    impl Write for Probe {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            self.written.store(true, Ordering::Relaxed);
            Ok(buf.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    impl Drop for Probe {
        fn drop(&mut self) {
            self.dropped.store(true, Ordering::Relaxed);
        }
    }

    #[test]
    fn spawn_failure_returns_error_and_drops_untouched_writer() {
        // 4 deflate threads then the writer thread: fail the first, a middle and the last spawn.
        for fail_at in [0, 2, 4] {
            let written = Arc::new(AtomicBool::new(false));
            let dropped = Arc::new(AtomicBool::new(false));
            let probe = Probe {
                written: Arc::clone(&written),
                dropped: Arc::clone(&dropped),
            };
            crate::FAIL_SPAWN_AT.with(|at| at.set(Some(fail_at)));
            let res = WriterBuilder::new()
                .set_worker_count(NonZeroUsize::new(4).unwrap())
                .build_from_writer(probe);
            crate::FAIL_SPAWN_AT.with(|at| at.set(None));
            let err = res.expect_err("spawn failure must be returned");
            assert!(
                err.to_string().contains("failed to spawn BGZF thread"),
                "{err}"
            );
            assert!(dropped.load(Ordering::Relaxed), "fail_at {fail_at}");
            assert!(!written.load(Ordering::Relaxed), "fail_at {fail_at}");
        }
    }

    /// A writer whose every write fails with `PermissionDenied`.
    #[derive(Debug)]
    struct Denied;

    impl Write for Denied {
        fn write(&mut self, _: &[u8]) -> io::Result<usize> {
            Err(io::Error::new(io::ErrorKind::PermissionDenied, "denied"))
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn calls_after_a_write_error_repeat_its_kind() {
        let mut writer = WriterBuilder::new()
            .set_worker_count(NonZeroUsize::new(2).unwrap())
            .build_from_writer(Denied)
            .unwrap();
        writer.write_all(b"ACGT\n").unwrap();
        let err = writer.flush().unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::PermissionDenied);
        for _ in 0..2 {
            let err = writer.write_all(b"ACGT\n").unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::PermissionDenied, "{err}");
            assert!(err.to_string().contains("denied"), "{err}");
        }
        let err = writer.flush().unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::PermissionDenied);
        let err = writer.finish().unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::PermissionDenied);
    }

    #[test]
    fn spawn_failure_leaves_created_file_empty() {
        let path = std::env::temp_dir().join(format!(
            "okazaki-bgzf-spawn-fail-{}.bgz",
            std::process::id()
        ));
        crate::FAIL_SPAWN_AT.with(|at| at.set(Some(1)));
        let res = WriterBuilder::new()
            .set_worker_count(NonZeroUsize::new(2).unwrap())
            .build_from_path(&path);
        crate::FAIL_SPAWN_AT.with(|at| at.set(None));
        assert!(res.is_err());
        assert_eq!(std::fs::metadata(&path).unwrap().len(), 0);
        let _ = std::fs::remove_file(&path);
    }
}
