//! Batch-parallel BGZF writer ([`MultithreadedWriter`]).
//!
//! A bounded pool of `WriteSlot { plain, compressed }` buffers circulates in one direction:
//! producer -> deflate workers -> ordered writer thread -> recycle channel. Workers therefore never
//! wait on a second buffer channel, which rules out deadlock between the stages.

use std::collections::BTreeMap;
use std::fmt;
use std::fs::File;
use std::io::{self, Write};
use std::num::NonZeroUsize;
use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::thread::{self, JoinHandle};

use crossbeam_channel::{Receiver, Sender};

use crate::codec::{CompressionLevel, Encoder};
use crate::format::{EOF_BLOCK, MAX_BLOCK_PAYLOAD, check_block_framing};
use crate::spawn_named;
use crate::writer::encode_block_with;

const DEFAULT_BLOCKS_PER_BATCH: usize = 16;
const MAX_BLOCKS_PER_BATCH: usize = 4096;

/// Builder for [`MultithreadedWriter`].
///
/// Defaults: one deflate worker per available CPU (as reported by
/// [`std::thread::available_parallelism`], 1 if unknown), compression level 6, and 16 blocks per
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
///     .build_from_writer(Vec::new());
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
    /// default 16). Each batch in flight buffers up to about `blocks * 128 KiB` of plain and
    /// compressed data; buffers are allocated as batches fill.
    #[must_use]
    pub fn set_blocks_per_batch(mut self, blocks: usize) -> Self {
        self.blocks_per_batch = blocks.clamp(1, MAX_BLOCKS_PER_BATCH);
        self
    }

    /// Spawns the worker threads and returns a [`MultithreadedWriter`] over `writer`.
    ///
    /// # Panics
    ///
    /// Panics if the OS refuses to spawn the background threads.
    #[must_use]
    pub fn build_from_writer<W: Write + Send + 'static>(self, writer: W) -> MultithreadedWriter<W> {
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
    /// Returns any error from creating the file.
    ///
    /// # Panics
    ///
    /// Panics if the OS refuses to spawn the background threads.
    pub fn build_from_path(self, path: impl AsRef<Path>) -> io::Result<MultithreadedWriter<File>> {
        File::create(path).map(|file| self.build_from_writer(file))
    }
}

struct WriteSlot {
    seq: u64,
    /// Flush barrier: carries no data; the writer thread flushes `W` when it reaches it in
    /// sequence order and acknowledges on the flush channel.
    flush: bool,
    /// `compressed` already holds BGZF blocks from the caller; workers pass it through.
    precompressed: bool,
    /// Compression failure for this batch, reported by the writer thread in sequence order.
    err: Option<io::Error>,
    plain: Vec<u8>,
    compressed: Vec<u8>,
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
/// a compression or write error, later writes and flushes return an error, and the EOF marker is
/// never written.
pub struct MultithreadedWriter<W> {
    work_tx: Option<Sender<WriteSlot>>,
    recycle_rx: Receiver<WriteSlot>,
    staged: WriteSlot,
    batch_capacity: usize,
    next_seq: u64,
    aborted: Arc<AtomicBool>,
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
    fn dispatch_staged(&mut self) -> io::Result<()> {
        if self.staged.plain.is_empty() {
            return Ok(());
        }
        if self.aborted.load(Ordering::Relaxed) {
            return Err(io::Error::other("BGZF writer failed"));
        }
        let Ok(replacement) = self.recycle_rx.recv() else {
            return Err(io::Error::other("BGZF writer workers stopped unexpectedly"));
        };
        let mut to_send = std::mem::replace(&mut self.staged, replacement);
        to_send.seq = self.next_seq;
        self.next_seq += 1;
        if let Some(ref tx) = self.work_tx {
            tx.send(to_send)
                .map_err(|_| io::Error::other("BGZF writer workers stopped unexpectedly"))?;
        }
        Ok(())
    }

    /// Takes a free slot, fills it with `fill`, and sends it to the workers in sequence order.
    fn send_slot(&mut self, fill: impl FnOnce(&mut WriteSlot)) -> io::Result<()> {
        if self.aborted.load(Ordering::Relaxed) {
            return Err(io::Error::other("BGZF writer failed"));
        }
        let Ok(mut slot) = self.recycle_rx.recv() else {
            return Err(io::Error::other("BGZF writer workers stopped unexpectedly"));
        };
        slot.plain.clear();
        fill(&mut slot);
        slot.seq = self.next_seq;
        self.next_seq += 1;
        if let Some(ref tx) = self.work_tx {
            tx.send(slot)
                .map_err(|_| io::Error::other("BGZF writer workers stopped unexpectedly"))?;
        }
        Ok(())
    }

    /// Writes complete BGZF blocks compressed elsewhere, for example by
    /// [`encode_blocks`](crate::encode_blocks) on worker threads, after the bytes written so far.
    ///
    /// Staged bytes are first sent for compression, so the output stays in write order; the
    /// blocks are copied into a batch that bypasses the deflate workers. `blocks` must not contain
    /// the EOF marker if more data follows; [`finish`](Self::finish) writes it. Only the block
    /// framing is checked; the blocks are not inflated.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `blocks` is not a sequence of complete BGZF
    /// blocks (nothing is written then), and an error if an earlier compression or write failed.
    pub fn write_compressed_blocks(&mut self, blocks: &[u8]) -> io::Result<()> {
        check_block_framing(blocks)?;
        if self.aborted.load(Ordering::Relaxed) {
            return Err(io::Error::other("BGZF writer failed"));
        }
        if blocks.is_empty() {
            return Ok(());
        }
        self.dispatch_staged()?;
        self.send_slot(|slot| {
            slot.compressed.clear();
            slot.compressed.extend_from_slice(blocks);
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
        let mut worker_panicked = false;
        for h in self.worker_handles.drain(..) {
            if h.join().is_err() {
                worker_panicked = true;
            }
        }
        if worker_panicked {
            self.aborted.store(true, Ordering::Relaxed);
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
    /// # Panics
    ///
    /// Panics if the OS refuses to spawn the background threads.
    pub fn new(inner: W) -> Self {
        WriterBuilder::new().build_from_writer(inner)
    }

    /// Creates a multithreaded BGZF writer at the default compression level (6) with
    /// `worker_count` worker threads.
    ///
    /// # Panics
    ///
    /// Panics if the OS refuses to spawn the background threads.
    pub fn with_worker_count(worker_count: NonZeroUsize, inner: W) -> Self {
        WriterBuilder::new()
            .set_worker_count(worker_count)
            .build_from_writer(inner)
    }

    fn start(
        inner: W,
        worker_count: usize,
        level: CompressionLevel,
        blocks_per_batch: usize,
    ) -> Self {
        let batch_capacity = blocks_per_batch * MAX_BLOCK_PAYLOAD;
        let inflight = (worker_count * 2 + 2).max(4);

        let (work_tx, work_rx) = crossbeam_channel::bounded::<WriteSlot>(inflight);
        let (recycle_tx, recycle_rx) = crossbeam_channel::bounded::<WriteSlot>(inflight);
        let (done_tx, done_rx) = crossbeam_channel::bounded::<WriteSlot>(inflight);

        for _ in 0..inflight {
            let _ = recycle_tx.send(WriteSlot::new());
        }

        let (flush_ack_tx, flush_ack_rx) = crossbeam_channel::bounded::<io::Result<()>>(1);
        let aborted = Arc::new(AtomicBool::new(false));

        // Deflate workers: each owns one persistent `Encoder` and writes directly into
        // `slot.compressed`.
        let mut worker_handles = Vec::with_capacity(worker_count);
        for i in 0..worker_count {
            let work_rx = work_rx.clone();
            let done_tx = done_tx.clone();
            let worker_aborted = Arc::clone(&aborted);

            worker_handles.push(spawn_named(format!("okazaki-bgzf-d{i}"), move || {
                let mut encoder = Encoder::new(level);
                while let Ok(mut slot) = work_rx.recv() {
                    if slot.precompressed {
                        if done_tx.send(slot).is_err() {
                            break;
                        }
                        continue;
                    }
                    slot.compressed.clear();
                    let mut err = None;
                    // After a failure batches are passed through uncompressed so that every
                    // sequence number (and flush barrier) still reaches the writer thread.
                    if !worker_aborted.load(Ordering::Relaxed) {
                        match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                            for chunk in slot.plain.chunks(MAX_BLOCK_PAYLOAD) {
                                encode_block_with(&mut encoder, chunk, &mut slot.compressed)?;
                            }
                            Ok::<(), io::Error>(())
                        })) {
                            Ok(Ok(())) => {},
                            Ok(Err(e)) => err = Some(e),
                            Err(_) => {
                                worker_aborted.store(true, Ordering::Relaxed);
                                err = Some(io::Error::other("BGZF deflate worker panicked"));
                            },
                        }
                    }
                    slot.plain.clear();
                    slot.err = err;
                    if done_tx.send(slot).is_err() {
                        break;
                    }
                }
            }));
        }
        drop(done_tx);

        // Writer thread: reorders completed slots and writes them sequentially to `W`.
        let writer_aborted = Arc::clone(&aborted);
        let writer_handle = spawn_named("okazaki-bgzf-wr".into(), move || -> io::Result<W> {
            let mut inner = inner;
            let mut next_seq: u64 = 0;
            let mut pending: BTreeMap<u64, WriteSlot> = BTreeMap::new();
            let mut first_err: Option<io::Error> = None;

            // Writes one in-order slot (or performs a flush barrier) and recycles it.
            let emit = |inner: &mut W, mut slot: WriteSlot, first_err: &mut Option<io::Error>| {
                if let Some(e) = slot.err.take() {
                    writer_aborted.store(true, Ordering::Relaxed);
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
                                writer_aborted.store(true, Ordering::Relaxed);
                                let copy = io::Error::new(e.kind(), e.to_string());
                                *first_err = Some(e);
                                Err(copy)
                            },
                        },
                    };
                    let _ = flush_ack_tx.send(res);
                    slot.flush = false;
                } else if first_err.is_none()
                    && let Err(e) = inner.write_all(&slot.compressed)
                {
                    writer_aborted.store(true, Ordering::Relaxed);
                    *first_err = Some(e);
                }
                slot.precompressed = false;
                let _ = recycle_tx.send(slot);
            };

            for slot in &done_rx {
                if slot.seq == next_seq {
                    emit(&mut inner, slot, &mut first_err);
                    next_seq += 1;
                    while let Some(next_slot) = pending.remove(&next_seq) {
                        emit(&mut inner, next_slot, &mut first_err);
                        next_seq += 1;
                    }
                } else {
                    pending.insert(slot.seq, slot);
                }
            }

            if let Some(e) = first_err {
                return Err(e);
            }
            if writer_aborted.load(Ordering::Relaxed) {
                return Err(io::Error::other("BGZF writer abandoned"));
            }
            if !pending.is_empty() {
                return Err(io::Error::other("BGZF deflate worker stopped unexpectedly"));
            }
            inner.write_all(&EOF_BLOCK)?;
            inner.flush()?;
            Ok(inner)
        });

        Self {
            work_tx: Some(work_tx),
            recycle_rx,
            staged: WriteSlot::new(),
            batch_capacity,
            next_seq: 0,
            aborted,
            worker_handles,
            writer_handle: Some(writer_handle),
            flush_ack_rx,
            finished: false,
        }
    }
}

impl<W> Write for MultithreadedWriter<W> {
    fn write(&mut self, mut buf: &[u8]) -> io::Result<usize> {
        if self.aborted.load(Ordering::Relaxed) {
            return Err(io::Error::other("BGZF writer failed"));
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
        self.send_slot(|barrier| barrier.flush = true)?;
        match self.flush_ack_rx.recv() {
            Ok(res) => res,
            Err(_) => Err(io::Error::other("BGZF writer failed")),
        }
    }
}

impl<W> Drop for MultithreadedWriter<W> {
    fn drop(&mut self) {
        if !self.finished {
            if thread::panicking() {
                // Leave the output without the EOF marker; workers skip the remaining batches.
                self.aborted.store(true, Ordering::Relaxed);
            } else {
                let _ = self.dispatch_staged();
            }
            self.work_tx.take();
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
}
