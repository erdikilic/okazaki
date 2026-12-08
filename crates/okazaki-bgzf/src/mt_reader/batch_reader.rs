//! [`BatchReader`]: receives inflated batches from the background threads, restores stream
//! order, and hands batches to the consumer.

use std::fmt;
use std::io::{self, Read};
use std::num::NonZeroUsize;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::thread::JoinHandle;

use crossbeam_channel::{Receiver, Sender};

use super::ReaderBuilder;
use super::batch::{BatchScanner, BatchSlot, InflatedBatch, OwnedBatch, ScannerCell};
use crate::reader::EofBlockStatus;

/// Parallel BGZF reader yielding contiguous inflated batches in strict stream order.
///
/// The input is split into batches of whole BGZF blocks that are inflated in parallel and
/// reordered, so that [`next_batch`](Self::next_batch) and
/// [`next_owned_batch`](Self::next_owned_batch) return them in input order. Batches without
/// inflated bytes are skipped. Dropping the reader stops and joins the background threads.
///
/// Two engines produce the batches, with the same data, [`BlockMeta`](crate::BlockMeta) sequence
/// and errors:
///
/// - Positioned reads (Unix and Windows, `R` = [`std::fs::File`] referring to a regular file): each
///   inflate job reads its own byte range of the file with positioned reads (`pread`, `seek_read`),
///   locates the blocks in it, and inflates them. The reader confirms the jobs' block boundaries in
///   stream order. No thread is dedicated to I/O, so reading the compressed input scales with the
///   number of inflate threads; the thread waiting for the next batch runs queued jobs when a CPU
///   is free. See [`ReaderBuilder::set_positioned_reads`].
/// - Streaming (any other input): a background I/O thread reads the input sequentially and frames
///   it into batches for the inflate threads. With a Rayon pool, this thread runs in addition to
///   the pool's threads.
///
/// Build with [`ReaderBuilder`] or [`BatchReader::with_worker_count`].
pub struct BatchReader<R> {
    pub(super) engine: Engine<R>,
    pub(super) recycle_tx: Option<Sender<BatchSlot>>,
    pub(super) current: Option<BatchSlot>,
    /// Rayon pool running the inflate jobs, if any.
    #[cfg(feature = "rayon")]
    pub(super) help_pool: Option<Arc<rayon::ThreadPool>>,
    pub(super) eof: bool,
    /// Whether the input ended right after a block holding data.
    pub(super) eof_status: EofBlockStatus,
    /// The kind and message of the error that stopped the reader; later reads repeat it.
    pub(super) failed: Option<(io::ErrorKind, String)>,
    /// Scanner run by the inflate jobs on each batch; shared with every batch buffer.
    pub(super) scanner: ScannerCell,
}

/// The source of a [`BatchReader`]'s inflated batches.
pub(super) enum Engine<R> {
    Streaming(Streaming<R>),
    #[cfg(any(unix, windows))]
    Positioned(Box<super::positioned::Positioned<R>>),
}

/// Message delivered from background framing and inflate tasks to the consumer thread.
pub(super) enum StreamMsg {
    Batch(u64, io::Result<BatchSlot>),
    /// The end of the input, after this many batches, and whether it came right after a block
    /// holding data.
    Eof(u64, bool),
    IoError(u64, io::Error),
}

/// Streaming engine: an I/O thread frames the input and inflate jobs return batches tagged with
/// their sequence number.
pub(super) struct Streaming<R> {
    pub(super) done_rx: Receiver<StreamMsg>,
    pub(super) stop_tx: Option<Sender<()>>,
    /// Power-of-two ring buffer of out-of-order completed batches indexed by `seq & mask`.
    pub(super) pending: Vec<Option<io::Result<BatchSlot>>>,
    pub(super) pending_count: usize,
    pub(super) next_seq: u64,
    pub(super) eof_seq: Option<u64>,
    /// Whether the input ended right after a block holding data; set with `eof_seq`.
    pub(super) eof_block_missing: bool,
    pub(super) io_err: Option<(u64, io::Error)>,
    pub(super) aborted: Arc<AtomicBool>,
    pub(super) reader_handle: Option<JoinHandle<R>>,
    pub(super) worker_handles: Vec<JoinHandle<()>>,
    /// Rayon pool running the inflate jobs; a consumer running on one of its workers must
    /// keep executing pool jobs while it waits, or the jobs it waits for could never run.
    #[cfg(feature = "rayon")]
    pub(super) help_pool: Option<Arc<rayon::ThreadPool>>,
}

impl<R> fmt::Debug for BatchReader<R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("BatchReader")
            .field("positioned_reads", &self.uses_positioned_reads())
            .field("eof", &self.eof)
            .field("failed", &self.failed)
            .finish_non_exhaustive()
    }
}

/// Receives from `rx` while executing pending jobs of the current Rayon pool, so a caller
/// running on a pool worker never blocks the jobs that produce the value it waits for.
#[cfg(feature = "rayon")]
pub(super) fn recv_while_helping<T>(rx: &Receiver<T>) -> Result<T, crossbeam_channel::RecvError> {
    use crossbeam_channel::{RecvError, RecvTimeoutError, TryRecvError};
    loop {
        match rx.try_recv() {
            Ok(v) => return Ok(v),
            Err(TryRecvError::Disconnected) => return Err(RecvError),
            Err(TryRecvError::Empty) => {},
        }
        if rayon::yield_now() != Some(rayon::Yield::Executed) {
            match rx.recv_timeout(std::time::Duration::from_micros(200)) {
                Ok(v) => return Ok(v),
                Err(RecvTimeoutError::Timeout) => {},
                Err(RecvTimeoutError::Disconnected) => return Err(RecvError),
            }
        }
    }
}

impl<R: Read + Send + 'static> BatchReader<R> {
    /// Creates a batch reader with one dedicated inflate thread per available CPU and otherwise
    /// default [`ReaderBuilder`] settings.
    ///
    /// # Errors
    ///
    /// As for [`ReaderBuilder::build_batch_reader`].
    pub fn new(inner: R) -> io::Result<Self> {
        ReaderBuilder::new().build_batch_reader(inner)
    }

    /// Creates a batch reader with `worker_count` dedicated inflate threads and otherwise default
    /// [`ReaderBuilder`] settings.
    ///
    /// # Errors
    ///
    /// As for [`ReaderBuilder::build_batch_reader`].
    pub fn with_worker_count(worker_count: NonZeroUsize, inner: R) -> io::Result<Self> {
        ReaderBuilder::new()
            .set_worker_count(worker_count)
            .build_batch_reader(inner)
    }

    fn recv_next_slot(&mut self) -> io::Result<Option<BatchSlot>> {
        if let Some((kind, msg)) = &self.failed {
            return Err(io::Error::new(*kind, msg.clone()));
        }
        if self.eof {
            return Ok(None);
        }

        loop {
            let res = match &mut self.engine {
                Engine::Streaming(s) => s.next_slot(),
                #[cfg(any(unix, windows))]
                Engine::Positioned(p) => p.next_slot(),
            };
            match res {
                Ok(Some(slot)) => {
                    if slot.inflated.is_empty() {
                        self.recycle(slot);
                        continue;
                    }
                    return Ok(Some(slot));
                },
                Ok(None) => {
                    self.eof = true;
                    self.eof_status.set(match &self.engine {
                        Engine::Streaming(s) => s.eof_block_missing,
                        #[cfg(any(unix, windows))]
                        Engine::Positioned(p) => p.eof_block_missing(),
                    });
                    return Ok(None);
                },
                Err(e) => {
                    self.failed = Some((e.kind(), e.to_string()));
                    match &mut self.engine {
                        Engine::Streaming(s) => s.aborted.store(true, Ordering::Relaxed),
                        #[cfg(any(unix, windows))]
                        Engine::Positioned(p) => p.abort(),
                    }
                    return Err(e);
                },
            }
        }
    }

    /// Returns a batch buffer to the engine for reuse.
    pub(super) fn recycle(&mut self, slot: BatchSlot) {
        match &mut self.engine {
            #[cfg(any(unix, windows))]
            Engine::Positioned(p) => p.recycle_slot(slot),
            Engine::Streaming(_) => {
                if let Some(ref tx) = self.recycle_tx {
                    let _ = tx.send(slot);
                }
            },
        }
    }

    /// Sets the scanner run on each batch inflated after this call; see
    /// [`ReaderBuilder::set_batch_scanner`].
    ///
    /// Batches inflated before the call, which can include batches not yet returned, carry no
    /// marks.
    ///
    /// # Errors
    ///
    /// Returns `scanner` unchanged if a scanner is already set, by the builder or an earlier call;
    /// the existing scanner stays in place.
    pub fn set_batch_scanner(&self, scanner: BatchScanner) -> Result<(), BatchScanner> {
        self.scanner.set(scanner)
    }

    /// Advances to the next non-empty [`InflatedBatch`] borrowed from this reader.
    ///
    /// Returns `Ok(None)` at end of input. The batch returned by the preceding call is handed back
    /// to the reader for reuse.
    ///
    /// # Errors
    ///
    /// Returns an error if reading the underlying stream fails, if the input is not valid BGZF
    /// (invalid header or `BSIZE`, truncated final block, or, with
    /// [`ReaderBuilder::set_require_eof_block(true)`](ReaderBuilder::set_require_eof_block), no
    /// empty end-of-file marker block after the last block holding data), or if a block fails to
    /// inflate, its
    /// inflated length differs from `ISIZE`, or (when enabled) its CRC-32 does not match. After an
    /// error every later call returns an error.
    pub fn next_batch(&mut self) -> io::Result<Option<&InflatedBatch>> {
        if let Some(prev) = self.current.take() {
            self.recycle(prev);
        }
        match self.recv_next_slot()? {
            Some(slot) => {
                self.current = Some(slot);
                Ok(self.current.as_ref().map(|s| &s.inflated))
            },
            None => Ok(None),
        }
    }

    /// Returns the next non-empty batch as an [`OwnedBatch`] that can be moved to another thread.
    ///
    /// Returns `Ok(None)` at end of input. The batch's buffers return to the reader when the
    /// handle is dropped.
    ///
    /// # Errors
    ///
    /// Same conditions as [`next_batch`](Self::next_batch).
    pub fn next_owned_batch(&mut self) -> io::Result<Option<OwnedBatch>> {
        if let Some(prev) = self.current.take() {
            self.recycle(prev);
        }
        match self.recv_next_slot()? {
            Some(slot) => {
                let recycle_tx = self
                    .recycle_tx
                    .as_ref()
                    .expect("recycle channel open")
                    .clone();
                Ok(Some(OwnedBatch {
                    slot: Some(slot),
                    recycle_tx,
                }))
            },
            None => Ok(None),
        }
    }

    /// Stops the background threads and returns the underlying reader.
    ///
    /// With streaming reads the I/O thread reads ahead of the consumer, so the position of the
    /// returned reader is unspecified. Positioned reads leave the position of a
    /// [`File`](std::fs::File) where it was when the reader was built.
    ///
    /// # Panics
    ///
    /// Panics if the background I/O thread panicked.
    pub fn finish(mut self) -> R {
        self.stop();
        match &mut self.engine {
            Engine::Streaming(s) => s
                .reader_handle
                .take()
                .expect("reader handle should exist")
                .join()
                .expect("BGZF reader thread panicked"),
            #[cfg(any(unix, windows))]
            Engine::Positioned(p) => p.take_inner(),
        }
    }
}

impl<R> BatchReader<R> {
    /// Returns the Rayon pool running the inflate jobs, if the reader was built with
    /// [`ReaderBuilder::set_rayon_pool`](crate::ReaderBuilder::set_rayon_pool).
    #[cfg(feature = "rayon")]
    pub fn rayon_pool(&self) -> Option<&Arc<rayon::ThreadPool>> {
        self.help_pool.as_ref()
    }

    /// Returns `true` if the reader reads its input with positioned reads, `false` if a
    /// background I/O thread streams it; see [`ReaderBuilder::set_positioned_reads`].
    pub fn uses_positioned_reads(&self) -> bool {
        match self.engine {
            Engine::Streaming(_) => false,
            #[cfg(any(unix, windows))]
            Engine::Positioned(_) => true,
        }
    }

    /// Returns `true` if the reader has returned the end of the input and the input ended right
    /// after a block holding data, without an empty block such as the BGZF end-of-file marker.
    ///
    /// The batches returned are complete up to that block, but the stream may have been cut
    /// short at a block boundary; htslib warns about such input. Returns `false` before the end
    /// of the input, for empty input, and after an error. With
    /// [`ReaderBuilder::set_require_eof_block`] set to `true` such input is an error instead.
    pub fn eof_block_missing(&self) -> bool {
        self.eof_status.eof_block_missing()
    }

    /// Returns a handle that reports what [`eof_block_missing`](Self::eof_block_missing) does,
    /// and stays valid after this reader is moved or consumed.
    pub fn eof_block_status(&self) -> EofBlockStatus {
        self.eof_status.clone()
    }

    /// Stops the background work and drops the batches held by the reader.
    fn stop(&mut self) {
        self.current = None;
        self.recycle_tx.take();
        match &mut self.engine {
            Engine::Streaming(s) => s.stop_workers(),
            #[cfg(any(unix, windows))]
            Engine::Positioned(p) => p.stop(),
        }
    }
}

impl<R> Streaming<R> {
    #[inline]
    fn recv_done(&self) -> Result<StreamMsg, crossbeam_channel::RecvError> {
        #[cfg(feature = "rayon")]
        if let Some(pool) = &self.help_pool
            && pool.current_thread_index().is_some()
        {
            return recv_while_helping(&self.done_rx);
        }
        self.done_rx.recv()
    }

    /// Returns the next batch in stream order, which can be empty, `Ok(None)` at the end of the
    /// input, or the first error in stream order.
    fn next_slot(&mut self) -> io::Result<Option<BatchSlot>> {
        let mask = self.pending.len() - 1;
        loop {
            let idx = (self.next_seq as usize) & mask;
            if let Some(res) = self.pending[idx].take() {
                self.pending_count -= 1;
                self.next_seq += 1;
                return res.map(Some);
            }
            if self.eof_seq == Some(self.next_seq) {
                if self.pending_count == 0 {
                    return Ok(None);
                }
                return Err(io::Error::other(
                    "BGZF background reader produced unexpected batches after EOF",
                ));
            }
            if self
                .io_err
                .as_ref()
                .is_some_and(|(seq, _)| *seq == self.next_seq)
            {
                let (_, e) = self.io_err.take().expect("io_err present");
                return Err(e);
            }
            match self.recv_done() {
                Ok(StreamMsg::Batch(seq, res)) if seq == self.next_seq => {
                    self.next_seq += 1;
                    return res.map(Some);
                },
                Ok(StreamMsg::Batch(seq, res)) => {
                    let slot_idx = (seq as usize) & mask;
                    debug_assert!(self.pending[slot_idx].is_none());
                    self.pending[slot_idx] = Some(res);
                    self.pending_count += 1;
                },
                Ok(StreamMsg::Eof(seq, missing)) => {
                    self.eof_seq = Some(seq);
                    self.eof_block_missing = missing;
                },
                Ok(StreamMsg::IoError(seq, e)) => {
                    if self.io_err.is_none() {
                        self.io_err = Some((seq, e));
                    }
                },
                Err(_) => {
                    if let Some((_, e)) = self.io_err.take() {
                        return Err(e);
                    }
                    if self.eof_seq == Some(self.next_seq) && self.pending_count == 0 {
                        return Ok(None);
                    }
                    return Err(io::Error::other(
                        "BGZF background reader stopped unexpectedly",
                    ));
                },
            }
        }
    }

    /// Signals the background threads to stop and joins the dedicated inflate workers.
    ///
    /// The wait blocks without spinning. It ends once the I/O thread stops, which can take until
    /// a blocked `read` on the underlying reader returns.
    fn stop_workers(&mut self) {
        self.aborted.store(true, Ordering::Relaxed);
        self.stop_tx.take();
        for slot in &mut self.pending {
            *slot = None;
        }
        self.pending_count = 0;
        if !self.worker_handles.is_empty() {
            // Only the workers hold senders of `done_rx`: draining it until it disconnects
            // unblocks workers waiting to send and returns once all of them have exited.
            while self.done_rx.recv().is_ok() {}
            for h in self.worker_handles.drain(..) {
                let _ = h.join();
            }
        }
        while self.done_rx.try_recv().is_ok() {}
    }
}

impl<R> Drop for BatchReader<R> {
    fn drop(&mut self) {
        self.stop();
        if let Engine::Streaming(s) = &mut self.engine
            && let Some(h) = s.reader_handle.take()
        {
            let _ = h.join();
        }
    }
}
