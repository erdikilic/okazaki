//! Parallel read-transform-write pipeline over [`ZeroCopyBatch`]es.

use std::cell::Cell;
use std::io::{self, Read, Write};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Condvar, Mutex};
use std::time::Duration;

use okazaki_bgzf::{CompressionLevel, MultithreadedReader as BgzfMtReader};
use okazaki_sam::Header;

use super::{Reader, ZeroCopyBatch, default_pool};

/// Upper bound on capacity retained in reusable worker framing and block buffers.
const MAX_REUSABLE_BUF_CAP: usize = 16 << 20;

thread_local! {
    /// Reusable uncompressed BAM framing scratch buffer for transform workers.
    static TRANSFORM_FRAMED: Cell<Vec<u8>> = const { Cell::new(Vec::new()) };
}

/// Borrows the thread-local framing buffer using [`Cell::take`] (safe under Rayon work-stealing
/// re-entrancy) and returns its capacity on drop, including on error or unwind.
struct TlFramedGuard {
    buf: Vec<u8>,
}

impl TlFramedGuard {
    fn take(hint: usize) -> Self {
        let mut buf = TRANSFORM_FRAMED.try_with(Cell::take).unwrap_or_default();
        buf.clear();
        if buf.capacity() < hint {
            buf.reserve(hint);
        }
        Self { buf }
    }
}

impl Drop for TlFramedGuard {
    fn drop(&mut self) {
        let mut buf = std::mem::take(&mut self.buf);
        buf.clear();
        if buf.capacity() <= MAX_REUSABLE_BUF_CAP {
            let _ = TRANSFORM_FRAMED.try_with(|cell| {
                let prev = cell.take();
                if buf.capacity() > prev.capacity() {
                    cell.set(buf);
                } else {
                    cell.set(prev);
                }
            });
        }
    }
}

/// Written batch progress and stop state shared across stages of
/// [`Reader::into_par_transform_on_pool`].
struct TransformProgress {
    written_seq: AtomicU64,
    stopped: AtomicBool,
    admit_waiting: AtomicBool,
    wait: Mutex<()>,
    cvar: Condvar,
}

impl TransformProgress {
    fn new() -> Self {
        Self {
            written_seq: AtomicU64::new(0),
            stopped: AtomicBool::new(false),
            admit_waiting: AtomicBool::new(false),
            wait: Mutex::new(()),
            cvar: Condvar::new(),
        }
    }

    #[inline]
    fn mark_written(&self, next: u64) {
        self.written_seq.store(next, Ordering::SeqCst);
        if self.admit_waiting.load(Ordering::SeqCst) {
            let _guard = self
                .wait
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            self.cvar.notify_all();
        }
    }

    fn stop(&self) {
        self.stopped.store(true, Ordering::SeqCst);
        if self.admit_waiting.load(Ordering::SeqCst) {
            let _guard = self
                .wait
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            self.cvar.notify_all();
        }
    }
}

/// Marks an [`Reader::into_par_transform`] pipeline as stopped when dropped, waking a reader
/// that waits for room in the in-flight window.
struct StopOnDrop<'a>(&'a TransformProgress);

impl Drop for StopOnDrop<'_> {
    fn drop(&mut self) {
        self.0.stop();
    }
}

impl<R: Read + Send + 'static> Reader<BgzfMtReader<R>> {
    /// Consumes the reader, rewrites every batch of records with `f` in parallel, and writes the
    /// result as a BGZF-compressed BAM file to `out`; see [`into_par_transform_on_pool`].
    ///
    /// Runs on the Rayon pool of the BGZF reader when it was built on one (as with
    /// [`ReaderBuilder::set_rayon_pool`](crate::ReaderBuilder::set_rayon_pool)), and otherwise on
    /// a pool with one thread per available CPU created for this call.
    ///
    /// # Errors
    ///
    /// As for [`into_par_transform_on_pool`], and an error if the pool cannot be created.
    ///
    /// [`into_par_transform_on_pool`]: Self::into_par_transform_on_pool
    pub fn into_par_transform<W, F>(
        self,
        header: &Header,
        level: CompressionLevel,
        out: W,
        f: F,
    ) -> io::Result<W>
    where
        W: Write + Send,
        F: Fn(&ZeroCopyBatch, &mut Vec<u8>) -> io::Result<()> + Sync,
    {
        match self.inner.rayon_pool().cloned() {
            Some(pool) => self.into_par_transform_on_pool(&pool, header, level, out, f),
            None => self.into_par_transform_on_pool(&default_pool()?, header, level, out, f),
        }
    }

    /// Consumes the reader, rewrites every batch of records with `f` in parallel across `pool`,
    /// and writes the result as a BGZF-compressed BAM file to `out`, in stream order.
    ///
    /// `f` receives one [`ZeroCopyBatch`] and appends the output records for it, each framed
    /// with its 4-byte `block_size` prefix (see [`RecordEditor::write_framed_into`] and
    /// [`RecordRef::write_framed_into`]), to the buffer it is given; it may drop, edit, or add
    /// records. Each batch's output is compressed on the pool at `level`. The calling thread
    /// reads input, and one extra thread writes the BAM header (`header`), the compressed
    /// batches in input order, and the BGZF end-of-file marker. At most a bounded number of
    /// batches are in flight, so memory use does not grow with the input.
    ///
    /// Returns `out` after a successful write.
    ///
    /// # Errors
    ///
    /// Returns the first error from `f`, from reading or validating the input (including
    /// [`io::ErrorKind::InvalidData`] for a `block_size` above `i32::MAX`, the htslib limit),
    /// from compressing, or from writing to `out`, and any error from spawning the writer thread
    /// (then `out` holds only the header and is dropped). Output written before the error is
    /// incomplete.
    ///
    /// [`RecordEditor::write_framed_into`]: crate::RecordEditor::write_framed_into
    /// [`RecordRef::write_framed_into`]: crate::RecordRef::write_framed_into
    pub fn into_par_transform_on_pool<W, F>(
        self,
        pool: &rayon::ThreadPool,
        header: &Header,
        level: CompressionLevel,
        mut out: W,
        f: F,
    ) -> io::Result<W>
    where
        W: Write + Send,
        F: Fn(&ZeroCopyBatch, &mut Vec<u8>) -> io::Result<()> + Sync,
    {
        let mut header_bytes = Vec::new();
        crate::writer::write_header(&mut header_bytes, header)?;
        let mut blocks = Vec::new();
        okazaki_bgzf::encode_blocks(level, &header_bytes, &mut blocks)?;
        out.write_all(&blocks)?;

        let max_in_flight = 4 * pool.current_num_threads().max(1) as u64 + 4;
        let ring_len = (max_in_flight as usize).next_power_of_two();
        let ring_mask = ring_len - 1;
        let on_pool = pool.current_thread_index().is_some();
        let progress = TransformProgress::new();

        std::thread::scope(|scope| {
            // Created inside the scope so that unwinding drops `tx`, which ends the writer.
            let (tx, rx) = crossbeam_channel::unbounded::<(u64, Vec<u8>)>();
            let (recycle_tx, recycle_rx) =
                crossbeam_channel::bounded::<Vec<u8>>(max_in_flight as usize + 4);
            let progress = &progress;
            let writer = std::thread::Builder::new()
                .name("okazaki-bam-wr".into())
                .spawn_scoped(scope, move || -> io::Result<W> {
                    let _stop = StopOnDrop(progress);
                    let mut ring: Vec<Option<Vec<u8>>> = vec![None; ring_len];
                    let mut next = 0u64;
                    for (seq, bytes) in rx {
                        let slot = (seq as usize) & ring_mask;
                        debug_assert!(ring[slot].is_none());
                        ring[slot] = Some(bytes);
                        while let Some(mut bytes) = ring[(next as usize) & ring_mask].take() {
                            out.write_all(&bytes)?;
                            bytes.clear();
                            if bytes.capacity() <= MAX_REUSABLE_BUF_CAP {
                                let _ = recycle_tx.try_send(bytes);
                            }
                            next += 1;
                            progress.mark_written(next);
                        }
                    }
                    Ok(out)
                })
                .map_err(|e| {
                    io::Error::new(
                        e.kind(),
                        format!("failed to spawn the BAM writer thread: {e}"),
                    )
                })?;

            let read = self.par_batches(
                pool,
                |seq| loop {
                    if progress.stopped.load(Ordering::Acquire) {
                        return false;
                    }
                    if seq < progress.written_seq.load(Ordering::Acquire) + max_in_flight {
                        return true;
                    }
                    if on_pool {
                        // The coordinator runs on a worker of `pool`: drive pending tasks while
                        // waiting so a small or single-threaded pool cannot deadlock.
                        if pool.yield_now() != Some(rayon::Yield::Executed) {
                            std::thread::sleep(Duration::from_micros(200));
                        }
                    } else {
                        let guard = progress
                            .wait
                            .lock()
                            .unwrap_or_else(std::sync::PoisonError::into_inner);
                        progress.admit_waiting.store(true, Ordering::SeqCst);
                        if !progress.stopped.load(Ordering::SeqCst)
                            && seq >= progress.written_seq.load(Ordering::SeqCst) + max_in_flight
                        {
                            let _guard = progress
                                .cvar
                                .wait(guard)
                                .unwrap_or_else(std::sync::PoisonError::into_inner);
                        }
                        progress.admit_waiting.store(false, Ordering::Release);
                    }
                },
                |seq, batch| {
                    // A batch that fails or panics never reaches the writer, so the writer can
                    // never pass it; mark the pipeline stopped so that `admit` stops waiting.
                    let stop = StopOnDrop(progress);
                    let mut framed = TlFramedGuard::take(batch.raw_len_hint());
                    f(batch, &mut framed.buf)?;
                    let mut blocks = recycle_rx
                        .try_recv()
                        .unwrap_or_else(|_| Vec::with_capacity(framed.buf.len() / 2 + 64));
                    blocks.clear();
                    okazaki_bgzf::encode_blocks(level, &framed.buf, &mut blocks)?;
                    std::mem::forget(stop);
                    // The writer only disconnects after an error, which is reported below.
                    let _ = tx.send((seq, blocks));
                    Ok(())
                },
            );
            drop(tx);
            let written = writer
                .join()
                .map_err(|_| io::Error::other("BAM writer thread panicked"))?;
            read?;
            let mut out = written?;
            out.write_all(&okazaki_bgzf::EOF_BLOCK)?;
            out.flush()?;
            Ok(out)
        })
    }
}
