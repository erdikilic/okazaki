//! Ordered parallel rewriting of batches: [`ParallelReader::par_transform`] and
//! [`ParallelReader::par_transform_on_pool`].

use std::cell::RefCell;
use std::collections::BTreeMap;
use std::io::{self, Write};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Condvar, Mutex};
use std::thread;
use std::time::Duration;

use super::{CallbackPanic, ParallelReader, ZeroCopyBatch, default_pool};
use crate::writer::Writer;

/// Upper bound on capacity retained in the worker thread-local formatting buffer.
const MAX_TL_OUT_CAP: usize = 16 << 20;

thread_local! {
    /// Reusable uncompressed formatting scratch buffer for BGZF transform workers.
    static TRANSFORM_OUT: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
}

/// Borrows the thread-local formatting buffer and returns its capacity on drop, including on
/// error or unwind.
struct TlOutGuard {
    buf: Vec<u8>,
}

impl TlOutGuard {
    fn take(hint: usize) -> Self {
        let mut buf = TRANSFORM_OUT
            .try_with(|cell| {
                cell.try_borrow_mut()
                    .map_or_default(|mut slot| std::mem::take(&mut *slot))
            })
            .unwrap_or_default();
        buf.clear();
        if buf.capacity() < hint {
            buf.reserve(hint);
        }
        Self { buf }
    }
}

impl Drop for TlOutGuard {
    fn drop(&mut self) {
        let mut buf = std::mem::take(&mut self.buf);
        buf.clear();
        if buf.capacity() <= MAX_TL_OUT_CAP {
            let _ = TRANSFORM_OUT.try_with(|cell| {
                if let Ok(mut slot) = cell.try_borrow_mut()
                    && buf.capacity() > slot.capacity()
                {
                    *slot = buf;
                }
            });
        }
    }
}

/// Written batch progress and stop state shared by the stages of
/// [`ParallelReader::par_transform_on_pool`].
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

    fn mark_written(&self, next: u64) {
        self.written_seq.store(next, Ordering::SeqCst);
        std::sync::atomic::fence(Ordering::SeqCst);
        if self.admit_waiting.load(Ordering::Acquire) {
            let _guard = self
                .wait
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            self.cvar.notify_all();
        }
    }

    fn stop(&self) {
        self.stopped.store(true, Ordering::SeqCst);
        std::sync::atomic::fence(Ordering::SeqCst);
        if self.admit_waiting.load(Ordering::Acquire) {
            let _guard = self
                .wait
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            self.cvar.notify_all();
        }
    }
}

/// Marks a transform pipeline as stopped when dropped, waking a coordinator that waits for room
/// in the in-flight window. Dropped on every path where a batch does not reach the writer, and
/// when the writer ends.
struct StopOnDrop<'a>(&'a TransformProgress);

impl Drop for StopOnDrop<'_> {
    fn drop(&mut self) {
        self.0.stop();
    }
}

impl ParallelReader {
    /// Rewrites every batch of records with `f` in parallel and writes the output to `writer` in
    /// input order, on a pool with one thread per available CPU created for this call; see
    /// [`par_transform_on_pool`](Self::par_transform_on_pool).
    ///
    /// # Errors
    ///
    /// As for [`par_transform_on_pool`](Self::par_transform_on_pool), and an error if the pool
    /// cannot be created.
    pub fn par_transform<W, F>(&self, writer: &mut Writer<W>, f: F) -> io::Result<()>
    where
        W: Write + Send,
        F: Fn(&ZeroCopyBatch, &mut Vec<u8>) -> io::Result<()> + Sync,
    {
        self.par_transform_on_pool(&default_pool()?, writer, f)
    }

    /// Rewrites every batch of records with `f` in parallel on `pool` and writes the output to
    /// `writer` in input order.
    ///
    /// `f` receives one [`ZeroCopyBatch`] and appends formatted FASTQ text for it to the buffer
    /// it is given, for example with [`append_fastq_ascii`](crate::append_fastq_ascii); it may
    /// drop, edit, or add records. With BGZF output (including gzip output compressed on several
    /// threads), each batch's output is compressed on `pool` and passed to
    /// [`Writer::write_bgzf_blocks`]; otherwise it is compressed by `writer`. One extra thread
    /// writes the outputs in input order, while the calling thread reads input. At most a
    /// bounded number of batches are in flight, so memory use does not grow with the input.
    ///
    /// Input is decoded as for [`par_for_each_batch_on_pool`](Self::par_for_each_batch_on_pool),
    /// except that plain gzip is inflated in parallel into an ordered stream by
    /// [`okazaki_bgzf::parallel_gz::Reader`]. `writer` is not finished, so several inputs can be
    /// written to one output; call [`Writer::finish`] afterwards.
    ///
    /// May be called from a worker thread of `pool`. If `f` panics, processing stops as after an
    /// error and the panic resumes on the calling thread once the batches in flight are done.
    ///
    /// # Errors
    ///
    /// Returns the first error from reading, decompressing or parsing the input (as for
    /// [`par_for_each_batch_on_pool`](Self::par_for_each_batch_on_pool)), from `f`, from
    /// compressing, or from writing. Output written before the error is incomplete.
    ///
    /// # Example
    ///
    /// ```
    /// use okazaki_fastq::{ParallelReader, Writer, append_fastq_ascii};
    ///
    /// let dir = std::env::temp_dir();
    /// let input = dir.join(format!("okazaki-transform-doc-{}.fq", std::process::id()));
    /// std::fs::write(
    ///     &input,
    ///     b"@r1\nACGTN\n+\nIIII#\n@r2\nNNNN\n+\n####\n@r3\nGG\n+\nII\n",
    /// )?;
    ///
    /// // Keep reads with at most one N, in input order.
    /// let mut writer = Writer::new(Vec::new());
    /// ParallelReader::from_path(&input)?.par_transform(&mut writer, |batch, out| {
    ///     for rec in batch.iter() {
    ///         if rec.sequence().iter().filter(|&&b| b == b'N').count() <= 1 {
    ///             append_fastq_ascii(out, rec.head(), rec.sequence(), rec.quality_scores());
    ///         }
    ///     }
    ///     Ok(())
    /// })?;
    /// assert_eq!(writer.finish()?, b"@r1\nACGTN\n+\nIIII#\n@r3\nGG\n+\nII\n");
    /// # std::fs::remove_file(&input)?;
    /// # Ok::<(), std::io::Error>(())
    /// ```
    pub fn par_transform_on_pool<W, F>(
        &self,
        pool: &Arc<rayon::ThreadPool>,
        writer: &mut Writer<W>,
        f: F,
    ) -> io::Result<()>
    where
        W: Write + Send,
        F: Fn(&ZeroCopyBatch, &mut Vec<u8>) -> io::Result<()> + Sync,
    {
        let level = writer.bgzf_level();
        let max_in_flight = 4 * pool.current_num_threads().max(1) as u64 + 4;
        let on_pool = pool.current_thread_index().is_some();
        let progress = TransformProgress::new();
        let panic = CallbackPanic::default();

        let res = thread::scope(|scope| {
            // Created inside the scope so that unwinding drops `tx`, which ends the writer.
            let (tx, rx) = crossbeam_channel::unbounded::<(u64, Vec<u8>)>();
            let (recycle_tx, recycle_rx) =
                crossbeam_channel::bounded::<Vec<u8>>(max_in_flight as usize + 4);
            let (progress, panic, f) = (&progress, &panic, &f);
            let writer_thread = thread::Builder::new().name("okazaki-fq-wr".into());
            let written = writer_thread.spawn_scoped(scope, move || -> io::Result<()> {
                // Marks the pipeline stopped however the writer ends, including by a panic of
                // `writer`, so that `admit` never waits for a writer that is gone.
                let _stop = StopOnDrop(progress);
                let mut pending = BTreeMap::new();
                let mut next = 0u64;
                for (seq, bytes) in rx {
                    pending.insert(seq, bytes);
                    while let Some(mut bytes) = pending.remove(&next) {
                        if level.is_some() {
                            writer.write_bgzf_blocks(&bytes)?;
                        } else {
                            writer.write_all(&bytes)?;
                        }
                        bytes.clear();
                        let _ = recycle_tx.try_send(bytes);
                        next += 1;
                        progress.mark_written(next);
                    }
                }
                Ok(())
            })?;

            let admit = |seq: u64| loop {
                if progress.stopped.load(Ordering::Acquire) {
                    return false;
                }
                if seq < progress.written_seq.load(Ordering::Acquire) + max_in_flight {
                    return true;
                }
                if on_pool {
                    // The coordinator runs on a worker of `pool`: run pending batches while
                    // waiting, since they are what the writer waits for.
                    if rayon::yield_now() != Some(rayon::Yield::Executed) {
                        thread::sleep(Duration::from_micros(200));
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
            };
            let transform = move |seq: u64, batch: &ZeroCopyBatch| {
                // A batch that fails or panics never reaches the writer, so the writer can never
                // pass it; mark the pipeline stopped so that `admit` stops waiting.
                let stop = StopOnDrop(progress);
                let hint = batch.byte_len();
                let bytes = match level {
                    Some(level) => {
                        let mut out_guard = TlOutGuard::take(hint);
                        panic.call(|| f(batch, &mut out_guard.buf))?;
                        let mut blocks = recycle_rx
                            .try_recv()
                            .unwrap_or_else(|_| Vec::with_capacity(out_guard.buf.len() / 2 + 64));
                        blocks.clear();
                        okazaki_bgzf::encode_blocks(level, &out_guard.buf, &mut blocks)?;
                        blocks
                    },
                    None => {
                        let mut out = recycle_rx
                            .try_recv()
                            .unwrap_or_else(|_| Vec::with_capacity(hint));
                        out.clear();
                        out.reserve(hint);
                        panic.call(|| f(batch, &mut out))?;
                        out
                    },
                };
                std::mem::forget(stop);
                // The writer only disconnects after an error, which is reported below.
                let _ = tx.send((seq, bytes));
                Ok(())
            };
            let read = self.run(pool, transform, admit, true);
            let written = written
                .join()
                .map_err(|_| io::Error::other("FASTQ writer thread panicked"))?;
            read?;
            written
        });
        panic.resume();
        res
    }
}
