//! Ordered parallel rewriting of batches: [`ParallelReader::par_transform`] and
//! [`ParallelReader::par_transform_on_pool`].

use std::collections::BTreeMap;
use std::io::{self, Write};
use std::sync::{Arc, Condvar, Mutex, mpsc};
use std::thread;
use std::time::Duration;

use super::{CallbackPanic, ParallelReader, ZeroCopyBatch, default_pool};
use crate::writer::Writer;

/// Written batches and whether the writer has stopped, shared by the stages of
/// [`ParallelReader::par_transform_on_pool`].
type Progress = (Mutex<(u64, bool)>, Condvar);

/// Marks a transform pipeline as stopped when dropped, waking a coordinator that waits for room
/// in the in-flight window. Dropped on every path where a batch does not reach the writer, and
/// when the writer ends.
struct StopOnDrop<'a>(&'a Progress);

impl Drop for StopOnDrop<'_> {
    fn drop(&mut self) {
        let (lock, cvar) = self.0;
        lock.lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .1 = true;
        cvar.notify_all();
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
        let progress: Progress = (Mutex::new((0, false)), Condvar::new());
        let panic = CallbackPanic::default();

        let res = thread::scope(|scope| {
            // Created inside the scope so that unwinding drops `tx`, which ends the writer.
            let (tx, rx) = mpsc::channel::<(u64, Vec<u8>)>();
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
                    while let Some(bytes) = pending.remove(&next) {
                        if level.is_some() {
                            writer.write_bgzf_blocks(&bytes)?;
                        } else {
                            writer.write_all(&bytes)?;
                        }
                        next += 1;
                        let (lock, cvar) = progress;
                        lock.lock()
                            .unwrap_or_else(std::sync::PoisonError::into_inner)
                            .0 = next;
                        cvar.notify_all();
                    }
                }
                Ok(())
            })?;

            let admit = |seq: u64| {
                let (lock, cvar) = progress;
                let mut state = lock
                    .lock()
                    .unwrap_or_else(std::sync::PoisonError::into_inner);
                loop {
                    if state.1 {
                        return false;
                    }
                    if seq < state.0 + max_in_flight {
                        return true;
                    }
                    if on_pool {
                        // The coordinator runs on a worker of `pool`: run pending batches while
                        // waiting, since they are what the writer waits for.
                        drop(state);
                        if rayon::yield_now() != Some(rayon::Yield::Executed) {
                            thread::sleep(Duration::from_micros(200));
                        }
                        state = lock
                            .lock()
                            .unwrap_or_else(std::sync::PoisonError::into_inner);
                    } else {
                        state = cvar
                            .wait(state)
                            .unwrap_or_else(std::sync::PoisonError::into_inner);
                    }
                }
            };
            let transform = move |seq: u64, batch: &ZeroCopyBatch| {
                // A batch that fails or panics never reaches the writer, so the writer can never
                // pass it; mark the pipeline stopped so that `admit` stops waiting.
                let stop = StopOnDrop(progress);
                let mut out = Vec::with_capacity(batch_bytes_hint(batch));
                panic.call(|| f(batch, &mut out))?;
                let bytes = match level {
                    Some(level) => {
                        let mut blocks = Vec::with_capacity(out.len() / 2 + 64);
                        okazaki_bgzf::encode_blocks(level, &out, &mut blocks)?;
                        blocks
                    },
                    None => out,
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

/// Bytes of record text in `batch`, an estimate of the output of a transform.
fn batch_bytes_hint(batch: &ZeroCopyBatch) -> usize {
    batch
        .iter()
        .map(|r| r.head().len() + 2 * r.sequence().len() + 6)
        .sum()
}
