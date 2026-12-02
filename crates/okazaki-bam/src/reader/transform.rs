//! Parallel read-transform-write pipeline over [`ZeroCopyBatch`]es.

use std::io::{self, Read, Write};
use std::sync::{Condvar, Mutex, mpsc};

use okazaki_bgzf::{CompressionLevel, MultithreadedReader as BgzfMtReader};
use okazaki_sam::Header;

use super::{Reader, ZeroCopyBatch, default_pool};

/// Marks an [`Reader::into_par_transform`] pipeline as stopped when dropped, waking a reader
/// that waits for room in the in-flight window.
struct StopOnDrop<'a>(&'a (Mutex<(u64, bool)>, Condvar));

impl Drop for StopOnDrop<'_> {
    fn drop(&mut self) {
        let (lock, cvar) = self.0;
        lock.lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .1 = true;
        cvar.notify_all();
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
    /// Returns the first error from `f`, from reading or validating the input, from compressing,
    /// or from writing to `out`. Output written before the error is incomplete.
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
        // Batches written so far, and whether the writer has stopped.
        let progress = (Mutex::new((0u64, false)), Condvar::new());
        std::thread::scope(|scope| {
            // Created inside the scope so that unwinding drops `tx`, which ends the writer.
            let (tx, rx) = mpsc::channel::<(u64, Vec<u8>)>();
            let progress = &progress;
            let writer = std::thread::Builder::new()
                .name("okazaki-bam-wr".into())
                .spawn_scoped(scope, move || -> io::Result<W> {
                    let mut pending = std::collections::BTreeMap::new();
                    let mut next = 0u64;
                    let result = (|| {
                        for (seq, bytes) in rx {
                            pending.insert(seq, bytes);
                            while let Some(bytes) = pending.remove(&next) {
                                out.write_all(&bytes)?;
                                next += 1;
                                let (lock, cvar) = progress;
                                lock.lock().unwrap().0 = next;
                                cvar.notify_all();
                            }
                        }
                        Ok(())
                    })();
                    let (lock, cvar) = progress;
                    lock.lock().unwrap().1 = true;
                    cvar.notify_all();
                    result.map(|()| out)
                })
                .expect("failed to spawn the BAM writer thread");
            let read = self.par_batches(
                pool,
                |seq| {
                    let (lock, cvar) = progress;
                    let mut state = lock.lock().unwrap();
                    while !state.1 && seq >= state.0 + max_in_flight {
                        state = cvar.wait(state).unwrap();
                    }
                    !state.1
                },
                |seq, batch| {
                    // A batch that fails or panics never reaches the writer, so the writer can
                    // never pass it; mark the pipeline stopped so that `admit` stops waiting.
                    let stop = StopOnDrop(progress);
                    let mut framed = Vec::with_capacity(batch.raw_len_hint());
                    f(batch, &mut framed)?;
                    let mut blocks = Vec::with_capacity(framed.len() / 2 + 64);
                    okazaki_bgzf::encode_blocks(level, &framed, &mut blocks)?;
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
