//! [`RecordBatch`] arenas: batched reads, batch iteration and parallel processing of copied
//! batches.

use std::io::{self, BufRead};
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, Ordering};

use super::{Reader, append_exact_bufread, default_pool, read_block_size_bufread};
use crate::record::{RecordRef, validate_record_bytes};

/// A contiguous arena of validated raw BAM records.
///
/// Framed records (each with its 4-byte `block_size` prefix followed by the record body) are
/// stored back to back in one byte buffer with an offset table, so filling a batch copies
/// complete record runs contiguously without a heap allocation per record. Records are kept in
/// stream order.
#[derive(Debug, Clone)]
pub struct RecordBatch {
    data: Vec<u8>,
    /// Start byte offset of each framed record (`offsets.len() == record_count + 1`).
    offsets: Vec<usize>,
}

impl Default for RecordBatch {
    fn default() -> Self {
        Self::with_capacity(1 << 20, 1024)
    }
}

impl RecordBatch {
    /// Creates an empty batch with pre-allocated byte and record capacities.
    pub fn with_capacity(byte_cap: usize, record_cap: usize) -> Self {
        let mut offsets = Vec::with_capacity(record_cap + 1);
        offsets.push(0);
        Self {
            data: Vec::with_capacity(byte_cap),
            offsets,
        }
    }

    /// Clears the batch while retaining allocated capacity for reuse.
    #[inline]
    pub fn clear(&mut self) {
        self.data.clear();
        self.offsets.clear();
        self.offsets.push(0);
    }

    /// Number of BAM records in this batch.
    #[inline]
    pub fn len(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    /// Returns `true` if the batch holds no records.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Total raw BAM record bytes stored in this batch (excluding 4-byte `block_size` prefixes).
    #[inline]
    pub fn raw_bytes_len(&self) -> usize {
        self.data.len() - self.len() * 4
    }

    /// Returns record `index` as a [`RecordRef`] borrowing from the batch, or `None` if
    /// `index >= self.len()`.
    #[inline]
    pub fn get(&self, index: usize) -> Option<RecordRef<'_>> {
        if index >= self.len() {
            return None;
        }
        let s = self.offsets[index] + 4;
        let e = self.offsets[index + 1];
        Some(RecordRef::from_bytes_unchecked(&self.data[s..e]))
    }

    /// Iterates over every [`RecordRef`] in this batch in stream order.
    #[inline]
    pub fn iter(&self) -> impl ExactSizeIterator<Item = RecordRef<'_>> {
        self.offsets
            .windows(2)
            .map(|w| RecordRef::from_bytes_unchecked(&self.data[w[0] + 4..w[1]]))
    }
}

impl<R: BufRead> Reader<R> {
    /// Fills `batch` with raw BAM records until at least `target_bytes` have been loaded or the
    /// stream ends. Clears `batch` first and returns the number of records read (`0` at end of
    /// stream).
    ///
    /// Records are always read whole, so a batch can exceed `target_bytes` by up to one
    /// record; a `target_bytes` of `0` is treated as `1`. Bytes are copied directly from
    /// `BufRead::fill_buf` into the batch buffer.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`Reader::read_record`]. On error `batch` keeps the
    /// records read before the failing one.
    pub fn read_batch(
        &mut self,
        batch: &mut RecordBatch,
        target_bytes: usize,
    ) -> io::Result<usize> {
        batch.clear();
        let target = target_bytes.max(1);

        while batch.raw_bytes_len() < target {
            let avail = match self.inner.fill_buf() {
                Ok(b) => b,
                Err(ref e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            };
            if avail.is_empty() {
                break;
            }
            let base = batch.data.len();
            let mut body_bytes = batch.raw_bytes_len();
            let mut pos = 0usize;
            let mut err: Option<(io::Error, usize)> = None;
            while body_bytes < target && pos + 4 <= avail.len() {
                let bsz = u32::from_le_bytes([
                    avail[pos],
                    avail[pos + 1],
                    avail[pos + 2],
                    avail[pos + 3],
                ]) as usize;
                let rec_start = pos + 4;
                if bsz > avail.len() - rec_start {
                    break;
                }
                let rec_end = rec_start + bsz;
                if let Err(e) = validate_record_bytes(&avail[rec_start..rec_end]) {
                    err = Some((e, rec_end));
                    break;
                }
                batch.offsets.push(base + rec_end);
                body_bytes += bsz;
                pos = rec_end;
            }
            if pos > 0 {
                batch.data.extend_from_slice(&avail[..pos]);
            }
            if let Some((e, consume_end)) = err {
                self.inner.consume(consume_end);
                return Err(e);
            }
            if pos > 0 {
                self.inner.consume(pos);
                continue;
            }
            // Boundary path: the next record straddles the BufRead buffer.
            let Some(block_size) = read_block_size_bufread(&mut self.inner)? else {
                break;
            };
            let start = batch.data.len();
            batch
                .data
                .extend_from_slice(&(block_size as u32).to_le_bytes());
            let body_start = batch.data.len();
            let res =
                append_exact_bufread(&mut self.inner, &mut batch.data, block_size).and_then(|()| {
                    validate_record_bytes(&batch.data[body_start..body_start + block_size])
                });
            if let Err(e) = res {
                batch.data.truncate(start);
                return Err(e);
            }
            batch.offsets.push(body_start + block_size);
        }

        Ok(batch.len())
    }

    /// Returns an iterator yielding owned [`RecordBatch`] arenas of about `target_bytes` each
    /// (at least 64 KiB), filled with [`Reader::read_batch`].
    ///
    /// Each item allocates a fresh batch, so batches can be moved to other threads. The
    /// iterator yields `Err` when reading fails and terminates on the following call.
    pub fn batches(&mut self, target_bytes: usize) -> BatchIter<'_, R> {
        BatchIter {
            reader: self,
            target_bytes: target_bytes.max(64 * 1024),
            done: false,
        }
    }

    /// Calls `f` on batches of records in parallel, on a pool with one thread per available CPU
    /// created for this call; see [`par_for_each_batch_on_pool`].
    ///
    /// # Errors
    ///
    /// As for [`par_for_each_batch_on_pool`], and an error if the pool cannot be created.
    ///
    /// [`par_for_each_batch_on_pool`]: Self::par_for_each_batch_on_pool
    pub fn par_for_each_batch<F>(&mut self, target_bytes: usize, f: F) -> io::Result<()>
    where
        F: Fn(&RecordBatch) -> io::Result<()> + Sync,
    {
        self.par_for_each_batch_on_pool(&default_pool()?, target_bytes, f)
    }

    /// Calls `f` on batches of records in parallel across `pool`.
    ///
    /// The calling thread fills [`RecordBatch`] arenas of about `target_bytes` each (at least
    /// 64 KiB) and spawns one task per batch on `pool`. A constant set of twice the pool's thread
    /// count batches is allocated up front and reused, which bounds memory use. Batches are
    /// processed concurrently and in no particular order.
    ///
    /// When `self` was built with [`ReaderBuilder::set_rayon_pool`] on the same pool (or over a
    /// BGZF reader using it), BGZF decompression and `f` share the threads of `pool` instead of
    /// using additional threads.
    ///
    /// [`ReaderBuilder::set_rayon_pool`]: crate::ReaderBuilder::set_rayon_pool
    ///
    /// Processing stops after the first error: no further batches are read, batches already
    /// spawned skip `f`, and the call returns after all spawned tasks finish.
    ///
    /// # Errors
    ///
    /// Returns the first error returned by `f` or by [`Reader::read_batch`].
    pub fn par_for_each_batch_on_pool<F>(
        &mut self,
        pool: &rayon::ThreadPool,
        target_bytes: usize,
        f: F,
    ) -> io::Result<()>
    where
        F: Fn(&RecordBatch) -> io::Result<()> + Sync,
    {
        /// Returns a batch to the recycle channel on task exit and signals abort on unwind.
        struct RecycleGuard<'a> {
            batch: Option<RecordBatch>,
            tx: crossbeam_channel::Sender<RecordBatch>,
            aborted: &'a AtomicBool,
        }

        impl Drop for RecycleGuard<'_> {
            fn drop(&mut self) {
                if std::thread::panicking() {
                    self.aborted.store(true, Ordering::Relaxed);
                }
                if let Some(batch) = self.batch.take() {
                    let _ = self.tx.send(batch);
                }
            }
        }

        let target = target_bytes.max(64 * 1024);
        let workers = pool.current_num_threads().max(1);
        let inflight = (workers * 2).max(2);
        // Preallocate at most 64 MiB per batch; `read_batch` grows a batch on demand, so a huge
        // target such as `usize::MAX` (one batch for everything) does not fail up front.
        let batch_cap = target.min(64 << 20).saturating_add(64 << 10);
        let (recycle_tx, recycle_rx) = crossbeam_channel::bounded::<RecordBatch>(inflight);
        for _ in 0..inflight {
            let _ = recycle_tx.send(RecordBatch::with_capacity(batch_cap, 256));
        }

        let aborted = AtomicBool::new(false);
        let first_err: Mutex<Option<io::Error>> = Mutex::new(None);
        let on_pool = pool.current_thread_index().is_some();

        pool.in_place_scope(|s| {
            while !aborted.load(Ordering::Relaxed) {
                let batch = if on_pool {
                    // The calling thread is a worker of `pool`: drive pending tasks while waiting
                    // for a recycled batch so a small or single-threaded pool cannot deadlock.
                    loop {
                        match recycle_rx.try_recv() {
                            Ok(b) => break Some(b),
                            Err(crossbeam_channel::TryRecvError::Disconnected) => break None,
                            Err(crossbeam_channel::TryRecvError::Empty) => {
                                if aborted.load(Ordering::Relaxed) {
                                    break None;
                                }
                                if pool.yield_now() != Some(rayon::Yield::Executed)
                                    && let Ok(b) = recycle_rx
                                        .recv_timeout(std::time::Duration::from_micros(200))
                                {
                                    break Some(b);
                                }
                            },
                        }
                    }
                } else {
                    recycle_rx.recv().ok()
                };
                let Some(mut batch) = batch else {
                    break;
                };
                if aborted.load(Ordering::Relaxed) {
                    break;
                }
                match self.read_batch(&mut batch, target) {
                    Ok(0) => break,
                    Ok(_) => {
                        let tx = recycle_tx.clone();
                        let f_ref = &f;
                        let ab_ref = &aborted;
                        let err_ref = &first_err;
                        s.spawn(move |_| {
                            let guard = RecycleGuard {
                                batch: Some(batch),
                                tx,
                                aborted: ab_ref,
                            };
                            if !ab_ref.load(Ordering::Relaxed)
                                && let Err(e) = f_ref(guard.batch.as_ref().unwrap())
                            {
                                ab_ref.store(true, Ordering::Relaxed);
                                let mut slot = err_ref
                                    .lock()
                                    .unwrap_or_else(std::sync::PoisonError::into_inner);
                                if slot.is_none() {
                                    *slot = Some(e);
                                }
                            }
                        });
                    },
                    Err(e) => {
                        aborted.store(true, Ordering::Relaxed);
                        let mut slot = first_err
                            .lock()
                            .unwrap_or_else(std::sync::PoisonError::into_inner);
                        if slot.is_none() {
                            *slot = Some(e);
                        }
                        break;
                    },
                }
            }
        });

        if let Some(e) = first_err
            .into_inner()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
        {
            return Err(e);
        }
        Ok(())
    }
}

/// Iterator yielding owned [`RecordBatch`] arenas from a [`Reader`].
///
/// Returned by [`Reader::batches`].
#[derive(Debug)]
pub struct BatchIter<'a, R> {
    reader: &'a mut Reader<R>,
    target_bytes: usize,
    done: bool,
}

impl<R: BufRead> Iterator for BatchIter<'_, R> {
    type Item = io::Result<RecordBatch>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let mut batch = RecordBatch::with_capacity(
            self.target_bytes.min(64 << 20).saturating_add(64 << 10),
            256,
        );
        match self.reader.read_batch(&mut batch, self.target_bytes) {
            Ok(0) => {
                self.done = true;
                None
            },
            Ok(_) => Some(Ok(batch)),
            Err(e) => {
                self.done = true;
                Some(Err(e))
            },
        }
    }
}
