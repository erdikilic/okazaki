//! [`RecordBatch`] arenas: batched reads, batch iteration and parallel processing of copied
//! batches.

use std::io::{self, BufRead};
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, Ordering};

use super::{Reader, append_exact_bufread, default_pool, read_block_size_bufread};
use crate::record::{RecordRef, validate_record_bytes};

/// A contiguous arena of validated raw BAM records.
///
/// Record bodies (without their `block_size` prefixes) are stored back to back in one byte
/// buffer with an offset table, so filling a batch performs no heap allocation per record.
/// Records are kept in stream order.
#[derive(Debug, Clone)]
pub struct RecordBatch {
    data: Vec<u8>,
    /// Start byte offset of each record (`offsets.len() == record_count + 1`).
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

    /// Total raw BAM record bytes stored in this batch.
    #[inline]
    pub fn raw_bytes_len(&self) -> usize {
        self.data.len()
    }

    /// Returns record `index` as a [`RecordRef`] borrowing from the batch, or `None` if
    /// `index >= self.len()`.
    #[inline]
    pub fn get(&self, index: usize) -> Option<RecordRef<'_>> {
        if index >= self.len() {
            return None;
        }
        let s = self.offsets[index];
        let e = self.offsets[index + 1];
        Some(RecordRef::from_bytes_unchecked(&self.data[s..e]))
    }

    /// Iterates over every [`RecordRef`] in this batch in stream order.
    #[inline]
    pub fn iter(&self) -> impl ExactSizeIterator<Item = RecordRef<'_>> {
        self.offsets
            .windows(2)
            .map(|w| RecordRef::from_bytes_unchecked(&self.data[w[0]..w[1]]))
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

        while batch.data.len() < target {
            let Some(block_size) = read_block_size_bufread(&mut self.inner)? else {
                break;
            };
            let start = batch.data.len();
            let res = append_exact_bufread(&mut self.inner, &mut batch.data, block_size)
                .and_then(|()| validate_record_bytes(&batch.data[start..start + block_size]));
            if let Err(e) = res {
                batch.data.truncate(start);
                return Err(e);
            }
            batch.offsets.push(start + block_size);
        }

        Ok(batch.len())
    }

    /// Returns an iterator yielding owned [`RecordBatch`] arenas of about `target_bytes` each
    /// (at least 64 KiB), filled with [`Reader::read_batch`].
    ///
    /// Each item allocates a fresh batch, so batches can be moved to other threads. The
    /// iterator yields `Err` when reading fails.
    pub fn batches(&mut self, target_bytes: usize) -> BatchIter<'_, R> {
        BatchIter {
            reader: self,
            target_bytes: target_bytes.max(64 * 1024),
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
        let target = target_bytes.max(64 * 1024);
        let workers = pool.current_num_threads().max(1);
        let inflight = (workers * 2).max(2);
        let (recycle_tx, recycle_rx) = crossbeam_channel::bounded::<RecordBatch>(inflight);
        for _ in 0..inflight {
            let _ = recycle_tx.send(RecordBatch::with_capacity(target + (64 << 10), 256));
        }

        let aborted = AtomicBool::new(false);
        let first_err: Mutex<Option<io::Error>> = Mutex::new(None);

        pool.in_place_scope(|s| {
            while !aborted.load(Ordering::Relaxed) {
                let Ok(mut batch) = recycle_rx.recv() else {
                    break;
                };
                match self.read_batch(&mut batch, target) {
                    Ok(0) => break,
                    Ok(_) => {
                        let tx = recycle_tx.clone();
                        let f_ref = &f;
                        let ab_ref = &aborted;
                        let err_ref = &first_err;
                        s.spawn(move |_| {
                            if !ab_ref.load(Ordering::Relaxed)
                                && let Err(e) = f_ref(&batch)
                            {
                                ab_ref.store(true, Ordering::Relaxed);
                                let mut slot = err_ref.lock().unwrap();
                                if slot.is_none() {
                                    *slot = Some(e);
                                }
                            }
                            let _ = tx.send(batch);
                        });
                    },
                    Err(e) => {
                        aborted.store(true, Ordering::Relaxed);
                        let mut slot = first_err.lock().unwrap();
                        if slot.is_none() {
                            *slot = Some(e);
                        }
                        break;
                    },
                }
            }
        });

        if let Some(e) = first_err.into_inner().unwrap() {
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
}

impl<R: BufRead> Iterator for BatchIter<'_, R> {
    type Item = io::Result<RecordBatch>;

    fn next(&mut self) -> Option<Self::Item> {
        let mut batch = RecordBatch::with_capacity(self.target_bytes + (64 << 10), 256);
        match self.reader.read_batch(&mut batch, self.target_bytes) {
            Ok(0) => None,
            Ok(_) => Some(Ok(batch)),
            Err(e) => Some(Err(e)),
        }
    }
}
