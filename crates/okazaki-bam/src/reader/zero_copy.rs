//! [`ZeroCopyBatch`]es borrowed from decompressed BGZF buffers and their parallel dispatch.

use std::fmt;
use std::io::{self, Read};
use std::ops::Range;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};

use okazaki_bgzf::{BatchScanner, MultithreadedReader as BgzfMtReader, OwnedBatch};

use super::spec::{self, locate, spec_walk};
use super::{Reader, default_pool};
use crate::record::{RecordRef, validate_record_bytes};

/// Smallest pool on which record boundaries are located on the BGZF inflate threads.
pub(super) const SCAN_MIN_THREADS: usize = 4;

/// Upper bound on bytes buffered in [`Splitter::carry`] for a single record straddling BGZF
/// batches (256 MiB). A corrupt `block_size` cannot grow the seam buffer past this limit.
const MAX_SEAM_RECORD_BYTES: usize = 256 << 20;

/// Batch of BAM records borrowed from a decompressed BGZF buffer ([`OwnedBatch`]).
///
/// Produced by [`Reader::into_par_for_each_zero_copy`]. Records that lie entirely inside the
/// decompressed buffer are referenced in place; only a record that straddles the boundary with
/// the previous buffer is copied into a separate seam buffer. Every record has been validated
/// with the same checks as [`RecordRef::from_bytes`].
///
/// Dropping the batch returns its [`OwnedBatch`] buffer to the BGZF reader for reuse.
pub struct ZeroCopyBatch {
    /// Complete records that straddled the boundary from the previous batch (typically 0 or 1).
    seam_data: Vec<u8>,
    seam_spans: Vec<(usize, usize)>,
    /// Underlying decompressed BGZF batch; records inside it are referenced without copying.
    owned: Option<OwnedBatch>,
    /// `(start, end)` byte spans of the complete records inside `owned.data()` that precede
    /// `chain`.
    owned_spans: Vec<(usize, usize)>,
    /// Range of the record boundaries in `owned.scan_marks()` delimiting the remaining records
    /// (see [`spec::Located::chain`]).
    chain: Range<usize>,
}

impl fmt::Debug for ZeroCopyBatch {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ZeroCopyBatch")
            .field("records", &self.len())
            .finish_non_exhaustive()
    }
}

impl ZeroCopyBatch {
    /// Record boundaries of the chained records: each consecutive pair delimits one record.
    #[inline]
    fn chain_bounds(&self) -> &[u32] {
        match &self.owned {
            Some(owned) if !self.chain.is_empty() => {
                &spec::bounds(owned.scan_marks())[self.chain.clone()]
            },
            _ => &[],
        }
    }

    /// Bytes of the batch's records including their `block_size` prefixes.
    pub(super) fn raw_len_hint(&self) -> usize {
        let spans = self.seam_spans.iter().chain(&self.owned_spans);
        let walked: usize = spans.map(|&(s, e)| e - s + 4).sum();
        let chained = match self.chain_bounds() {
            [first, .., last] => (last - first) as usize,
            _ => 0,
        };
        walked + chained
    }

    /// Total number of BAM records in this batch.
    #[inline]
    pub fn len(&self) -> usize {
        self.seam_spans.len() + self.owned_spans.len() + self.chain.len().saturating_sub(1)
    }

    /// Returns `true` if the batch holds no records.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Iterates over every [`RecordRef`] in this batch in stream order.
    #[inline]
    pub fn iter(&self) -> impl Iterator<Item = RecordRef<'_>> {
        let seam_iter = self
            .seam_spans
            .iter()
            .map(|&(s, e)| RecordRef::from_bytes_unchecked(&self.seam_data[s..e]));
        let owned_slice: &[u8] = self.owned.as_ref().map_or(&[], OwnedBatch::data);
        let owned_iter = self
            .owned_spans
            .iter()
            .map(move |&(s, e)| RecordRef::from_bytes_unchecked(&owned_slice[s..e]));
        let chain_iter = self.chain_bounds().windows(2).map(move |w| {
            RecordRef::from_bytes_unchecked(&owned_slice[w[0] as usize + 4..w[1] as usize])
        });
        seam_iter.chain(owned_iter).chain(chain_iter)
    }
}

/// Cuts consecutive decompressed BGZF batches into [`ZeroCopyBatch`]es of complete records.
///
/// A record that straddles two batches is completed in the seam buffer; the records after it are
/// located in place with [`locate`], from the marks of [`spec_walk`] when `use_marks` is set.
pub(super) struct Splitter {
    /// Bytes of the record that straddles into the next batch.
    carry: Vec<u8>,
    /// Capacity for the next batch's walked span table.
    spans_capacity: usize,
    /// Whether the batches carry marks written by [`spec_walk`].
    use_marks: bool,
    /// Maximum record payload bytes buffered in `carry` before rejecting the stream.
    max_seam_bytes: usize,
}

impl Splitter {
    /// Creates a splitter whose stream starts with `initial` (bytes already read from the first
    /// batch). `use_marks` must only be set if every batch's marks are empty or were written by
    /// [`spec_walk`].
    pub(super) fn new(initial: Vec<u8>, use_marks: bool) -> Self {
        Self {
            carry: initial,
            spans_capacity: 64,
            use_marks,
            max_seam_bytes: MAX_SEAM_RECORD_BYTES,
        }
    }

    #[cfg(test)]
    pub(super) fn with_max_seam_bytes(mut self, max_seam_bytes: usize) -> Self {
        self.max_seam_bytes = max_seam_bytes;
        self
    }

    fn check_carry_limit(&self, next_len: usize) -> io::Result<()> {
        if next_len > self.max_seam_bytes.saturating_add(4) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "BAM record exceeds maximum seam size ({} bytes)",
                    self.max_seam_bytes
                ),
            ));
        }
        Ok(())
    }

    /// Returns the complete records at the start of the initial bytes as a batch, keeping a
    /// trailing partial record. Call once, before [`split`](Self::split).
    pub(super) fn take_initial(&mut self) -> io::Result<Option<ZeroCopyBatch>> {
        let carry = &mut self.carry;
        let mut spans = Vec::new();
        let mut pos = 0usize;
        while pos + 4 <= carry.len() {
            let bsz =
                u32::from_le_bytes([carry[pos], carry[pos + 1], carry[pos + 2], carry[pos + 3]])
                    as usize;
            let rec_start = pos + 4;
            if bsz > carry.len() - rec_start {
                break;
            }
            let rec_end = rec_start + bsz;
            validate_record_bytes(&carry[rec_start..rec_end])?;
            spans.push((rec_start, rec_end));
            pos = rec_end;
        }
        if spans.is_empty() {
            return Ok(None);
        }
        let tail = carry[pos..].to_vec();
        let seam_data = std::mem::replace(carry, tail);
        self.check_carry_limit(self.carry.len())?;
        Ok(Some(ZeroCopyBatch {
            seam_data,
            seam_spans: spans,
            owned: None,
            owned_spans: Vec::new(),
            chain: 0..0,
        }))
    }

    /// Takes the next decompressed batch and returns its complete records, including a record
    /// completed from the previous batches, or `None` if it completes none.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] for the first complete record that fails
    /// validation; no records of `owned` are returned then.
    pub(super) fn split(&mut self, owned: OwnedBatch) -> io::Result<Option<ZeroCopyBatch>> {
        let carry = &mut self.carry;
        let data = owned.data();
        let mut pos = 0usize;
        let mut seam_data = Vec::new();
        let mut seam_spans = Vec::new();

        // 1. If a partial record was carried from the previous batch, complete only that single
        //    seam record using the prefix of `data`.
        if !carry.is_empty() {
            // Ensure at least 4 bytes for `block_size`.
            if carry.len() < 4 {
                let need = (4 - carry.len()).min(data.len());
                carry.extend_from_slice(&data[..need]);
                pos += need;
            }
            if carry.len() < 4 {
                return Ok(None);
            }
            let bsz = u32::from_le_bytes([carry[0], carry[1], carry[2], carry[3]]);
            let total_needed = 4u64 + u64::from(bsz);
            if (carry.len() as u64) < total_needed {
                let remaining = total_needed - carry.len() as u64;
                let need = remaining.min((data.len() - pos) as u64) as usize;
                let next_len = carry.len().saturating_add(need);
                if next_len > self.max_seam_bytes.saturating_add(4) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "BAM record exceeds maximum seam size ({} bytes)",
                            self.max_seam_bytes
                        ),
                    ));
                }
                carry.extend_from_slice(&data[pos..pos + need]);
                pos += need;
            }
            if (carry.len() as u64) < total_needed {
                // Even this entire batch was not enough to finish the record; `owned` drops and
                // returns to the reader.
                return Ok(None);
            }
            let total_needed = total_needed as usize;
            validate_record_bytes(&carry[4..total_needed])?;
            seam_data = std::mem::take(carry);
            seam_spans.push((4, total_needed));
        }

        // 2. Locate all complete records in place inside `owned.data()` without copying.
        let marks = if self.use_marks {
            owned.scan_marks()
        } else {
            &[]
        };
        let mut owned_spans = Vec::with_capacity(self.spans_capacity);
        let located = locate(data, marks, pos, &mut owned_spans)?;

        // 3. Copy only the final incomplete record tail (< 1 record) into `carry`.
        let tail = &data[located.tail..];
        if tail.len() > self.max_seam_bytes.saturating_add(4) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "BAM record exceeds maximum seam size ({} bytes)",
                    self.max_seam_bytes
                ),
            ));
        }
        carry.extend_from_slice(tail);

        // Consecutive buffers hold similar numbers of records; sizing the next span table from
        // this one avoids regrowing it record by record.
        self.spans_capacity = owned_spans.len() + owned_spans.len() / 4 + 16;
        if seam_spans.is_empty() && owned_spans.is_empty() && located.chain_records() == 0 {
            return Ok(None);
        }
        Ok(Some(ZeroCopyBatch {
            seam_data,
            seam_spans,
            owned: Some(owned),
            owned_spans,
            chain: located.chain,
        }))
    }

    /// Checks that the stream did not end inside a record.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::UnexpectedEof`] if bytes of an incomplete record remain.
    pub(super) fn finish(&self) -> io::Result<()> {
        if self.carry.is_empty() {
            Ok(())
        } else {
            Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated BAM record at end of stream",
            ))
        }
    }
}

impl<R: Read + Send + 'static> Reader<BgzfMtReader<R>> {
    /// Consumes the reader and calls `f` on every record in parallel, without copying records
    /// into a [`RecordBatch`]; see [`into_par_for_each_zero_copy_on_pool`].
    ///
    /// Runs on the Rayon pool of the BGZF reader when it was built on one (as with
    /// [`ReaderBuilder::set_rayon_pool`](crate::ReaderBuilder::set_rayon_pool)), and otherwise on
    /// a pool with one thread per available CPU created for this call.
    ///
    /// # Errors
    ///
    /// As for [`into_par_for_each_zero_copy_on_pool`], and an error if the pool cannot be
    /// created.
    ///
    /// [`into_par_for_each_zero_copy_on_pool`]: Self::into_par_for_each_zero_copy_on_pool
    /// [`RecordBatch`]: crate::RecordBatch
    pub fn into_par_for_each_zero_copy<F>(self, f: F) -> io::Result<()>
    where
        F: Fn(&ZeroCopyBatch) -> io::Result<()> + Sync,
    {
        match self.inner.rayon_pool().cloned() {
            Some(pool) => self.into_par_for_each_zero_copy_on_pool(&pool, f),
            None => self.into_par_for_each_zero_copy_on_pool(&default_pool()?, f),
        }
    }

    /// Consumes the reader and calls `f` on every record in parallel across `pool`, without
    /// copying records into a [`RecordBatch`].
    ///
    /// The calling thread pulls decompressed [`OwnedBatch`] buffers from the BGZF reader, locates
    /// the complete records inside each buffer, and spawns one task per non-empty
    /// [`ZeroCopyBatch`] on `pool`. Records within a batch are in stream order, but batches are
    /// processed concurrently and in no particular order. Each record is visited exactly once.
    ///
    /// Processing stops after the first error: no further batches are read, batches already
    /// spawned skip `f`, and the call returns after all spawned tasks finish.
    ///
    /// # Errors
    ///
    /// Returns the first error returned by `f`, by the BGZF reader, or by record validation
    /// ([`io::ErrorKind::InvalidData`]). Returns [`io::ErrorKind::UnexpectedEof`] if the stream
    /// ends inside a record.
    ///
    /// [`RecordBatch`]: crate::RecordBatch
    pub fn into_par_for_each_zero_copy_on_pool<F>(
        self,
        pool: &rayon::ThreadPool,
        f: F,
    ) -> io::Result<()>
    where
        F: Fn(&ZeroCopyBatch) -> io::Result<()> + Sync,
    {
        self.par_batches(pool, |_| true, |_, batch| f(batch))
    }

    /// Spawns one task per [`ZeroCopyBatch`] on `pool`, numbering batches in stream order from
    /// 0. `admit(seq)` runs on the calling thread before batch `seq` is spawned and may block
    /// to bound the number of batches in flight; returning `false` stops reading.
    ///
    /// On pools of at least [`SCAN_MIN_THREADS`] threads, installs [`spec_walk`] as the BGZF
    /// reader's batch scanner, so record boundaries are mostly found on the inflate threads;
    /// batches inflated before, readers that already have a scanner, and smaller pools (where the
    /// calling thread, outside the pool, has time to spare) are walked on the calling thread.
    pub(super) fn par_batches<F, A>(
        self,
        pool: &rayon::ThreadPool,
        mut admit: A,
        f: F,
    ) -> io::Result<()>
    where
        F: Fn(u64, &ZeroCopyBatch) -> io::Result<()> + Sync,
        A: FnMut(u64) -> bool,
    {
        let mut seq = 0u64;
        let (mut bgzf, initial_rem) = self.inner.into_batch_reader_with_remainder();
        let scanner: BatchScanner = Arc::new(spec_walk);
        let use_marks = pool.current_num_threads() >= SCAN_MIN_THREADS
            && bgzf.set_batch_scanner(scanner).is_ok();
        let mut splitter = Splitter::new(initial_rem, use_marks);
        let aborted = AtomicBool::new(false);
        let first_err: Mutex<Option<io::Error>> = Mutex::new(None);
        let fail = |e: io::Error| {
            aborted.store(true, Ordering::Relaxed);
            let mut slot = first_err.lock().unwrap();
            if slot.is_none() {
                *slot = Some(e);
            }
        };

        pool.in_place_scope(|s| {
            // Process any complete records already sitting in the remainder of the header batch.
            match splitter.take_initial() {
                Ok(Some(batch)) => {
                    let f_ref = &f;
                    let ab_ref = &aborted;
                    let fail_ref = &fail;
                    let my_seq = seq;
                    seq += 1;
                    if !admit(my_seq) {
                        aborted.store(true, Ordering::Relaxed);
                    }
                    s.spawn(move |_| {
                        if !ab_ref.load(Ordering::Relaxed)
                            && let Err(e) = f_ref(my_seq, &batch)
                        {
                            fail_ref(e);
                        }
                    });
                },
                Ok(None) => {},
                Err(e) => fail(e),
            }

            while !aborted.load(Ordering::Relaxed) {
                let owned = match bgzf.next_owned_batch() {
                    Ok(Some(b)) => b,
                    Ok(None) => break,
                    Err(e) => {
                        fail(e);
                        break;
                    },
                };
                let batch = match splitter.split(owned) {
                    Ok(Some(batch)) => batch,
                    Ok(None) => continue,
                    Err(e) => {
                        fail(e);
                        break;
                    },
                };
                let my_seq = seq;
                seq += 1;
                if !admit(my_seq) {
                    aborted.store(true, Ordering::Relaxed);
                    break;
                }
                let f_ref = &f;
                let ab_ref = &aborted;
                let fail_ref = &fail;
                s.spawn(move |_| {
                    if !ab_ref.load(Ordering::Relaxed)
                        && let Err(e) = f_ref(my_seq, &batch)
                    {
                        fail_ref(e);
                    }
                    // Dropping `batch` here returns its `OwnedBatch` to the BGZF reader.
                });
            }

            if !aborted.load(Ordering::Relaxed)
                && let Err(e) = splitter.finish()
            {
                fail(e);
            }
        });

        if let Some(e) = first_err.into_inner().unwrap() {
            return Err(e);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests;
