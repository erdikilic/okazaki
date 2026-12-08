//! Batch dispatch for inflated BGZF batches and slabs read on an I/O thread: records are carried
//! across buffer boundaries, numbered and spawned on the pool.

use std::fs::File;
use std::io::{self, Read};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;

use okazaki_bgzf::ReaderBuilder as BgzfReaderBuilder;

use super::spec::{batch_scanner, locate};

/// Smallest pool on which BGZF record boundaries are located on the inflate threads.
pub(super) const SCAN_MIN_THREADS: usize = 4;
use super::{BatchBacking, PLAIN_CHUNK_BYTES, ParallelReader, ZeroCopyBatch, recv_while_helping};
use crate::error::{ParseError, ParseErrorKind};
use crate::scan::{QualityEnd, QualityLines, is_blank_tail, quality_end_by, scan_fastq_chunk};

impl ParallelReader {
    pub(super) fn par_for_each_bgzf<F, A>(
        &self,
        pool: &Arc<rayon::ThreadPool>,
        f: F,
        admit: A,
    ) -> io::Result<()>
    where
        F: Fn(u64, &ZeroCopyBatch) -> io::Result<()> + Sync,
        A: FnMut(u64) -> bool,
    {
        // A regular file goes to the BGZF reader as a `File`, which it reads with positioned
        // reads on the pool instead of streaming it through a dedicated I/O thread.
        if let (true, Some(path)) = (self.regular, &self.path) {
            let file = File::open(path)?;
            return self.par_for_each_bgzf_from(file, pool, f, admit);
        }
        let stream = self.raw_stream()?;
        self.par_for_each_bgzf_from(stream, pool, f, admit)
    }

    fn par_for_each_bgzf_from<R, F, A>(
        &self,
        input: R,
        pool: &Arc<rayon::ThreadPool>,
        f: F,
        admit: A,
    ) -> io::Result<()>
    where
        R: Read + Send + 'static,
        F: Fn(u64, &ZeroCopyBatch) -> io::Result<()> + Sync,
        A: FnMut(u64) -> bool,
    {
        let mut builder = self.with_eof_status_out(
            BgzfReaderBuilder::new()
                .set_rayon_pool(Arc::clone(pool))
                .set_require_eof_block(self.require_eof_block),
        );
        if let Some(blocks) = self.bgzf_blocks_per_batch {
            builder = builder.set_blocks_per_batch(blocks);
        }
        // Record boundaries are mostly found on the inflate threads; see `spec`. On small pools
        // the coordinating thread, which runs outside the pool, has time to spare and scans them.
        let scan = self
            .bgzf_record_scan
            .unwrap_or(pool.current_num_threads() >= SCAN_MIN_THREADS);
        if scan {
            builder = builder.set_batch_scanner(batch_scanner(self.qual));
        }
        let mut bgzf = builder.build_batch_reader(input)?;
        self.track_eof_status(bgzf.eof_block_status());

        let aborted = AtomicBool::new(false);
        let first_err: Mutex<Option<io::Error>> = Mutex::new(None);
        let splitter = Splitter::new(scan, self.qual);
        let mut d = Dispatcher::new(&f, admit, &aborted, &first_err, splitter);

        pool.in_place_scope(|s| {
            while !d.is_aborted() {
                let owned = match bgzf.next_owned_batch() {
                    Ok(Some(b)) => b,
                    Ok(None) => break,
                    Err(e) => {
                        d.fail(e);
                        break;
                    },
                };
                let backing = BatchBacking::Bgzf {
                    batch: owned,
                    chain: 0..0,
                };
                if !d.chunk(s, backing) {
                    break;
                }
            }
            d.finish(s);
        });

        if let Some(e) = first_err.into_inner().unwrap() {
            return Err(e);
        }
        Ok(())
    }

    pub(super) fn par_for_each_slab_reader<R, F, A>(
        &self,
        mut reader: R,
        pool: &Arc<rayon::ThreadPool>,
        f: F,
        admit: A,
    ) -> io::Result<()>
    where
        R: Read + Send + 'static,
        F: Fn(u64, &ZeroCopyBatch) -> io::Result<()> + Sync,
        A: FnMut(u64) -> bool,
    {
        let workers = pool.current_num_threads().max(1);
        let inflight = (workers * 2 + 2).max(4);
        let (recycle_tx, recycle_rx) = crossbeam_channel::bounded::<Vec<u8>>(inflight);
        let (filled_tx, filled_rx) =
            crossbeam_channel::bounded::<io::Result<(Vec<u8>, usize)>>(inflight);
        let (stop_tx, stop_rx) = crossbeam_channel::bounded::<()>(0);

        for _ in 0..inflight {
            let _ = recycle_tx.send(vec![0u8; PLAIN_CHUNK_BYTES]);
        }

        let io_thread = thread::Builder::new().name("okazaki-fq-io".into());
        let io_handle = io_thread.spawn(move || {
            loop {
                let mut buf = crossbeam_channel::select! {
                    recv(stop_rx) -> _ => break,
                    recv(recycle_rx) -> msg => match msg {
                        Ok(b) => b,
                        Err(_) => break,
                    }
                };
                if buf.len() < PLAIN_CHUNK_BYTES {
                    buf.resize(PLAIN_CHUNK_BYTES, 0);
                }
                let mut filled = 0usize;
                let mut err = None;
                while filled < buf.len() {
                    match reader.read(&mut buf[filled..]) {
                        Ok(0) => break,
                        Ok(n) => filled += n,
                        Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {},
                        Err(e) => {
                            err = Some(e);
                            break;
                        },
                    }
                }
                if filled > 0 && filled_tx.send(Ok((buf, filled))).is_err() {
                    break;
                }
                if let Some(e) = err {
                    let _ = filled_tx.send(Err(e));
                    break;
                }
                if filled == 0 {
                    break;
                }
            }
        })?;

        let aborted = AtomicBool::new(false);
        let first_err: Mutex<Option<io::Error>> = Mutex::new(None);
        let splitter = Splitter::new(false, self.qual);
        let mut d = Dispatcher::new(&f, admit, &aborted, &first_err, splitter);

        let on_pool = pool.current_thread_index().is_some();
        pool.in_place_scope(|s| {
            while !d.is_aborted() {
                let next = if on_pool {
                    recv_while_helping(&filled_rx)
                } else {
                    filled_rx.recv()
                };
                let (buf, len) = match next {
                    Ok(Ok(pair)) => pair,
                    Ok(Err(e)) => {
                        d.fail(e);
                        break;
                    },
                    Err(_) => break,
                };
                let backing = BatchBacking::Slab {
                    buf,
                    len,
                    recycle_tx: recycle_tx.clone(),
                };
                if !d.chunk(s, backing) {
                    break;
                }
            }
            d.finish(s);
        });

        drop(stop_tx);
        drop(filled_rx);
        let io_panicked = io_handle.join().is_err();

        if let Some(e) = first_err.into_inner().unwrap() {
            return Err(e);
        }
        if io_panicked {
            return Err(io::Error::other("FASTQ I/O thread panicked"));
        }
        Ok(())
    }
}

#[inline]
fn record_err(aborted: &AtomicBool, first_err: &Mutex<Option<io::Error>>, e: io::Error) {
    aborted.store(true, Ordering::Relaxed);
    let mut slot = first_err.lock().unwrap();
    if slot.is_none() {
        *slot = Some(e);
    }
}

/// Offsets of the first `N` newlines of `carry` followed by `data`, in their concatenation, or
/// `None` if they hold fewer.
fn first_newlines<const N: usize>(carry: &[u8], data: &[u8]) -> Option<[usize; N]> {
    let mut nls = [0usize; N];
    let mut found = 0usize;
    let newlines = memchr::memchr_iter(b'\n', carry)
        .chain(memchr::memchr_iter(b'\n', data).map(|p| carry.len() + p));
    for (slot, nl) in nls.iter_mut().zip(newlines) {
        *slot = nl;
        found += 1;
    }
    (found == N).then_some(nls)
}

/// Returns the number of bytes from the start of `data` needed to complete the FASTQ record
/// already begun in `carry` (0 if `carry` already holds it), with the mode to scan that record
/// in, or `None` if `data` does not hold the rest of it.
///
/// With [`QualityLines::Scan`] the record is four lines. With [`QualityLines::Skip`] it ends at
/// the line end after the sequence-length bytes that follow the separator line, as the scanner
/// finds it, so that the seam record is the record the scanner takes; where no line end follows
/// them, or without a `+` line, the record is invalid. It is then taken as four lines and scanned
/// with [`QualityLines::Scan`], which reports its defect at that record, as the sequential reader
/// does: in `Skip` mode the scanner would wait for more input after it.
fn seam_record_take_len(
    carry: &[u8],
    data: &[u8],
    qual: QualityLines,
) -> Option<(usize, QualityLines)> {
    if qual == QualityLines::Skip {
        let [nl1, nl2, nl3] = first_newlines::<3>(carry, data)?;
        let byte = |i: usize| {
            if i < carry.len() {
                carry.get(i).copied()
            } else {
                data.get(i - carry.len()).copied()
            }
        };
        if byte(nl2 + 1) == Some(b'+') {
            let seq_end = nl2 - usize::from(byte(nl2 - 1) == Some(b'\r'));
            let qual_end = nl3 + 1 + (seq_end - (nl1 + 1));
            match quality_end_by(byte, qual_end, false) {
                QualityEnd::Next(end) => {
                    return Some((end.saturating_sub(carry.len()), QualityLines::Skip));
                },
                QualityEnd::Incomplete => return None,
                QualityEnd::Invalid => {},
            }
        }
    }
    let [.., nl4] = first_newlines::<4>(carry, data)?;
    Some(((nl4 + 1).saturating_sub(carry.len()), QualityLines::Scan))
}

/// Completes the partial FASTQ record in `carry` with the bytes it lacks from the start of `data`
/// (see [`seam_record_take_len`]) and returns the number of bytes of `data` taken (0 if `carry`
/// already holds the record) with the mode to scan the record in, or `None`, leaving `carry`
/// unchanged, if `data` does not hold the rest of the record.
pub(super) fn complete_seam_record(
    carry: &mut Vec<u8>,
    data: &[u8],
    qual: QualityLines,
) -> Option<(usize, QualityLines)> {
    let (dpos, seam_qual) = seam_record_take_len(carry, data, qual)?;
    carry.extend_from_slice(&data[..dpos]);
    Some((dpos, seam_qual))
}

/// Cuts consecutive buffers of FASTQ text into [`ZeroCopyBatch`]es of complete records.
///
/// A record that straddles two buffers is completed in the seam buffer; the records after it are
/// located in place with [`locate`], from the marks of [`scan_batch`](super::spec::scan_batch)
/// on BGZF batches when `use_marks` is set.
pub(crate) struct Splitter {
    /// Bytes of the record, or the blank lines, that straddle into the next buffer.
    carry: Vec<u8>,
    /// Maximum byte length of a single carried record (default `u32::MAX`).
    max_record_bytes: usize,
    /// Records cut so far: the position of parse errors.
    records: u64,
    /// Capacity for the next buffer's walked span table.
    spans_capacity: usize,
    /// Whether BGZF batches carry marks written by [`scan_batch`](super::spec::scan_batch).
    use_marks: bool,
    /// How quality lines are parsed.
    qual: QualityLines,
}

impl Splitter {
    /// Creates a splitter at the start of the input. `use_marks` must only be set if the marks
    /// of every BGZF batch passed to [`split`](Self::split) are empty or written by
    /// [`scan_batch`](super::spec::scan_batch) for the batch with the same `qual`.
    pub(crate) fn new(use_marks: bool, qual: QualityLines) -> Self {
        Self::with_max_record_bytes(use_marks, qual, u32::MAX as usize)
    }

    fn with_max_record_bytes(use_marks: bool, qual: QualityLines, max_record_bytes: usize) -> Self {
        Self {
            carry: Vec::with_capacity(64 * 1024),
            max_record_bytes,
            records: 0,
            spans_capacity: 64,
            use_marks,
            qual,
        }
    }

    fn record_too_large(&self) -> ParseError {
        let record = self.records + 1;
        ParseError::new(
            ParseErrorKind::RecordTooLarge,
            Some(record),
            Some(4 * (record - 1) + 1),
            None,
        )
    }

    /// Takes the next buffer and returns its complete records, including a record completed from
    /// the previous buffers, or `None` if it completes none.
    ///
    /// # Errors
    ///
    /// Returns the [`ParseError`] of the first invalid record; no records of `backing` are
    /// returned then.
    pub(crate) fn split(&mut self, mut backing: BatchBacking) -> io::Result<Option<ZeroCopyBatch>> {
        let data = backing.as_slice();
        let mut start_in_backing = 0usize;
        let mut seam_data = Vec::new();
        let mut seam_spans = Vec::new();

        if self.carry.first().is_some_and(|&b| b != b'@') {
            // The carry holds trailing blank lines: valid only if nothing but blank lines follows.
            if is_blank_tail(data) {
                return Ok(None);
            }
            let record = self.records + 1;
            let e = ParseError::new(
                ParseErrorKind::BlankLine,
                Some(record),
                Some(4 * (record - 1) + 1),
                None,
            );
            return Err(e.into());
        }

        if !self.carry.is_empty() {
            let Some((used, seam_qual)) = seam_record_take_len(&self.carry, data, self.qual) else {
                // A single record spans the entire buffer; accumulate it and continue.
                if self.carry.len().saturating_add(data.len()) > self.max_record_bytes {
                    return Err(self.record_too_large().into());
                }
                self.carry.extend_from_slice(data);
                return Ok(None);
            };
            start_in_backing = used;
            let total = self.carry.len().saturating_add(used);
            if total > self.max_record_bytes {
                return Err(self.record_too_large().into());
            }
            if self.carry.len() > 64 * 1024 {
                // Move unusually large carried records without cloning them.
                self.carry.extend_from_slice(&data[..used]);
                seam_data = std::mem::take(&mut self.carry);
            } else {
                // Copy compact seam records into an exact-sized buffer so `self.carry` keeps its
                // capacity across batches.
                seam_data = Vec::with_capacity(total);
                seam_data.extend_from_slice(&self.carry);
                seam_data.extend_from_slice(&data[..used]);
                self.carry.clear();
            }
            let consumed = scan_fastq_chunk(&seam_data, &mut seam_spans, false, seam_qual)
                .map_err(|e| e.at(Some(self.records)))?;
            if consumed < seam_data.len() {
                // Bytes the scanner did not take are carried to the next call.
                self.carry.extend_from_slice(&seam_data[consumed..]);
            }
            self.records += seam_spans.len() as u64;
        }

        let marks = match &backing {
            BatchBacking::Bgzf { batch, .. } if self.use_marks => batch.scan_marks(),
            _ => &[],
        };
        let has_marks = self.use_marks && !marks.is_empty();
        let mut backing_spans = if has_marks {
            Vec::new()
        } else {
            Vec::with_capacity(self.spans_capacity)
        };
        let located = locate(data, marks, start_in_backing, &mut backing_spans, self.qual)
            .map_err(|e| e.at(Some(self.records)))?;
        let records = backing_spans.len() + located.chain.len();
        self.records += records as u64;
        // Consecutive unmarked buffers hold similar numbers of records; sizing the next span table
        // from this one avoids regrowing it record by record.
        if !has_marks {
            self.spans_capacity = backing_spans.len() + backing_spans.len() / 4 + 16;
        }

        if located.tail < data.len() {
            let tail = &data[located.tail..];
            if self.carry.len().saturating_add(tail.len()) > self.max_record_bytes {
                return Err(self.record_too_large().into());
            }
            self.carry.extend_from_slice(tail);
        }

        if seam_spans.is_empty() && records == 0 {
            return Ok(None);
        }
        if let BatchBacking::Bgzf { chain, .. } = &mut backing {
            *chain = located.chain;
        }
        Ok(Some(ZeroCopyBatch {
            seam_data,
            seam_spans,
            backing: (records > 0).then_some(backing),
            backing_spans,
        }))
    }

    /// Parses the record carried past the last buffer, which must end the input, and returns it
    /// as a batch, or `None` if no record remains.
    ///
    /// # Errors
    ///
    /// Returns the [`ParseError`] of an incomplete or invalid final record.
    pub(crate) fn finish(&mut self) -> io::Result<Option<ZeroCopyBatch>> {
        if self.carry.is_empty() {
            return Ok(None);
        }
        let seam_data = std::mem::take(&mut self.carry);
        if seam_data.len() > self.max_record_bytes {
            return Err(self.record_too_large().into());
        }
        let mut seam_spans = Vec::new();
        let consumed = scan_fastq_chunk(&seam_data, &mut seam_spans, true, self.qual)
            .map_err(|e| e.at(Some(self.records)))?;
        if consumed != seam_data.len() || seam_spans.is_empty() {
            return Ok(None);
        }
        self.records += seam_spans.len() as u64;
        Ok(Some(ZeroCopyBatch {
            seam_data,
            seam_spans,
            backing: None,
            backing_spans: Vec::new(),
        }))
    }
}

/// Coordinator state of one pass over the input: the [`Splitter`] cutting the buffers into
/// batches and the sequence number of the next batch.
struct Dispatcher<'scope, F, A> {
    f: &'scope F,
    admit: A,
    aborted: &'scope AtomicBool,
    first_err: &'scope Mutex<Option<io::Error>>,
    splitter: Splitter,
    next_seq: u64,
}

impl<'scope, F, A> Dispatcher<'scope, F, A>
where
    F: Fn(u64, &ZeroCopyBatch) -> io::Result<()> + Sync,
    A: FnMut(u64) -> bool,
{
    fn new(
        f: &'scope F,
        admit: A,
        aborted: &'scope AtomicBool,
        first_err: &'scope Mutex<Option<io::Error>>,
        splitter: Splitter,
    ) -> Self {
        Self {
            f,
            admit,
            aborted,
            first_err,
            splitter,
            next_seq: 0,
        }
    }

    fn is_aborted(&self) -> bool {
        self.aborted.load(Ordering::Relaxed)
    }

    fn fail(&self, e: io::Error) {
        record_err(self.aborted, self.first_err, e);
    }

    /// Cuts the records of `backing`, completing the record carried from the previous buffer,
    /// and spawns them as one batch. Returns `false` once processing must stop.
    fn chunk(&mut self, s: &rayon::Scope<'scope>, backing: BatchBacking) -> bool {
        match self.splitter.split(backing) {
            Ok(Some(batch)) => self.spawn(s, batch),
            Ok(None) => true,
            Err(e) => {
                self.fail(e);
                false
            },
        }
    }

    /// Parses the record carried past the last buffer, which must end the input.
    fn finish(&mut self, s: &rayon::Scope<'scope>) {
        if self.is_aborted() {
            return;
        }
        match self.splitter.finish() {
            Ok(Some(batch)) => {
                self.spawn(s, batch);
            },
            Ok(None) => {},
            Err(e) => self.fail(e),
        }
    }

    /// Admits `batch` under the next sequence number and runs `f` on it on the pool. Returns
    /// `false` if the batch was not admitted.
    fn spawn(&mut self, s: &rayon::Scope<'scope>, batch: ZeroCopyBatch) -> bool {
        let seq = self.next_seq;
        if !(self.admit)(seq) {
            self.aborted.store(true, Ordering::Relaxed);
            return false;
        }
        self.next_seq += 1;
        let (f, aborted, first_err) = (self.f, self.aborted, self.first_err);
        s.spawn(move |_| {
            if !aborted.load(Ordering::Relaxed)
                && let Err(e) = f(seq, &batch)
            {
                record_err(aborted, first_err, e);
            }
        });
        true
    }
}

#[cfg(test)]
mod tests;
