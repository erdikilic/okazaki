//! N-way synchronized FASTQ reading: `N >= 1` files (for example `I1 + R1 + R2` or 4-file
//! single-cell sets) read in lockstep, sequentially or in parallel.

use std::fmt;
use std::io::{self, Read};
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};

use crate::paired::{BATCHES_AHEAD, InFlight, Parts, PartsIter, Queue, Scanners, pair_id};
use crate::parallel::{CallbackPanic, ParallelReader, default_pool};
use crate::reader::Reader;
use crate::record::{Record, RecordRef};

fn name_mismatch(tuple: u64, stream_idx: usize, expected: &[u8], found: &[u8]) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "FASTQ tuple {tuple} has different names in stream 0 and stream {stream_idx}: {} and {}",
            String::from_utf8_lossy(expected),
            String::from_utf8_lossy(found)
        ),
    )
}

fn unequal_counts(tuples: u64, ended_idx: usize, longer_idx: usize) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "synchronized FASTQ files hold different numbers of records: stream {ended_idx} ends \
             after {tuples} records, stream {longer_idx} has more"
        ),
    )
}

/// Synchronized batch of records across `N` FASTQ streams, in input order: record `i` of stream
/// `s` corresponds to record `i` of every other stream in the batch.
pub struct MultiBatch {
    streams: Vec<Parts>,
    len: usize,
}

impl fmt::Debug for MultiBatch {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("MultiBatch")
            .field("streams", &self.streams.len())
            .field("tuples", &self.len)
            .finish_non_exhaustive()
    }
}

impl MultiBatch {
    /// Number of synchronized record tuples in the batch.
    #[inline]
    pub fn len(&self) -> usize {
        self.len
    }

    /// Returns `true` if the batch holds no records.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Number of synchronized FASTQ streams in the batch.
    #[inline]
    pub fn num_streams(&self) -> usize {
        self.streams.len()
    }

    /// Iterates over the records of stream `i` in input order.
    ///
    /// # Panics
    ///
    /// Panics if `i >= self.num_streams()`.
    pub fn stream(&self, i: usize) -> impl Iterator<Item = RecordRef<'_>> {
        PartsIter::new(&self.streams[i])
    }

    /// Iterates over synchronized tuples of [`RecordRef`]s across all `N` streams in input order.
    ///
    /// Each yielded `Vec<RecordRef<'_>>` has length [`num_streams`](Self::num_streams), with entry
    /// `i` coming from stream `i`.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = Vec<RecordRef<'_>>> {
        let iters = self.streams.iter().map(PartsIter::new).collect();
        MultiBatchIter {
            iters,
            remaining: self.len,
        }
    }

    /// Invokes `f` on each synchronized tuple as a `&[RecordRef<'_>]` slice without allocating per
    /// record.
    pub fn for_each_tuple(&self, mut f: impl FnMut(&[RecordRef<'_>])) {
        let mut iters: Vec<PartsIter<'_>> = self.streams.iter().map(PartsIter::new).collect();
        let mut row: Vec<RecordRef<'_>> = Vec::with_capacity(iters.len());
        for _ in 0..self.len {
            row.clear();
            for it in &mut iters {
                if let Some(rec) = it.next() {
                    row.push(rec);
                }
            }
            if row.len() == iters.len() {
                f(&row);
            }
        }
    }
}

struct MultiBatchIter<'a> {
    iters: Vec<PartsIter<'a>>,
    remaining: usize,
}

impl<'a> Iterator for MultiBatchIter<'a> {
    type Item = Vec<RecordRef<'a>>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if self.remaining == 0 {
            return None;
        }
        let mut row = Vec::with_capacity(self.iters.len());
        for it in &mut self.iters {
            row.push(it.next()?);
        }
        self.remaining -= 1;
        Some(row)
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        (self.remaining, Some(self.remaining))
    }
}

impl ExactSizeIterator for MultiBatchIter<'_> {}

/// Reader for `N >= 1` synchronized FASTQ files (such as `I1 + R1 + R2`), read in step
/// sequentially or in parallel.
///
/// With [`check_names`](Self::check_names) enabled (the default), read identifiers must match
/// across all streams up to the first space or tab, ignoring a trailing `/1` or `/2`.
///
/// # Example
///
/// ```
/// use std::sync::atomic::{AtomicU64, Ordering};
///
/// use okazaki_fastq::MultiReader;
///
/// let dir = std::env::temp_dir();
/// let pid = std::process::id();
/// let i1 = dir.join(format!("okazaki-multi-doc-{pid}_I1.fq"));
/// let r1 = dir.join(format!("okazaki-multi-doc-{pid}_R1.fq"));
/// let r2 = dir.join(format!("okazaki-multi-doc-{pid}_R2.fq"));
/// std::fs::write(&i1, b"@a/1\nACGT\n+\nIIII\n")?;
/// std::fs::write(&r1, b"@a/1\nGGGG\n+\nIIII\n")?;
/// std::fs::write(&r2, b"@a/2\nCCCC\n+\nIIII\n")?;
///
/// let count = AtomicU64::new(0);
/// MultiReader::from_paths(&[&i1, &r1, &r2])?.par_for_each_batch(|batch| {
///     for tuple in batch.iter() {
///         assert_eq!(tuple.len(), 3);
///         assert_eq!(tuple[0].sequence(), b"ACGT");
///         assert_eq!(tuple[1].sequence(), b"GGGG");
///         assert_eq!(tuple[2].sequence(), b"CCCC");
///     }
///     count.fetch_add(batch.len() as u64, Ordering::Relaxed);
///     Ok(())
/// })?;
/// assert_eq!(count.into_inner(), 1);
/// # std::fs::remove_file(&i1)?;
/// # std::fs::remove_file(&r1)?;
/// # std::fs::remove_file(&r2)?;
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug)]
pub struct MultiReader {
    readers: Vec<ParallelReader>,
    check_names: bool,
    seq: Option<MultiRecords>,
}

impl MultiReader {
    /// Opens `paths` (`N >= 1`), detecting the compression of each file as in
    /// [`ParallelReader::from_path`].
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `paths` is empty, and any error from opening
    /// any of the files.
    pub fn from_paths<P: AsRef<Path>>(paths: &[P]) -> io::Result<Self> {
        if paths.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "MultiReader requires at least one FASTQ file",
            ));
        }
        let mut readers = Vec::with_capacity(paths.len());
        for path in paths {
            readers.push(ParallelReader::from_path(path)?);
        }
        Self::new(readers)
    }

    /// Combines `N >= 1` opened [`ParallelReader`]s into a synchronized reader.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `readers` is empty.
    pub fn new(readers: Vec<ParallelReader>) -> io::Result<Self> {
        if readers.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "MultiReader requires at least one FASTQ reader",
            ));
        }
        Ok(Self {
            readers,
            check_names: true,
            seq: None,
        })
    }

    /// Sets whether read identifiers must agree across all streams (default `true`). Identifiers
    /// are compared up to the first space or tab, ignoring a trailing `/1` or `/2`.
    #[must_use]
    pub fn check_names(mut self, check: bool) -> Self {
        self.check_names = check;
        if let Some(seq) = &mut self.seq {
            seq.check_names = check;
        }
        self
    }

    /// Sets for every stream whether every quality line is searched for its end (default `true`);
    /// see [`ParallelReader::set_scan_quality_lines`].
    #[must_use]
    pub fn set_scan_quality_lines(mut self, scan: bool) -> Self {
        self.readers = self
            .readers
            .into_iter()
            .map(|r| r.set_scan_quality_lines(scan))
            .collect();
        self
    }

    /// Returns `true` if every quality line of every stream is searched for its end; see
    /// [`set_scan_quality_lines`](Self::set_scan_quality_lines).
    pub fn scan_quality_lines(&self) -> bool {
        self.readers.iter().all(ParallelReader::scan_quality_lines)
    }

    /// Sets whether BGZF streams must end with the BGZF end-of-file marker block (default
    /// `false`); see [`ParallelReader::set_require_eof_block`].
    #[must_use]
    pub fn set_require_eof_block(mut self, require: bool) -> Self {
        self.readers = self
            .readers
            .into_iter()
            .map(|r| r.set_require_eof_block(require))
            .collect();
        self
    }

    /// Returns `true` if any of the streams is BGZF that ended without the BGZF end-of-file
    /// marker block; see [`ParallelReader::eof_block_missing`]. It reflects reading with
    /// [`read_tuple`](Self::read_tuple): [`records`](Self::records) and the
    /// `par_for_each_batch` methods consume the reader, so set
    /// [`set_require_eof_block(true)`](Self::set_require_eof_block) to have a missing marker
    /// returned as an error there.
    pub fn eof_block_missing(&self) -> bool {
        self.readers.iter().any(ParallelReader::eof_block_missing)
    }

    /// Number of synchronized FASTQ streams.
    #[inline]
    pub fn len(&self) -> usize {
        self.readers.len()
    }

    /// Returns `true` if there are no streams (always `false` for a constructed `MultiReader`).
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.readers.is_empty()
    }

    /// Reads the next synchronized tuple of records sequentially into `dst`, reusing its buffers.
    /// Returns `Ok(false)` once all streams have ended cleanly.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `dst.len() != self.len()`, and the errors
    /// described for [`MultiRecords::read_tuple`].
    pub fn read_tuple(&mut self, dst: &mut [Record]) -> io::Result<bool> {
        if self.seq.is_none() {
            let mut seq_readers = Vec::with_capacity(self.readers.len());
            for r in &self.readers {
                seq_readers.push(r.sequential_reader()?);
            }
            self.seq = Some(MultiRecords {
                readers: seq_readers,
                check_names: self.check_names,
                tuples: 0,
                failed: None,
            });
        }
        self.seq.as_mut().unwrap().read_tuple(dst)
    }

    /// Consumes this reader and returns a sequential [`MultiRecords`] iterator over tuples of
    /// records read on the calling thread.
    ///
    /// # Errors
    ///
    /// Returns any error from opening any stream sequentially.
    pub fn records(self) -> io::Result<MultiRecords> {
        if let Some(seq) = self.seq {
            return Ok(seq);
        }
        let mut seq_readers = Vec::with_capacity(self.readers.len());
        for r in &self.readers {
            seq_readers.push(r.sequential_reader()?);
        }
        Ok(MultiRecords {
            readers: seq_readers,
            check_names: self.check_names,
            tuples: 0,
            failed: None,
        })
    }

    /// Reads all streams to the end and calls `f` on synchronized [`MultiBatch`]es, in parallel on
    /// a pool with one thread per available CPU created for this call; see
    /// [`par_for_each_batch_on_pool`](Self::par_for_each_batch_on_pool).
    ///
    /// # Errors
    ///
    /// As for [`par_for_each_batch_on_pool`](Self::par_for_each_batch_on_pool), and an error if
    /// the pool cannot be created.
    pub fn par_for_each_batch<F>(self, f: F) -> io::Result<()>
    where
        F: Fn(&MultiBatch) -> io::Result<()> + Sync,
    {
        self.par_for_each_batch_on_pool(&default_pool()?, f)
    }

    /// Reads all streams to the end and calls `f` on synchronized [`MultiBatch`]es, in parallel on
    /// `pool`.
    ///
    /// BGZF streams are inflated and speculatively scanned on `pool` when `pool` has at least four
    /// threads. `f` is called concurrently with batches in arbitrary order; tuples within each
    /// batch are in input order and every tuple is delivered exactly once.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if [`read_tuple`](Self::read_tuple) has been
    /// called, since the batches would start again from the first tuple; use
    /// [`records`](Self::records) to continue after it. Otherwise returns the first error from
    /// any stream or from `f`; [`io::ErrorKind::InvalidData`] if the streams hold different
    /// numbers of records or, with [`check_names`](Self::check_names), if the read identifiers
    /// of a tuple disagree.
    pub fn par_for_each_batch_on_pool<F>(
        self,
        pool: &Arc<rayon::ThreadPool>,
        f: F,
    ) -> io::Result<()>
    where
        F: Fn(&MultiBatch) -> io::Result<()> + Sync,
    {
        if self.seq.is_some() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "MultiReader::par_for_each_batch cannot continue after read_tuple; use records()",
            ));
        }
        let workers = pool.current_num_threads().max(1);
        let max_in_flight = (workers * 2).max(4);
        let recycle_cap = max_in_flight + BATCHES_AHEAD + 4;
        // Declared before `rxs` so receivers drop first on every return path, unblocking scanner
        // threads before `scanners` joins them.
        let mut scanners = Scanners::default();
        let mut rxs = Vec::with_capacity(self.readers.len());
        for reader in &self.readers {
            rxs.push(scanners.spawn_reader(reader, pool, recycle_cap, self.readers.len())?);
        }
        let panic = CallbackPanic::default();

        let aborted = AtomicBool::new(false);
        let first_err: Mutex<Option<io::Error>> = Mutex::new(None);
        let fail = |e: io::Error| {
            aborted.store(true, Ordering::Relaxed);
            let mut slot = first_err.lock().unwrap();
            if slot.is_none() {
                *slot = Some(e);
            }
        };
        let check = self.check_names;
        let on_pool = pool.current_thread_index().is_some();
        let in_flight = InFlight::new();

        pool.in_place_scope(|scope| {
            let mut queues: Vec<Queue<'_>> = rxs.iter().map(Queue::new).collect();
            let mut paired = 0u64;
            let mut avails = vec![0usize; queues.len()];
            loop {
                let Some(permit) = in_flight.acquire(max_in_flight, on_pool, &aborted) else {
                    break;
                };
                let mut err = None;
                for (slot, q) in avails.iter_mut().zip(queues.iter_mut()) {
                    match q.fill() {
                        Ok(a) => *slot = a,
                        Err(e) => {
                            err = Some(e);
                            break;
                        },
                    }
                }
                if let Some(e) = err {
                    fail(e);
                    break;
                }
                let min_avail = avails.iter().copied().min().unwrap_or(0);
                let max_avail = avails.iter().copied().max().unwrap_or(0);
                if max_avail == 0 {
                    break;
                }
                if min_avail == 0 {
                    let ended = avails.iter().position(|&a| a == 0).unwrap();
                    let longer = avails.iter().position(|&a| a > 0).unwrap();
                    fail(unequal_counts(paired, ended, longer));
                    break;
                }
                let n = min_avail;
                let streams: Vec<Parts> = queues.iter_mut().map(|q| q.take(n)).collect();
                let batch = MultiBatch { streams, len: n };
                let first = paired;
                paired += n as u64;
                let (f, aborted, fail, panic) = (&f, &aborted, &fail, &panic);
                scope.spawn(move |_| {
                    let _permit = permit;
                    if aborted.load(Ordering::Relaxed) {
                        return;
                    }
                    if check && batch.num_streams() > 1 {
                        for stream_idx in 1..batch.num_streams() {
                            for (i, (a, b)) in
                                batch.stream(0).zip(batch.stream(stream_idx)).enumerate()
                            {
                                if a.head() == b.head() {
                                    continue;
                                }
                                if pair_id(a.id()) != pair_id(b.id()) {
                                    fail(name_mismatch(
                                        first + i as u64 + 1,
                                        stream_idx,
                                        a.id(),
                                        b.id(),
                                    ));
                                    return;
                                }
                            }
                        }
                    }
                    if let Err(e) = panic.call(|| f(&batch)) {
                        fail(e);
                    }
                });
            }
        });

        drop(rxs);
        let scanners_ok = scanners.join();
        panic.resume();
        match first_err.into_inner().unwrap() {
            Some(e) => Err(e),
            None if !scanners_ok => Err(io::Error::other("FASTQ scanner thread panicked")),
            None => Ok(()),
        }
    }
}

/// Sequential reader of synchronized FASTQ record tuples, returned by [`MultiReader::records`].
///
/// [`read_tuple`](Self::read_tuple) fills a caller-provided slice of reused [`Record`]s; the
/// [`Iterator`] yields owned `Vec<Record>` tuples and stops after the first error.
pub struct MultiRecords {
    readers: Vec<Reader<Box<dyn Read + Send>>>,
    check_names: bool,
    tuples: u64,
    failed: Option<(io::ErrorKind, String)>,
}

impl fmt::Debug for MultiRecords {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("MultiRecords")
            .field("streams", &self.readers.len())
            .field("tuples", &self.tuples)
            .field("check_names", &self.check_names)
            .finish_non_exhaustive()
    }
}

impl MultiRecords {
    /// Number of synchronized FASTQ streams.
    #[inline]
    pub fn len(&self) -> usize {
        self.readers.len()
    }

    /// Returns `true` if there are no streams.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.readers.is_empty()
    }

    /// Reads the next synchronized tuple into `dst`, reusing its buffers. Returns `Ok(false)` once
    /// all streams have ended.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `dst.len() != self.len()`, any error from
    /// reading any stream, and [`io::ErrorKind::InvalidData`] if the streams end at different
    /// record counts or, with name checks enabled, if the identifiers of a tuple disagree.
    pub fn read_tuple(&mut self, dst: &mut [Record]) -> io::Result<bool> {
        if dst.len() != self.readers.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "expected destination slice of length {}, got {}",
                    self.readers.len(),
                    dst.len()
                ),
            ));
        }
        if let Some((kind, msg)) = &self.failed {
            return Err(io::Error::new(*kind, msg.clone()));
        }
        let res = self.next_tuple(dst);
        if let Err(e) = &res {
            self.failed = Some((e.kind(), e.to_string()));
        }
        res
    }

    fn next_tuple(&mut self, dst: &mut [Record]) -> io::Result<bool> {
        let mut any_more = false;
        let mut first_ended = None;
        let mut first_more = None;
        for (idx, (reader, slot)) in self.readers.iter_mut().zip(dst.iter_mut()).enumerate() {
            if reader.read_record(slot)? {
                any_more = true;
                first_more.get_or_insert(idx);
            } else {
                first_ended.get_or_insert(idx);
            }
        }
        if !any_more {
            return Ok(false);
        }
        if let (Some(ended), Some(longer)) = (first_ended, first_more) {
            return Err(unequal_counts(self.tuples, ended, longer));
        }
        self.tuples += 1;
        if self.check_names && dst.len() > 1 {
            let first = dst[0].as_ref();
            let first_pid = pair_id(first.id());
            for (idx, rec) in dst.iter().enumerate().skip(1) {
                let view = rec.as_ref();
                if view.head() != first.head() && pair_id(view.id()) != first_pid {
                    return Err(name_mismatch(self.tuples, idx, first.id(), view.id()));
                }
            }
        }
        Ok(true)
    }
}

impl Iterator for MultiRecords {
    type Item = io::Result<Vec<Record>>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.failed.is_some() {
            return None;
        }
        let mut row = vec![Record::default(); self.readers.len()];
        match self.read_tuple(&mut row) {
            Ok(true) => Some(Ok(row)),
            Ok(false) => None,
            Err(e) => Some(Err(e)),
        }
    }
}

#[cfg(test)]
mod tests {
    use std::io::Write;
    use std::path::PathBuf;
    use std::sync::atomic::AtomicUsize;

    use okazaki_bgzf::{CompressionLevel, Writer as BgzfWriter};

    use super::*;

    fn make_pool(n: usize) -> Arc<rayon::ThreadPool> {
        Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(n)
                .build()
                .unwrap(),
        )
    }

    fn make_three_streams(n: usize) -> (Vec<u8>, Vec<u8>, Vec<u8>) {
        let (mut i1, mut r1, mut r2) = (Vec::new(), Vec::new(), Vec::new());
        for i in 0..n {
            let l1 = 80 + i % 40;
            let l2 = 40 + (i * 5) % 60;
            writeln!(i1, "@read{i:05} I1").unwrap();
            i1.extend_from_slice(b"ACGTACGT\n+\nIIIIIIII\n");

            writeln!(r1, "@read{i:05}/1 R1").unwrap();
            r1.extend(std::iter::repeat_n(b'A', l1));
            r1.extend_from_slice(b"\n+\n");
            r1.extend(std::iter::repeat_n(b'I', l1));
            r1.push(b'\n');

            writeln!(r2, "@read{i:05}/2 R2").unwrap();
            r2.extend(std::iter::repeat_n(b'T', l2));
            r2.extend_from_slice(b"\n+\n");
            r2.extend(std::iter::repeat_n(b'5', l2));
            r2.push(b'\n');
        }
        (i1, r1, r2)
    }

    fn gzip(data: &[u8]) -> Vec<u8> {
        let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        enc.write_all(data).unwrap();
        enc.finish().unwrap()
    }

    fn bgzf(data: &[u8]) -> Vec<u8> {
        let mut w = BgzfWriter::with_level(Vec::new(), CompressionLevel::FAST);
        w.write_all(data).unwrap();
        w.finish().unwrap()
    }

    fn tmp(name: &str, bytes: &[u8]) -> PathBuf {
        let p = std::env::temp_dir().join(format!("okazaki-multi-{}-{name}", std::process::id()));
        std::fs::write(&p, bytes).unwrap();
        p
    }

    #[test]
    fn three_way_plain_gzip_bgzf_sequential_and_parallel() {
        let n = 4_000usize;
        let (t_i1, t_r1, t_r2) = make_three_streams(n);

        let plain = [
            tmp("p_i1.fq", &t_i1),
            tmp("p_r1.fq", &t_r1),
            tmp("p_r2.fq", &t_r2),
        ];
        let gz = [
            tmp("g_i1.fq.gz", &gzip(&t_i1)),
            tmp("g_r1.fq.gz", &gzip(&t_r1)),
            tmp("g_r2.fq.gz", &gzip(&t_r2)),
        ];
        let bgz = [
            tmp("b_i1.fq.bgz", &bgzf(&t_i1)),
            tmp("b_r1.fq.bgz", &bgzf(&t_r1)),
            tmp("b_r2.fq.bgz", &bgzf(&t_r2)),
        ];

        for paths in [&plain, &gz, &bgz] {
            // Sequential via `read_tuple`.
            let mut mr = MultiReader::from_paths(paths).unwrap();
            assert_eq!(mr.len(), 3);
            assert!(!mr.is_empty());
            let mut buf = vec![Record::default(); 3];
            let mut seq_count = 0usize;
            while mr.read_tuple(&mut buf).unwrap() {
                assert_eq!(buf[0].as_ref().sequence(), b"ACGTACGT");
                assert_eq!(
                    buf[1].as_ref().id(),
                    format!("read{seq_count:05}/1").as_bytes()
                );
                assert_eq!(
                    buf[2].as_ref().id(),
                    format!("read{seq_count:05}/2").as_bytes()
                );
                seq_count += 1;
            }
            assert_eq!(seq_count, n);

            // Sequential via `records()` iterator.
            let iter_count = MultiReader::from_paths(paths)
                .unwrap()
                .records()
                .unwrap()
                .collect::<io::Result<Vec<_>>>()
                .unwrap()
                .len();
            assert_eq!(iter_count, n);

            // Parallel across pool sizes (1, 2, 4 -> exercises both streaming and parallel BGZF).
            for threads in [1, 2, 4] {
                let pool = make_pool(threads);
                let seen = Mutex::new(Vec::with_capacity(n));
                MultiReader::from_paths(paths)
                    .unwrap()
                    .par_for_each_batch_on_pool(&pool, |batch| {
                        let mut local = Vec::with_capacity(batch.len());
                        assert_eq!(batch.num_streams(), 3);
                        for tuple in batch.iter() {
                            assert_eq!(tuple.len(), 3);
                            assert_eq!(tuple[0].sequence(), b"ACGTACGT");
                            local.push(tuple[0].id().to_vec());
                        }
                        seen.lock().unwrap().append(&mut local);
                        Ok(())
                    })
                    .unwrap();
                let mut ids = seen.into_inner().unwrap();
                ids.sort();
                assert_eq!(ids.len(), n);
                assert_eq!(ids[0], b"read00000");
                assert_eq!(ids[n - 1], format!("read{:05}", n - 1).as_bytes());
            }
        }

        for p in plain.into_iter().chain(gz).chain(bgz) {
            let _ = std::fs::remove_file(p);
        }
    }

    #[test]
    fn parallel_batches_after_read_tuple_are_rejected() {
        let (t_i1, t_r1, t_r2) = make_three_streams(3);
        let paths = [
            tmp("seq_i1.fq", &t_i1),
            tmp("seq_r1.fq", &t_r1),
            tmp("seq_r2.fq", &t_r2),
        ];
        let mut buf = vec![Record::default(); 3];

        let mut mr = MultiReader::from_paths(&paths).unwrap();
        assert!(mr.read_tuple(&mut buf).unwrap());
        let tuples = AtomicUsize::new(0);
        let err = mr
            .par_for_each_batch_on_pool(&make_pool(2), |batch| {
                tuples.fetch_add(batch.len(), Ordering::Relaxed);
                Ok(())
            })
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
        assert_eq!(tuples.into_inner(), 0);

        // `records` continues after the tuple already read.
        let mut mr = MultiReader::from_paths(&paths).unwrap();
        assert!(mr.read_tuple(&mut buf).unwrap());
        let rest = mr
            .records()
            .unwrap()
            .collect::<io::Result<Vec<_>>>()
            .unwrap();
        assert_eq!(rest.len(), 2);
        assert_eq!(rest[0][0].as_ref().id(), b"read00001");

        for p in paths {
            let _ = std::fs::remove_file(p);
        }
    }

    #[test]
    fn rejects_empty_paths_unequal_counts_name_mismatch_and_early_stop() {
        let empty: &[&Path] = &[];
        assert_eq!(
            MultiReader::from_paths(empty).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );

        let (t_i1, t_r1, mut t_r2) = make_three_streams(100);
        let p_i1 = tmp("err_i1.fq", &t_i1);
        let p_r1 = tmp("err_r1.fq", &t_r1);

        // Unequal counts: truncate R2 by removing last record.
        let cut = t_r2.windows(10).rposition(|w| w == b"@read00099").unwrap();
        let p_r2_short = tmp("err_r2_short.fq", &t_r2[..cut]);
        let err = MultiReader::from_paths(&[&p_i1, &p_r1, &p_r2_short])
            .unwrap()
            .par_for_each_batch_on_pool(&make_pool(2), |_| Ok(()))
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(
            err.to_string().contains("different numbers of records"),
            "{err}"
        );

        let seq_err = MultiReader::from_paths(&[&p_i1, &p_r1, &p_r2_short])
            .unwrap()
            .records()
            .unwrap()
            .collect::<io::Result<Vec<_>>>()
            .unwrap_err();
        assert_eq!(seq_err.kind(), io::ErrorKind::InvalidData);

        // Name mismatch: mutate one read name in R2.
        let pos = t_r2.windows(10).position(|w| w == b"@read00050").unwrap();
        t_r2[pos + 5] = b'9';
        let p_r2_bad = tmp("err_r2_bad.fq", &t_r2);

        let err = MultiReader::from_paths(&[&p_i1, &p_r1, &p_r2_bad])
            .unwrap()
            .par_for_each_batch_on_pool(&make_pool(2), |_| Ok(()))
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("different names"), "{err}");

        // `check_names(false)` succeeds despite mismatch.
        let count = AtomicUsize::new(0);
        MultiReader::from_paths(&[&p_i1, &p_r1, &p_r2_bad])
            .unwrap()
            .check_names(false)
            .par_for_each_batch_on_pool(&make_pool(2), |batch| {
                count.fetch_add(batch.len(), Ordering::Relaxed);
                Ok(())
            })
            .unwrap();
        assert_eq!(count.into_inner(), 100);

        // Callback error stops early and propagates.
        let err = MultiReader::from_paths(&[&p_i1, &p_r1, &p_r2_bad])
            .unwrap()
            .check_names(false)
            .par_for_each_batch_on_pool(&make_pool(2), |_| {
                Err(io::Error::new(io::ErrorKind::BrokenPipe, "stop early"))
            })
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::BrokenPipe);

        for p in [p_i1, p_r1, p_r2_short, p_r2_bad] {
            let _ = std::fs::remove_file(p);
        }
    }
}
