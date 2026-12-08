//! Paired-end FASTQ reading: two files (R1 and R2) read in step.

use std::collections::VecDeque;
use std::io::{self, Read};
use std::ops::Range;
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex};
use std::time::Duration;
use std::{fmt, thread};

use crossbeam_channel::{Receiver, Sender};

use crate::parallel::{
    BatchBacking, BgzfBatchReader, CallbackPanic, ParallelReader, Splitter, ZeroCopyBatch,
    ZeroCopyRangeIter, default_pool, recv_while_helping,
};
use crate::reader::{Compression, Reader, RecordBatch};
use crate::record::{FastqSpan, Record, RecordRef};
use crate::scan::QualityLines;

/// Bytes of decompressed input per batch read from one file.
const BATCH_BYTES: usize = 1 << 20;

/// Batches of one file buffered ahead of the pairing step.
pub(crate) const BATCHES_AHEAD: usize = 4;

/// Pool size from which BGZF files are inflated and speculatively scanned on the pool.
pub(crate) const PARALLEL_BGZF_THREADS: usize = 4;

/// Pool size from which each file is decompressed by the parallel gzip decoder instead of one
/// thread per file.
const PARALLEL_GZ_THREADS: usize = 12;

/// A [`RecordBatch`] returned to its scanner thread for reuse once all references drop.
pub(crate) struct RecycledBatch {
    batch: Option<RecordBatch>,
    recycle_tx: Sender<RecordBatch>,
}

impl RecycledBatch {
    fn new(batch: RecordBatch, recycle_tx: Sender<RecordBatch>) -> Self {
        Self {
            batch: Some(batch),
            recycle_tx,
        }
    }

    #[inline]
    fn get(&self) -> &RecordBatch {
        self.batch.as_ref().expect("RecycledBatch dropped")
    }
}

impl Drop for RecycledBatch {
    fn drop(&mut self) {
        if let Some(mut batch) = self.batch.take() {
            batch.clear();
            let _ = self.recycle_tx.try_send(batch);
        }
    }
}

/// One scanned batch of FASTQ records from either a streaming reader or a parallel BGZF reader.
pub(crate) enum MateBatch {
    Recycled(RecycledBatch),
    ZeroCopy(ZeroCopyBatch),
}

impl MateBatch {
    #[inline]
    pub(crate) fn len(&self) -> usize {
        match self {
            Self::Recycled(b) => b.get().len(),
            Self::ZeroCopy(b) => b.len(),
        }
    }

    #[inline]
    fn iter_range(&self, range: Range<usize>) -> MateBatchIter<'_> {
        match self {
            Self::Recycled(b) => {
                let (spans, data) = b.get().spans_and_data(range);
                MateBatchIter::Spans {
                    data,
                    spans: spans.iter(),
                }
            },
            Self::ZeroCopy(b) => MateBatchIter::ZeroCopy(b.iter_range(range)),
        }
    }
}

enum MateBatchIter<'a> {
    Spans {
        data: &'a [u8],
        spans: std::slice::Iter<'a, FastqSpan>,
    },
    ZeroCopy(ZeroCopyRangeIter<'a>),
}

impl<'a> Iterator for MateBatchIter<'a> {
    type Item = RecordRef<'a>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::Spans { data, spans } => spans.next().map(|s| s.slice(data)),
            Self::ZeroCopy(iter) => iter.next(),
        }
    }
}

/// Reads of one file inside a shared [`MateBatch`].
#[derive(Clone)]
pub(crate) struct Part {
    pub(crate) batch: Arc<MateBatch>,
    pub(crate) range: Range<usize>,
}

/// One or more [`Part`] slices making up one stream of a synchronized batch.
pub(crate) enum Parts {
    One(Part),
    Many(Vec<Part>),
}

impl Parts {
    #[inline]
    pub(crate) fn as_slice(&self) -> &[Part] {
        match self {
            Self::One(part) => std::slice::from_ref(part),
            Self::Many(parts) => parts.as_slice(),
        }
    }
}

/// Records of both files of a pair, in input order: record `i` of R1 is the mate of record `i`
/// of R2.
pub struct PairedBatch {
    r1: Parts,
    r2: Parts,
    len: usize,
}

impl fmt::Debug for PairedBatch {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("PairedBatch")
            .field("pairs", &self.len)
            .finish_non_exhaustive()
    }
}

impl PairedBatch {
    /// Number of read pairs.
    #[inline]
    pub fn len(&self) -> usize {
        self.len
    }

    /// Returns `true` if the batch holds no pairs.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Iterates over the R1 records.
    pub fn r1(&self) -> impl Iterator<Item = RecordRef<'_>> {
        PartsIter::new(&self.r1)
    }

    /// Iterates over the R2 records.
    pub fn r2(&self) -> impl Iterator<Item = RecordRef<'_>> {
        PartsIter::new(&self.r2)
    }

    /// Iterates over the pairs as `(R1 record, R2 record)`.
    pub fn iter(&self) -> impl Iterator<Item = (RecordRef<'_>, RecordRef<'_>)> {
        match (&self.r1, &self.r2) {
            (Parts::One(p1), Parts::One(p2)) => match (p1.batch.as_ref(), p2.batch.as_ref()) {
                (MateBatch::Recycled(b1), MateBatch::Recycled(b2)) => {
                    let (s1, d1) = b1.get().spans_and_data(p1.range.clone());
                    let (s2, d2) = b2.get().spans_and_data(p2.range.clone());
                    PairedIter::One {
                        data1: d1,
                        spans1: s1.iter(),
                        data2: d2,
                        spans2: s2.iter(),
                    }
                },
                _ => PairedIter::Many {
                    r1: PartsIter::new(&self.r1),
                    r2: PartsIter::new(&self.r2),
                },
            },
            _ => PairedIter::Many {
                r1: PartsIter::new(&self.r1),
                r2: PartsIter::new(&self.r2),
            },
        }
    }
}

pub(crate) struct PartsIter<'a> {
    parts: &'a [Part],
    current: MateBatchIter<'a>,
}

impl<'a> PartsIter<'a> {
    #[inline]
    pub(crate) fn new(parts: &'a Parts) -> Self {
        let slice = parts.as_slice();
        if let Some((first, rest)) = slice.split_first() {
            Self {
                parts: rest,
                current: first.batch.iter_range(first.range.clone()),
            }
        } else {
            Self {
                parts: &[],
                current: MateBatchIter::Spans {
                    data: &[],
                    spans: [].iter(),
                },
            }
        }
    }
}

impl<'a> Iterator for PartsIter<'a> {
    type Item = RecordRef<'a>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if let Some(rec) = self.current.next() {
                return Some(rec);
            }
            let (first, rest) = self.parts.split_first()?;
            self.parts = rest;
            self.current = first.batch.iter_range(first.range.clone());
        }
    }
}

enum PairedIter<'a> {
    One {
        data1: &'a [u8],
        spans1: std::slice::Iter<'a, FastqSpan>,
        data2: &'a [u8],
        spans2: std::slice::Iter<'a, FastqSpan>,
    },
    Many {
        r1: PartsIter<'a>,
        r2: PartsIter<'a>,
    },
}

impl<'a> Iterator for PairedIter<'a> {
    type Item = (RecordRef<'a>, RecordRef<'a>);

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::One {
                data1,
                spans1,
                data2,
                spans2,
            } => Some((spans1.next()?.slice(data1), spans2.next()?.slice(data2))),
            Self::Many { r1, r2 } => Some((r1.next()?, r2.next()?)),
        }
    }
}

/// Read identifier without a trailing `/1` or `/2` mate suffix.
pub(crate) fn pair_id(id: &[u8]) -> &[u8] {
    okazaki_core::seq::strip_mate_suffix(id)
}

/// The error for mates whose names differ; `pair` is 1-based.
fn name_mismatch(pair: u64, r1: &[u8], r2: &[u8]) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "read pair {pair} has different names in R1 and R2: {} and {}",
            String::from_utf8_lossy(r1),
            String::from_utf8_lossy(r2)
        ),
    )
}

/// The error for files holding different numbers of records, after `pairs` complete pairs.
fn unequal_counts(pairs: u64, r1_ended: bool) -> io::Error {
    let (ended, longer) = if r1_ended { ("R1", "R2") } else { ("R2", "R1") };
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "paired FASTQ files hold different numbers of records: {ended} ends after {pairs} \
             records, {longer} has more"
        ),
    )
}

/// Reader for a pair of FASTQ files, R1 and R2, read in step and processed in parallel.
///
/// [`PairedReader`] decompresses and scans both files at the same time, each on its own
/// thread, and cuts the two record streams into [`PairedBatch`]es holding the same reads of
/// both files. The batches are processed on a Rayon pool. With
/// [`check_names`](PairedReader::check_names) on (the default), the identifiers of every
/// pair must agree, ignoring a trailing `/1` or `/2`.
///
/// [`pairs`](Self::pairs) reads the pairs one by one on the calling thread instead.
///
/// # Example
///
/// ```
/// use std::sync::Arc;
/// use std::sync::atomic::{AtomicU64, Ordering};
///
/// use okazaki_fastq::{PairedReader, rayon};
///
/// let dir = std::env::temp_dir();
/// let (r1, r2) = (
///     dir.join(format!("okazaki-paired-doc-{}_R1.fq", std::process::id())),
///     dir.join(format!("okazaki-paired-doc-{}_R2.fq", std::process::id())),
/// );
/// std::fs::write(&r1, b"@a/1\nACGT\n+\nIIII\n@b/1\nGG\n+\nII\n")?;
/// std::fs::write(&r2, b"@a/2\nTTTT\n+\nIIII\n@b/2\nCC\n+\nII\n")?;
///
/// let pool = Arc::new(
///     rayon::ThreadPoolBuilder::new()
///         .num_threads(4)
///         .build()
///         .unwrap(),
/// );
/// let pairs = AtomicU64::new(0);
/// PairedReader::from_paths(&r1, &r2)?.par_for_each_batch_on_pool(&pool, |batch| {
///     for (m1, m2) in batch.iter() {
///         assert_eq!(m1.sequence().len(), m2.sequence().len());
///     }
///     pairs.fetch_add(batch.len() as u64, Ordering::Relaxed);
///     Ok(())
/// })?;
/// assert_eq!(pairs.into_inner(), 2);
/// # std::fs::remove_file(&r1)?;
/// # std::fs::remove_file(&r2)?;
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug)]
pub struct PairedReader {
    r1: ParallelReader,
    r2: ParallelReader,
    check_names: bool,
}

impl PairedReader {
    /// Opens both files, detecting the compression of each like [`ParallelReader::from_path`].
    ///
    /// # Errors
    ///
    /// Returns any error from opening either file.
    pub fn from_paths(r1: impl AsRef<Path>, r2: impl AsRef<Path>) -> io::Result<Self> {
        Ok(Self::new(
            ParallelReader::from_path(r1)?,
            ParallelReader::from_path(r2)?,
        ))
    }

    /// Pairs two opened files.
    pub fn new(r1: ParallelReader, r2: ParallelReader) -> Self {
        Self {
            r1,
            r2,
            check_names: true,
        }
    }

    /// Sets whether the identifiers of the two reads of each pair must agree (default `true`).
    /// Identifiers are compared up to the first space or tab, ignoring a trailing `/1` or `/2`.
    #[must_use]
    pub fn check_names(mut self, check: bool) -> Self {
        self.check_names = check;
        self
    }

    /// Sets for both files whether BGZF input must end with the BGZF end-of-file marker block
    /// (default `false`); see [`ParallelReader::set_require_eof_block`].
    #[must_use]
    pub fn set_require_eof_block(mut self, require: bool) -> Self {
        self.r1 = self.r1.set_require_eof_block(require);
        self.r2 = self.r2.set_require_eof_block(require);
        self
    }

    /// Returns `true` if either file is BGZF that ended without the BGZF end-of-file marker
    /// block; see [`ParallelReader::eof_block_missing`].
    pub fn eof_block_missing(&self) -> bool {
        self.r1.eof_block_missing() || self.r2.eof_block_missing()
    }

    /// Sets for both files whether every quality line is searched for its end (default `true`);
    /// see [`ParallelReader::set_scan_quality_lines`].
    #[must_use]
    pub fn set_scan_quality_lines(mut self, scan: bool) -> Self {
        self.r1 = self.r1.set_scan_quality_lines(scan);
        self.r2 = self.r2.set_scan_quality_lines(scan);
        self
    }

    /// Returns `true` if every quality line of both files is searched for its end; see
    /// [`set_scan_quality_lines`](Self::set_scan_quality_lines).
    pub fn scan_quality_lines(&self) -> bool {
        self.r1.scan_quality_lines() && self.r2.scan_quality_lines()
    }

    /// Returns an iterator over the read pairs that reads, decompresses and parses both files on
    /// the calling thread; see [`Pairs`]. Identifiers are checked as set with
    /// [`check_names`](Self::check_names).
    ///
    /// # Errors
    ///
    /// As for [`ParallelReader::sequential_reader`], for either file.
    pub fn pairs(&self) -> io::Result<Pairs> {
        Ok(Pairs {
            r1: self.r1.sequential_reader()?,
            r2: self.r2.sequential_reader()?,
            check_names: self.check_names,
            pairs: 0,
            failed: None,
        })
    }

    /// Reads both files to the end and calls `f` on batches of read pairs, in parallel on a pool
    /// with one thread per available CPU created for this call; see
    /// [`par_for_each_batch_on_pool`](Self::par_for_each_batch_on_pool).
    ///
    /// # Errors
    ///
    /// As for [`par_for_each_batch_on_pool`](Self::par_for_each_batch_on_pool), and an error if
    /// the pool cannot be created.
    pub fn par_for_each_batch<F>(&self, f: F) -> io::Result<()>
    where
        F: Fn(&PairedBatch) -> io::Result<()> + Sync,
    {
        self.par_for_each_batch_on_pool(&default_pool()?, f)
    }

    /// Reads both files to the end and calls `f` on batches of read pairs, in parallel on `pool`.
    ///
    /// Each file is decompressed and scanned on its own coordinator thread. With a pool of at
    /// least four threads, BGZF files are inflated and speculatively scanned in parallel on
    /// `pool`. With a pool of at least twelve threads, plain gzip files are also inflated in
    /// parallel on `pool`, under the conditions listed for
    /// [`ParallelReader::par_for_each_batch_on_pool`]. `f` is called
    /// concurrently, with batches in no particular order; pairs within a batch are in input
    /// order, and every pair is delivered exactly once. May be called from a worker thread of
    /// `pool`. If `f` panics, processing stops as after an error and the panic resumes on the
    /// calling thread once the batches in flight are done. The decompression and scanning threads
    /// have finished when this returns.
    ///
    /// # Errors
    ///
    /// Returns the first error from either file (as for [`ParallelReader::par_for_each_batch`])
    /// or from `f`; [`io::ErrorKind::InvalidData`] if the files hold different numbers of records
    /// or, with [`check_names`](Self::check_names), if the identifiers of a pair differ.
    /// Processing stops after the first error, and every batch delivered so far must be
    /// discarded.
    pub fn par_for_each_batch_on_pool<F>(
        &self,
        pool: &Arc<rayon::ThreadPool>,
        f: F,
    ) -> io::Result<()>
    where
        F: Fn(&PairedBatch) -> io::Result<()> + Sync,
    {
        let workers = pool.current_num_threads().max(1);
        let max_in_flight = (workers * 2).max(4);
        let recycle_cap = max_in_flight + BATCHES_AHEAD + 4;
        // Declared before the receivers so that, on every return path, the receivers are dropped
        // first (unblocking the scanners) and the scanner threads are then stopped and joined.
        let mut scanners = Scanners::default();
        let rx1 = scanners.spawn_reader(&self.r1, pool, recycle_cap, 2)?;
        let rx2 = scanners.spawn_reader(&self.r2, pool, recycle_cap, 2)?;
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
            let mut q1 = Queue::new(&rx1);
            let mut q2 = Queue::new(&rx2);
            // Pairs before the next batch, for 1-based pair numbers in errors.
            let mut paired = 0u64;
            loop {
                let Some(permit) = in_flight.acquire(max_in_flight, on_pool, &aborted) else {
                    break;
                };
                let avail1 = match q1.fill() {
                    Ok(a) => a,
                    Err(e) => {
                        fail(e);
                        break;
                    },
                };
                let avail2 = match q2.fill() {
                    Ok(b) => b,
                    Err(e) => {
                        fail(e);
                        break;
                    },
                };
                if avail1 == 0 && avail2 == 0 {
                    break;
                }
                if avail1 == 0 || avail2 == 0 {
                    fail(unequal_counts(paired, avail1 == 0));
                    break;
                }
                let n = avail1.min(avail2);
                let batch = PairedBatch {
                    r1: q1.take(n),
                    r2: q2.take(n),
                    len: n,
                };
                let first = paired;
                paired += n as u64;
                let (f, aborted, fail, panic) = (&f, &aborted, &fail, &panic);
                scope.spawn(move |_| {
                    let _permit = permit;
                    if aborted.load(Ordering::Relaxed) {
                        return;
                    }
                    if check {
                        for (i, (a, b)) in batch.iter().enumerate() {
                            if a.head() == b.head() {
                                continue;
                            }
                            if pair_id(a.id()) != pair_id(b.id()) {
                                fail(name_mismatch(first + i as u64 + 1, a.id(), b.id()));
                                return;
                            }
                        }
                    }
                    if let Err(e) = panic.call(|| f(&batch)) {
                        fail(e);
                    }
                });
            }
        });
        drop((rx1, rx2));
        let scanners_ok = scanners.join();
        panic.resume();
        match first_err.into_inner().unwrap() {
            Some(e) => Err(e),
            // A scanner that panicked closed its channel as if its file had ended.
            None if !scanners_ok => Err(io::Error::other("FASTQ scanner thread panicked")),
            None => Ok(()),
        }
    }
}

/// Sequential reader of read pairs, returned by [`PairedReader::pairs`].
///
/// [`read_pair`](Self::read_pair) fills two reused [`Record`]s; the [`Iterator`] yields owned
/// pairs and ends after the first error.
///
/// ```
/// use okazaki_fastq::{PairedReader, Record};
///
/// let dir = std::env::temp_dir();
/// let (r1, r2) = (
///     dir.join(format!("okazaki-pairs-doc-{}_R1.fq", std::process::id())),
///     dir.join(format!("okazaki-pairs-doc-{}_R2.fq", std::process::id())),
/// );
/// std::fs::write(&r1, b"@a/1\nACGT\n+\nIIII\n@b/1\nGG\n+\nII\n")?;
/// std::fs::write(&r2, b"@a/2\nTTTT\n+\nIIII\n@b/2\nCC\n+\nII\n")?;
///
/// let mut pairs = PairedReader::from_paths(&r1, &r2)?.pairs()?;
/// let (mut m1, mut m2) = (Record::default(), Record::default());
/// let mut n = 0;
/// while pairs.read_pair(&mut m1, &mut m2)? {
///     assert_eq!(m1.as_ref().sequence().len(), m2.as_ref().sequence().len());
///     n += 1;
/// }
/// assert_eq!(n, 2);
/// # std::fs::remove_file(&r1)?;
/// # std::fs::remove_file(&r2)?;
/// # Ok::<(), std::io::Error>(())
/// ```
pub struct Pairs {
    r1: Reader<Box<dyn Read + Send>>,
    r2: Reader<Box<dyn Read + Send>>,
    check_names: bool,
    /// Pairs read so far.
    pairs: u64,
    /// Error already returned; every later call returns it again.
    failed: Option<(io::ErrorKind, String)>,
}

impl fmt::Debug for Pairs {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Pairs")
            .field("pairs", &self.pairs)
            .field("check_names", &self.check_names)
            .finish_non_exhaustive()
    }
}

impl Pairs {
    /// Reads the next pair into `r1` and `r2`, reusing their buffers. Returns `Ok(false)` once
    /// both files have ended.
    ///
    /// # Errors
    ///
    /// Returns any error from reading either file (as for [`Reader::read_record`]), and
    /// [`io::ErrorKind::InvalidData`] if one file ends before the other or, with name checks on,
    /// if the identifiers of the pair differ. After an error, every later call returns it again.
    pub fn read_pair(&mut self, r1: &mut Record, r2: &mut Record) -> io::Result<bool> {
        if let Some((kind, msg)) = &self.failed {
            return Err(io::Error::new(*kind, msg.clone()));
        }
        let res = self.next_pair(r1, r2);
        if let Err(e) = &res {
            self.failed = Some((e.kind(), e.to_string()));
        }
        res
    }

    fn next_pair(&mut self, r1: &mut Record, r2: &mut Record) -> io::Result<bool> {
        let more1 = self.r1.read_record(r1)?;
        let more2 = self.r2.read_record(r2)?;
        match (more1, more2) {
            (false, false) => return Ok(false),
            (true, true) => {},
            (more1, _) => return Err(unequal_counts(self.pairs, !more1)),
        }
        self.pairs += 1;
        let (a, b) = (r1.as_ref(), r2.as_ref());
        if self.check_names && a.head() != b.head() && pair_id(a.id()) != pair_id(b.id()) {
            return Err(name_mismatch(self.pairs, a.id(), b.id()));
        }
        Ok(true)
    }
}

impl Iterator for Pairs {
    type Item = io::Result<(Record, Record)>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.failed.is_some() {
            return None;
        }
        let (mut r1, mut r2) = (Record::default(), Record::default());
        match self.read_pair(&mut r1, &mut r2) {
            Ok(true) => Some(Ok((r1, r2))),
            Ok(false) => None,
            Err(e) => Some(Err(e)),
        }
    }
}

/// Scanner threads of one call; dropping this stops and joins them.
#[derive(Default)]
pub(crate) struct Scanners {
    stop: Arc<AtomicBool>,
    handles: Vec<thread::JoinHandle<()>>,
}

/// Channel receiving scanned batches from a stream scanner thread.
pub(crate) type BatchRx = Receiver<io::Result<Arc<MateBatch>>>;

impl Scanners {
    /// Opens and scans `reader` on a background coordinator thread, using parallel BGZF
    /// inflation and speculative record scanning on `pool` when `reader` is BGZF and `pool` has
    /// at least [`PARALLEL_BGZF_THREADS`] threads. `streams` is the number of files read
    /// together on `pool`; parallel gzip decoding splits its memory budget between them.
    pub(crate) fn spawn_reader(
        &mut self,
        reader: &ParallelReader,
        pool: &Arc<rayon::ThreadPool>,
        recycle_cap: usize,
        streams: usize,
    ) -> io::Result<BatchRx> {
        if reader.compression() == Compression::Bgzf
            && pool.current_num_threads() >= PARALLEL_BGZF_THREADS
        {
            let bgzf = reader.bgzf_batch_reader_on_pool(pool)?;
            let qual = reader.quality_lines();
            let (rx, handle) = spawn_bgzf_scanner(bgzf, qual, Arc::clone(&self.stop))?;
            self.handles.push(handle);
            return Ok(rx);
        }
        let parallel_gz = pool.current_num_threads() >= PARALLEL_GZ_THREADS;
        let stream = reader.decoded_stream(pool, parallel_gz, streams)?;
        self.spawn(stream, reader.quality_lines(), recycle_cap)
    }

    /// Scans `stream` into batches on a dedicated thread.
    fn spawn(
        &mut self,
        stream: Box<dyn Read + Send>,
        qual: QualityLines,
        recycle_cap: usize,
    ) -> io::Result<BatchRx> {
        let (rx, handle) = spawn_scanner(stream, qual, Arc::clone(&self.stop), recycle_cap)?;
        self.handles.push(handle);
        Ok(rx)
    }

    /// Stops the threads and waits for them; returns `false` if one of them panicked. A scanner
    /// blocked on a full channel ends once its receiver is dropped; one blocked on input ends
    /// after its current read.
    pub(crate) fn join(&mut self) -> bool {
        self.stop.store(true, Ordering::Relaxed);
        let mut ok = true;
        for h in self.handles.drain(..) {
            ok &= h.join().is_ok();
        }
        ok
    }
}

impl Drop for Scanners {
    fn drop(&mut self) {
        self.join();
    }
}

/// Consumes inflated and speculatively scanned BGZF batches from `bgzf`, resolving seams into
/// [`ZeroCopyBatch`]es on a dedicated coordinator thread.
fn spawn_bgzf_scanner(
    mut bgzf: BgzfBatchReader,
    qual: QualityLines,
    stop: Arc<AtomicBool>,
) -> io::Result<(BatchRx, thread::JoinHandle<()>)> {
    let (tx, rx) = crossbeam_channel::bounded(BATCHES_AHEAD);
    let handle = thread::Builder::new()
        .name("okazaki-fq-bgzf".into())
        .spawn(move || {
            let mut splitter = Splitter::new(true, qual);
            loop {
                if stop.load(Ordering::Relaxed) {
                    break;
                }
                let owned = match bgzf.next_owned_batch() {
                    Ok(Some(b)) => b,
                    Ok(None) => {
                        match splitter.finish() {
                            Ok(Some(batch)) => {
                                let _ = tx.send(Ok(Arc::new(MateBatch::ZeroCopy(batch))));
                            },
                            Ok(None) => {},
                            Err(e) => {
                                let _ = tx.send(Err(e));
                            },
                        }
                        break;
                    },
                    Err(e) => {
                        let _ = tx.send(Err(e));
                        break;
                    },
                };
                let backing = BatchBacking::Bgzf {
                    batch: owned,
                    chain: 0..0,
                };
                match splitter.split(backing) {
                    Ok(Some(batch)) => {
                        if tx.send(Ok(Arc::new(MateBatch::ZeroCopy(batch)))).is_err() {
                            break;
                        }
                    },
                    Ok(None) => {},
                    Err(e) => {
                        let _ = tx.send(Err(e));
                        break;
                    },
                }
            }
        })?;
    Ok((rx, handle))
}

/// Scans `stream` into batches on a dedicated thread, reusing returned [`RecordBatch`] buffers.
fn spawn_scanner(
    stream: Box<dyn Read + Send>,
    qual: QualityLines,
    stop: Arc<AtomicBool>,
    recycle_cap: usize,
) -> io::Result<(BatchRx, thread::JoinHandle<()>)> {
    let (tx, rx) = crossbeam_channel::bounded(BATCHES_AHEAD);
    let (recycle_tx, recycle_rx) = crossbeam_channel::bounded::<RecordBatch>(recycle_cap);
    let handle = thread::Builder::new()
        .name("okazaki-fq-mate".into())
        .spawn(move || {
            let mut reader = Reader::with_capacity(stream, BATCH_BYTES);
            reader.set_scan_quality_lines(qual == QualityLines::Scan);
            loop {
                if stop.load(Ordering::Relaxed) {
                    break;
                }
                let mut batch = recycle_rx
                    .try_recv()
                    .unwrap_or_else(|_| RecordBatch::with_capacity(BATCH_BYTES, 4096));
                match reader.read_batch(&mut batch) {
                    Ok(0) => break,
                    Ok(_) => {
                        let recycled = Arc::new(MateBatch::Recycled(RecycledBatch::new(
                            batch,
                            recycle_tx.clone(),
                        )));
                        if tx.send(Ok(recycled)).is_err() {
                            break;
                        }
                    },
                    Err(e) => {
                        let _ = tx.send(Err(e));
                        break;
                    },
                }
            }
        })?;
    Ok((rx, handle))
}

/// Records of one file received but not yet synchronized.
pub(crate) struct Queue<'a> {
    rx: &'a BatchRx,
    parts: VecDeque<Part>,
    available: usize,
    done: bool,
}

impl<'a> Queue<'a> {
    pub(crate) fn new(rx: &'a BatchRx) -> Self {
        Self {
            rx,
            parts: VecDeque::new(),
            available: 0,
            done: false,
        }
    }

    /// Receives batches until at least one record is queued or the file ends; returns the
    /// number of queued records.
    pub(crate) fn fill(&mut self) -> io::Result<usize> {
        while self.available == 0 && !self.done {
            match recv_while_helping(self.rx) {
                Ok(Ok(batch)) => {
                    let n = batch.len();
                    if n > 0 {
                        self.available += n;
                        self.parts.push_back(Part { batch, range: 0..n });
                    }
                },
                Ok(Err(e)) => return Err(e),
                Err(_) => self.done = true,
            }
        }
        Ok(self.available)
    }

    /// Removes the first `n` queued records (`n <= available`).
    pub(crate) fn take(&mut self, mut n: usize) -> Parts {
        self.available -= n;
        let front = self.parts.front_mut().expect("n <= available");
        if front.range.len() == n {
            return Parts::One(self.parts.pop_front().expect("front exists"));
        }
        if front.range.len() > n {
            let part = Part {
                batch: Arc::clone(&front.batch),
                range: front.range.start..front.range.start + n,
            };
            front.range.start += n;
            return Parts::One(part);
        }
        let mut out = Vec::with_capacity(2);
        while n > 0 {
            let front = self.parts.front_mut().expect("n <= available");
            let k = front.range.len().min(n);
            out.push(Part {
                batch: Arc::clone(&front.batch),
                range: front.range.start..front.range.start + k,
            });
            front.range.start += k;
            n -= k;
            if front.range.is_empty() {
                self.parts.pop_front();
            }
        }
        Parts::Many(out)
    }
}

/// Bounds the number of synchronized batches spawned on the pool at once.
pub(crate) struct InFlight {
    count: AtomicUsize,
    waiting: AtomicBool,
    wait: Mutex<()>,
    cvar: Condvar,
}

impl InFlight {
    pub(crate) fn new() -> Self {
        Self {
            count: AtomicUsize::new(0),
            waiting: AtomicBool::new(false),
            wait: Mutex::new(()),
            cvar: Condvar::new(),
        }
    }

    /// Waits until fewer than `limit` batches are in flight, or `aborted` is set.
    pub(crate) fn acquire<'a>(
        &'a self,
        limit: usize,
        on_pool: bool,
        aborted: &AtomicBool,
    ) -> Option<InFlightGuard<'a>> {
        loop {
            if aborted.load(Ordering::Relaxed) {
                return None;
            }
            if self.count.load(Ordering::Acquire) < limit {
                self.count.fetch_add(1, Ordering::AcqRel);
                return Some(InFlightGuard(self));
            }
            if on_pool {
                if rayon::yield_now() != Some(rayon::Yield::Executed) {
                    thread::sleep(Duration::from_micros(200));
                }
            } else {
                let guard = self
                    .wait
                    .lock()
                    .unwrap_or_else(std::sync::PoisonError::into_inner);
                self.waiting.store(true, Ordering::SeqCst);
                if self.count.load(Ordering::SeqCst) >= limit && !aborted.load(Ordering::Relaxed) {
                    let _guard = self
                        .cvar
                        .wait(guard)
                        .unwrap_or_else(std::sync::PoisonError::into_inner);
                }
                self.waiting.store(false, Ordering::Release);
            }
        }
    }
}

/// Releases one in-flight batch slot on drop, waking a waiting coordinator.
pub(crate) struct InFlightGuard<'a>(&'a InFlight);

impl Drop for InFlightGuard<'_> {
    fn drop(&mut self) {
        self.0.count.fetch_sub(1, Ordering::SeqCst);
        std::sync::atomic::fence(Ordering::SeqCst);
        if self.0.waiting.load(Ordering::Acquire) {
            let _guard = self
                .0
                .wait
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            self.0.cvar.notify_one();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::pair_id;

    #[test]
    fn mate_suffixes_are_ignored() {
        assert_eq!(pair_id(b"read1/1"), b"read1");
        assert_eq!(pair_id(b"read1/2"), b"read1");
        assert_eq!(pair_id(b"read1/3"), b"read1/3");
        assert_eq!(pair_id(b"read1"), b"read1");
    }
}
