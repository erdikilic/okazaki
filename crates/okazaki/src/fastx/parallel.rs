//! Parallel processing of FASTX records: [`ParallelProcessor`], ordered [`ParMap`], and stats.

use std::any::Any;
#[cfg(test)]
use std::cell::Cell;
use std::collections::BTreeMap;
use std::iter::FusedIterator;
use std::num::NonZeroUsize;
use std::panic::{self, AssertUnwindSafe};
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{self, Receiver, Sender, SyncSender};
use std::sync::{Arc, Condvar, Mutex, PoisonError, TryLockError};
use std::{fmt, io};

use okazaki_fastq::{EofBlockStatus, ParallelReader as FastqParallelReader};
use okazaki_seq::{FastxStats, FastxStatsAccumulator};

use super::FastxFormat;
use super::reader::{BATCH_BYTES, FastxBatch, FastxReader, ReaderBuilder, fastq_ref, open_input};
use super::record::{FastxRecord, FastxRef};

/// Per-thread state for [`process_parallel`](super::process_parallel), merged at the end.
///
/// Each worker thread clones the processor passed in once, calls
/// [`process_record`](Self::process_record) on its clone for every record it is given, and the
/// clones are merged into the original with [`merge`](Self::merge) once all records are
/// processed, in worker order (worker 0 first). Which records a worker is given depends on
/// timing, so the result is the same from run to run when `merge` is commutative and
/// associative, as for counts and sums.
///
/// The processor may borrow data (an index, a `&HashSet`): no `'static` bound is needed.
///
/// Pass the processor with empty results (zero counts, empty tables): it is the starting state
/// of every worker as well as of the result, so a count already in it is merged once from the
/// original and once from each worker, which on one thread is twice.
///
/// ```
/// use std::io;
///
/// use okazaki::fastx::{FastxRef, ParallelProcessor};
///
/// #[derive(Clone, Default)]
/// struct GcBases(u64);
///
/// impl ParallelProcessor for GcBases {
///     fn process_record(&mut self, rec: FastxRef<'_>) -> io::Result<()> {
///         self.0 += rec
///             .seq()
///             .iter()
///             .filter(|&&b| matches!(b, b'G' | b'C'))
///             .count() as u64;
///         Ok(())
///     }
///
///     fn merge(&mut self, other: Self) {
///         self.0 += other.0;
///     }
/// }
/// ```
pub trait ParallelProcessor: Clone + Send {
    /// Processes one record on a worker thread.
    ///
    /// # Errors
    ///
    /// An error stops processing and is returned by
    /// [`process_parallel`](super::process_parallel).
    fn process_record(&mut self, rec: FastxRef<'_>) -> io::Result<()>;

    /// Merges the state of a finished worker into `self`.
    fn merge(&mut self, other: Self);
}

/// Resolves a thread count, `0` meaning one thread per available CPU.
pub(super) fn resolve_threads(threads: usize) -> usize {
    match threads {
        0 => std::thread::available_parallelism().map_or(1, NonZeroUsize::get),
        n => n,
    }
}

/// Builds a pool of `threads` workers, or `None` if threads cannot be started (as on
/// `wasm32-unknown-unknown`).
fn build_pool(threads: usize) -> Option<rayon::ThreadPool> {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .thread_name(|i| format!("okazaki-fastx-{i}"))
        .build()
        .ok()
}

/// One processor per worker thread, cloned from `template` on first use.
struct Workers<P> {
    template: Mutex<P>,
    /// One slot per pool thread, plus one for any other thread.
    slots: Vec<Mutex<Option<P>>>,
    /// Clones made when a slot is already in use on its own thread (nested parallelism).
    extra: Mutex<Vec<P>>,
}

impl<P: ParallelProcessor> Workers<P> {
    fn new(template: P, threads: usize) -> Self {
        Self {
            template: Mutex::new(template),
            slots: (0..=threads).map(|_| Mutex::new(None)).collect(),
            extra: Mutex::new(Vec::new()),
        }
    }

    fn fresh(&self) -> P {
        self.template
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .clone()
    }

    /// Runs `f` with the processor of the current thread.
    fn with<R>(&self, f: impl FnOnce(&mut P) -> R) -> R {
        let idx = rayon::current_thread_index()
            .filter(|&i| i + 1 < self.slots.len())
            .unwrap_or(self.slots.len() - 1);
        match self.slots[idx].try_lock() {
            Ok(mut slot) => f(slot.get_or_insert_with(|| self.fresh())),
            Err(TryLockError::Poisoned(e)) => f(e.into_inner().get_or_insert_with(|| self.fresh())),
            Err(TryLockError::WouldBlock) => {
                let mut local = self.fresh();
                let out = f(&mut local);
                self.extra
                    .lock()
                    .unwrap_or_else(PoisonError::into_inner)
                    .push(local);
                out
            },
        }
    }

    /// Merges every worker's state into `into`, in worker order.
    fn merge_into(self, into: &mut P) {
        for slot in self.slots {
            if let Some(p) = slot.into_inner().unwrap_or_else(PoisonError::into_inner) {
                into.merge(p);
            }
        }
        for p in self
            .extra
            .into_inner()
            .unwrap_or_else(PoisonError::into_inner)
        {
            into.merge(p);
        }
    }
}

/// First error of a parallel run, and whether to stop.
#[derive(Default)]
struct Failure {
    stop: AtomicBool,
    error: Mutex<Option<io::Error>>,
}

impl Failure {
    fn set(&self, e: io::Error) {
        self.stop.store(true, Ordering::Relaxed);
        self.error
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .get_or_insert(e);
    }

    fn stopped(&self) -> bool {
        self.stop.load(Ordering::Relaxed)
    }

    fn into_result(self) -> io::Result<()> {
        match self
            .error
            .into_inner()
            .unwrap_or_else(PoisonError::into_inner)
        {
            Some(e) => Err(e),
            None => Ok(()),
        }
    }
}

/// Record bytes of the batches in flight, bounded so that long records (whole chromosomes) do
/// not multiply memory by the number of batches in flight.
struct Budget {
    /// Bytes in flight, and whether the consumer is gone.
    state: Mutex<(usize, bool)>,
    released: Condvar,
    limit: usize,
}

impl Budget {
    fn new(limit: usize) -> Self {
        Self {
            state: Mutex::new((0, false)),
            released: Condvar::new(),
            limit,
        }
    }

    /// Waits until `bytes` more fit in the limit, or nothing is in flight, so that a batch larger
    /// than the limit (one long record) still goes through alone. Returns `false` once
    /// [`close`](Self::close) has been called.
    fn acquire(&self, bytes: usize) -> bool {
        let mut state = self.state.lock().unwrap_or_else(PoisonError::into_inner);
        while !state.1 && state.0 > 0 && state.0.saturating_add(bytes) > self.limit {
            state = self
                .released
                .wait(state)
                .unwrap_or_else(PoisonError::into_inner);
        }
        state.0 += bytes;
        !state.1
    }

    fn release(&self, bytes: usize) {
        let mut state = self.state.lock().unwrap_or_else(PoisonError::into_inner);
        state.0 = state.0.saturating_sub(bytes);
        drop(state);
        self.released.notify_all();
    }

    /// Wakes a waiting [`acquire`](Self::acquire) for good.
    fn close(&self) {
        self.state.lock().unwrap_or_else(PoisonError::into_inner).1 = true;
        self.released.notify_all();
    }
}

/// Returns a batch to the reading thread and its bytes to the budget when dropped, also when
/// processing it panics.
struct Lent<'a> {
    batch: Option<FastxBatch>,
    bytes: usize,
    free: SyncSender<FastxBatch>,
    budget: &'a Budget,
    failure: &'a Failure,
}

impl Drop for Lent<'_> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.failure.stop.store(true, Ordering::Relaxed);
        }
        if let Some(mut batch) = self.batch.take() {
            batch.recycle();
            let _ = self.free.try_send(batch);
        }
        self.budget.release(self.bytes);
    }
}

impl ReaderBuilder {
    /// Runs `processor` over every record of `path` on `threads` worker threads (`0`: one per
    /// available CPU) and returns it with the workers' states merged in; see
    /// [`ParallelProcessor`].
    ///
    /// The input is opened once. Regular FASTQ files (plain, gzip, BGZF, Zstandard) are read
    /// with `okazaki_fastq::ParallelReader`, which decompresses and parses on the workers. Other
    /// input (FASTA, BAM, multi-line FASTQ, pipes and standard input) is read and decompressed
    /// on the calling thread, while the workers process earlier batches. Batches end after about
    /// 1 MiB of records; at most `2 * threads + 2` of them, holding at most `2 * threads + 2`
    /// MiB of records, are in flight, except that a record longer than that (a chromosome) goes
    /// through alone. With one thread, or where threads cannot be started, everything runs on
    /// the calling thread.
    ///
    /// BGZF input without the end-of-file marker block is read; give the builder a status with
    /// [`set_eof_block_status`](Self::set_eof_block_status) to learn whether the marker was
    /// missing, or require it with [`set_require_eof_block`](Self::set_require_eof_block).
    ///
    /// # Errors
    ///
    /// Returns the first error from opening, reading or parsing the input, or from
    /// [`ParallelProcessor::process_record`].
    pub fn process_parallel<P: ParallelProcessor>(
        self,
        path: impl AsRef<Path>,
        threads: usize,
        mut processor: P,
    ) -> io::Result<P> {
        let path = path.as_ref();
        let threads = resolve_threads(threads);
        let (input, regular) = open_input(path)?;
        let require_eof_block = self.require_eof_block;
        let eof_status = self.eof_status.clone();
        let scan_quality_lines = self.scan_quality_lines;
        let forced_compression = self.compression.is_some();
        let mut reader = self.build_from_reader(input)?;
        let pool = if threads > 1 {
            build_pool(threads)
        } else {
            None
        };
        let Some(pool) = pool else {
            let mut local = processor.clone();
            reader.for_each_record(|rec| local.process_record(rec))?;
            processor.merge(local);
            return Ok(processor);
        };

        let workers = Workers::new(processor.clone(), threads);
        let parallel_fastq = regular
            && reader.format() == FastxFormat::Fastq
            && !reader.skipped_prefix()
            && !reader.multiline()
            && !forced_compression;
        if parallel_fastq {
            // A regular file can be opened again; `ParallelReader` reads it with positioned
            // reads and decompresses it on the pool.
            drop(reader);
            let pool = Arc::new(pool);
            let mut fastq = FastqParallelReader::from_path(path)?
                .set_require_eof_block(require_eof_block)
                .set_scan_quality_lines(scan_quality_lines);
            if let Some(status) = eof_status {
                fastq = fastq.set_eof_block_status(status);
            }
            fastq.par_for_each_batch_on_pool(&pool, |batch| {
                workers.with(|p| {
                    batch
                        .iter()
                        .try_for_each(|rec| p.process_record(fastq_ref(rec)))
                })
            })?;
        } else {
            run_batches(&mut reader, &pool, threads, &workers)?;
        }
        workers.merge_into(&mut processor);
        Ok(processor)
    }

    /// Computes [`FastxStats`] for `path` on `threads` worker threads (`0`: one per available
    /// CPU), through [`process_parallel`](Self::process_parallel).
    ///
    /// [`FastxStats::eof_block_missing`](okazaki_seq::FastxStats::eof_block_missing) tells
    /// whether BGZF input ended without the end-of-file marker block.
    ///
    /// # Errors
    ///
    /// As for [`process_parallel`](Self::process_parallel).
    pub fn stats(self, path: impl AsRef<Path>, threads: usize) -> io::Result<FastxStats> {
        let status = self.eof_status.clone().unwrap_or_default();
        let acc = self.set_eof_block_status(status.clone()).process_parallel(
            path,
            threads,
            StatsProcessor::default(),
        )?;
        let mut stats = acc.0.finish();
        stats.eof_block_missing = status.eof_block_missing();
        Ok(stats)
    }

    /// Opens `path` and maps every record with `f` on `threads` worker threads, yielding the
    /// results in input order; see [`FastxReader::par_map`].
    ///
    /// # Errors
    ///
    /// As for [`build_from_path`](Self::build_from_path).
    pub fn par_map<T, F>(
        self,
        path: impl AsRef<Path>,
        threads: usize,
        f: F,
    ) -> io::Result<ParMap<T>>
    where
        T: Send + 'static,
        F: Fn(FastxRecord) -> io::Result<T> + Send + Sync + 'static,
    {
        Ok(self.build_from_path(path)?.par_map(threads, f))
    }
}

/// Reads batches on the calling thread and processes them on `pool`, keeping at most
/// `2 * threads + 2` batches and about as many MiB of records in flight.
fn run_batches<P: ParallelProcessor>(
    reader: &mut FastxReader,
    pool: &rayon::ThreadPool,
    threads: usize,
    workers: &Workers<P>,
) -> io::Result<()> {
    let in_flight = 2 * threads + 2;
    let (free_tx, free_rx) = mpsc::sync_channel(in_flight);
    for _ in 0..in_flight {
        let _ = free_tx.try_send(FastxBatch::new());
    }
    let failure = Failure::default();
    let budget = Budget::new(in_flight * BATCH_BYTES);
    pool.in_place_scope(|scope| {
        while !failure.stopped() {
            let Ok(mut batch) = free_rx.recv() else {
                break;
            };
            match reader.read_batch(&mut batch) {
                Ok(0) => break,
                Ok(_) => {},
                Err(e) => {
                    failure.set(e);
                    break;
                },
            }
            let bytes = batch.data_bytes();
            budget.acquire(bytes);
            #[cfg(test)]
            note_in_flight(&budget);
            let lent = Lent {
                batch: Some(batch),
                bytes,
                free: free_tx.clone(),
                budget: &budget,
                failure: &failure,
            };
            let failure = &failure;
            scope.spawn(move |_| {
                if failure.stopped() {
                    return;
                }
                let Some(batch) = &lent.batch else {
                    return;
                };
                let res = workers.with(|p| batch.iter().try_for_each(|rec| p.process_record(rec)));
                if let Err(e) = res {
                    failure.set(e);
                }
                drop(lent);
            });
        }
    });
    #[cfg(test)]
    {
        let retained: usize = free_rx.try_iter().map(|b| b.retained_bytes()).sum();
        RETAINED_AFTER_RUN.with(|r| r.set(retained));
    }
    failure.into_result()
}

#[cfg(test)]
thread_local! {
    /// Bytes kept by the batches of the last `run_batches` on this thread once it returned.
    pub(super) static RETAINED_AFTER_RUN: Cell<usize> = const { Cell::new(0) };
    /// Most record bytes in flight seen by `run_batches` on this thread.
    pub(super) static PEAK_IN_FLIGHT: Cell<usize> = const { Cell::new(0) };
}

#[cfg(test)]
fn note_in_flight(budget: &Budget) {
    let used = budget
        .state
        .lock()
        .unwrap_or_else(PoisonError::into_inner)
        .0;
    PEAK_IN_FLIGHT.with(|p| p.set(p.get().max(used)));
}

#[derive(Clone, Default)]
struct StatsProcessor(FastxStatsAccumulator);

impl ParallelProcessor for StatsProcessor {
    fn process_record(&mut self, rec: FastxRef<'_>) -> io::Result<()> {
        self.0.add_record(rec.seq(), rec.qual());
        Ok(())
    }

    fn merge(&mut self, other: Self) {
        self.0.merge(other.0);
    }
}

type MapFn<T> = dyn Fn(FastxRecord) -> io::Result<T> + Send + Sync;

/// Message from the `par_map` pipeline to the consuming [`ParMap`], tagged with a batch number.
enum Msg<T> {
    /// The results of a batch, and the record bytes of the batch, returned to the budget once
    /// the results are consumed.
    Mapped(Vec<io::Result<T>>, usize),
    Failed(io::Error),
    Panicked(Box<dyn Any + Send>),
    End,
}

impl FastxReader {
    /// Maps every record with `f` on `threads` worker threads (`0`: one per available CPU) and
    /// returns an iterator over the results in input order.
    ///
    /// A background thread reads and decompresses batches of records (about 1 MiB each) while
    /// the workers map earlier batches, and the iterator yields each batch's results once all
    /// earlier ones have been yielded. At most `2 * threads + 2` batches, holding at most
    /// `2 * threads + 2` MiB of records, are read ahead of the consumer (a single longer record,
    /// such as a chromosome, goes through alone), so the memory for input stays bounded however
    /// large the input is; the results held for the consumer come on top of it. The iterator ends
    /// after the first error from reading or from `f`. A panic in `f` resumes on the thread that
    /// calls [`next`](Iterator::next). Dropping the iterator stops the pipeline.
    ///
    /// With one thread, or where threads cannot be started, records are read and mapped on
    /// the thread that calls `next`.
    ///
    /// ```no_run
    /// use std::io::Write;
    ///
    /// let mut out = okazaki::fastx::create("rc.fq.gz")?;
    /// for rec in okazaki::fastx::open("reads.fq.gz")?.par_map(4, |r| Ok(r.reverse_complement())) {
    ///     out.write_record(&rec?)?;
    /// }
    /// out.finish()?;
    /// # Ok::<(), std::io::Error>(())
    /// ```
    pub fn par_map<T, F>(self, threads: usize, f: F) -> ParMap<T>
    where
        T: Send + 'static,
        F: Fn(FastxRecord) -> io::Result<T> + Send + Sync + 'static,
    {
        let f: Arc<MapFn<T>> = Arc::new(f);
        let threads = resolve_threads(threads);
        let pool = if threads > 1 {
            build_pool(threads)
        } else {
            None
        };
        let eof_status = self.eof_block_status();
        let Some(pool) = pool else {
            return ParMap::sequential(self, f, eof_status);
        };
        let in_flight = 2 * threads + 2;
        let (token_tx, token_rx) = mpsc::sync_channel::<()>(in_flight);
        for _ in 0..in_flight {
            let _ = token_tx.try_send(());
        }
        let (tx, rx) = mpsc::channel();
        let shared = Arc::new(Mutex::new(Some(self)));
        let reader = Arc::clone(&shared);
        let map = Arc::clone(&f);
        let budget = Arc::new(Budget::new(in_flight * BATCH_BYTES));
        let feed_budget = Arc::clone(&budget);
        let spawned = std::thread::Builder::new()
            .name("okazaki-fastx-read".into())
            .spawn(move || {
                let Some(reader) = reader.lock().unwrap_or_else(PoisonError::into_inner).take()
                else {
                    return;
                };
                feed(reader, &pool, &map, &token_rx, &feed_budget, &tx);
            });
        match spawned {
            Ok(_) => ParMap {
                state: State::Parallel {
                    rx,
                    tokens: token_tx,
                    pending: BTreeMap::new(),
                    next_seq: 0,
                    current: Vec::new().into_iter(),
                    holds_token: false,
                    budget,
                    held_bytes: 0,
                },
                done: false,
                eof_status,
            },
            Err(_) => {
                let reader = shared
                    .lock()
                    .unwrap_or_else(PoisonError::into_inner)
                    .take()
                    .expect("reader thread did not start");
                ParMap::sequential(reader, f, eof_status)
            },
        }
    }
}

/// Body of the `par_map` reading thread: reads batches while tokens are available and maps
/// each one on `pool`.
fn feed<T: Send + 'static>(
    mut reader: FastxReader,
    pool: &rayon::ThreadPool,
    f: &Arc<MapFn<T>>,
    tokens: &Receiver<()>,
    budget: &Budget,
    tx: &Sender<(u64, Msg<T>)>,
) {
    let (free_tx, free_rx) = mpsc::channel::<FastxBatch>();
    let mut seq = 0u64;
    loop {
        if tokens.recv().is_err() {
            return;
        }
        let mut batch = free_rx.try_recv().unwrap_or_default();
        match reader.read_batch(&mut batch) {
            Ok(0) => {
                let _ = tx.send((seq, Msg::End));
                return;
            },
            Ok(_) => {},
            Err(e) => {
                let _ = tx.send((seq, Msg::Failed(e)));
                return;
            },
        }
        let bytes = batch.data_bytes();
        if !budget.acquire(bytes) {
            return;
        }
        let (f, tx, free_tx) = (Arc::clone(f), tx.clone(), free_tx.clone());
        pool.spawn(move || {
            let res = panic::catch_unwind(AssertUnwindSafe(|| {
                let mut out = Vec::with_capacity(batch.len());
                batch.drain_owned(|rec| {
                    let r = f(rec);
                    let ok = r.is_ok();
                    out.push(r);
                    ok
                });
                out
            }));
            batch.recycle();
            let _ = free_tx.send(batch);
            let msg = match res {
                Ok(out) => Msg::Mapped(out, bytes),
                Err(payload) => Msg::Panicked(payload),
            };
            let _ = tx.send((seq, msg));
        });
        seq += 1;
    }
}

enum State<T> {
    Sequential {
        reader: FastxReader,
        f: Arc<MapFn<T>>,
    },
    Parallel {
        rx: Receiver<(u64, Msg<T>)>,
        /// Returns a read-ahead token to the reading thread for every batch consumed.
        tokens: SyncSender<()>,
        pending: BTreeMap<u64, Msg<T>>,
        next_seq: u64,
        current: std::vec::IntoIter<io::Result<T>>,
        holds_token: bool,
        /// Record bytes of the reading thread, returned as results are consumed.
        budget: Arc<Budget>,
        /// Bytes of the batch whose results are in `current`.
        held_bytes: usize,
    },
}

/// Iterator over the results of [`FastxReader::par_map`] and [`par_map`](super::par_map), in
/// input order.
///
/// Ends after the first error. `par_map(..)?.collect::<io::Result<Vec<_>>>()` gathers all
/// results.
pub struct ParMap<T> {
    state: State<T>,
    done: bool,
    /// Whether BGZF input ended without the end-of-file marker block.
    eof_status: EofBlockStatus,
}

impl<T> fmt::Debug for ParMap<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mode = match self.state {
            State::Sequential { .. } => "sequential",
            State::Parallel { .. } => "parallel",
        };
        f.debug_struct("ParMap")
            .field("mode", &mode)
            .field("done", &self.done)
            .finish_non_exhaustive()
    }
}

impl<T> ParMap<T> {
    fn sequential(reader: FastxReader, f: Arc<MapFn<T>>, eof_status: EofBlockStatus) -> Self {
        Self {
            state: State::Sequential { reader, f },
            done: false,
            eof_status,
        }
    }

    /// Returns `true` if the input is BGZF, has been read to its end, and ended without the BGZF
    /// end-of-file marker block; see [`FastxReader::eof_block_missing`]. Valid once the iterator
    /// has returned `None`; the iterator also ends early after an error, which this does not
    /// report.
    #[must_use]
    pub fn eof_block_missing(&self) -> bool {
        self.eof_status.eof_block_missing()
    }
}

impl<T> Iterator for ParMap<T> {
    type Item = io::Result<T>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let item = match &mut self.state {
            State::Sequential { reader, f } => reader.next().map(|rec| rec.and_then(|r| f(r))),
            State::Parallel {
                rx,
                tokens,
                pending,
                next_seq,
                current,
                holds_token,
                budget,
                held_bytes,
            } => loop {
                if let Some(item) = current.next() {
                    break Some(item);
                }
                if std::mem::take(holds_token) {
                    budget.release(std::mem::take(held_bytes));
                    let _ = tokens.try_send(());
                }
                let msg = loop {
                    if let Some(msg) = pending.remove(next_seq) {
                        break Some(msg);
                    }
                    match rx.recv() {
                        Ok((seq, msg)) => {
                            pending.insert(seq, msg);
                        },
                        Err(_) => break None,
                    }
                };
                *next_seq += 1;
                match msg {
                    Some(Msg::Mapped(out, bytes)) => {
                        *current = out.into_iter();
                        *holds_token = true;
                        *held_bytes = bytes;
                    },
                    Some(Msg::Failed(e)) => break Some(Err(e)),
                    Some(Msg::Panicked(payload)) => {
                        self.done = true;
                        panic::resume_unwind(payload);
                    },
                    Some(Msg::End) => break None,
                    None => {
                        break Some(Err(io::Error::other(
                            "par_map stopped before the end of the input",
                        )));
                    },
                }
            },
        };
        if !matches!(item, Some(Ok(_))) {
            self.done = true;
        }
        item
    }
}

impl<T> FusedIterator for ParMap<T> {}

impl<T> Drop for ParMap<T> {
    /// Stops the reading thread if it waits for record bytes to be consumed.
    fn drop(&mut self) {
        if let State::Parallel { budget, .. } = &self.state {
            budget.close();
        }
    }
}
