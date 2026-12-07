//! Multithreaded CRAM reader ([`MultithreadedReader`]).
//!
//! Sequential container framing runs on a background I/O thread while container decoding (and, for
//! multi-slice containers, slice decoding) runs in parallel on a Rayon thread pool using a shared
//! [`SyncReferenceSource`]. Decoded record batches are reordered into strict stream order through
//! a bounded ring buffer. Unordered parallel scans are supported via
//! [`MultithreadedReader::par_for_each_container`] and
//! [`MultithreadedReader::par_for_each_container_on_pool`].

use std::collections::VecDeque;
use std::fmt;
use std::fs::File;
use std::io::{self, BufReader, Read};
use std::num::NonZeroUsize;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex};
use std::thread::{self, JoinHandle};
use std::time::Duration;

use crossbeam_channel::{Receiver, RecvError, RecvTimeoutError, Sender, TryRecvError};
use okazaki_sam::Header;
use rayon::prelude::*;

use crate::container::FileDefinition;
use crate::reader::{
    Container, ReaderBuilder, header_not_read, read_container_from, read_file_header,
};
use crate::record::Record;
use crate::reference::{MutexReference, ReferenceSource, SyncReferenceSource};
use crate::slice::{ReferenceAccess, SliceContext};

/// Receives from `rx` while helping the current Rayon pool execute queued jobs, preventing
/// deadlock when a caller waits from inside a thread of the same pool.
pub(crate) fn recv_while_helping<T>(rx: &Receiver<T>) -> Result<T, RecvError> {
    loop {
        match rx.try_recv() {
            Ok(v) => return Ok(v),
            Err(TryRecvError::Disconnected) => return Err(RecvError),
            Err(TryRecvError::Empty) => {},
        }
        if rayon::yield_now() != Some(rayon::Yield::Executed) {
            match rx.recv_timeout(Duration::from_micros(200)) {
                Ok(v) => return Ok(v),
                Err(RecvTimeoutError::Timeout) => {},
                Err(RecvTimeoutError::Disconnected) => return Err(RecvError),
            }
        }
    }
}

/// Receives from `rx`, helping the current Rayon pool when called from a Rayon worker thread.
pub(crate) fn recv_maybe_helping<T>(rx: &Receiver<T>) -> Result<T, RecvError> {
    if rayon::current_thread_index().is_some() {
        recv_while_helping(rx)
    } else {
        rx.recv()
    }
}

#[cfg(test)]
thread_local! {
    /// Makes [`spawn_named`] fail on this thread, for tests of thread-creation errors.
    pub(crate) static FAIL_SPAWN: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Spawns a named background thread.
pub(crate) fn spawn_named<F, T>(name: &str, f: F) -> io::Result<JoinHandle<T>>
where
    F: FnOnce() -> T + Send + 'static,
    T: Send + 'static,
{
    #[cfg(test)]
    if FAIL_SPAWN.with(std::cell::Cell::get) {
        return Err(io::Error::other("thread creation refused by test"));
    }
    thread::Builder::new().name(name.to_owned()).spawn(f)
}

fn input_unavailable() -> io::Error {
    io::Error::other("the CRAM input is not available")
}

/// Builds a private Rayon thread pool for CRAM workers.
pub(crate) fn build_worker_pool(
    threads: usize,
    prefix: &'static str,
) -> io::Result<Arc<rayon::ThreadPool>> {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .thread_name(move |i| format!("{prefix}{i}"))
        .build()
        .map(Arc::new)
        .map_err(|e| io::Error::other(format!("failed to create CRAM worker pool: {e}")))
}

/// Decodes all slices of `container` using a shared reference source.
///
/// Multi-slice containers decode their slices in parallel on the current Rayon pool.
fn decode_container_shared(
    container: &Container,
    header: &Header,
    reference: Option<&dyn SyncReferenceSource>,
    name_prefix: &[u8],
    generate_md_nm: bool,
) -> io::Result<Vec<Record>> {
    let compression = container.compression_header()?;
    let slices = container.slices()?;
    if slices.len() <= 1 {
        let mut out = Vec::with_capacity(container.header.record_count.min(1 << 16));
        let mut ctx = SliceContext {
            header,
            compression: &compression,
            reference: reference.map(ReferenceAccess::Shared),
            name_prefix,
            generate_md_nm,
        };
        for slice in slices {
            slice.decode(&mut ctx, &mut out)?;
        }
        return Ok(out);
    }

    let per_slice: Vec<Vec<Record>> = slices
        .par_iter()
        .map(|slice| {
            let mut out = Vec::with_capacity(slice.header.record_count.min(1 << 16));
            let mut ctx = SliceContext {
                header,
                compression: &compression,
                reference: reference.map(ReferenceAccess::Shared),
                name_prefix,
                generate_md_nm,
            };
            slice.decode(&mut ctx, &mut out)?;
            Ok(out)
        })
        .collect::<io::Result<Vec<_>>>()?;

    let total: usize = per_slice.iter().map(Vec::len).sum();
    let mut out = Vec::with_capacity(total);
    for mut batch in per_slice {
        out.append(&mut batch);
    }
    Ok(out)
}

enum DecodeMsg {
    Batch(u64, io::Result<Vec<Record>>),
    Eof(u64),
    IoError(u64, io::Error),
}

struct Pipeline<R> {
    permits_tx: Option<Sender<()>>,
    done_rx: Receiver<DecodeMsg>,
    stop_tx: Option<Sender<()>>,
    /// Power-of-two ring buffer of out-of-order decoded containers indexed by `seq & mask`.
    pending: Vec<Option<io::Result<Vec<Record>>>>,
    next_seq: u64,
    eof_seq: Option<u64>,
    io_err: Option<(u64, io::Error)>,
    aborted: Arc<AtomicBool>,
    reader_handle: Option<JoinHandle<Option<R>>>,
}

impl<R: Read + Send + 'static> Pipeline<R> {
    /// Starts the I/O thread over `inner`. If the thread cannot be started, `inner` is returned
    /// with the error.
    fn start(
        inner: R,
        pool: Arc<rayon::ThreadPool>,
        concurrency: usize,
        header: Arc<Header>,
        reference: Option<Arc<dyn SyncReferenceSource>>,
        name_prefix: Arc<[u8]>,
        generate_md_nm: bool,
    ) -> Result<Self, (io::Error, R)> {
        let inflight = (concurrency * 2 + 2).max(4);
        let (permits_tx, permits_rx) = crossbeam_channel::bounded::<()>(inflight);
        for _ in 0..inflight {
            let _ = permits_tx.send(());
        }
        // Capacity holds every in-flight container batch plus a terminal EOF or I/O error message,
        // so worker tasks never block on `done_tx.send`.
        let (done_tx, done_rx) = crossbeam_channel::bounded::<DecodeMsg>(inflight + 2);
        let (stop_tx, stop_rx) = crossbeam_channel::bounded::<()>(0);
        let aborted = Arc::new(AtomicBool::new(false));
        let io_aborted = Arc::clone(&aborted);

        // The input moves to the thread only once it runs, so it can be handed back on failure.
        let (input_tx, input_rx) = crossbeam_channel::bounded::<R>(1);
        let spawned = spawn_named("okazaki-cram-io", move || {
            let mut inner = input_rx.recv().ok()?;
            let mut seq = 0u64;
            while !io_aborted.load(Ordering::Relaxed) {
                crossbeam_channel::select! {
                    recv(stop_rx) -> _ => break,
                    recv(permits_rx) -> msg => {
                        if msg.is_err() {
                            break;
                        }
                    }
                }
                if io_aborted.load(Ordering::Relaxed) {
                    break;
                }
                match catch_unwind(AssertUnwindSafe(|| read_container_from(&mut inner))) {
                    Ok(Ok(Some(container))) => {
                        let container_seq = seq;
                        seq += 1;
                        let tx = done_tx.clone();
                        let ab = Arc::clone(&io_aborted);
                        let hdr = Arc::clone(&header);
                        let ref_src = reference.clone();
                        let prefix = Arc::clone(&name_prefix);
                        pool.spawn(move || {
                            if ab.load(Ordering::Relaxed) {
                                return;
                            }
                            let res = catch_unwind(AssertUnwindSafe(|| {
                                decode_container_shared(
                                    &container,
                                    &hdr,
                                    ref_src.as_deref(),
                                    &prefix,
                                    generate_md_nm,
                                )
                            }))
                            .unwrap_or_else(|_| {
                                Err(io::Error::other("CRAM decode worker panicked"))
                            });
                            let _ = tx.send(DecodeMsg::Batch(container_seq, res));
                        });
                    },
                    Ok(Ok(None)) => {
                        let _ = done_tx.send(DecodeMsg::Eof(seq));
                        break;
                    },
                    Ok(Err(e)) => {
                        let _ = done_tx.send(DecodeMsg::IoError(seq, e));
                        break;
                    },
                    Err(_) => {
                        let _ = done_tx.send(DecodeMsg::IoError(
                            seq,
                            io::Error::other("CRAM reader thread panicked"),
                        ));
                        break;
                    },
                }
            }
            drop(done_tx);
            Some(inner)
        });
        let reader_handle = match spawned {
            Ok(handle) => handle,
            Err(e) => return Err((e, inner)),
        };
        if let Err(e) = input_tx.send(inner) {
            return Err((
                io::Error::other("CRAM reader thread exited before it started"),
                e.into_inner(),
            ));
        }

        let ring_cap = (inflight + 2).next_power_of_two();
        Ok(Self {
            permits_tx: Some(permits_tx),
            done_rx,
            stop_tx: Some(stop_tx),
            pending: (0..ring_cap).map(|_| None).collect(),
            next_seq: 0,
            eof_seq: None,
            io_err: None,
            aborted,
            reader_handle: Some(reader_handle),
        })
    }

    fn next_batch(&mut self) -> io::Result<Option<Vec<Record>>> {
        let mask = self.pending.len() - 1;
        loop {
            let slot = (self.next_seq as usize) & mask;
            if let Some(res) = self.pending[slot].take() {
                self.next_seq += 1;
                if let Some(ref tx) = self.permits_tx {
                    let _ = tx.try_send(());
                }
                return res.map(Some);
            }
            if self.eof_seq == Some(self.next_seq) {
                return Ok(None);
            }
            if self
                .io_err
                .as_ref()
                .is_some_and(|(seq, _)| *seq == self.next_seq)
            {
                let (_, err) = self.io_err.take().expect("io_err present");
                return Err(err);
            }
            match recv_maybe_helping(&self.done_rx) {
                Ok(DecodeMsg::Batch(seq, res)) => {
                    let idx = (seq as usize) & mask;
                    debug_assert!(self.pending[idx].is_none());
                    self.pending[idx] = Some(res);
                },
                Ok(DecodeMsg::Eof(seq)) => {
                    self.eof_seq = Some(seq);
                },
                Ok(DecodeMsg::IoError(seq, e)) => {
                    if self.io_err.is_none() {
                        self.io_err = Some((seq, e));
                    }
                },
                Err(_) => {
                    if let Some((_, err)) = self.io_err.take() {
                        return Err(err);
                    }
                    if self.eof_seq.is_some() {
                        return Ok(None);
                    }
                    return Err(io::Error::other(
                        "CRAM decode pipeline stopped unexpectedly",
                    ));
                },
            }
        }
    }

    fn abort(&mut self) {
        self.aborted.store(true, Ordering::Relaxed);
        self.stop_tx.take();
        self.permits_tx.take();
    }
}

impl<R> Drop for Pipeline<R> {
    fn drop(&mut self) {
        self.aborted.store(true, Ordering::Relaxed);
        self.stop_tx.take();
        self.permits_tx.take();
        if let Some(handle) = self.reader_handle.take() {
            let _ = handle.join();
        }
    }
}

/// Drop guard that decrements the in-flight counter and wakes a waiting producer even if a task
/// panics.
struct InFlightGuard<'a> {
    in_flight: &'a AtomicUsize,
    wait_lock: &'a Mutex<()>,
    wait_cv: &'a Condvar,
}

impl Drop for InFlightGuard<'_> {
    fn drop(&mut self) {
        self.in_flight.fetch_sub(1, Ordering::Release);
        let _guard = self
            .wait_lock
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        self.wait_cv.notify_one();
    }
}

/// Waits until fewer than `max_in_flight` containers are in flight or `stop` is set. Inside a
/// Rayon pool the wait runs other pool jobs, so a single-threaded pool still makes progress.
fn wait_for_slot(
    in_flight: &AtomicUsize,
    max_in_flight: usize,
    stop: &AtomicBool,
    wait_lock: &Mutex<()>,
    wait_cv: &Condvar,
) {
    while in_flight.load(Ordering::Acquire) >= max_in_flight && !stop.load(Ordering::Relaxed) {
        if rayon::current_thread_index().is_some() {
            if rayon::yield_now() != Some(rayon::Yield::Executed) {
                thread::yield_now();
            }
        } else {
            let guard = wait_lock
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            if in_flight.load(Ordering::Acquire) >= max_in_flight && !stop.load(Ordering::Relaxed) {
                let _ = wait_cv
                    .wait_timeout(guard, Duration::from_millis(5))
                    .unwrap_or_else(std::sync::PoisonError::into_inner);
            }
        }
    }
}

/// Multithreaded CRAM 3.0 and 3.1 reader.
///
/// Call [`read_header`](Self::read_header) once before reading records. Sequential reading
/// ([`read_record`](Self::read_record) and [`records`](Self::records)) decodes containers in
/// parallel on a Rayon thread pool and yields records in strict stream order. Unordered parallel
/// container scans are available through [`par_for_each_container`](Self::par_for_each_container)
/// and [`par_for_each_container_on_pool`](Self::par_for_each_container_on_pool).
///
/// Build with [`ReaderBuilder::build_multithreaded_from_reader`] or
/// [`ReaderBuilder::build_multithreaded_from_path`] to configure the reference source, worker
/// count, or Rayon thread pool.
pub struct MultithreadedReader<R> {
    inner: Option<R>,
    file_definition: Option<FileDefinition>,
    header: Option<Arc<Header>>,
    reference: Option<Arc<dyn SyncReferenceSource>>,
    name_prefix: Arc<[u8]>,
    generate_md_nm: bool,
    worker_count: NonZeroUsize,
    rayon_pool: Option<Arc<rayon::ThreadPool>>,
    pipeline: Option<Pipeline<R>>,
    pending: VecDeque<Record>,
    done: bool,
    failed: bool,
}

impl<R> fmt::Debug for MultithreadedReader<R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("MultithreadedReader")
            .field("file_definition", &self.file_definition)
            .field("has_reference", &self.reference.is_some())
            .field("generate_md_nm", &self.generate_md_nm)
            .field("worker_count", &self.worker_count)
            .field("buffered_records", &self.pending.len())
            .field("done", &self.done)
            .field("failed", &self.failed)
            .finish_non_exhaustive()
    }
}

impl MultithreadedReader<BufReader<File>> {
    /// Opens a CRAM file for multithreaded reading with default settings; see [`ReaderBuilder`].
    ///
    /// # Errors
    ///
    /// Returns any error from opening the file.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        ReaderBuilder::new().build_multithreaded_from_path(path)
    }
}

impl<R> MultithreadedReader<R> {
    /// Creates a multithreaded CRAM reader over `inner` with default settings and no reference
    /// source; see [`ReaderBuilder`] for configuration options.
    #[must_use]
    pub fn new(inner: R) -> Self {
        Self::from_parts(
            inner,
            None,
            b"cram".to_vec(),
            true,
            thread::available_parallelism().unwrap_or(NonZeroUsize::MIN),
            None,
        )
    }

    pub(crate) fn from_parts(
        inner: R,
        reference: Option<Arc<dyn SyncReferenceSource>>,
        name_prefix: Vec<u8>,
        generate_md_nm: bool,
        worker_count: NonZeroUsize,
        rayon_pool: Option<Arc<rayon::ThreadPool>>,
    ) -> Self {
        Self {
            inner: Some(inner),
            file_definition: None,
            header: None,
            reference,
            name_prefix: Arc::from(name_prefix),
            generate_md_nm,
            worker_count,
            rayon_pool,
            pipeline: None,
            pending: VecDeque::new(),
            done: false,
            failed: false,
        }
    }

    /// Returns the file definition, or `None` before [`read_header`](Self::read_header).
    pub fn file_definition(&self) -> Option<FileDefinition> {
        self.file_definition
    }

    /// Returns the SAM header, or `None` before [`read_header`](Self::read_header).
    pub fn header(&self) -> Option<&Header> {
        self.header.as_deref()
    }

    /// Sets a reference source wrapped in a [`MutexReference`] for thread-safe access.
    ///
    /// Fetches through it are serialized. Prefer
    /// [`set_shared_reference`](Self::set_shared_reference) with a [`SyncReferenceSource`] that
    /// does not serialize every fetch behind one mutex, such as
    /// [`SharedReference`](okazaki_fasta::SharedReference),
    /// [`MemoryReference`](crate::MemoryReference), or
    /// [`RefCacheReference`](crate::RefCacheReference).
    pub fn set_reference(&mut self, source: impl ReferenceSource + 'static) {
        self.reference = Some(Arc::new(MutexReference::new(source)));
    }

    /// Sets a thread-safe shared reference source.
    pub fn set_shared_reference(&mut self, source: Arc<dyn SyncReferenceSource>) {
        self.reference = Some(source);
    }

    /// Sets the prefix of generated read names; see [`Reader::set_name_prefix`](crate::Reader::set_name_prefix).
    pub fn set_name_prefix(&mut self, prefix: impl Into<Vec<u8>>) {
        self.name_prefix = Arc::from(prefix.into());
    }

    /// Sets whether `MD` and `NM` fields are computed for mapped reads that do not store them
    /// (default `true`); see [`Reader::set_generate_md_nm`](crate::Reader::set_generate_md_nm).
    pub fn set_generate_md_nm(&mut self, generate: bool) {
        self.generate_md_nm = generate;
    }

    fn resolve_pool(&mut self) -> io::Result<Arc<rayon::ThreadPool>> {
        if let Some(ref pool) = self.rayon_pool {
            return Ok(Arc::clone(pool));
        }
        let pool = build_worker_pool(self.worker_count.get(), "okazaki-cram-r")?;
        self.rayon_pool = Some(Arc::clone(&pool));
        Ok(pool)
    }
}

impl<R: Read + Send + 'static> MultithreadedReader<R> {
    /// Reads the file definition and the SAM header from the header container.
    ///
    /// Call this once before reading records.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the header has already been read,
    /// [`io::ErrorKind::InvalidData`] for a malformed file definition or header,
    /// [`io::ErrorKind::Unsupported`] for unsupported CRAM versions, and any read error.
    pub fn read_header(&mut self) -> io::Result<&Header> {
        if self.header.is_some() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "the CRAM header has already been read",
            ));
        }
        let inner = self.inner.as_mut().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "the CRAM header has already been read",
            )
        })?;
        let (file_definition, header) = read_file_header(inner)?;
        self.file_definition = Some(file_definition);
        self.header = Some(Arc::new(header));
        Ok(self.header.as_deref().expect("header was just set"))
    }

    fn ensure_pipeline(&mut self) -> io::Result<&mut Pipeline<R>> {
        if self.pipeline.is_none() {
            let header = self
                .header
                .as_ref()
                .map(Arc::clone)
                .ok_or_else(header_not_read)?;
            let pool = self.resolve_pool()?;
            let inner = self.inner.take().ok_or_else(input_unavailable)?;
            let concurrency = pool.current_num_threads().max(1);
            match Pipeline::start(
                inner,
                pool,
                concurrency,
                header,
                self.reference.clone(),
                Arc::clone(&self.name_prefix),
                self.generate_md_nm,
            ) {
                Ok(pipeline) => self.pipeline = Some(pipeline),
                Err((e, inner)) => {
                    self.inner = Some(inner);
                    return Err(e);
                },
            }
        }
        Ok(self.pipeline.as_mut().expect("pipeline initialized"))
    }

    /// Reads the next record into `dst` in strict stream order. Returns `false` at end of stream.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if [`read_header`](Self::read_header) has not been
    /// called, and the decoding and I/O errors listed for
    /// [`Reader::read_record`](crate::Reader::read_record).
    pub fn read_record(&mut self, dst: &mut Record) -> io::Result<bool> {
        if self.failed {
            return Err(io::Error::other("CRAM reader failed"));
        }
        while self.pending.is_empty() {
            if self.done {
                return Ok(false);
            }
            let next = self.ensure_pipeline()?.next_batch();
            match next {
                Ok(Some(batch)) => {
                    self.pending.extend(batch);
                },
                Ok(None) => {
                    self.done = true;
                    return Ok(false);
                },
                Err(e) => {
                    self.failed = true;
                    self.done = true;
                    if let Some(ref mut p) = self.pipeline {
                        p.abort();
                    }
                    return Err(e);
                },
            }
        }
        *dst = self
            .pending
            .pop_front()
            .expect("pending records are not empty");
        Ok(true)
    }

    /// Returns an iterator over the remaining records in stream order.
    pub fn records(&mut self) -> MultithreadedRecords<'_, R> {
        MultithreadedRecords { reader: self }
    }

    /// Decodes every remaining container in parallel on the reader's thread pool and invokes `f`
    /// with each container's decoded records in arbitrary completion order.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if [`read_header`](Self::read_header) has not been
    /// called, any pool creation error, and the first decoding, I/O, or callback error.
    pub fn par_for_each_container<F>(&mut self, f: F) -> io::Result<()>
    where
        F: Fn(Vec<Record>) -> io::Result<()> + Send + Sync,
    {
        let pool = self.resolve_pool()?;
        self.par_for_each_container_on_pool(&pool, f)
    }

    /// Decodes every remaining container in parallel on `pool` and invokes `f` with each
    /// container's decoded records in arbitrary completion order.
    ///
    /// At most about twice the pool size of decoded containers wait for or run in `f` at a time,
    /// so memory stays proportional to the pool size. Safe to call from inside a thread belonging
    /// to `pool`, including a single-threaded pool.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if [`read_header`](Self::read_header) has not been
    /// called, and the first decoding, I/O, or callback error.
    pub fn par_for_each_container_on_pool<F>(
        &mut self,
        pool: &rayon::ThreadPool,
        f: F,
    ) -> io::Result<()>
    where
        F: Fn(Vec<Record>) -> io::Result<()> + Send + Sync,
    {
        let header = self
            .header
            .as_ref()
            .map(Arc::clone)
            .ok_or_else(header_not_read)?;
        if self.failed {
            return Err(io::Error::other("CRAM reader failed"));
        }
        if self.done {
            return Ok(());
        }

        if !self.pending.is_empty() {
            let buffered: Vec<Record> = self.pending.drain(..).collect();
            if let Err(e) = f(buffered) {
                if let Some(pipeline) = self.pipeline.as_mut() {
                    pipeline.abort();
                }
                self.failed = true;
                self.done = true;
                return Err(e);
            }
        }

        // If the streaming pipeline was already started, drain its remaining batches on `pool`.
        let max_in_flight = (pool.current_num_threads() * 2 + 2).max(4);
        if let Some(pipeline) = self.pipeline.as_mut() {
            let in_flight = AtomicUsize::new(0);
            let wait_lock = Mutex::new(());
            let wait_cv = Condvar::new();
            let stop = AtomicBool::new(false);
            let first_err: Mutex<Option<io::Error>> = Mutex::new(None);
            let record_err = |e: io::Error| {
                stop.store(true, Ordering::Relaxed);
                let mut guard = first_err
                    .lock()
                    .unwrap_or_else(std::sync::PoisonError::into_inner);
                if guard.is_none() {
                    *guard = Some(e);
                }
            };
            let f_ref = &f;
            let stop_ref = &stop;
            let err_ref = &first_err;
            let in_flight_ref = &in_flight;
            let wait_lock_ref = &wait_lock;
            let wait_cv_ref = &wait_cv;
            pool.scope(|s| {
                while !stop_ref.load(Ordering::Relaxed) {
                    wait_for_slot(
                        in_flight_ref,
                        max_in_flight,
                        stop_ref,
                        wait_lock_ref,
                        wait_cv_ref,
                    );
                    if stop_ref.load(Ordering::Relaxed) {
                        break;
                    }
                    match pipeline.next_batch() {
                        Ok(Some(batch)) => {
                            in_flight_ref.fetch_add(1, Ordering::AcqRel);
                            s.spawn(move |_| {
                                let _guard = InFlightGuard {
                                    in_flight: in_flight_ref,
                                    wait_lock: wait_lock_ref,
                                    wait_cv: wait_cv_ref,
                                };
                                if stop_ref.load(Ordering::Relaxed) {
                                    return;
                                }
                                if let Err(e) = f_ref(batch) {
                                    stop_ref.store(true, Ordering::Relaxed);
                                    let mut guard = err_ref
                                        .lock()
                                        .unwrap_or_else(std::sync::PoisonError::into_inner);
                                    if guard.is_none() {
                                        *guard = Some(e);
                                    }
                                }
                            });
                        },
                        Ok(None) => break,
                        Err(e) => {
                            record_err(e);
                            break;
                        },
                    }
                }
            });
            if let Some(e) = first_err
                .into_inner()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
            {
                pipeline.abort();
                self.failed = true;
                self.done = true;
                return Err(e);
            }
            self.done = true;
            return Ok(());
        }

        let inner = self.inner.as_mut().ok_or_else(input_unavailable)?;
        let in_flight = AtomicUsize::new(0);
        let wait_lock = Mutex::new(());
        let wait_cv = Condvar::new();
        let stop = AtomicBool::new(false);
        let first_err: Mutex<Option<io::Error>> = Mutex::new(None);

        let reference = self.reference.clone();
        let name_prefix = Arc::clone(&self.name_prefix);
        let generate_md_nm = self.generate_md_nm;

        let f_ref = &f;
        let header_ref = header.as_ref();
        let ref_src = reference.as_deref();
        let prefix_ref = name_prefix.as_ref();
        let in_flight_ref = &in_flight;
        let wait_lock_ref = &wait_lock;
        let wait_cv_ref = &wait_cv;
        let stop_ref = &stop;
        let err_ref = &first_err;

        pool.scope(|s| {
            while !stop_ref.load(Ordering::Relaxed) {
                wait_for_slot(
                    in_flight_ref,
                    max_in_flight,
                    stop_ref,
                    wait_lock_ref,
                    wait_cv_ref,
                );
                if stop_ref.load(Ordering::Relaxed) {
                    break;
                }
                match read_container_from(inner) {
                    Ok(Some(container)) => {
                        in_flight_ref.fetch_add(1, Ordering::AcqRel);
                        s.spawn(move |_| {
                            let _guard = InFlightGuard {
                                in_flight: in_flight_ref,
                                wait_lock: wait_lock_ref,
                                wait_cv: wait_cv_ref,
                            };
                            if stop_ref.load(Ordering::Relaxed) {
                                return;
                            }
                            let res = decode_container_shared(
                                &container,
                                header_ref,
                                ref_src,
                                prefix_ref,
                                generate_md_nm,
                            )
                            .and_then(f_ref);
                            if let Err(e) = res {
                                stop_ref.store(true, Ordering::Relaxed);
                                let mut guard = err_ref
                                    .lock()
                                    .unwrap_or_else(std::sync::PoisonError::into_inner);
                                if guard.is_none() {
                                    *guard = Some(e);
                                }
                            }
                        });
                    },
                    Ok(None) => break,
                    Err(e) => {
                        stop_ref.store(true, Ordering::Relaxed);
                        let mut guard = err_ref
                            .lock()
                            .unwrap_or_else(std::sync::PoisonError::into_inner);
                        if guard.is_none() {
                            *guard = Some(e);
                        }
                        break;
                    },
                }
            }
        });

        self.done = true;
        if let Some(e) = first_err
            .into_inner()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
        {
            self.failed = true;
            return Err(e);
        }
        Ok(())
    }
}

/// Iterator over the records of a [`MultithreadedReader`].
#[derive(Debug)]
pub struct MultithreadedRecords<'a, R> {
    reader: &'a mut MultithreadedReader<R>,
}

impl<R: Read + Send + 'static> Iterator for MultithreadedRecords<'_, R> {
    type Item = io::Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.reader.done {
            return None;
        }
        let mut record = Record::default();
        match self.reader.read_record(&mut record) {
            Ok(true) => Some(Ok(record)),
            Ok(false) => None,
            Err(e) => {
                self.reader.done = true;
                self.reader.pending.clear();
                Some(Err(e))
            },
        }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use std::io::Cursor;

    use okazaki_sam::Flags;

    use super::*;
    use crate::{Writer, WriterBuilder};

    pub(crate) fn unmapped_records(n: usize) -> Vec<Record> {
        (0..n)
            .map(|i| Record {
                name: format!("r{i}").into_bytes(),
                flags: Flags::UNMAPPED,
                mapping_quality: Some(0),
                sequence: b"ACGT".to_vec(),
                quality_scores: vec![30; 4],
                ..Record::default()
            })
            .collect()
    }

    fn small_cram(records: &[Record]) -> Vec<u8> {
        let mut writer: Writer<Vec<u8>> = WriterBuilder::new()
            .set_records_per_slice(3)
            .build_from_writer(Vec::new())
            .unwrap();
        writer.write_header(&Header::new()).unwrap();
        for r in records {
            writer.write_record(r).unwrap();
        }
        writer.finish().unwrap()
    }

    #[test]
    fn reader_keeps_its_input_when_the_io_thread_cannot_start() {
        let records = unmapped_records(10);
        let cram = small_cram(&records);
        let mut reader = MultithreadedReader::new(Cursor::new(cram));
        reader.read_header().unwrap();

        FAIL_SPAWN.with(|f| f.set(true));
        let mut record = Record::default();
        let err = reader.read_record(&mut record);
        FAIL_SPAWN.with(|f| f.set(false));
        assert!(err.is_err());

        let read: Vec<Record> = reader.records().collect::<io::Result<_>>().unwrap();
        assert_eq!(read, records);
    }
}
