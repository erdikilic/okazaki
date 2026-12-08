//! Positioned-read parallel parsing of uncompressed plain `.fastq` files.
//!
//! A regular file is cut into byte-range partitions: a single one on a pool of one thread,
//! otherwise about [`PARTITIONS_PER_THREAD`] per thread, each between [`MIN_PARTITION_BYTES`] and
//! [`MAX_PARTITION_BYTES`]. On the pool, each partition is read in [`SLAB_BYTES`] positioned reads
//! (`read_at` on Unix, `seek_read` on Windows) into a worker-local buffer. Partition 0 starts at
//! a record; every other partition first looks for a confirmed record boundary with
//! [`FastqSyncScanner`]. The complete records of each slab are handed to `f` from that buffer.
//!
//! The bytes between the last record of one partition and the first record of the next
//! partition that found a boundary are a seam: a byte range of the file that starts at a record
//! and must consist of whole records. Seams are read again from the file and parsed the same way
//! on the pool once every partition is done. A partition that finds no boundary within
//! [`MAX_SYNC_WINDOW`] bytes (line-wrapped FASTQ, FASTA, or reads too long to confirm two records
//! within the window) delivers nothing and becomes part of the seam around it.
//!
//! Memory per worker is one slab plus the longest record (at most 4 GiB, the limit of every
//! reader of this crate) or the sync window. Every worker checks for an error of another worker
//! before each slab.

#[cfg(any(unix, windows))]
use std::fs::File;
use std::io;
#[cfg(any(unix, windows))]
use std::ops::Range;
#[cfg(any(unix, windows))]
use std::path::Path;
use std::sync::Arc;
#[cfg(any(unix, windows))]
use std::sync::Mutex;
#[cfg(any(unix, windows))]
use std::sync::atomic::{AtomicBool, Ordering};

#[cfg(any(unix, windows))]
use rayon::prelude::*;

#[cfg(any(unix, windows))]
use super::gzip::SYNC_HEAD_PREVIEW;
#[cfg(any(unix, windows))]
use super::{BatchBacking, BorrowedSlice};
use super::{ParallelReader, ZeroCopyBatch};
#[cfg(any(unix, windows))]
use crate::error::{ParseError, ParseErrorKind};
#[cfg(any(unix, windows))]
use crate::record::FastqSpan;
#[cfg(any(unix, windows))]
use crate::scan::{
    FastqSyncScanner, QualityLines, Unfinished, is_blank_tail, scan_fastq_chunk_partial,
    scan_fastq_chunk_resume,
};

/// Smallest file read with positioned reads on a pool of two or more threads (4 MiB). A pool of
/// one thread reads every regular file this way.
#[cfg(any(unix, windows))]
const PLAIN_PARALLEL_MIN_BYTES: u64 = 4 << 20;

/// Bytes read by one positioned read (256 KiB).
#[cfg(any(unix, windows))]
const SLAB_BYTES: usize = 256 << 10;

/// Partitions per pool thread, so that a thread that finishes early takes partitions from the
/// others.
#[cfg(any(unix, windows))]
const PARTITIONS_PER_THREAD: u64 = 4;

/// Smallest partition on a pool of two or more threads (1 MiB).
#[cfg(any(unix, windows))]
const MIN_PARTITION_BYTES: u64 = 1 << 20;

/// Largest partition on a pool of two or more threads (64 MiB).
#[cfg(any(unix, windows))]
const MAX_PARTITION_BYTES: u64 = 64 << 20;

/// Most bytes a partition keeps while it looks for its first record boundary (16 MiB). The
/// boundary needs two complete records after it, so reads longer than about half of this are
/// parsed in a seam instead.
#[cfg(any(unix, windows))]
const MAX_SYNC_WINDOW: usize = 16 << 20;

/// Alignment of the destination of every positioned read after the first of a slab stream.
#[cfg(any(unix, windows))]
const READ_ALIGN: usize = 64;

/// Worker buffers larger than this (64 MiB) are shrunk once the long record that grew them has
/// been delivered.
#[cfg(any(unix, windows))]
const SHRINK_ABOVE: usize = 64 << 20;

/// Size of the partitions of a `file_len`-byte file read on `workers` threads.
#[cfg(any(unix, windows))]
fn partition_bytes(file_len: u64, workers: usize) -> u64 {
    if workers <= 1 {
        return file_len.max(1);
    }
    (file_len / (workers as u64 * PARTITIONS_PER_THREAD))
        .clamp(MIN_PARTITION_BYTES, MAX_PARTITION_BYTES)
}

#[cfg(unix)]
fn read_exact_at_file(file: &File, offset: u64, dst: &mut [u8]) -> io::Result<()> {
    use std::os::unix::fs::FileExt;
    let mut done = 0usize;
    while done < dst.len() {
        match file.read_at(&mut dst[done..], offset + done as u64) {
            Ok(0) => {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "unexpected EOF during positioned FASTQ read",
                ));
            },
            Ok(n) => done += n,
            Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {},
            Err(e) => return Err(e),
        }
    }
    Ok(())
}

#[cfg(windows)]
fn read_exact_at_file(file: &File, offset: u64, dst: &mut [u8]) -> io::Result<()> {
    use std::os::windows::fs::FileExt;
    let mut done = 0usize;
    while done < dst.len() {
        match file.seek_read(&mut dst[done..], offset + done as u64) {
            Ok(0) => {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "unexpected EOF during positioned FASTQ read",
                ));
            },
            Ok(n) => done += n,
            Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {},
            Err(e) => return Err(e),
        }
    }
    Ok(())
}

/// State shared by the partition and seam jobs of one pass.
#[cfg(any(unix, windows))]
struct Pass<'a, F> {
    /// Bytes per positioned read.
    slab: usize,
    /// How quality lines are parsed.
    qual: QualityLines,
    /// Set by the first error; every job stops at its next slab.
    aborted: &'a AtomicBool,
    first_err: &'a Mutex<Option<io::Error>>,
    f: &'a F,
}

#[cfg(any(unix, windows))]
impl<F> Pass<'_, F>
where
    F: Fn(&ZeroCopyBatch) -> io::Result<()> + Sync,
{
    #[inline]
    fn stopped(&self) -> bool {
        self.aborted.load(Ordering::Acquire)
    }

    fn record_err(&self, e: io::Error) {
        let mut slot = self
            .first_err
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if slot.is_none() {
            *slot = Some(e);
        }
        drop(slot);
        self.aborted.store(true, Ordering::Release);
    }

    /// Reads `len` bytes at `offset` into `buf[valid..]`, growing `buf` as needed so that at
    /// least [`READ_ALIGN`] bytes follow them, room to realign the bytes kept. Fails with
    /// [`ParseErrorKind::RecordTooLarge`] if `buf` would exceed 4 GiB, the most a span can
    /// address; `buf[..valid]` then holds a single incomplete record.
    fn read_more(
        &self,
        file: &File,
        offset: u64,
        len: usize,
        buf: &mut Vec<u8>,
        valid: usize,
    ) -> io::Result<()> {
        let needed = valid + len;
        if needed > u32::MAX as usize {
            return Err(ParseError::new(ParseErrorKind::RecordTooLarge, None, None, None).into());
        }
        if buf.len() < needed + READ_ALIGN {
            let grown = buf.len().saturating_mul(2).min(u32::MAX as usize);
            buf.resize((needed + READ_ALIGN).max(grown), 0);
        }
        read_exact_at_file(file, offset, &mut buf[valid..needed])
    }

    /// Parses the records of the file from `base`, a record start, up to `end`, and hands each
    /// slab's complete records to `f`. `buf[..valid]` already holds the bytes from `base`.
    ///
    /// Returns the offset just past the last complete record and the range of `buf` holding the
    /// bytes from there: the bytes up to `end` (or only the first of them if they are all line
    /// terminators), or whatever was buffered when another job failed. `records`, if given,
    /// counts the records before `base` and is advanced past the delivered ones; it numbers
    /// parse errors.
    #[allow(clippy::too_many_arguments)]
    fn stream_records(
        &self,
        file: &File,
        buf: &mut Vec<u8>,
        spans: &mut Vec<FastqSpan>,
        mut base: u64,
        valid: usize,
        end: u64,
        mut records: Option<&mut u64>,
    ) -> io::Result<(u64, Range<usize>)> {
        // The unparsed bytes are `buf[lo..hi]`, from file offset `base`.
        let (mut lo, mut hi) = (0usize, valid);
        let mut cursor = base + valid as u64;
        let mut scan = valid > 0;
        // Line ends found so far in the incomplete record at `buf[lo..]`.
        let mut unfinished: Option<Unfinished> = None;
        loop {
            if scan {
                spans.clear();
                let resume = unfinished.take();
                #[cfg(test)]
                tests::SCANNED.with(|c| {
                    let skipped = resume.map_or(0, |u| u.searched());
                    c.set(c.get() + (hi - lo - skipped) as u64);
                });
                let (consumed, err) = scan_fastq_chunk_resume(
                    &buf[lo..hi],
                    spans,
                    resume,
                    &mut unfinished,
                    self.qual,
                );
                if let Some(e) = err {
                    return Err(e.at(records.as_deref().copied()).into());
                }
                if !spans.is_empty() {
                    if let Some(n) = records.as_deref_mut() {
                        *n += spans.len() as u64;
                    }
                    deliver_slice(&buf[lo..lo + consumed], spans, self.f)?;
                }
                if consumed > 0 {
                    base += consumed as u64;
                    let rest = lo + consumed..hi;
                    let rest_len = rest.len();
                    if buf.len() > SHRINK_ABOVE && rest_len <= self.slab {
                        // Give back the memory of a long record once it has been delivered.
                        buf.copy_within(rest, 0);
                        buf.truncate(2 * self.slab + READ_ALIGN);
                        buf.shrink_to_fit();
                        (lo, hi) = (0, rest_len);
                    } else {
                        (lo, hi) = (rest.start, rest.end);
                    }
                    // Keep the partial record so that it ends on a `READ_ALIGN` boundary: the
                    // kernel copies into an aligned destination noticeably faster. Only when it
                    // fits: `read_more` leaves `READ_ALIGN` bytes of room after every read, but a
                    // buffer passed in already full has none.
                    let new_lo =
                        (READ_ALIGN - (buf.as_ptr() as usize + rest_len) % READ_ALIGN) % READ_ALIGN;
                    if new_lo != lo && new_lo + rest_len <= buf.len() {
                        buf.copy_within(lo..hi, new_lo);
                        (lo, hi) = (new_lo, new_lo + rest_len);
                    }
                } else if hi - lo > 1 && matches!(buf[lo], b'\n' | b'\r') {
                    // Nothing was consumed from bytes starting with a line terminator, so they
                    // are only blank lines. Whatever follows them is an error or the end of the
                    // input either way, and the first byte decides which error.
                    hi = lo + 1;
                }
            }
            if cursor >= end || self.stopped() {
                return Ok((base, lo..hi));
            }
            let len = usize::try_from(end - cursor).map_or(self.slab, |r| r.min(self.slab));
            self.read_more(file, cursor, len, buf, hi)?;
            // `buf[lo..hi]` is at most one incomplete record. Scanning it again can only find
            // something new once a line has ended: after a newline, or where the bytes before
            // ended with one, so that the first byte of the next line is now known.
            scan = unfinished.is_some()
                || hi == lo
                || buf[hi - 1] == b'\n'
                || memchr::memchr(b'\n', &buf[hi..hi + len]).is_some();
            hi += len;
            cursor += len as u64;
        }
    }

    /// Looks for the first confirmed record boundary of `[start, end)`. Returns its offset, with
    /// `buf[..valid]` holding the bytes from there, or `None` if there is none within
    /// [`MAX_SYNC_WINDOW`] bytes of the boundary candidate being checked.
    fn find_first_record(
        &self,
        file: &File,
        buf: &mut Vec<u8>,
        start: u64,
        end: u64,
    ) -> io::Result<Option<(u64, usize)>> {
        let mut scanner = FastqSyncScanner::default();
        let mut base = start;
        let mut valid = 0usize;
        while base + (valid as u64) < end && !self.stopped() {
            let cursor = base + valid as u64;
            let len = usize::try_from(end - cursor).map_or(self.slab, |r| r.min(self.slab));
            self.read_more(file, cursor, len, buf, valid)?;
            valid += len;
            if let Some(off) = scanner.scan(&buf[..valid]) {
                buf.copy_within(off..valid, 0);
                return Ok(Some((base + off as u64, valid - off)));
            }
            let keep_from = scanner.needed_from().min(valid);
            if keep_from > 0 {
                buf.copy_within(keep_from..valid, 0);
                valid -= keep_from;
                base += keep_from as u64;
                scanner.discard_front(keep_from);
            }
            if valid > MAX_SYNC_WINDOW {
                return Ok(None);
            }
        }
        Ok(None)
    }

    /// Parses partition `idx`, `[start, end)`, and returns where its records begin and end.
    fn run_partition(
        &self,
        file: &File,
        buf: &mut Vec<u8>,
        spans: &mut Vec<FastqSpan>,
        idx: usize,
        start: u64,
        end: u64,
    ) -> io::Result<PartitionEnd> {
        let mut records = 0u64;
        let (first, valid, counter) = if idx == 0 {
            (start, 0, Some(&mut records))
        } else {
            match self.find_first_record(file, buf, start, end)? {
                Some((first, valid)) => (first, valid, None),
                None => {
                    return Ok(PartitionEnd {
                        first: None,
                        tail: end,
                        records: None,
                    });
                },
            }
        };
        let (tail, _) = self.stream_records(file, buf, spans, first, valid, end, counter)?;
        Ok(PartitionEnd {
            first: Some(first),
            tail,
            records: (idx == 0).then_some(records),
        })
    }

    /// Parses `seam`, which must consist of whole records.
    fn run_seam(
        &self,
        file: &File,
        buf: &mut Vec<u8>,
        spans: &mut Vec<FastqSpan>,
        seam: &Seam,
    ) -> io::Result<()> {
        let mut records = seam.records_before;
        let (_, left) =
            self.stream_records(file, buf, spans, seam.start, 0, seam.end, records.as_mut())?;
        if left.is_empty() || self.stopped() {
            return Ok(());
        }
        let tail = &buf[left];
        if seam.is_eof {
            // The end of the input: a final record may lack its newline, and blank lines may
            // follow the last record.
            spans.clear();
            let (consumed, err) = scan_fastq_chunk_partial(tail, spans, true, self.qual);
            if let Some(e) = err {
                return Err(e.at(records).into());
            }
            return deliver_slice(&tail[..consumed], spans, self.f);
        }
        if is_blank_tail(tail) {
            return Err(ParseError::new(ParseErrorKind::BlankLine, None, None, None).into());
        }
        // An incomplete record before a confirmed record start. Scan it followed by the start of
        // the next record, so that the error has the exact kind.
        let mut probe = tail.to_vec();
        let mut head = vec![
            0u8;
            SYNC_HEAD_PREVIEW.min(
                usize::try_from(seam.file_len - seam.end).unwrap_or(usize::MAX)
            )
        ];
        read_exact_at_file(file, seam.end, &mut head)?;
        if head.is_empty() {
            head.push(b'@');
        }
        probe.extend_from_slice(&head);
        spans.clear();
        if let (_, Some(e)) = scan_fastq_chunk_partial(&probe, spans, true, self.qual) {
            return Err(e.at(None).into());
        }
        Err(ParseError::new(ParseErrorKind::Truncated, None, None, None).into())
    }
}

/// Where the records of a partition begin and end.
#[cfg(any(unix, windows))]
struct PartitionEnd {
    /// Offset of its first record; `None` if it found no record boundary and delivered nothing.
    first: Option<u64>,
    /// Offset just past its last complete record.
    tail: u64,
    /// Records delivered, for partition 0.
    records: Option<u64>,
}

/// A byte range of the file between two partitions' records, starting at a record.
#[cfg(any(unix, windows))]
struct Seam {
    start: u64,
    /// A confirmed record start, or the end of the file.
    end: u64,
    is_eof: bool,
    file_len: u64,
    /// Records before `start`, if known.
    records_before: Option<u64>,
}

/// Lists the seams between the partitions `ends`, in file order.
#[cfg(any(unix, windows))]
fn seams(ends: &[PartitionEnd], file_len: u64) -> Vec<Seam> {
    let mut out = Vec::new();
    let Some(first) = ends.first() else {
        return out;
    };
    let mut start = first.tail;
    let mut records_before = first.records;
    for end in &ends[1..] {
        if let Some(next) = end.first {
            if next > start {
                out.push(Seam {
                    start,
                    end: next,
                    is_eof: false,
                    file_len,
                    records_before,
                });
            }
            start = end.tail;
            records_before = None;
        }
    }
    if start < file_len {
        out.push(Seam {
            start,
            end: file_len,
            is_eof: true,
            file_len,
            records_before,
        });
    }
    out
}

#[cfg(any(unix, windows))]
fn deliver_slice<F>(slice: &[u8], spans: &mut Vec<FastqSpan>, f: &F) -> io::Result<()>
where
    F: Fn(&ZeroCopyBatch) -> io::Result<()> + Sync,
{
    if spans.is_empty() {
        return Ok(());
    }
    // SAFETY: `batch` lives only on this stack frame, is passed by shared reference to the
    // synchronous callback `f`, and is dropped before `slice` is reused or dropped.
    let backing = Some(BatchBacking::BorrowedSlice(unsafe {
        BorrowedSlice::from_slice(slice)
    }));
    let batch = ZeroCopyBatch {
        seam_data: Vec::new(),
        seam_spans: Vec::new(),
        backing,
        backing_spans: std::mem::take(spans),
    };
    let res = f(&batch);
    *spans = batch.backing_spans;
    drop(batch.backing);
    res
}

/// Sets `aborted` if dropped during a panic, so that the other jobs stop at their next slab.
#[cfg(any(unix, windows))]
struct AbortOnUnwind<'a>(&'a AtomicBool);

#[cfg(any(unix, windows))]
impl Drop for AbortOnUnwind<'_> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.store(true, Ordering::Release);
        }
    }
}

/// File handle of a worker: shared on Unix, opened per worker on Windows.
#[cfg(unix)]
type WorkerFile = Arc<File>;
#[cfg(windows)]
type WorkerFile = io::Result<File>;

#[cfg(unix)]
fn worker_file(file: &WorkerFile) -> io::Result<&File> {
    Ok(file)
}

#[cfg(windows)]
fn worker_file(file: &WorkerFile) -> io::Result<&File> {
    file.as_ref()
        .map_err(|e| io::Error::new(e.kind(), e.to_string()))
}

/// Per-worker file handle and buffers.
#[cfg(any(unix, windows))]
struct Worker {
    file: WorkerFile,
    buf: Vec<u8>,
    spans: Vec<FastqSpan>,
}

/// Workers not in use, shared by the jobs of one pass, so that each job reuses the buffers (and
/// on Windows the file handle) of an earlier job instead of allocating its own. As many workers
/// are made as jobs run at once.
#[cfg(any(unix, windows))]
struct Workers<N> {
    free: Mutex<Vec<Worker>>,
    new_worker: N,
    #[cfg(test)]
    created: std::sync::atomic::AtomicUsize,
}

#[cfg(any(unix, windows))]
impl<N: Fn() -> Worker> Workers<N> {
    fn new(new_worker: N) -> Self {
        Self {
            free: Mutex::new(Vec::new()),
            new_worker,
            #[cfg(test)]
            created: std::sync::atomic::AtomicUsize::new(0),
        }
    }

    /// Runs `job` with a free worker, making one if none is free, and frees it again.
    fn with<R>(&self, job: impl FnOnce(&mut Worker) -> R) -> R {
        let free = self
            .free
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .pop();
        let mut worker = free.unwrap_or_else(|| {
            #[cfg(test)]
            self.created.fetch_add(1, Ordering::Relaxed);
            (self.new_worker)()
        });
        let out = job(&mut worker);
        self.free
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .push(worker);
        out
    }
}

#[cfg(all(test, any(unix, windows)))]
thread_local! {
    /// Workers made by the last `par_for_each_plain_positioned` call on this thread.
    static WORKERS_CREATED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Parses `path` (opened as `file`, `file_len` bytes) in partitions of `part_bytes` bytes read in
/// `slab_bytes` reads, on `pool`, with quality lines parsed as `qual` says.
#[cfg(any(unix, windows))]
#[allow(clippy::too_many_arguments)]
pub(super) fn par_for_each_plain_positioned<F>(
    path: &Path,
    file: File,
    file_len: u64,
    part_bytes: u64,
    slab_bytes: usize,
    qual: QualityLines,
    pool: &Arc<rayon::ThreadPool>,
    f: &F,
) -> io::Result<()>
where
    F: Fn(&ZeroCopyBatch) -> io::Result<()> + Sync,
{
    if file_len == 0 {
        return Ok(());
    }
    let part_bytes = part_bytes.max(1);
    let num_parts = usize::try_from(file_len.div_ceil(part_bytes))
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "FASTQ file too large"))?;
    let slab = slab_bytes.max(1);

    #[cfg(unix)]
    let shared = Arc::new(file);
    #[cfg(unix)]
    let _ = path;
    #[cfg(windows)]
    let _ = file;
    let workers = Workers::new(|| Worker {
        #[cfg(unix)]
        file: Arc::clone(&shared),
        #[cfg(windows)]
        file: File::open(path),
        buf: vec![0u8; 2 * slab + READ_ALIGN],
        spans: Vec::with_capacity(4096),
    });

    let aborted = AtomicBool::new(false);
    let first_err: Mutex<Option<io::Error>> = Mutex::new(None);
    let pass = Pass {
        slab,
        qual,
        aborted: &aborted,
        first_err: &first_err,
        f,
    };

    pool.install(|| {
        let ends: Vec<Option<PartitionEnd>> = (0..num_parts)
            .into_par_iter()
            .with_max_len(1)
            .map(|idx| {
                let _guard = AbortOnUnwind(&aborted);
                if pass.stopped() {
                    return None;
                }
                let start = idx as u64 * part_bytes;
                let end = (start + part_bytes).min(file_len);
                let res = workers.with(|Worker { file, buf, spans }| {
                    worker_file(file)
                        .and_then(|file| pass.run_partition(file, buf, spans, idx, start, end))
                });
                res.map_err(|e| pass.record_err(e)).ok()
            })
            .collect();
        if pass.stopped() {
            return;
        }
        let ends: Vec<PartitionEnd> = ends.into_iter().flatten().collect();
        seams(&ends, file_len)
            .into_par_iter()
            .with_max_len(1)
            .for_each(|seam| {
                let _guard = AbortOnUnwind(&aborted);
                if pass.stopped() {
                    return;
                }
                let res = workers.with(|Worker { file, buf, spans }| {
                    worker_file(file).and_then(|file| pass.run_seam(file, buf, spans, &seam))
                });
                if let Err(e) = res {
                    pass.record_err(e);
                }
            });
    });
    #[cfg(test)]
    WORKERS_CREATED.with(|c| c.set(workers.created.load(Ordering::Relaxed)));

    match first_err
        .into_inner()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
    {
        Some(e) => Err(e),
        None => Ok(()),
    }
}

impl ParallelReader {
    pub(super) fn par_for_each_plain<F>(
        &self,
        pool: &Arc<rayon::ThreadPool>,
        f: F,
    ) -> io::Result<()>
    where
        F: Fn(&ZeroCopyBatch) -> io::Result<()> + Sync,
    {
        #[cfg(any(unix, windows))]
        if let (true, Some(path)) = (self.regular, &self.path) {
            let file = File::open(path)?;
            let file_len = file.metadata()?.len();
            let workers = pool.current_num_threads().max(1);
            if workers == 1 || file_len >= PLAIN_PARALLEL_MIN_BYTES {
                let part_bytes = partition_bytes(file_len, workers);
                return par_for_each_plain_positioned(
                    path, file, file_len, part_bytes, SLAB_BYTES, self.qual, pool, &f,
                );
            }
        }

        self.par_for_each_slab_reader(self.raw_stream()?, pool, |_, b| f(b), |_| true)
    }
}

#[cfg(all(test, any(unix, windows)))]
mod tests {
    use std::io::Write;
    use std::sync::atomic::AtomicUsize;

    use super::*;
    use crate::error::{ParseError, ParseErrorKind};
    use crate::{Reader, Record};

    type Rec = (Vec<u8>, Vec<u8>, Vec<u8>);

    thread_local! {
        /// Bytes passed to the record scanner by `stream_records` on this thread.
        pub(super) static SCANNED: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
    }

    fn make_pool(n: usize) -> Arc<rayon::ThreadPool> {
        Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(n)
                .build()
                .unwrap(),
        )
    }

    fn temp_path(tag: &str) -> std::path::PathBuf {
        std::env::temp_dir().join(format!("okazaki-fq-{tag}-{}.fq", std::process::id()))
    }

    fn sequential_records(data: &[u8]) -> Vec<Rec> {
        let mut r = Reader::new(data);
        let mut rec = Record::default();
        let mut out = Vec::new();
        while r.read_record(&mut rec).unwrap() {
            let view = rec.as_ref();
            out.push((
                view.head().to_vec(),
                view.sequence().to_vec(),
                view.quality_scores().to_vec(),
            ));
        }
        out
    }

    /// Runs the positioned reader over `path` and returns the records in delivery order.
    fn positioned_records(
        path: &Path,
        part_bytes: u64,
        slab: usize,
        pool: &Arc<rayon::ThreadPool>,
    ) -> io::Result<Vec<Rec>> {
        positioned_records_with(path, part_bytes, slab, QualityLines::Scan, pool)
    }

    /// [`positioned_records`] with quality lines parsed as `qual` says.
    fn positioned_records_with(
        path: &Path,
        part_bytes: u64,
        slab: usize,
        qual: QualityLines,
        pool: &Arc<rayon::ThreadPool>,
    ) -> io::Result<Vec<Rec>> {
        let got = Mutex::new(Vec::new());
        let file = File::open(path)?;
        let len = file.metadata()?.len();
        par_for_each_plain_positioned(path, file, len, part_bytes, slab, qual, pool, &|b| {
            let mut local: Vec<Rec> = b
                .iter()
                .map(|r| {
                    (
                        r.head().to_vec(),
                        r.sequence().to_vec(),
                        r.quality_scores().to_vec(),
                    )
                })
                .collect();
            got.lock().unwrap().append(&mut local);
            Ok(())
        })?;
        Ok(got.into_inner().unwrap())
    }

    #[test]
    fn positioned_plain_matches_sequential_across_tiny_ranges() {
        let mut text = Vec::new();
        for i in 0..1_200usize {
            let len = [0usize, 1, 37, 150, 311, 12, 83][i % 7];
            let seq: Vec<u8> = (0..len).map(|k| b"ACGTN"[(k + i) % 5]).collect();
            let qual: Vec<u8> = (0..len)
                .map(|k| {
                    if k == 0 && i % 3 == 0 {
                        b'@'
                    } else {
                        33 + ((k + i) % 42) as u8
                    }
                })
                .collect();
            let eol = if i % 5 == 0 { "\r\n" } else { "\n" };
            write!(text, "@read{i:05} info={i}{eol}").unwrap();
            text.extend_from_slice(&seq);
            write!(text, "{eol}+{eol}").unwrap();
            text.extend_from_slice(&qual);
            if i + 1 < 1_200 {
                text.extend_from_slice(eol.as_bytes());
            }
        }
        let mut expected = sequential_records(&text);
        expected.sort();

        let path = temp_path("plain-pos");
        std::fs::write(&path, &text).unwrap();
        let pool = make_pool(4);
        for part in [32u64, 64, 127, 512, 4096, 32_768] {
            let slab = usize::try_from(part).unwrap().min(SLAB_BYTES);
            for qual in [QualityLines::Scan, QualityLines::Skip] {
                let mut got = positioned_records_with(&path, part, slab, qual, &pool).unwrap();
                got.sort();
                assert_eq!(got, expected, "part={part} {qual:?}");
            }
        }
        let _ = std::fs::remove_file(&path);
    }

    /// Partitions and seams reuse the buffers of earlier jobs: a pass makes no more workers than
    /// the pool has threads, however many partitions it has.
    #[test]
    fn positioned_plain_reuses_worker_buffers() {
        let mut text = Vec::new();
        for i in 0..2_000usize {
            writeln!(text, "@r{i}\nACGTACGTAC\n+\nIIIIIIIIII").unwrap();
        }
        let path = temp_path("plain-workers");
        std::fs::write(&path, &text).unwrap();
        let pool = make_pool(2);
        let got = positioned_records(&path, 512, 256, &pool).unwrap();
        assert_eq!(got.len(), 2_000);
        let created = WORKERS_CREATED.with(std::cell::Cell::get);
        assert!((1..=2).contains(&created), "{created} workers");
        let _ = std::fs::remove_file(&path);
    }

    /// One partition read in slabs of every size around the line and record lengths, with CRLF
    /// split across slabs, quality lines starting with `@` or `+`, empty reads, and no final
    /// newline.
    #[test]
    fn partition_streaming_matches_sequential_for_every_slab_size() {
        let mut text = Vec::new();
        for i in 0..300usize {
            let eol = if i % 2 == 0 { "\r\n" } else { "\n" };
            let len = [0usize, 1, 2, 63, 64, 65, 300][i % 7];
            write!(text, "@r{i}{eol}").unwrap();
            text.extend((0..len).map(|k| b"ACGT"[(k + i) % 4]));
            write!(text, "{eol}+{eol}").unwrap();
            text.extend((0..len).map(|k| if k == 0 { b"@+I"[i % 3] } else { b'5' }));
            if i + 1 < 300 {
                text.extend_from_slice(eol.as_bytes());
            }
        }
        let expected = sequential_records(&text);
        let path = temp_path("part-slab");
        std::fs::write(&path, &text).unwrap();
        let pool = make_pool(1);
        for slab in [1usize, 2, 3, 5, 63, 64, 65, 127, 128, 129, 4096] {
            for qual in [QualityLines::Scan, QualityLines::Skip] {
                // A single partition delivers in file order, then the end-of-file seam.
                let got =
                    positioned_records_with(&path, text.len() as u64, slab, qual, &pool).unwrap();
                assert_eq!(got, expected, "slab={slab} {qual:?}");
            }
        }
        let _ = std::fs::remove_file(&path);
    }

    /// Partitions of several slabs, seams at assorted offsets, and records longer than a slab.
    #[test]
    fn positioned_plain_multi_slab_partitions_match_sequential() {
        let mut text = Vec::new();
        let mut i = 0usize;
        while text.len() < 1_600_000 {
            let eol = if i.is_multiple_of(3) { "\r\n" } else { "\n" };
            let len = if i.is_multiple_of(97) {
                300_000
            } else {
                [0usize, 1, 90, 151][i % 4]
            };
            write!(text, "@r{i}{eol}").unwrap();
            text.extend((0..len).map(|k| b"ACGT"[(k + i) % 4]));
            write!(text, "{eol}+{eol}").unwrap();
            text.extend((0..len).map(|k| {
                if k == 0 && i.is_multiple_of(2) {
                    b'@'
                } else {
                    b'F'
                }
            }));
            text.extend_from_slice(eol.as_bytes());
            i += 1;
        }
        // Drop the final '\n'; a CRLF record keeps a lone '\r'.
        text.truncate(text.len() - 1);
        let mut expected = sequential_records(&text);
        expected.sort();
        let path = temp_path("mslab");
        std::fs::write(&path, &text).unwrap();
        let pool = make_pool(4);
        for part in [262_145u64, 300_001, 524_285, 700_000] {
            for qual in [QualityLines::Scan, QualityLines::Skip] {
                let mut got =
                    positioned_records_with(&path, part, SLAB_BYTES, qual, &pool).unwrap();
                got.sort();
                assert_eq!(got, expected, "part={part} {qual:?}");
            }
        }
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn positioned_plain_reports_parse_errors_and_early_stop() {
        let path = temp_path("plain-err");
        let pool = make_pool(4);

        // Corrupt record in the middle of the file.
        let mut bad = Vec::new();
        for i in 0..200 {
            writeln!(bad, "@r{i:04}\nACGTACGT\n+\nIIIIIIII").unwrap();
        }
        bad.extend_from_slice(b"@corrupt\nACGT\n+\nII\n");
        for i in 200..400 {
            writeln!(bad, "@r{i:04}\nACGTACGT\n+\nIIIIIIII").unwrap();
        }
        std::fs::write(&path, &bad).unwrap();
        let err = positioned_records(&path, 256, 256, &pool).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        let pe = ParseError::from_io_error(&err).expect("ParseError");
        assert_eq!(
            pe.kind(),
            ParseErrorKind::LengthMismatch {
                sequence: 4,
                quality: 2
            }
        );

        // Callback error stops processing and returns the callback error.
        let mut good = Vec::new();
        for i in 0..2_000 {
            writeln!(good, "@r{i:04}\nACGTACGT\n+\nIIIIIIII").unwrap();
        }
        std::fs::write(&path, &good).unwrap();
        let calls = AtomicUsize::new(0);
        let err = par_for_each_plain_positioned(
            &path,
            File::open(&path).unwrap(),
            good.len() as u64,
            256,
            256,
            QualityLines::Scan,
            &pool,
            &|_| {
                if calls.fetch_add(1, Ordering::Relaxed) >= 2 {
                    return Err(io::Error::new(io::ErrorKind::BrokenPipe, "stop"));
                }
                Ok(())
            },
        )
        .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::BrokenPipe);
        let _ = std::fs::remove_file(&path);
    }

    /// Blank lines spanning several slabs and partitions end the input, or fail with
    /// `BlankLine` when a record follows them, as with the sequential reader.
    #[test]
    fn positioned_plain_blank_line_runs_across_partitions() {
        let path = temp_path("blank");
        let mut records = Vec::new();
        for i in 0..300 {
            writeln!(records, "@r{i}\nACGTACGTAC\n+\nIIIIIIIIII").unwrap();
        }
        let blanks: Vec<u8> = b"\r\n\n".iter().copied().cycle().take(20_000).collect();
        let pool = make_pool(4);
        let mut expected = sequential_records(&records);
        expected.sort();
        for (part, slab) in [(700u64, 64usize), (4096, 4096), (10_000, 333)] {
            let mut at_end = records.clone();
            at_end.extend_from_slice(&blanks);
            std::fs::write(&path, &at_end).unwrap();
            let mut got = positioned_records(&path, part, slab, &pool).unwrap();
            got.sort();
            assert_eq!(got, expected, "part={part} slab={slab}");

            let mut inside = at_end.clone();
            inside.extend_from_slice(b"@late\nA\n+\nI\n");
            std::fs::write(&path, &inside).unwrap();
            let err = positioned_records(&path, part, slab, &pool).unwrap_err();
            let pe = ParseError::from_io_error(&err).expect("ParseError");
            assert_eq!(
                pe.kind(),
                ParseErrorKind::BlankLine,
                "part={part} slab={slab}"
            );
        }
        let _ = std::fs::remove_file(&path);
    }

    /// Errors in the first partition, and in the seam right after it, carry record numbers.
    #[test]
    fn positioned_plain_numbers_errors_in_the_first_partition() {
        let path = temp_path("plain-num");
        let mut data = Vec::new();
        for i in 0..5_000 {
            writeln!(data, "@r{i}\nACGTACGT\n+\nIIIIIIII").unwrap();
        }
        data.extend_from_slice(b"@bad\nACGT\n-\nIIII\n");
        std::fs::write(&path, &data).unwrap();
        for (part, slab) in [(data.len() as u64, SLAB_BYTES), (data.len() as u64, 100)] {
            let err = positioned_records(&path, part, slab, &make_pool(1)).unwrap_err();
            let pe = ParseError::from_io_error(&err).expect("ParseError");
            assert_eq!(pe.kind(), ParseErrorKind::InvalidSeparator { found: b'-' });
            assert_eq!(pe.record(), Some(5_001), "slab={slab}");
            assert_eq!(pe.line(), Some(4 * 5_000 + 3), "slab={slab}");
            assert_eq!(pe.name(), Some(&b"bad"[..]));
        }
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn positioned_plain_runs_for_files_above_threshold() {
        let path = temp_path("plain-large");
        let rec = b"@r000000\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n";
        let count = (PLAIN_PARALLEL_MIN_BYTES as usize / rec.len()) + 500;
        let mut data = Vec::with_capacity(count * rec.len());
        for _ in 0..count {
            data.extend_from_slice(rec);
        }
        assert!(data.len() as u64 >= PLAIN_PARALLEL_MIN_BYTES);
        std::fs::write(&path, &data).unwrap();

        for threads in [1, 2] {
            let pool = make_pool(threads);
            let seen = AtomicUsize::new(0);
            ParallelReader::from_path(&path)
                .unwrap()
                .par_for_each_batch_on_pool(&pool, |batch| {
                    seen.fetch_add(batch.len(), Ordering::Relaxed);
                    Ok(())
                })
                .unwrap();
            assert_eq!(seen.into_inner(), count, "threads={threads}");
        }
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn positioned_plain_handles_multi_megabyte_records_across_unaligned_ranges() {
        let path = temp_path("plain-longreads");
        // Six ~1.2 MiB records (~7.2 MiB total): most 1 MiB partitions find no record boundary.
        let seq_len = 600_000usize;
        let seq = vec![b'C'; seq_len];
        let qual = vec![b'H'; seq_len];
        let mut data = Vec::with_capacity(6 * (seq_len * 2 + 32));
        for i in 0..6usize {
            writeln!(data, "@lr_{i}").unwrap();
            data.extend_from_slice(&seq);
            data.extend_from_slice(b"\n+\n");
            data.extend_from_slice(&qual);
            data.push(b'\n');
        }
        assert!(data.len() as u64 >= PLAIN_PARALLEL_MIN_BYTES);
        std::fs::write(&path, &data).unwrap();

        let pool = make_pool(2);
        let seen_ids: Mutex<Vec<Vec<u8>>> = Mutex::new(Vec::new());
        ParallelReader::from_path(&path)
            .unwrap()
            .par_for_each_batch_on_pool(&pool, |batch| {
                let mut guard = seen_ids.lock().unwrap();
                for rec in batch.iter() {
                    assert_eq!(rec.sequence().len(), seq_len);
                    assert_eq!(rec.quality_scores().len(), seq_len);
                    guard.push(rec.id().to_vec());
                }
                Ok(())
            })
            .unwrap();

        let mut got = seen_ids.into_inner().unwrap();
        got.sort();
        let expected: Vec<Vec<u8>> = (0..6).map(|i| format!("lr_{i}").into_bytes()).collect();
        assert_eq!(got, expected);
        let _ = std::fs::remove_file(&path);
    }

    fn many_records(min_bytes: usize) -> Vec<u8> {
        let rec = b"@r\nACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n";
        let mut data = Vec::with_capacity(min_bytes + rec.len());
        while data.len() < min_bytes {
            data.extend_from_slice(rec);
        }
        data
    }

    #[test]
    fn positioned_plain_stops_workers_promptly_after_callback_error() {
        let path = temp_path("stop");
        std::fs::write(&path, many_records(16 << 20)).unwrap();
        let pool = make_pool(4);
        let calls = AtomicUsize::new(0);
        let err = ParallelReader::from_path(&path)
            .unwrap()
            .par_for_each_batch_on_pool(&pool, |_| {
                // Only the first call fails: the other workers must notice it.
                if calls.fetch_add(1, Ordering::Relaxed) == 0 {
                    return Err(io::Error::new(io::ErrorKind::BrokenPipe, "stop"));
                }
                Ok(())
            })
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::BrokenPipe);
        // At most one batch in flight per worker when the first error is recorded.
        let n = calls.into_inner();
        assert!(n <= 2 * 4, "f called {n} times after the first error");
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn positioned_plain_stops_workers_promptly_after_callback_panic() {
        let path = temp_path("panic");
        std::fs::write(&path, many_records(16 << 20)).unwrap();
        let pool = make_pool(4);
        let calls = AtomicUsize::new(0);
        let res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            ParallelReader::from_path(&path)
                .unwrap()
                .par_for_each_batch_on_pool(&pool, |_| {
                    if calls.fetch_add(1, Ordering::Relaxed) == 0 {
                        panic!("callback panic");
                    }
                    Ok(())
                })
        }));
        let payload = res.expect_err("the panic resumes on the caller");
        assert_eq!(payload.downcast_ref::<&str>(), Some(&"callback panic"));
        let n = calls.into_inner();
        assert!(n <= 2 * 4, "f called {n} times after the first panic");
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn positioned_plain_calls_f_only_on_pool_threads() {
        let mut data = Vec::new();
        let mut i = 0u32;
        while data.len() < 5 << 20 {
            // Odd record length so that partition boundaries fall inside records and seams exist.
            writeln!(data, "@r{i}\nACGTACGTACGTA\n+\nIIIIIIIIIIIII").unwrap();
            i += 1;
        }
        let path = temp_path("thr");
        std::fs::write(&path, &data).unwrap();
        for threads in [1, 4] {
            let pool = make_pool(threads);
            let off_pool = AtomicUsize::new(0);
            let seen = AtomicUsize::new(0);
            ParallelReader::from_path(&path)
                .unwrap()
                .par_for_each_batch_on_pool(&pool, |b| {
                    if pool.current_thread_index().is_none() {
                        off_pool.fetch_add(1, Ordering::Relaxed);
                    }
                    seen.fetch_add(b.len(), Ordering::Relaxed);
                    Ok(())
                })
                .unwrap();
            assert_eq!(
                off_pool.into_inner(),
                0,
                "f ran off the pool, threads={threads}"
            );
            assert_eq!(seen.into_inner(), i as usize);
        }
        let _ = std::fs::remove_file(&path);
    }

    /// FASTA and line-wrapped FASTQ fail with the error of the first record. The other
    /// partitions keep at most the sync window while they look for a record boundary.
    #[test]
    fn positioned_plain_rejects_unsyncable_input() {
        let path = temp_path("unsync");
        let line = [b'A'; 60];
        let mut fasta = Vec::new();
        let mut wrapped = Vec::new();
        let mut i = 0;
        while wrapped.len() < 8 << 20 {
            writeln!(fasta, ">r{i}").unwrap();
            writeln!(wrapped, "@r{i}").unwrap();
            for _ in 0..10 {
                fasta.extend_from_slice(&line);
                fasta.push(b'\n');
                wrapped.extend_from_slice(&line);
                wrapped.push(b'\n');
            }
            wrapped.extend_from_slice(b"+\n");
            for _ in 0..10 {
                wrapped.extend_from_slice(&[b'I'; 60]);
                wrapped.push(b'\n');
            }
            i += 1;
        }
        let pool = make_pool(4);
        for (data, kind) in [
            (&fasta, ParseErrorKind::InvalidRecordStart { found: b'>' }),
            (&wrapped, ParseErrorKind::InvalidSeparator { found: b'A' }),
        ] {
            std::fs::write(&path, data).unwrap();
            let err = ParallelReader::from_path(&path)
                .unwrap()
                .par_for_each_batch_on_pool(&pool, |_| Ok(()))
                .unwrap_err();
            let pe = ParseError::from_io_error(&err).expect("ParseError");
            assert_eq!(pe.kind(), kind);
            assert_eq!(pe.record(), Some(1));
        }
        let _ = std::fs::remove_file(&path);
    }

    #[cfg(target_os = "linux")]
    #[test]
    #[ignore = "writes a 2 GiB file"]
    fn positioned_plain_memory_is_bounded_on_unsyncable_input() {
        fn vm_hwm_kib() -> u64 {
            let s = std::fs::read_to_string("/proc/self/status").unwrap();
            let l = s.lines().find(|l| l.starts_with("VmHWM:")).unwrap();
            l.split_whitespace().nth(1).unwrap().parse().unwrap()
        }
        // Line-wrapped FASTQ: partition 0 fails at record 1; the others never find a boundary.
        let path = temp_path("wrap");
        {
            let mut w = io::BufWriter::new(File::create(&path).unwrap());
            let line_a = [b'A'; 60];
            let line_q = [b'I'; 60];
            let mut written = 0u64;
            let mut i = 0u64;
            while written < 2 << 30 {
                writeln!(w, "@r{i}").unwrap();
                for _ in 0..100 {
                    w.write_all(&line_a).unwrap();
                    w.write_all(b"\n").unwrap();
                }
                w.write_all(b"+\n").unwrap();
                for _ in 0..100 {
                    w.write_all(&line_q).unwrap();
                    w.write_all(b"\n").unwrap();
                }
                written += 12_220;
                i += 1;
            }
        }
        let before = vm_hwm_kib();
        let err = ParallelReader::from_path(&path)
            .unwrap()
            .par_for_each_batch_on_pool(&make_pool(4), |_| Ok(()))
            .unwrap_err();
        let grew_mib = (vm_hwm_kib() - before) / 1024;
        let _ = std::fs::remove_file(&path);
        assert_eq!(
            ParseError::from_io_error(&err).unwrap().kind(),
            ParseErrorKind::InvalidSeparator { found: b'A' }
        );
        assert!(grew_mib < 256, "peak RSS grew by {grew_mib} MiB");
    }

    /// A partial record that fills the buffer to its end stays in bounds when it is moved to
    /// align the next read, whatever the address of the buffer.
    #[test]
    fn carried_record_filling_the_buffer_is_realigned_in_bounds() {
        let first = b"@a\nA\n+\nI\n";
        let path = temp_path("realign");
        let aborted = AtomicBool::new(false);
        let first_err = Mutex::new(None);
        let f = |_: &ZeroCopyBatch| Ok(());
        let pass = Pass {
            slab: 4096,
            qual: QualityLines::Scan,
            aborted: &aborted,
            first_err: &first_err,
            f: &f,
        };
        // Every remainder length modulo `READ_ALIGN` occurs, so for some of them the aligned
        // position of the remainder lies past the start of the bytes being moved.
        for extra in 0..2 * READ_ALIGN {
            let mut data = first.to_vec();
            data.extend_from_slice(b"@b\n");
            data.extend(std::iter::repeat_n(b'C', 200 + extra));
            std::fs::write(&path, &data).unwrap();
            let file = File::open(&path).unwrap();
            // The buffer holds exactly the file, with no room after it.
            let mut buf = data.clone();
            let mut spans = Vec::new();
            let (tail, left) = pass
                .stream_records(
                    &file,
                    &mut buf,
                    &mut spans,
                    0,
                    data.len(),
                    data.len() as u64,
                    None,
                )
                .unwrap();
            assert_eq!(tail, first.len() as u64, "extra={extra}");
            assert_eq!(&buf[left], &data[first.len()..], "extra={extra}");
        }
        let _ = std::fs::remove_file(&path);
    }

    /// A record longer than a slab is scanned again only when a slab ends one of its lines.
    #[test]
    fn long_records_are_scanned_a_bounded_number_of_times() {
        let seq = vec![b'C'; 4 << 20];
        let mut data = Vec::new();
        for i in 0..3 {
            writeln!(data, "@lr{i}").unwrap();
            data.extend_from_slice(&seq);
            data.extend_from_slice(b"\n+\n");
            data.extend_from_slice(&vec![b'I'; seq.len()]);
            data.push(b'\n');
        }
        let path = temp_path("rescan");
        std::fs::write(&path, &data).unwrap();
        let file = File::open(&path).unwrap();
        for qual in [QualityLines::Scan, QualityLines::Skip] {
            let aborted = AtomicBool::new(false);
            let first_err = Mutex::new(None);
            let delivered = AtomicUsize::new(0);
            let f = |b: &ZeroCopyBatch| {
                delivered.fetch_add(b.len(), Ordering::Relaxed);
                Ok(())
            };
            let pass = Pass {
                slab: 64 << 10,
                qual,
                aborted: &aborted,
                first_err: &first_err,
                f: &f,
            };
            let (mut buf, mut spans) = (Vec::new(), Vec::new());
            SCANNED.with(|c| c.set(0));
            let (tail, left) = pass
                .stream_records(&file, &mut buf, &mut spans, 0, 0, data.len() as u64, None)
                .unwrap();
            assert_eq!(
                (tail, left.len(), delivered.into_inner()),
                (data.len() as u64, 0, 3),
                "{qual:?}"
            );
            let scanned = SCANNED.with(std::cell::Cell::get);
            // Scanning after every slab would pass about 64 times the file to the scanner.
            assert!(
                scanned <= 3 * data.len() as u64,
                "{qual:?}: scanned {scanned} bytes of a {}-byte file",
                data.len()
            );
        }
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    #[ignore = "timing"]
    fn positioned_plain_long_records_scan_linearly() {
        // Eight 16 MiB records, each spanning 64 slabs.
        let seq = vec![b'C'; 8 << 20];
        let mut data = Vec::new();
        for i in 0..8 {
            writeln!(data, "@lr{i}").unwrap();
            data.extend_from_slice(&seq);
            data.extend_from_slice(b"\n+\n");
            data.extend_from_slice(&vec![b'I'; seq.len()]);
            data.push(b'\n');
        }
        let path = temp_path("long");
        std::fs::write(&path, &data).unwrap();
        let t = std::time::Instant::now();
        let n = AtomicUsize::new(0);
        ParallelReader::from_path(&path)
            .unwrap()
            .par_for_each_batch_on_pool(&make_pool(2), |b| {
                n.fetch_add(b.len(), Ordering::Relaxed);
                Ok(())
            })
            .unwrap();
        let par = t.elapsed();
        let t = std::time::Instant::now();
        assert_eq!(sequential_records(&data).len(), n.into_inner());
        let seq_t = t.elapsed();
        let _ = std::fs::remove_file(&path);
        assert!(par < seq_t * 2, "parallel {par:?} vs sequential {seq_t:?}");
    }
}
