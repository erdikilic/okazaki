//! Parallel VCF text scanning for plain, BGZF-compressed, and gzip-compressed inputs.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Cursor, Read, Seek, SeekFrom};
use std::num::NonZeroUsize;
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};

use flate2::bufread::MultiGzDecoder;
use okazaki_bgzf::EofBlockStatus;

use super::Reader;
use crate::batch_error::{AFTER_LAST_BATCH, EarliestError};
use crate::bcf::parallel::default_pool;
use crate::header::Header;
use crate::record::Record;

/// Default target raw bytes per parallel VCF chunk (512 KiB).
const DEFAULT_BATCH_BYTES: usize = 512 * 1024;

/// Upper bound on bytes buffered in [`LineFramer::carry`] for a single line straddling read chunks
/// (256 MiB).
const MAX_SEAM_BYTES: usize = 256 << 20;

/// Bytes sniffed from the start of input to detect BGZF, plain gzip, or plain VCF text.
const MAGIC_LEN: usize = 64;

/// A reusable batch of parsed VCF [`Record`]s processed in parallel by [`ParallelReader`].
///
/// Raw line-aligned text bytes are framed on the coordinator thread, and UTF-8 validation plus
/// tab-column indexing run in parallel on the worker threads, reusing the [`Record`] buffers
/// across recycled batches.
#[derive(Debug, Clone, Default)]
pub struct RecordBatch {
    /// Position of the batch in the stream (see [`RecordBatch::sequence`]).
    sequence: u64,
    raw: Vec<u8>,
    records: Vec<Record>,
    len: usize,
}

impl RecordBatch {
    /// Creates an empty batch with pre-allocated raw byte and record capacities.
    pub fn with_capacity(byte_cap: usize, record_cap: usize) -> Self {
        Self {
            sequence: 0,
            raw: Vec::with_capacity(byte_cap),
            records: Vec::with_capacity(record_cap),
            len: 0,
        }
    }

    /// Clears the batch while retaining raw and per-record buffer capacities for reuse.
    #[inline]
    pub fn clear(&mut self) {
        self.raw.clear();
        self.len = 0;
    }

    /// Returns the parsed [`Record`]s in this batch, in stream order.
    #[inline]
    pub fn records(&self) -> &[Record] {
        &self.records[..self.len]
    }

    /// Number of parsed VCF records in this batch.
    #[inline]
    pub fn len(&self) -> usize {
        self.len
    }

    /// Returns the position of this batch in the stream: [`ParallelReader`] numbers the batches
    /// it delivers 0, 1, 2, … in the order of their records, so sorting batches by `sequence`
    /// restores stream order.
    #[inline]
    pub fn sequence(&self) -> u64 {
        self.sequence
    }

    /// Returns `true` if this batch contains no records.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Returns record `index`, or `None` if `index >= self.len()`.
    #[inline]
    pub fn get(&self, index: usize) -> Option<&Record> {
        self.records().get(index)
    }

    /// Iterates over the parsed [`Record`]s in this batch in stream order.
    #[inline]
    pub fn iter(&self) -> std::slice::Iter<'_, Record> {
        self.records().iter()
    }

    /// Returns the raw line-aligned UTF-8 bytes backing this batch.
    #[inline]
    pub fn raw_bytes(&self) -> &[u8] {
        &self.raw
    }

    /// Parses all non-empty lines in `self.raw` into `self.records`, reusing existing `Record`
    /// allocations.
    fn parse_lines(&mut self) -> io::Result<()> {
        let text = std::str::from_utf8(&self.raw)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "VCF input is not UTF-8"))?;
        self.len = 0;
        for mut line in text.split('\n') {
            if let Some(stripped) = line.strip_suffix('\r') {
                line = stripped;
            }
            if line.is_empty() {
                continue;
            }
            if self.len == self.records.len() {
                self.records.push(Record::default());
            }
            let rec = &mut self.records[self.len];
            let buf = rec.buf_mut();
            buf.push_str(line);
            rec.index()?;
            self.len += 1;
        }
        Ok(())
    }
}

/// Reader adapter recording raw compressed bytes read during header parsing on non-seekable BGZF
/// streams.
struct RecordingReader<R> {
    inner: R,
    recorded: Vec<u8>,
}

impl<R: Read> Read for RecordingReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.recorded.extend_from_slice(&buf[..n]);
        Ok(n)
    }
}

/// `BufRead` adapter that counts exact decompressed bytes consumed by `read_header`.
struct CountingBufRead<R> {
    inner: R,
    count: u64,
}

impl<R: Read> Read for CountingBufRead<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.count += n as u64;
        Ok(n)
    }
}

impl<R: BufRead> BufRead for CountingBufRead<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        self.inner.fill_buf()
    }

    fn consume(&mut self, amt: usize) {
        self.count += amt as u64;
        self.inner.consume(amt);
    }
}

enum Source {
    BgzfFile {
        file: File,
        header_bytes: u64,
    },
    BgzfStream {
        reader: Box<dyn Read + Send>,
        header_bytes: u64,
    },
    Plain(Box<dyn BufRead + Send>),
}

/// Parallel VCF text reader supporting plain text, BGZF (`.vcf.gz`), and plain gzip inputs.
///
/// For BGZF regular files, blocks are read and inflated in parallel with positioned reads via
/// [`okazaki_bgzf::BatchReader`]; for non-seekable BGZF streams, sequential block framing feeds
/// parallel inflation; for plain text and plain gzip, line-aligned chunks are framed sequentially
/// and parsed into reusable [`RecordBatch`]es in parallel across a Rayon thread pool.
///
/// BGZF input that ends without the BGZF end-of-file marker block is read to its end, as htslib
/// reads it with a warning, and reported through [`eof_block_status`](Self::eof_block_status);
/// [`set_require_eof_block(true)`](Self::set_require_eof_block) makes it an error.
///
/// Requires the `rayon` crate feature.
pub struct ParallelReader {
    header: Header,
    source: Source,
    batch_bytes: usize,
    require_eof_block: bool,
    /// Whether the last pass over BGZF input reached its end without the end-of-file marker
    /// block.
    eof_status: EofBlockStatus,
    max_seam_bytes: usize,
}

impl std::fmt::Debug for ParallelReader {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ParallelReader")
            .field("batch_bytes", &self.batch_bytes)
            .field("require_eof_block", &self.require_eof_block)
            .finish_non_exhaustive()
    }
}

impl ParallelReader {
    /// Opens a VCF file (plain, BGZF, or gzip, auto-detected from its first bytes) and parses its
    /// header.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened or its VCF header cannot be parsed.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let mut file = File::open(path)?;
        let mut magic = Vec::with_capacity(MAGIC_LEN);
        (&mut file).take(MAGIC_LEN as u64).read_to_end(&mut magic)?;

        if file.seek(SeekFrom::Start(0)).is_ok() {
            if okazaki_bgzf::is_bgzf(&magic) {
                let mut counting = CountingBufRead {
                    inner: okazaki_bgzf::Reader::new(BufReader::new(&mut file)),
                    count: 0,
                };
                let header = Reader::new(&mut counting).read_header()?;
                let header_bytes = counting.count;
                file.seek(SeekFrom::Start(0))?;
                return Ok(Self {
                    header,
                    source: Source::BgzfFile { file, header_bytes },
                    batch_bytes: DEFAULT_BATCH_BYTES,
                    require_eof_block: false,
                    eof_status: EofBlockStatus::default(),
                    max_seam_bytes: MAX_SEAM_BYTES,
                });
            }
            if magic.starts_with(&[0x1f, 0x8b]) {
                let gz = MultiGzDecoder::new(BufReader::with_capacity(256 * 1024, file));
                let mut reader = BufReader::with_capacity(256 * 1024, gz);
                let header = Reader::new(&mut reader).read_header()?;
                return Ok(Self {
                    header,
                    source: Source::Plain(Box::new(reader)),
                    batch_bytes: DEFAULT_BATCH_BYTES,
                    require_eof_block: false,
                    eof_status: EofBlockStatus::default(),
                    max_seam_bytes: MAX_SEAM_BYTES,
                });
            }
            let mut reader = BufReader::with_capacity(256 * 1024, file);
            let header = Reader::new(&mut reader).read_header()?;
            return Ok(Self {
                header,
                source: Source::Plain(Box::new(reader)),
                batch_bytes: DEFAULT_BATCH_BYTES,
                require_eof_block: false,
                eof_status: EofBlockStatus::default(),
                max_seam_bytes: MAX_SEAM_BYTES,
            });
        }

        Self::from_reader_with_magic(magic, file)
    }

    /// Creates a parallel VCF reader over any stream, auto-detecting plain text, BGZF, or gzip
    /// from its first bytes and parsing its header.
    ///
    /// # Errors
    ///
    /// Returns an error if reading or parsing the VCF header fails.
    pub fn from_reader<R: Read + Send + 'static>(mut reader: R) -> io::Result<Self> {
        let mut magic = Vec::with_capacity(MAGIC_LEN);
        (&mut reader)
            .take(MAGIC_LEN as u64)
            .read_to_end(&mut magic)?;
        Self::from_reader_with_magic(magic, reader)
    }

    fn from_reader_with_magic<R: Read + Send + 'static>(
        magic: Vec<u8>,
        reader: R,
    ) -> io::Result<Self> {
        if okazaki_bgzf::is_bgzf(&magic) {
            let mut rec = RecordingReader {
                inner: Cursor::new(magic).chain(reader),
                recorded: Vec::new(),
            };
            let mut counting = CountingBufRead {
                inner: okazaki_bgzf::Reader::new(&mut rec),
                count: 0,
            };
            let header = Reader::new(&mut counting).read_header()?;
            let header_bytes = counting.count;
            let chained = Cursor::new(rec.recorded).chain(rec.inner);
            Ok(Self {
                header,
                source: Source::BgzfStream {
                    reader: Box::new(chained),
                    header_bytes,
                },
                batch_bytes: DEFAULT_BATCH_BYTES,
                require_eof_block: false,
                eof_status: EofBlockStatus::default(),
                max_seam_bytes: MAX_SEAM_BYTES,
            })
        } else if magic.starts_with(&[0x1f, 0x8b]) {
            let gz = MultiGzDecoder::new(BufReader::with_capacity(
                256 * 1024,
                Cursor::new(magic).chain(reader),
            ));
            let mut buf_reader = BufReader::with_capacity(256 * 1024, gz);
            let header = Reader::new(&mut buf_reader).read_header()?;
            Ok(Self {
                header,
                source: Source::Plain(Box::new(buf_reader)),
                batch_bytes: DEFAULT_BATCH_BYTES,
                require_eof_block: false,
                eof_status: EofBlockStatus::default(),
                max_seam_bytes: MAX_SEAM_BYTES,
            })
        } else {
            let mut buf_reader =
                BufReader::with_capacity(256 * 1024, Cursor::new(magic).chain(reader));
            let header = Reader::new(&mut buf_reader).read_header()?;
            Ok(Self {
                header,
                source: Source::Plain(Box::new(buf_reader)),
                batch_bytes: DEFAULT_BATCH_BYTES,
                require_eof_block: false,
                eof_status: EofBlockStatus::default(),
                max_seam_bytes: MAX_SEAM_BYTES,
            })
        }
    }

    /// Returns the parsed VCF [`Header`].
    pub fn header(&self) -> &Header {
        &self.header
    }

    /// Sets the approximate target raw payload size per batch (clamped to at least 64 KiB).
    pub fn set_batch_bytes(&mut self, bytes: usize) -> &mut Self {
        self.batch_bytes = bytes.max(64 * 1024);
        self
    }

    /// Sets whether BGZF input must end with the BGZF end-of-file marker block (default `false`).
    ///
    /// By default, input that ends right after a complete block is read to that point, as
    /// htslib does with a warning, and the handle of [`eof_block_status`](Self::eof_block_status)
    /// reports it. With `true` the pass fails with
    /// [`io::ErrorKind::UnexpectedEof`] after the batches before the end. Input cut inside a
    /// block is an error either way.
    pub fn set_require_eof_block(&mut self, require: bool) -> &mut Self {
        self.require_eof_block = require;
        self
    }

    /// Returns a handle that reports, once a pass has read BGZF input to its end, whether the
    /// input ended right after a block holding data, without the BGZF end-of-file marker block.
    ///
    /// The passes consume the reader, so take the handle before the pass and ask
    /// [`EofBlockStatus::eof_block_missing`] afterwards. The records read are complete, but the
    /// file may have been cut short at a block boundary; htslib reads such a file with the
    /// warning "EOF marker is absent". Always `false` for input that is not BGZF.
    pub fn eof_block_status(&self) -> EofBlockStatus {
        self.eof_status.clone()
    }

    #[cfg(test)]
    fn set_max_seam_bytes(&mut self, bytes: usize) -> &mut Self {
        self.max_seam_bytes = bytes;
        self
    }

    /// Processes all remaining VCF records in parallel batches on a newly created Rayon pool sized
    /// to available parallelism.
    ///
    /// Batches may be delivered to `f` in any order; records within each batch are in stream order,
    /// and the batch `sequence` gives the order of the batches.
    ///
    /// # Errors
    ///
    /// Returns the error of the earliest failing batch in stream order (from record parsing or
    /// `f`), or else the first error from reading or decompression. Batches before a failing one
    /// are still processed, so the error returned does not depend on thread timing.
    pub fn par_for_each_batch<F>(self, f: F) -> io::Result<()>
    where
        F: Fn(&RecordBatch) -> io::Result<()> + Sync,
    {
        let pool = default_pool()?;
        self.par_for_each_batch_on_pool(&pool, f)
    }

    /// Processes all remaining VCF records in parallel batches on `pool`.
    ///
    /// Batches may be delivered to `f` in any order; records within each batch are in stream order,
    /// and the batch `sequence` gives the order of the batches.
    /// Stops reading after the first error from I/O, parsing, or `f`.
    ///
    /// # Errors
    ///
    /// Returns the error of the earliest failing batch in stream order (from record parsing or
    /// `f`), or else the first error from reading or decompression. Batches before a failing one
    /// are still processed, so the error returned does not depend on thread timing.
    pub fn par_for_each_batch_on_pool<F>(self, pool: &rayon::ThreadPool, f: F) -> io::Result<()>
    where
        F: Fn(&RecordBatch) -> io::Result<()> + Sync,
    {
        let target = self.batch_bytes.max(64 * 1024);
        let workers = pool.current_num_threads().max(1);
        let worker_nz = NonZeroUsize::new(workers).unwrap_or(NonZeroUsize::MIN);
        let inflight = (workers * 2).max(2);
        // Preallocate at most 64 MiB per batch; batches grow on demand if a larger target is set.
        let batch_cap = target.min(64 << 20).saturating_add(64 << 10);
        let (recycle_tx, recycle_rx) = crossbeam_channel::bounded::<RecordBatch>(inflight);
        for _ in 0..inflight {
            let _ = recycle_tx.send(RecordBatch::with_capacity(batch_cap, 512));
        }

        let aborted = AtomicBool::new(false);
        let errors = EarliestError::new();
        let on_pool = pool.current_thread_index().is_some();
        let require_eof = self.require_eof_block;
        let eof_status = self.eof_status;
        let max_seam_bytes = self.max_seam_bytes;

        let record_err = |e: io::Error| {
            aborted.store(true, Ordering::Relaxed);
            errors.record(AFTER_LAST_BATCH, e);
        };

        pool.in_place_scope(|s| {
            let mut framer = LineFramer {
                carry: Vec::new(),
                target,
                max_seam_bytes,
                current: recv_batch(&recycle_rx, pool, on_pool, &aborted),
            };

            let mut next_sequence = 0u64;
            let mut dispatch = |mut batch: RecordBatch| {
                if aborted.load(Ordering::Relaxed) || batch.raw.is_empty() {
                    batch.clear();
                    let _ = recycle_tx.try_send(batch);
                    return;
                }
                batch.sequence = next_sequence;
                next_sequence += 1;
                let tx = recycle_tx.clone();
                let f_ref = &f;
                let ab_ref = &aborted;
                let err_ref = &errors;
                s.spawn(move |_| {
                    let mut guard = RecycleGuard {
                        batch: Some(batch),
                        tx,
                        aborted: ab_ref,
                    };
                    let b = guard.batch.as_mut().unwrap();
                    if !err_ref.must_run(b.sequence) {
                        return;
                    }
                    let res = b
                        .parse_lines()
                        .and_then(|()| if b.is_empty() { Ok(()) } else { f_ref(b) });
                    if let Err(e) = res {
                        ab_ref.store(true, Ordering::Relaxed);
                        err_ref.record(b.sequence, e);
                    }
                });
            };

            let feed_res: io::Result<()> = match self.source {
                Source::BgzfFile { file, header_bytes } => {
                    match okazaki_bgzf::ReaderBuilder::new()
                        .set_worker_count(worker_nz)
                        .set_require_eof_block(require_eof)
                        .set_eof_block_status(eof_status.clone())
                        .build_batch_reader(file)
                    {
                        Ok(mut batch_reader) => feed_bgzf_lines(
                            &mut batch_reader,
                            header_bytes,
                            &mut framer,
                            &recycle_rx,
                            pool,
                            on_pool,
                            &aborted,
                            &mut dispatch,
                        ),
                        Err(e) => Err(e),
                    }
                },
                Source::BgzfStream {
                    reader,
                    header_bytes,
                } => match okazaki_bgzf::ReaderBuilder::new()
                    .set_worker_count(worker_nz)
                    .set_require_eof_block(require_eof)
                    .set_eof_block_status(eof_status.clone())
                    .build_batch_reader(reader)
                {
                    Ok(mut batch_reader) => feed_bgzf_lines(
                        &mut batch_reader,
                        header_bytes,
                        &mut framer,
                        &recycle_rx,
                        pool,
                        on_pool,
                        &aborted,
                        &mut dispatch,
                    ),
                    Err(e) => Err(e),
                },
                Source::Plain(mut reader) => {
                    let mut buf = vec![0u8; 256 * 1024];
                    loop {
                        if aborted.load(Ordering::Relaxed) {
                            break Ok(());
                        }
                        match reader.read(&mut buf) {
                            Ok(0) => break Ok(()),
                            Ok(n) => {
                                if let Err(e) = framer.push_bytes(
                                    &buf[..n],
                                    &recycle_rx,
                                    pool,
                                    on_pool,
                                    &aborted,
                                    &mut dispatch,
                                ) {
                                    break Err(e);
                                }
                            },
                            Err(e) if e.kind() == io::ErrorKind::Interrupted => {},
                            Err(e) => break Err(e),
                        }
                    }
                },
            };

            match feed_res {
                Ok(()) if !aborted.load(Ordering::Relaxed) => {
                    framer.finish(&mut dispatch);
                },
                Ok(()) => {},
                Err(e) => record_err(e),
            }
        });

        match errors.into_error() {
            Some(e) => Err(e),
            None => Ok(()),
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn feed_bgzf_lines<R: Read + Send + 'static>(
    batch_reader: &mut okazaki_bgzf::BatchReader<R>,
    mut header_skip: u64,
    framer: &mut LineFramer,
    recycle_rx: &crossbeam_channel::Receiver<RecordBatch>,
    pool: &rayon::ThreadPool,
    on_pool: bool,
    aborted: &AtomicBool,
    dispatch: &mut impl FnMut(RecordBatch),
) -> io::Result<()> {
    while !aborted.load(Ordering::Relaxed) {
        let Some(inflated) = batch_reader.next_batch()? else {
            break;
        };
        let mut data = inflated.data();
        if header_skip > 0 {
            if (data.len() as u64) <= header_skip {
                header_skip -= data.len() as u64;
                continue;
            }
            data = &data[header_skip as usize..];
            header_skip = 0;
        }
        if !data.is_empty() {
            framer.push_bytes(data, recycle_rx, pool, on_pool, aborted, dispatch)?;
        }
    }
    Ok(())
}

/// Frames newline-terminated VCF text chunks across arbitrary read/BGZF boundaries.
struct LineFramer {
    carry: Vec<u8>,
    target: usize,
    max_seam_bytes: usize,
    current: Option<RecordBatch>,
}

impl LineFramer {
    fn check_seam_len(&self, next_len: usize) -> io::Result<()> {
        if next_len > self.max_seam_bytes {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "VCF line exceeds maximum seam size ({} bytes)",
                    self.max_seam_bytes
                ),
            ));
        }
        Ok(())
    }

    fn push_bytes(
        &mut self,
        src: &[u8],
        recycle_rx: &crossbeam_channel::Receiver<RecordBatch>,
        pool: &rayon::ThreadPool,
        on_pool: bool,
        aborted: &AtomicBool,
        dispatch: &mut impl FnMut(RecordBatch),
    ) -> io::Result<()> {
        if self.current.is_none() {
            return Ok(());
        }
        let Some(last_nl) = memchr::memrchr(b'\n', src) else {
            self.check_seam_len(self.carry.len().saturating_add(src.len()))?;
            self.carry.extend_from_slice(src);
            return Ok(());
        };
        let complete = &src[..=last_nl];
        let tail = &src[last_nl + 1..];

        if let Some(batch) = self.current.as_mut() {
            if !self.carry.is_empty() {
                batch.raw.extend_from_slice(&self.carry);
                self.carry.clear();
            }
            batch.raw.extend_from_slice(complete);
            if batch.raw.len() >= self.target
                && let Some(full) = self.current.take()
            {
                dispatch(full);
                self.current = recv_batch(recycle_rx, pool, on_pool, aborted);
            }
        }
        if !tail.is_empty() && self.current.is_some() {
            self.check_seam_len(self.carry.len().saturating_add(tail.len()))?;
            self.carry.extend_from_slice(tail);
        }
        Ok(())
    }

    fn finish(mut self, dispatch: &mut impl FnMut(RecordBatch)) {
        if let Some(mut batch) = self.current.take() {
            if !self.carry.is_empty() {
                batch.raw.extend_from_slice(&self.carry);
            }
            if !batch.raw.is_empty() {
                dispatch(batch);
            }
        }
    }
}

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
        if let Some(mut batch) = self.batch.take() {
            batch.clear();
            let _ = self.tx.try_send(batch);
        }
    }
}

fn recv_batch(
    rx: &crossbeam_channel::Receiver<RecordBatch>,
    pool: &rayon::ThreadPool,
    on_pool: bool,
    aborted: &AtomicBool,
) -> Option<RecordBatch> {
    if on_pool {
        loop {
            match rx.try_recv() {
                Ok(b) => return Some(b),
                Err(crossbeam_channel::TryRecvError::Disconnected) => return None,
                Err(crossbeam_channel::TryRecvError::Empty) => {
                    if aborted.load(Ordering::Relaxed) {
                        return None;
                    }
                    if pool.yield_now() != Some(rayon::Yield::Executed)
                        && let Ok(b) = rx.recv_timeout(std::time::Duration::from_micros(200))
                    {
                        return Some(b);
                    }
                },
            }
        }
    } else {
        rx.recv().ok()
    }
}

#[cfg(test)]
mod tests {
    use std::sync::atomic::AtomicUsize;

    use super::*;

    fn sample_vcf_bytes(n_records: usize) -> Vec<u8> {
        let mut out = String::from(
            "##fileformat=VCFv4.3\n\
             ##contig=<ID=chr1,length=100000>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        );
        for i in 1..=n_records {
            out.push_str(&format!("chr1\t{i}\tv{i}\tA\tG\t.\tPASS\t.\n"));
        }
        out.into_bytes()
    }

    #[test]
    fn batch_bytes_usize_max_does_not_overflow_capacity() {
        let vcf = sample_vcf_bytes(20);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let mut reader = ParallelReader::from_reader(Cursor::new(vcf)).unwrap();
        reader.set_batch_bytes(usize::MAX);
        let count = AtomicUsize::new(0);
        reader
            .par_for_each_batch_on_pool(&pool, |batch| {
                count.fetch_add(batch.len(), Ordering::Relaxed);
                Ok(())
            })
            .unwrap();
        assert_eq!(count.load(Ordering::Relaxed), 20);
    }

    #[test]
    fn newline_free_input_is_bounded_by_max_seam_bytes() {
        let mut vcf = sample_vcf_bytes(1);
        vcf.extend(std::iter::repeat_n(b'A', 4096));

        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let mut reader = ParallelReader::from_reader(Cursor::new(vcf)).unwrap();
        reader.set_max_seam_bytes(1024);
        let err = reader
            .par_for_each_batch_on_pool(&pool, |_| Ok(()))
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("maximum seam size"), "{err}");
    }
}
