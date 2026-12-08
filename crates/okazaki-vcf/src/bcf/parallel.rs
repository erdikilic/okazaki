//! Parallel BGZF and uncompressed BCF scanning with zero-copy [`RecordRef`] batches.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Cursor, Read, Seek, SeekFrom};
use std::num::NonZeroUsize;
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};

use okazaki_bgzf::EofBlockStatus;

use super::{BcfDicts, Reader, RecordRef, invalid};
use crate::batch_error::{AFTER_LAST_BATCH, EarliestError};
use crate::header::Header;

/// Default target raw bytes per parallel BCF batch (512 KiB).
const DEFAULT_BATCH_BYTES: usize = 512 * 1024;

/// Upper bound on bytes buffered in [`RecordFramer::carry`] for a record straddling read chunks
/// (256 MiB).
const MAX_SEAM_BYTES: usize = 256 << 20;

/// Bytes read from the start of input to detect BGZF vs uncompressed BCF.
const MAGIC_LEN: usize = 64;

/// A contiguous batch of validated raw BCF records processed in parallel by [`ParallelReader`].
///
/// The `shared` and `indiv` bytes of each record are stored back to back in one reusable arena,
/// without the 8-byte length header; record boundaries are kept in separate offset and length
/// vectors. Batches are recycled across worker threads without per-record heap allocations.
#[derive(Debug, Clone)]
pub struct BcfBatch {
    /// Position of the batch in the stream (see [`BcfBatch::sequence`]).
    sequence: u64,
    data: Vec<u8>,
    /// Start byte offset of each framed record (`offsets.len() == record_count + 1`).
    offsets: Vec<usize>,
    /// Length of the `shared` section for each record.
    shared_lens: Vec<usize>,
}

impl Default for BcfBatch {
    fn default() -> Self {
        Self::with_capacity(DEFAULT_BATCH_BYTES, 1024)
    }
}

impl BcfBatch {
    /// Creates an empty batch with pre-allocated byte and record capacities.
    pub fn with_capacity(byte_cap: usize, record_cap: usize) -> Self {
        let mut offsets = Vec::with_capacity(record_cap + 1);
        offsets.push(0);
        Self {
            sequence: 0,
            data: Vec::with_capacity(byte_cap),
            offsets,
            shared_lens: Vec::with_capacity(record_cap),
        }
    }

    /// Clears the batch while retaining allocated capacity for reuse.
    #[inline]
    pub fn clear(&mut self) {
        self.data.clear();
        self.offsets.clear();
        self.offsets.push(0);
        self.shared_lens.clear();
    }

    /// Number of BCF records in this batch.
    #[inline]
    pub fn len(&self) -> usize {
        self.shared_lens.len()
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
        self.shared_lens.is_empty()
    }

    /// Total raw bytes stored in this batch (excluding the 8-byte per-record length headers).
    #[inline]
    pub fn raw_bytes_len(&self) -> usize {
        self.data.len()
    }

    /// Appends one framed record (`shared` followed by `indiv`) without the 8-byte header.
    #[inline]
    fn push_raw(&mut self, shared: &[u8], indiv: &[u8]) {
        self.data.extend_from_slice(shared);
        self.data.extend_from_slice(indiv);
        self.shared_lens.push(shared.len());
        self.offsets.push(self.data.len());
    }

    /// Validates every record in the batch against the header's declared sample count.
    fn validate(&self, expected_samples: usize) -> io::Result<()> {
        for i in 0..self.len() {
            let (shared, indiv) = self.raw_slices(i);
            let rec = RecordRef::parse(shared, indiv)?;
            if rec.n_fmt() > 0 && rec.n_sample() != expected_samples {
                return Err(invalid(format!(
                    "BCF record has {} samples, the header declares {expected_samples}",
                    rec.n_sample()
                )));
            }
        }
        Ok(())
    }

    #[inline]
    fn raw_slices(&self, index: usize) -> (&[u8], &[u8]) {
        let start = self.offsets[index];
        let end = self.offsets[index + 1];
        let split = start + self.shared_lens[index];
        (&self.data[start..split], &self.data[split..end])
    }

    /// Returns record `index` as a zero-copy [`RecordRef`], or `None` if `index >= self.len()`.
    #[inline]
    pub fn get(&self, index: usize) -> Option<RecordRef<'_>> {
        if index >= self.len() {
            return None;
        }
        let (shared, indiv) = self.raw_slices(index);
        RecordRef::parse(shared, indiv).ok()
    }

    /// Iterates over every [`RecordRef`] in this batch in stream order.
    #[inline]
    pub fn iter(&self) -> impl ExactSizeIterator<Item = RecordRef<'_>> {
        (0..self.len()).map(|i| {
            let (shared, indiv) = self.raw_slices(i);
            RecordRef::parse(shared, indiv).expect("BcfBatch records are validated before delivery")
        })
    }
}

/// Reader adapter that records compressed bytes read during header sniffing on non-seekable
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

/// Reader wrapper that counts decompressed bytes consumed while reading the BCF header.
struct CountingReader<R> {
    inner: R,
    count: u64,
}

impl<R: Read> Read for CountingReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.count += n as u64;
        Ok(n)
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

/// Parallel BCF reader for BGZF-compressed and uncompressed BCF inputs.
///
/// For BGZF regular files, blocks are read and inflated in parallel with positioned reads via
/// [`okazaki_bgzf::BatchReader`]; for non-seekable BGZF streams, sequential block framing feeds
/// parallel inflation. Complete BCF records are framed across BGZF block boundaries into reusable
/// [`BcfBatch`] arenas and dispatched to a Rayon thread pool for parallel validation and user
/// processing.
///
/// BGZF input that ends without the BGZF end-of-file marker block is read to its end, as htslib
/// reads it with a warning, and reported through [`eof_block_status`](Self::eof_block_status);
/// [`set_require_eof_block(true)`](Self::set_require_eof_block) makes it an error.
///
/// Requires the `rayon` crate feature.
pub struct ParallelReader {
    header: Header,
    dicts: BcfDicts,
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
    /// Opens a BCF file (BGZF-compressed or uncompressed, auto-detected from its magic bytes) and
    /// parses its header.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened or its BCF header cannot be parsed.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let mut file = File::open(path)?;
        let mut magic = Vec::with_capacity(MAGIC_LEN);
        (&mut file).take(MAGIC_LEN as u64).read_to_end(&mut magic)?;
        let is_bgzf = okazaki_bgzf::is_bgzf(&magic);

        if file.seek(SeekFrom::Start(0)).is_ok() {
            if is_bgzf {
                let mut counting = CountingReader {
                    inner: okazaki_bgzf::Reader::new(BufReader::new(&mut file)),
                    count: 0,
                };
                let header = Reader::from_decompressed(&mut counting).read_header()?;
                let header_bytes = counting.count;
                let dicts = BcfDicts::new(&header)?;
                file.seek(SeekFrom::Start(0))?;
                return Ok(Self {
                    header,
                    dicts,
                    source: Source::BgzfFile { file, header_bytes },
                    batch_bytes: DEFAULT_BATCH_BYTES,
                    require_eof_block: false,
                    eof_status: EofBlockStatus::default(),
                    max_seam_bytes: MAX_SEAM_BYTES,
                });
            }
            let mut reader = BufReader::with_capacity(256 * 1024, file);
            let header = Reader::from_decompressed(&mut reader).read_header()?;
            let dicts = BcfDicts::new(&header)?;
            return Ok(Self {
                header,
                dicts,
                source: Source::Plain(Box::new(reader)),
                batch_bytes: DEFAULT_BATCH_BYTES,
                require_eof_block: false,
                eof_status: EofBlockStatus::default(),
                max_seam_bytes: MAX_SEAM_BYTES,
            });
        }

        // Non-seekable path (e.g. FIFO / pipe).
        Self::from_reader_with_magic(magic, file, is_bgzf)
    }

    /// Creates a parallel BCF reader over any stream, detecting BGZF vs uncompressed BCF from its
    /// first bytes and parsing its header.
    ///
    /// # Errors
    ///
    /// Returns an error if reading or parsing the BCF header fails.
    pub fn from_reader<R: Read + Send + 'static>(mut reader: R) -> io::Result<Self> {
        let mut magic = Vec::with_capacity(MAGIC_LEN);
        (&mut reader)
            .take(MAGIC_LEN as u64)
            .read_to_end(&mut magic)?;
        let is_bgzf = okazaki_bgzf::is_bgzf(&magic);
        Self::from_reader_with_magic(magic, reader, is_bgzf)
    }

    fn from_reader_with_magic<R: Read + Send + 'static>(
        magic: Vec<u8>,
        reader: R,
        is_bgzf: bool,
    ) -> io::Result<Self> {
        if is_bgzf {
            let mut rec = RecordingReader {
                inner: Cursor::new(magic).chain(reader),
                recorded: Vec::new(),
            };
            let mut counting = CountingReader {
                inner: okazaki_bgzf::Reader::new(&mut rec),
                count: 0,
            };
            let header = Reader::from_decompressed(&mut counting).read_header()?;
            let header_bytes = counting.count;
            let dicts = BcfDicts::new(&header)?;
            let chained = Cursor::new(rec.recorded).chain(rec.inner);
            Ok(Self {
                header,
                dicts,
                source: Source::BgzfStream {
                    reader: Box::new(chained),
                    header_bytes,
                },
                batch_bytes: DEFAULT_BATCH_BYTES,
                require_eof_block: false,
                eof_status: EofBlockStatus::default(),
                max_seam_bytes: MAX_SEAM_BYTES,
            })
        } else {
            let mut buf_reader =
                BufReader::with_capacity(256 * 1024, Cursor::new(magic).chain(reader));
            let header = Reader::from_decompressed(&mut buf_reader).read_header()?;
            let dicts = BcfDicts::new(&header)?;
            Ok(Self {
                header,
                dicts,
                source: Source::Plain(Box::new(buf_reader)),
                batch_bytes: DEFAULT_BATCH_BYTES,
                require_eof_block: false,
                eof_status: EofBlockStatus::default(),
                max_seam_bytes: MAX_SEAM_BYTES,
            })
        }
    }

    /// Returns the parsed VCF/BCF [`Header`].
    pub fn header(&self) -> &Header {
        &self.header
    }

    /// Returns the [`BcfDicts`] built from the header.
    pub fn dicts(&self) -> &BcfDicts {
        &self.dicts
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

    /// Processes all remaining BCF records in parallel batches on a newly created Rayon pool sized
    /// to available parallelism.
    ///
    /// Batches may be delivered to `f` in any order; records within each batch are in stream order,
    /// and the batch `sequence` gives the order of the batches.
    ///
    /// # Errors
    ///
    /// Returns the error of the earliest failing batch in stream order (from BCF record validation
    /// or `f`), or else the first error from reading or BGZF decompression. Batches before a
    /// failing one are still processed, so the error returned does not depend on thread timing.
    pub fn par_for_each_batch<F>(self, f: F) -> io::Result<()>
    where
        F: Fn(&BcfBatch) -> io::Result<()> + Sync,
    {
        let pool = default_pool()?;
        self.par_for_each_batch_on_pool(&pool, f)
    }

    /// Processes all remaining BCF records in parallel batches on `pool`.
    ///
    /// Batches may be delivered to `f` in any order; records within each batch are in stream order,
    /// and the batch `sequence` gives the order of the batches.
    /// Stops reading after the first error from I/O, validation, or `f`.
    ///
    /// # Errors
    ///
    /// Returns the error of the earliest failing batch in stream order (from BCF record validation
    /// or `f`), or else the first error from reading or BGZF decompression. Batches before a
    /// failing one are still processed, so the error returned does not depend on thread timing.
    pub fn par_for_each_batch_on_pool<F>(self, pool: &rayon::ThreadPool, f: F) -> io::Result<()>
    where
        F: Fn(&BcfBatch) -> io::Result<()> + Sync,
    {
        let target = self.batch_bytes.max(64 * 1024);
        let workers = pool.current_num_threads().max(1);
        let worker_nz = NonZeroUsize::new(workers).unwrap_or(NonZeroUsize::MIN);
        let inflight = (workers * 2).max(2);
        // Preallocate at most 64 MiB per batch; batches grow on demand if a larger target is set.
        let batch_cap = target.min(64 << 20).saturating_add(64 << 10);
        let (recycle_tx, recycle_rx) = crossbeam_channel::bounded::<BcfBatch>(inflight);
        for _ in 0..inflight {
            let _ = recycle_tx.send(BcfBatch::with_capacity(batch_cap, 256));
        }

        let aborted = AtomicBool::new(false);
        let errors = EarliestError::new();
        let on_pool = pool.current_thread_index().is_some();
        let require_eof = self.require_eof_block;
        let eof_status = self.eof_status;
        let expected_samples = self.dicts.samples();
        let max_seam_bytes = self.max_seam_bytes;

        let record_err = |e: io::Error| {
            aborted.store(true, Ordering::Relaxed);
            errors.record(AFTER_LAST_BATCH, e);
        };

        pool.in_place_scope(|s| {
            let mut framer = RecordFramer {
                carry: Vec::new(),
                target,
                max_seam_bytes,
                current: recv_batch(&recycle_rx, pool, on_pool, &aborted),
            };

            let mut next_sequence = 0u64;
            let mut dispatch = |mut batch: BcfBatch| {
                if aborted.load(Ordering::Relaxed) || batch.is_empty() {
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
                    let guard = RecycleGuard {
                        batch: Some(batch),
                        tx,
                        aborted: ab_ref,
                    };
                    let b = guard.batch.as_ref().unwrap();
                    if !err_ref.must_run(b.sequence) {
                        return;
                    }
                    let res = b.validate(expected_samples).and_then(|()| f_ref(b));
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
                        Ok(mut batch_reader) => feed_bgzf_batches(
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
                    Ok(mut batch_reader) => feed_bgzf_batches(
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
                    if let Err(e) = framer.finish(&mut dispatch) {
                        record_err(e);
                    }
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
fn feed_bgzf_batches<R: Read + Send + 'static>(
    batch_reader: &mut okazaki_bgzf::BatchReader<R>,
    mut header_skip: u64,
    framer: &mut RecordFramer,
    recycle_rx: &crossbeam_channel::Receiver<BcfBatch>,
    pool: &rayon::ThreadPool,
    on_pool: bool,
    aborted: &AtomicBool,
    dispatch: &mut impl FnMut(BcfBatch),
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
    if header_skip > 0 && !aborted.load(Ordering::Relaxed) {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "unexpected EOF inside BCF header",
        ));
    }
    Ok(())
}

/// Frames complete BCF records across arbitrary decompressed byte chunk boundaries.
struct RecordFramer {
    carry: Vec<u8>,
    target: usize,
    max_seam_bytes: usize,
    current: Option<BcfBatch>,
}

impl RecordFramer {
    fn check_seam_len(&self, next_len: usize) -> io::Result<()> {
        if next_len > self.max_seam_bytes {
            return Err(invalid(format!(
                "BCF record exceeds maximum seam size ({} bytes)",
                self.max_seam_bytes
            )));
        }
        Ok(())
    }

    fn push_bytes(
        &mut self,
        src: &[u8],
        recycle_rx: &crossbeam_channel::Receiver<BcfBatch>,
        pool: &rayon::ThreadPool,
        on_pool: bool,
        aborted: &AtomicBool,
        dispatch: &mut impl FnMut(BcfBatch),
    ) -> io::Result<()> {
        let mut pos = 0usize;

        if !self.carry.is_empty() {
            if self.carry.len() < 8 {
                let need = (8 - self.carry.len()).min(src.len());
                self.check_seam_len(self.carry.len().saturating_add(need))?;
                self.carry.extend_from_slice(&src[..need]);
                pos = need;
                if self.carry.len() < 8 {
                    return Ok(());
                }
            }
            let (l_shared, l_indiv, total) = parse_record_lengths(&self.carry[..8])?;
            let need = total.saturating_sub(self.carry.len());
            let take = need.min(src.len() - pos);
            self.check_seam_len(self.carry.len().saturating_add(take))?;
            self.carry.extend_from_slice(&src[pos..pos + take]);
            pos += take;
            if self.carry.len() < total {
                return Ok(());
            }
            let carry = std::mem::take(&mut self.carry);
            let shared = &carry[8..8 + l_shared];
            let indiv = &carry[8 + l_shared..8 + l_shared + l_indiv];
            self.append_record(shared, indiv, recycle_rx, pool, on_pool, aborted, dispatch);
            self.carry = carry;
            self.carry.clear();
        }

        while pos + 8 <= src.len() {
            if aborted.load(Ordering::Relaxed) {
                return Ok(());
            }
            let (l_shared, _l_indiv, total) = parse_record_lengths(&src[pos..pos + 8])?;
            if total > src.len() - pos {
                break;
            }
            let shared = &src[pos + 8..pos + 8 + l_shared];
            let indiv = &src[pos + 8 + l_shared..pos + total];
            pos += total;
            self.append_record(shared, indiv, recycle_rx, pool, on_pool, aborted, dispatch);
        }

        if pos < src.len() {
            let tail = &src[pos..];
            self.check_seam_len(self.carry.len().saturating_add(tail.len()))?;
            self.carry.extend_from_slice(tail);
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn append_record(
        &mut self,
        shared: &[u8],
        indiv: &[u8],
        recycle_rx: &crossbeam_channel::Receiver<BcfBatch>,
        pool: &rayon::ThreadPool,
        on_pool: bool,
        aborted: &AtomicBool,
        dispatch: &mut impl FnMut(BcfBatch),
    ) {
        let Some(batch) = self.current.as_mut() else {
            return;
        };
        batch.push_raw(shared, indiv);
        if batch.raw_bytes_len() >= self.target
            && let Some(full) = self.current.take()
        {
            dispatch(full);
            self.current = recv_batch(recycle_rx, pool, on_pool, aborted);
        }
    }

    fn finish(mut self, dispatch: &mut impl FnMut(BcfBatch)) -> io::Result<()> {
        if !self.carry.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated BCF record at end of stream",
            ));
        }
        if let Some(batch) = self.current.take()
            && !batch.is_empty()
        {
            dispatch(batch);
        }
        Ok(())
    }
}

fn parse_record_lengths(header: &[u8]) -> io::Result<(usize, usize, usize)> {
    let l_shared = u32::from_le_bytes([header[0], header[1], header[2], header[3]]) as usize;
    let l_indiv = u32::from_le_bytes([header[4], header[5], header[6], header[7]]) as usize;
    let total = 8usize
        .checked_add(l_shared)
        .and_then(|n| n.checked_add(l_indiv))
        .ok_or_else(|| invalid("BCF record length overflow"))?;
    Ok((l_shared, l_indiv, total))
}

struct RecycleGuard<'a> {
    batch: Option<BcfBatch>,
    tx: crossbeam_channel::Sender<BcfBatch>,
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
    rx: &crossbeam_channel::Receiver<BcfBatch>,
    pool: &rayon::ThreadPool,
    on_pool: bool,
    aborted: &AtomicBool,
) -> Option<BcfBatch> {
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

pub(crate) fn default_pool() -> io::Result<rayon::ThreadPool> {
    let threads = std::thread::available_parallelism().map_or(1, NonZeroUsize::get);
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(io::Error::other)
}

#[cfg(test)]
mod tests {
    use std::sync::atomic::AtomicUsize;

    use super::*;
    use crate::bcf::Writer as BcfWriter;
    use crate::record::Record;

    fn sample_bcf_bytes(n_records: usize) -> Vec<u8> {
        let header = Header::parse(
            b"##fileformat=VCFv4.3\n\
              ##contig=<ID=chr1,length=100000>\n\
              #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        )
        .unwrap();
        let mut writer = BcfWriter::from_uncompressed(Vec::new());
        writer.write_header(&header).unwrap();
        for i in 1..=n_records {
            let rec = Record::parse(&format!("chr1\t{i}\tv{i}\tA\tG\t.\tPASS\t.")).unwrap();
            writer.write_record(&rec).unwrap();
        }
        writer.into_inner()
    }

    #[test]
    fn batch_bytes_usize_max_does_not_overflow_capacity() {
        let bcf = sample_bcf_bytes(20);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let mut reader = ParallelReader::from_reader(Cursor::new(bcf)).unwrap();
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
    fn corrupt_record_length_is_bounded_by_max_seam_bytes() {
        let mut bcf = sample_bcf_bytes(200);
        // Inflate the first record's l_shared far beyond the remaining stream while keeping
        // enough payload bytes to exceed a small seam cap.
        let l_text = u32::from_le_bytes(bcf[5..9].try_into().unwrap()) as usize;
        let rec_start = 9 + l_text;
        bcf[rec_start..rec_start + 4].copy_from_slice(&(1u32 << 28).to_le_bytes());

        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let mut reader = ParallelReader::from_reader(Cursor::new(bcf)).unwrap();
        reader.set_max_seam_bytes(1024);
        let err = reader
            .par_for_each_batch_on_pool(&pool, |_| Ok(()))
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("maximum seam size"), "{err}");
    }
}
