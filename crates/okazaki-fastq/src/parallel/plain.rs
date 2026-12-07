//! Positioned-read parallel parsing of uncompressed plain `.fastq` files.
//!
//! Regular files of at least [`PLAIN_PARALLEL_MIN_BYTES`] on pools of at least two threads are
//! split into ~2 MiB byte ranges. Workers read their own ranges with positioned reads (`read_at`
//! on Unix, `seek_read` on Windows) into worker-local buffers, synchronize to the first confirmed
//! record boundary via [`FastqSyncScanner`] (range 0 starts at byte 0), parse complete records in
//! place and invoke `f` while the buffer is cache-hot. Leading and trailing partial records
//! between consecutive ranges are stitched and verified on the pool with [`parse_seam`].

use std::fs::File;
use std::io;
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};

use rayon::prelude::*;

use super::gzip::{SYNC_HEAD_PREVIEW, SeamJob, drain_carry_prefix};
use super::{BatchBacking, BorrowedSlice, ParallelReader, ZeroCopyBatch};
use crate::record::FastqSpan;
use crate::scan::{FastqSyncScanner, scan_fastq_chunk};

/// Minimum uncompressed file size to use positioned parallel reading (4 MiB).
#[cfg(any(unix, windows))]
const PLAIN_PARALLEL_MIN_BYTES: u64 = 4 << 20;

/// Byte span of each positioned read range (2 MiB).
#[cfg(any(unix, windows))]
const PLAIN_RANGE_BYTES: usize = 2 << 20;

#[cfg(any(unix, windows))]
struct RangeSeam {
    aligned: bool,
    lead_in: Vec<u8>,
    carry: Vec<u8>,
    sync_head: Vec<u8>,
}

#[cfg(any(unix, windows))]
impl RangeSeam {
    fn empty() -> Self {
        Self {
            aligned: true,
            lead_in: Vec::new(),
            carry: Vec::new(),
            sync_head: Vec::new(),
        }
    }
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

#[cfg(any(unix, windows))]
#[inline]
fn record_err(aborted: &AtomicBool, first_err: &Mutex<Option<io::Error>>, e: io::Error) {
    aborted.store(true, Ordering::Release);
    let mut slot = first_err
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    if slot.is_none() {
        *slot = Some(e);
    }
}

#[cfg(any(unix, windows))]
fn process_range<F>(
    file: &File,
    range_idx: usize,
    start: u64,
    len: usize,
    buf: &mut Vec<u8>,
    spans: &mut Vec<FastqSpan>,
    f: &F,
) -> io::Result<RangeSeam>
where
    F: Fn(&ZeroCopyBatch) -> io::Result<()> + Sync,
{
    if buf.len() < len {
        buf.resize(len, 0);
    }
    let slice = &mut buf[..len];
    read_exact_at_file(file, start, slice)?;
    let data: &[u8] = &buf[..len];

    let (aligned, off, lead_in) = if range_idx == 0 {
        (true, 0usize, Vec::new())
    } else if let Some(sync_off) = FastqSyncScanner::default().scan(data) {
        (true, sync_off, data[..sync_off].to_vec())
    } else {
        return Ok(RangeSeam {
            aligned: false,
            lead_in: data.to_vec(),
            carry: Vec::new(),
            sync_head: Vec::new(),
        });
    };

    let sub = &data[off..];
    let sync_head = if range_idx == 0 {
        Vec::new()
    } else {
        sub[..sub.len().min(SYNC_HEAD_PREVIEW)].to_vec()
    };

    spans.clear();
    let consumed = scan_fastq_chunk(sub, spans, false).map_err(|e| e.at(None))?;
    let carry = sub[consumed..].to_vec();

    if !spans.is_empty() {
        // SAFETY: `batch` lives only on this stack frame, is passed by shared reference to the
        // synchronous callback `f`, and is dropped before `buf` is reused or dropped.
        let backing = Some(BatchBacking::BorrowedSlice(unsafe {
            BorrowedSlice::from_slice(&sub[..consumed])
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
        res?;
    }

    Ok(RangeSeam {
        aligned,
        lead_in,
        carry,
        sync_head,
    })
}

/// Runs positioned-read parallel FASTQ parsing over `path` using `range_bytes`-sized chunks.
#[cfg(any(unix, windows))]
pub(super) fn par_for_each_plain_positioned<F>(
    path: &Path,
    file: File,
    file_len: u64,
    range_bytes: usize,
    pool: &Arc<rayon::ThreadPool>,
    f: &F,
) -> io::Result<()>
where
    F: Fn(&ZeroCopyBatch) -> io::Result<()> + Sync,
{
    if file_len == 0 {
        return Ok(());
    }
    let range_u64 = range_bytes.max(1) as u64;
    let num_ranges = usize::try_from(file_len.div_ceil(range_u64))
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "FASTQ file too large"))?;
    let workers = pool.current_num_threads().max(1);
    let window_size = (workers * 4).max(8);

    #[cfg(unix)]
    let shared_file = Arc::new(file);
    #[cfg(windows)]
    let _ = file;

    let aborted = AtomicBool::new(false);
    let first_err: Mutex<Option<io::Error>> = Mutex::new(None);
    let mut prev_carry: Vec<u8> = Vec::new();

    let mut win_start = 0usize;
    while win_start < num_ranges && !aborted.load(Ordering::Acquire) {
        let win_end = (win_start + window_size).min(num_ranges);
        let is_last_window = win_end == num_ranges;

        let window_seams: Vec<RangeSeam> = pool.install(|| {
            (win_start..win_end)
                .into_par_iter()
                .map_init(
                    || {
                        #[cfg(unix)]
                        let handle: io::Result<Arc<File>> = Ok(Arc::clone(&shared_file));
                        #[cfg(windows)]
                        let handle: io::Result<File> = File::open(path);
                        (
                            handle,
                            Vec::<u8>::with_capacity(range_bytes),
                            Vec::<FastqSpan>::with_capacity(2048),
                        )
                    },
                    |(handle, buf, spans), range_idx| {
                        if aborted.load(Ordering::Acquire) {
                            return RangeSeam::empty();
                        }
                        let file_ref = match handle.as_ref() {
                            Ok(f) => f,
                            Err(e) => {
                                record_err(
                                    &aborted,
                                    &first_err,
                                    io::Error::new(e.kind(), e.to_string()),
                                );
                                return RangeSeam::empty();
                            },
                        };
                        let start = range_idx as u64 * range_u64;
                        let end = (start + range_u64).min(file_len);
                        let len = (end - start) as usize;
                        match process_range(file_ref, range_idx, start, len, buf, spans, f) {
                            Ok(seam) => seam,
                            Err(e) => {
                                record_err(&aborted, &first_err, e);
                                RangeSeam::empty()
                            },
                        }
                    },
                )
                .collect()
        });

        if aborted.load(Ordering::Acquire) {
            break;
        }

        // Stitch `tail_{i-1} + lead_in_i` in exact file order and verify/dispatch seams on `pool`.
        let mut seam_batches: Vec<SeamJob> =
            Vec::with_capacity(window_seams.len() + usize::from(is_last_window));
        let drain_threshold = range_bytes.max(1);
        for seam in window_seams {
            let mut combined = std::mem::take(&mut prev_carry);
            combined.extend_from_slice(&seam.lead_in);
            if seam.aligned {
                if !combined.is_empty() {
                    seam_batches.push(SeamJob::Raw {
                        buf: combined,
                        is_eof: false,
                        next_head: seam.sync_head,
                    });
                }
                prev_carry = seam.carry;
            } else {
                combined.extend_from_slice(&seam.carry);
                prev_carry = combined;
                if let Err(e) =
                    drain_carry_prefix(&mut prev_carry, &mut seam_batches, drain_threshold)
                {
                    record_err(&aborted, &first_err, e);
                    break;
                }
            }
        }
        if aborted.load(Ordering::Acquire) {
            break;
        }
        if is_last_window && !prev_carry.is_empty() {
            seam_batches.push(SeamJob::Raw {
                buf: std::mem::take(&mut prev_carry),
                is_eof: true,
                next_head: Vec::new(),
            });
        }

        if !seam_batches.is_empty() {
            pool.install(|| {
                seam_batches.into_par_iter().for_each(|job| {
                    if aborted.load(Ordering::Acquire) {
                        return;
                    }
                    if let Err(e) = job.run(f) {
                        record_err(&aborted, &first_err, e);
                    }
                });
            });
        }

        win_start = win_end;
    }

    #[cfg(unix)]
    let _ = path;

    if let Some(e) = first_err
        .into_inner()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
    {
        return Err(e);
    }
    Ok(())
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
        if let (true, Some(path)) = (self.regular && pool.current_num_threads() >= 2, &self.path) {
            let file = File::open(path)?;
            let file_len = file.metadata()?.len();
            if file_len >= PLAIN_PARALLEL_MIN_BYTES {
                return par_for_each_plain_positioned(
                    path,
                    file,
                    file_len,
                    PLAIN_RANGE_BYTES,
                    pool,
                    &f,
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

    fn make_pool(n: usize) -> Arc<rayon::ThreadPool> {
        Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(n)
                .build()
                .unwrap(),
        )
    }

    fn sequential_records(data: &[u8]) -> Vec<(Vec<u8>, Vec<u8>, Vec<u8>)> {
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

    #[test]
    fn positioned_plain_matches_sequential_across_tiny_ranges() {
        let mut text = Vec::new();
        for i in 0..1_200usize {
            let len = match i % 7 {
                0 => 0,
                1 => 1,
                2 => 37,
                3 => 150,
                4 => 311,
                5 => 12,
                _ => 83,
            };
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
        let expected = sequential_records(&text);

        let path =
            std::env::temp_dir().join(format!("okazaki-fq-plain-pos-{}.fq", std::process::id()));
        std::fs::write(&path, &text).unwrap();
        let pool = make_pool(4);

        for range_bytes in [32usize, 64, 127, 512, 4096, 32_768] {
            let collected = Mutex::new(Vec::new());
            let file = File::open(&path).unwrap();
            par_for_each_plain_positioned(
                &path,
                file,
                text.len() as u64,
                range_bytes,
                &pool,
                &|batch| {
                    let mut local: Vec<_> = batch
                        .iter()
                        .map(|r| {
                            (
                                r.head().to_vec(),
                                r.sequence().to_vec(),
                                r.quality_scores().to_vec(),
                            )
                        })
                        .collect();
                    collected.lock().unwrap().append(&mut local);
                    Ok(())
                },
            )
            .unwrap();
            let mut got = collected.into_inner().unwrap();
            got.sort();
            assert_eq!(got, expected, "range_bytes={range_bytes}");
        }

        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn positioned_plain_reports_parse_errors_and_early_stop() {
        let path =
            std::env::temp_dir().join(format!("okazaki-fq-plain-err-{}.fq", std::process::id()));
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

        let err = par_for_each_plain_positioned(
            &path,
            File::open(&path).unwrap(),
            bad.len() as u64,
            256,
            &pool,
            &|_| Ok(()),
        )
        .unwrap_err();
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

    #[test]
    fn positioned_plain_runs_for_files_above_threshold() {
        let path =
            std::env::temp_dir().join(format!("okazaki-fq-plain-large-{}.fq", std::process::id()));
        let rec = b"@r000000\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n";
        let count = (PLAIN_PARALLEL_MIN_BYTES as usize / rec.len()) + 500;
        let mut data = Vec::with_capacity(count * rec.len());
        for _ in 0..count {
            data.extend_from_slice(rec);
        }
        assert!(data.len() as u64 >= PLAIN_PARALLEL_MIN_BYTES);
        std::fs::write(&path, &data).unwrap();

        let pool = make_pool(2);
        let seen = AtomicUsize::new(0);
        ParallelReader::from_path(&path)
            .unwrap()
            .par_for_each_batch_on_pool(&pool, |batch| {
                seen.fetch_add(batch.len(), Ordering::Relaxed);
                Ok(())
            })
            .unwrap();
        assert_eq!(seen.into_inner(), count);

        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn positioned_plain_handles_multi_megabyte_records_across_unaligned_ranges() {
        let path = std::env::temp_dir().join(format!(
            "okazaki-fq-plain-longreads-{}.fq",
            std::process::id()
        ));
        // Six ~1.2 MiB records (~7.2 MiB total) span multiple 2 MiB ranges without syncing.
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
}
