//! Paired-end reading checked against reading each file on its own.

use std::io::Write;
use std::path::PathBuf;
use std::sync::{Arc, Mutex};

use okazaki_fastq::{PairedReader, Reader, Record};

fn pool(n: usize) -> Arc<rayon::ThreadPool> {
    Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap(),
    )
}

/// R1 and R2 texts with `n` pairs; R2 reads are shorter, so batch boundaries differ.
fn pair_texts(n: usize, suffixes: bool) -> (Vec<u8>, Vec<u8>) {
    let (mut r1, mut r2) = (Vec::new(), Vec::new());
    for i in 0..n {
        let (s1, s2) = if suffixes { ("/1", "/2") } else { ("", "") };
        let l1 = 100 + i % 51;
        let l2 = 30 + (i * 7) % 90;
        let seq = |l: usize| -> Vec<u8> { (0..l).map(|k| b"ACGT"[(k + i) % 4]).collect() };
        writeln!(r1, "@read{i}{s1} x").unwrap();
        r1.extend_from_slice(&seq(l1));
        r1.extend_from_slice(b"\n+\n");
        r1.extend(std::iter::repeat_n(b'I', l1));
        r1.push(b'\n');
        writeln!(r2, "@read{i}{s2}").unwrap();
        r2.extend_from_slice(&seq(l2));
        r2.extend_from_slice(b"\n+\n");
        r2.extend(std::iter::repeat_n(b'5', l2));
        r2.push(b'\n');
    }
    (r1, r2)
}

fn gzip(data: &[u8], level: u32) -> Vec<u8> {
    let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(level));
    e.write_all(data).unwrap();
    e.finish().unwrap()
}

fn tmp(name: &str, bytes: &[u8]) -> PathBuf {
    let p = std::env::temp_dir().join(format!("okazaki_paired_{}_{name}", std::process::id()));
    std::fs::write(&p, bytes).unwrap();
    p
}

fn ids(text: &[u8]) -> Vec<Vec<u8>> {
    let mut r = Reader::new(text);
    let mut rec = Record::default();
    let mut out = Vec::new();
    while r.read_record(&mut rec).unwrap() {
        out.push(rec.as_ref().head().to_vec());
    }
    out
}

/// Collects pairs as `(R1 head, R2 head)` and sorts them by R1 position.
fn collect(r1: &PathBuf, r2: &PathBuf, threads: usize) -> std::io::Result<Vec<(Vec<u8>, Vec<u8>)>> {
    let out = Mutex::new(Vec::new());
    PairedReader::from_paths(r1, r2)?.par_for_each_batch_on_pool(&pool(threads), |batch| {
        let mut local: Vec<_> = batch
            .iter()
            .map(|(a, b)| (a.head().to_vec(), b.head().to_vec()))
            .collect();
        assert_eq!(local.len(), batch.len());
        out.lock().unwrap().append(&mut local);
        Ok(())
    })?;
    let mut v = out.into_inner().unwrap();
    v.sort_by_key(|(a, _)| {
        let digits: String = a[4..]
            .iter()
            .take_while(|c| c.is_ascii_digit())
            .map(|&c| c as char)
            .collect();
        digits.parse::<usize>().unwrap()
    });
    Ok(v)
}

#[test]
fn pairs_match_for_plain_and_gzip_with_any_pool_size() {
    for suffixes in [false, true] {
        let (t1, t2) = pair_texts(60_000, suffixes);
        let expected: Vec<_> = ids(&t1).into_iter().zip(ids(&t2)).collect();
        let plain = (tmp("p1.fq", &t1), tmp("p2.fq", &t2));
        let gz = (
            tmp("g1.fq.gz", &gzip(&t1, 6)),
            tmp("g2.fq.gz", &gzip(&t2, 1)),
        );
        for (a, b) in [&plain, &gz] {
            for threads in [1, 2, 4, 8] {
                assert_eq!(
                    collect(a, b, threads).unwrap(),
                    expected,
                    "{threads} threads"
                );
            }
        }
        for p in [plain.0, plain.1, gz.0, gz.1] {
            let _ = std::fs::remove_file(p);
        }
    }
}

#[test]
fn unequal_record_counts_are_an_error() {
    let (t1, t2) = pair_texts(5_000, false);
    let short = ids(&t2).len() - 1;
    let mut cut = Vec::new();
    let mut r = Reader::new(&t2[..]);
    let mut rec = Record::default();
    for _ in 0..short {
        r.read_record(&mut rec).unwrap();
        let x = rec.as_ref();
        cut.extend_from_slice(b"@");
        cut.extend_from_slice(x.head());
        cut.extend_from_slice(b"\n");
        cut.extend_from_slice(x.sequence());
        cut.extend_from_slice(b"\n+\n");
        cut.extend_from_slice(x.quality_scores());
        cut.extend_from_slice(b"\n");
    }
    let (a, b) = (tmp("u1.fq", &t1), tmp("u2.fq", &cut));
    let err = collect(&a, &b, 4).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
    let _ = std::fs::remove_file(a);
    let _ = std::fs::remove_file(b);
}

#[test]
fn mismatched_names_are_an_error_unless_unchecked() {
    let (t1, mut t2) = pair_texts(3_000, false);
    let at = t2.windows(10).position(|w| w == b"@read1500\n").unwrap();
    t2[at + 5] = b'9';
    let (a, b) = (tmp("n1.fq", &t1), tmp("n2.fq", &t2));
    let err = collect(&a, &b, 4).unwrap_err();
    assert!(err.to_string().contains("different names"), "{err}");
    let pairs = std::sync::atomic::AtomicUsize::new(0);
    PairedReader::from_paths(&a, &b)
        .unwrap()
        .check_names(false)
        .par_for_each_batch_on_pool(&pool(4), |batch| {
            pairs.fetch_add(batch.len(), std::sync::atomic::Ordering::Relaxed);
            Ok(())
        })
        .unwrap();
    assert_eq!(pairs.into_inner(), 3_000);
    let _ = std::fs::remove_file(a);
    let _ = std::fs::remove_file(b);
}

#[test]
fn bounded_in_flight_batches_apply_backpressure() {
    use std::io::Read;
    use std::sync::Condvar;
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
    use std::time::Duration;

    use okazaki_fastq::ParallelReader;

    /// Repeats a single valid FASTQ record up to `total` bytes, counting bytes read.
    struct RepeatingFastq {
        rec: Vec<u8>,
        pos: usize,
        total: usize,
        bytes_read: Arc<AtomicUsize>,
    }

    impl Read for RepeatingFastq {
        fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
            let rem = self.total.saturating_sub(self.pos);
            if rem == 0 {
                return Ok(0);
            }
            let n = buf.len().min(rem);
            let mut written = 0;
            while written < n {
                let off = (self.pos + written) % self.rec.len();
                let k = (n - written).min(self.rec.len() - off);
                buf[written..written + k].copy_from_slice(&self.rec[off..off + k]);
                written += k;
            }
            self.pos += n;
            self.bytes_read.fetch_add(n, Ordering::Relaxed);
            Ok(n)
        }
    }

    // 1024-byte record * 32_768 = 32 MiB (~32 batches).
    let mut rec = Vec::with_capacity(1024);
    rec.extend_from_slice(b"@r00000\n");
    rec.extend(std::iter::repeat_n(b'A', 506));
    rec.extend_from_slice(b"\n+\n");
    rec.extend(std::iter::repeat_n(b'I', 506));
    rec.push(b'\n');
    assert_eq!(rec.len(), 1024);
    let num_recs = 32_768usize;
    let total = num_recs * rec.len();

    let bytes_r1 = Arc::new(AtomicUsize::new(0));
    let bytes_r2 = Arc::new(AtomicUsize::new(0));
    let r1 = ParallelReader::from_reader(RepeatingFastq {
        rec: rec.clone(),
        pos: 0,
        total,
        bytes_read: Arc::clone(&bytes_r1),
    })
    .unwrap();
    let r2 = ParallelReader::from_reader(RepeatingFastq {
        rec,
        pos: 0,
        total,
        bytes_read: Arc::clone(&bytes_r2),
    })
    .unwrap();

    let gate = Arc::new((Mutex::new(false), Condvar::new()));
    let entered = Arc::new(AtomicBool::new(false));
    let gate_release = Arc::clone(&gate);
    let entered_check = Arc::clone(&entered);
    let bytes_check = Arc::clone(&bytes_r1);

    let releaser = std::thread::spawn(move || {
        while !entered_check.load(Ordering::Acquire) {
            std::thread::sleep(Duration::from_millis(5));
        }
        std::thread::sleep(Duration::from_millis(80));
        let read_while_blocked = bytes_check.load(Ordering::Relaxed);
        let (lock, cvar) = &*gate_release;
        *lock.lock().unwrap() = true;
        cvar.notify_all();
        read_while_blocked
    });

    let pairs = AtomicUsize::new(0);
    PairedReader::new(r1, r2)
        .par_for_each_batch_on_pool(&pool(2), |batch| {
            entered.store(true, Ordering::Release);
            let (lock, cvar) = &*gate;
            let mut open = lock.lock().unwrap();
            while !*open {
                open = cvar.wait(open).unwrap();
            }
            drop(open);
            pairs.fetch_add(batch.len(), Ordering::Relaxed);
            Ok(())
        })
        .unwrap();

    let read_while_blocked = releaser.join().unwrap();
    assert_eq!(pairs.into_inner(), num_recs);
    assert!(
        read_while_blocked < total,
        "coordinator read all {read_while_blocked} / {total} bytes while workers were blocked"
    );
}

#[test]
fn on_pool_paired_reading_completes_beyond_in_flight_limit() {
    use std::sync::atomic::{AtomicUsize, Ordering};

    let (t1, t2) = pair_texts(40_000, true);
    let (a, b) = (tmp("onpool1.fq", &t1), tmp("onpool2.fq", &t2));
    for threads in [1, 2] {
        let p = pool(threads);
        let pairs = AtomicUsize::new(0);
        p.install(|| {
            PairedReader::from_paths(&a, &b)
                .unwrap()
                .par_for_each_batch_on_pool(&p, |batch| {
                    pairs.fetch_add(batch.len(), Ordering::Relaxed);
                    Ok(())
                })
        })
        .unwrap();
        assert_eq!(pairs.into_inner(), 40_000, "{threads} threads");
    }
    let _ = std::fs::remove_file(a);
    let _ = std::fs::remove_file(b);
}

#[test]
fn r1_error_returns_promptly_without_consuming_r2() {
    use std::io::Read;

    use okazaki_fastq::ParallelReader;

    struct FailAfterMagic {
        prefix: Vec<u8>,
        pos: usize,
    }

    impl Read for FailAfterMagic {
        fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
            if self.pos < self.prefix.len() {
                let n = buf.len().min(self.prefix.len() - self.pos);
                buf[..n].copy_from_slice(&self.prefix[self.pos..self.pos + n]);
                self.pos += n;
                return Ok(n);
            }
            Err(std::io::Error::new(
                std::io::ErrorKind::BrokenPipe,
                "r1 failed",
            ))
        }
    }

    // A 70-byte incomplete header satisfies the magic probe without completing a record, so the
    // scanner immediately hits the inner BrokenPipe error.
    let mut prefix = vec![b'a'; 70];
    prefix[0] = b'@';
    let r1 = ParallelReader::from_reader(FailAfterMagic { prefix, pos: 0 }).unwrap();
    let r2_data = b"@r1\nACGT\n+\nIIII\n".repeat(10);
    let r2 = ParallelReader::from_reader(std::io::Cursor::new(r2_data)).unwrap();
    let err = PairedReader::new(r1, r2)
        .par_for_each_batch_on_pool(&pool(2), |_| Ok(()))
        .unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::BrokenPipe);
}

#[test]
fn pairs_match_for_bgzf_across_small_and_large_pools() {
    fn bgzf(data: &[u8]) -> Vec<u8> {
        let mut w =
            okazaki_bgzf::Writer::with_level(Vec::new(), okazaki_bgzf::CompressionLevel::FAST);
        w.write_all(data).unwrap();
        w.finish().unwrap()
    }

    let (t1, t2) = pair_texts(20_000, true);
    let expected: Vec<_> = ids(&t1).into_iter().zip(ids(&t2)).collect();
    let (a, b) = (
        tmp("bgz1.fq.bgz", &bgzf(&t1)),
        tmp("bgz2.fq.bgz", &bgzf(&t2)),
    );

    // Exercises both streaming BGZF (< 4 threads) and parallel pool BGZF (>= 4 threads).
    for threads in [1, 2, 4, 8] {
        assert_eq!(
            collect(&a, &b, threads).unwrap(),
            expected,
            "bgzf {threads} threads"
        );
    }

    // Nested call from inside the pool on parallel BGZF (>= 4 threads) must not deadlock.
    let p = pool(4);
    let count = std::sync::atomic::AtomicUsize::new(0);
    p.install(|| {
        PairedReader::from_paths(&a, &b)
            .unwrap()
            .par_for_each_batch_on_pool(&p, |batch| {
                count.fetch_add(batch.len(), std::sync::atomic::Ordering::Relaxed);
                Ok(())
            })
    })
    .unwrap();
    assert_eq!(count.into_inner(), 20_000);

    let _ = std::fs::remove_file(a);
    let _ = std::fs::remove_file(b);
}

/// Pairs of BGZF files without the end-of-file marker are read and reported by default, and are
/// an `UnexpectedEof` error with `set_require_eof_block(true)`; the quality-line setting reads
/// back for both files.
#[test]
fn paired_reader_reports_or_requires_the_bgzf_eof_block() {
    let bgzf_cut = |data: &[u8]| {
        let mut w = okazaki_bgzf::Writer::new(Vec::new());
        w.write_all(data).unwrap();
        let full = w.finish().unwrap();
        full[..full.len() - okazaki_bgzf::EOF_BLOCK.len()].to_vec()
    };
    let (t1, t2) = pair_texts(500, true);
    let (a, b) = (
        tmp("cut1.fq.bgz", &bgzf_cut(&t1)),
        tmp("cut2.fq.bgz", &bgzf_cut(&t2)),
    );
    let read_all = |reader: &PairedReader| -> std::io::Result<usize> {
        let mut pairs = reader.pairs()?;
        let (mut r1, mut r2) = (Record::default(), Record::default());
        let mut n = 0;
        while pairs.read_pair(&mut r1, &mut r2)? {
            n += 1;
        }
        Ok(n)
    };

    let reader = PairedReader::from_paths(&a, &b).unwrap();
    assert!(reader.scan_quality_lines());
    assert_eq!(read_all(&reader).unwrap(), 500);
    assert!(reader.eof_block_missing());

    let reader = PairedReader::from_paths(&a, &b)
        .unwrap()
        .set_require_eof_block(true)
        .set_scan_quality_lines(false);
    assert!(!reader.scan_quality_lines());
    let err = read_all(&reader).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::UnexpectedEof, "{err}");
    let err = reader
        .par_for_each_batch_on_pool(&pool(2), |_| Ok(()))
        .unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::UnexpectedEof, "{err}");
    std::fs::remove_file(a).unwrap();
    std::fs::remove_file(b).unwrap();
}
