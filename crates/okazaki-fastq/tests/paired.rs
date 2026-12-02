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
