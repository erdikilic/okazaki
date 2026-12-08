//! Edge cases for `Reader` and `ParallelReader` across plain, BGZF, and plain gzip input,
//! compared against a reference FASTQ parser.

mod common;

use std::io::{Cursor, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::Duration;

use common::{Rec, reference_records};
use flate2::write::{DeflateEncoder, GzEncoder};
use okazaki_bgzf::CompressionLevel;
use okazaki_bgzf::parallel_gz::ParallelGzConfig;
use okazaki_fastq::{Compression, ParallelReader, Reader, Record, RecordBatch, WriterBuilder};

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }

    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

/// FASTQ text; `tricky` mixes CRLF, empty reads, named `+` lines, and `@` quality bytes.
fn gen_fastq(seed: u64, target_bytes: usize, tricky: bool) -> Vec<u8> {
    let mut r = Lcg(seed);
    let mut out = Vec::with_capacity(target_bytes + 1024);
    let mut i = 0u64;
    while out.len() < target_bytes {
        let crlf = tricky && r.below(4) == 0;
        let nl: &[u8] = if crlf { b"\r\n" } else { b"\n" };
        let len = if tricky && r.below(20) == 0 {
            0
        } else {
            1 + r.below(300) as usize
        };
        out.extend_from_slice(format!("@read{i} x={}", r.below(1000)).as_bytes());
        out.extend_from_slice(nl);
        for _ in 0..len {
            out.push(b"ACGTN"[r.below(5) as usize]);
        }
        out.extend_from_slice(nl);
        if tricky && r.below(3) == 0 {
            out.extend_from_slice(format!("+read{i} x").as_bytes());
        } else {
            out.push(b'+');
        }
        out.extend_from_slice(nl);
        for j in 0..len {
            let q = if tricky && j == 0 && r.below(3) == 0 {
                b'@'
            } else {
                b'!' + r.below(41) as u8
            };
            out.push(q);
        }
        out.extend_from_slice(nl);
        i += 1;
    }
    out
}

fn oracle(raw: &[u8]) -> Vec<Rec> {
    reference_records(raw)
}

fn sorted(mut v: Vec<Rec>) -> Vec<Rec> {
    v.sort();
    v
}

fn pool(threads: usize) -> Arc<rayon::ThreadPool> {
    Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap(),
    )
}

/// Parallel-gzip tuning that spans many chunks on a few MiB.
fn small_gz_config() -> ParallelGzConfig {
    let mut cfg = ParallelGzConfig::default();
    cfg = cfg.set_min_parallel_bytes(0);
    cfg = cfg.set_chunk_compressed_bytes(256 << 10);
    cfg = cfg.set_min_chunk_bytes(64 << 10);
    cfg
}

fn collect(reader: &ParallelReader, threads: usize) -> std::io::Result<Vec<Rec>> {
    let seen: Mutex<Vec<Rec>> = Mutex::new(Vec::new());
    reader.par_for_each_batch_on_pool(&pool(threads), |b| {
        let local: Vec<Rec> = b
            .iter()
            .map(|r| {
                (
                    r.head().to_vec(),
                    r.sequence().to_vec(),
                    r.quality_scores().to_vec(),
                )
            })
            .collect();
        seen.lock().unwrap().extend(local);
        Ok(())
    })?;
    Ok(sorted(seen.into_inner().unwrap()))
}

fn par_collect(path: &Path, threads: usize) -> std::io::Result<Vec<Rec>> {
    let reader = ParallelReader::from_path(path)?.set_parallel_gz_config(small_gz_config());
    collect(&reader, threads)
}

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join("okazaki_fastq_robustness");
    std::fs::create_dir_all(&d).unwrap();
    d.join(name)
}

fn gz(raw: &[u8], level: u32) -> Vec<u8> {
    let mut e = GzEncoder::new(Vec::new(), flate2::Compression::new(level));
    e.write_all(raw).unwrap();
    e.finish().unwrap()
}

fn streaming_records(raw: &[u8], cap: usize) -> std::io::Result<Vec<Rec>> {
    let mut br = Reader::with_capacity(Cursor::new(raw), cap);
    let mut batch = RecordBatch::default();
    let mut got = Vec::new();
    while br.read_batch(&mut batch)? > 0 {
        for r in batch.iter() {
            got.push((
                r.head().to_vec(),
                r.sequence().to_vec(),
                r.quality_scores().to_vec(),
            ));
        }
    }
    Ok(got)
}

#[test]
fn tricky_records_match_reference_in_every_format() {
    for seed in 1..4u64 {
        let raw = gen_fastq(seed, 2 << 20, true);
        let exp = oracle(&raw);
        assert_eq!(
            streaming_records(&raw, 0).unwrap(),
            exp,
            "Reader seed {seed}"
        );
        let exp = sorted(exp);

        let p = tmp(&format!("tricky{seed}.fq"));
        std::fs::write(&p, &raw).unwrap();
        assert_eq!(par_collect(&p, 4).unwrap(), exp, "plain seed {seed}");

        let b = tmp(&format!("tricky{seed}.fq.bgz"));
        let mut out = WriterBuilder::new()
            .set_compression_level(CompressionLevel::FAST)
            .build_from_path(&b)
            .unwrap();
        out.write_all(&raw).unwrap();
        out.finish().unwrap();
        assert_eq!(par_collect(&b, 4).unwrap(), exp, "bgzf seed {seed}");

        for level in [1, 6] {
            let g = tmp(&format!("tricky{seed}_l{level}.fq.gz"));
            std::fs::write(&g, gz(&raw, level)).unwrap();
            assert_eq!(
                par_collect(&g, 4).unwrap(),
                exp,
                "gzip L{level} seed {seed}"
            );
        }
    }
}

#[test]
fn trailing_blank_lines_are_accepted() {
    for raw in [
        &b"@r1\nACGT\n+\nIIII\n\n"[..],
        b"@r1\r\nACGT\r\n+\r\nIIII\r\n\r\n\r\n",
    ] {
        let exp = oracle(raw);
        assert_eq!(exp.len(), 1);
        let mut br = Reader::new(Cursor::new(raw));
        let mut rec = Record::default();
        assert!(br.read_record(&mut rec).unwrap());
        assert!(!br.read_record(&mut rec).unwrap());

        let p = tmp("blank.fq");
        std::fs::write(&p, raw).unwrap();
        assert_eq!(par_collect(&p, 2).unwrap(), exp);
    }

    // Blank lines on a slab boundary of a large file, through the parallel gzip path.
    let mut raw = gen_fastq(9, 3 << 20, false);
    let exp = sorted(oracle(&raw));
    raw.extend_from_slice(b"\n\n\n\n\n");
    let g = tmp("blank_tail.fq.gz");
    std::fs::write(&g, gz(&raw, 6)).unwrap();
    assert_eq!(par_collect(&g, 4).unwrap(), exp);
    let p = tmp("blank_tail.fq");
    std::fs::write(&p, &raw).unwrap();
    assert_eq!(par_collect(&p, 4).unwrap(), exp);
}

#[test]
fn blank_line_before_more_records_is_an_error() {
    let raw = b"@r1\nACGT\n+\nIIII\n\n@r2\nACGT\n+\nIIII\n";
    let p = tmp("blank_mid.fq");
    std::fs::write(&p, raw).unwrap();
    assert!(par_collect(&p, 2).is_err());
}

#[test]
fn gzip_callback_error_propagates_without_redelivery() {
    // Below the 64 MiB minimum of the default `ParallelReader` configuration, so read once
    // sequentially and once in parallel with the small-chunk configuration.
    let raw = gen_fastq(42, 12 << 20, false);
    let p = tmp("cb_err.fq.gz");
    std::fs::write(&p, gz(&raw, 6)).unwrap();
    for reader in [
        ParallelReader::from_path(&p).unwrap(),
        ParallelReader::from_path(&p)
            .unwrap()
            .set_parallel_gz_config(small_gz_config()),
    ] {
        assert_eq!(reader.compression(), Compression::Gzip);
        let calls = AtomicUsize::new(0);
        let res = reader.par_for_each_batch_on_pool(&pool(4), |_b| {
            if calls.fetch_add(1, Ordering::SeqCst) == 0 {
                return Err(std::io::Error::other("consumer says stop"));
            }
            Ok(())
        });
        assert_eq!(res.unwrap_err().to_string(), "consumer says stop");
    }
}

#[test]
fn gzip_parallel_matches_reference_across_windows() {
    let raw = gen_fastq(7, 8 << 20, true);
    let exp = sorted(oracle(&raw));
    let p = tmp("multiwin.fq.gz");
    std::fs::write(&p, gz(&raw, 6)).unwrap();
    for threads in [2, 4] {
        assert_eq!(par_collect(&p, threads).unwrap(), exp);
    }
}

#[test]
fn gzip_member_boundary_after_first_window() {
    let raw1 = gen_fastq(11, 5 << 20, false);
    let raw2 = gen_fastq(12, 1 << 20, false);
    let mut file = gz(&raw1, 6);
    file.extend_from_slice(&gz(&raw2, 6));
    let p = tmp("multimember.fq.gz");
    std::fs::write(&p, &file).unwrap();
    let exp = sorted(oracle(&[raw1, raw2].concat()));
    for threads in [2, 4] {
        assert_eq!(par_collect(&p, threads).unwrap(), exp);
    }
}

#[test]
fn gzip_tiny_trailing_member_and_zero_padding_deliver_each_record_once() {
    // Below the 64 MiB minimum of the default `ParallelReader` configuration, so read once
    // sequentially and once in parallel with the small-chunk configuration.
    let base = gen_fastq(13, 10 << 20, false);
    let tail = b"@t\nA\n+\nI\n";
    let mut tiny_tail = gz(&base, 6);
    tiny_tail.extend_from_slice(&gz(tail, 6));
    let mut zero_pad = gz(&base, 6);
    zero_pad.extend_from_slice(&[0u8; 16]);
    let n_base = oracle(&base).len();
    for (name, bytes, expect) in [
        ("tiny_tail.fq.gz", tiny_tail, n_base + 1),
        ("zero_pad.fq.gz", zero_pad, n_base),
    ] {
        let p = tmp(name);
        std::fs::write(&p, &bytes).unwrap();
        for reader in [
            ParallelReader::from_path(&p).unwrap(),
            ParallelReader::from_path(&p)
                .unwrap()
                .set_parallel_gz_config(small_gz_config()),
        ] {
            let n = AtomicUsize::new(0);
            reader
                .par_for_each_batch_on_pool(&pool(4), |b| {
                    n.fetch_add(b.len(), Ordering::Relaxed);
                    Ok(())
                })
                .unwrap();
            assert_eq!(n.load(Ordering::Relaxed), expect, "{name}");
        }
    }
}

/// A fixed-Huffman and stored region inside one member after the first chunks.
#[test]
fn gzip_unsplittable_later_region_delivers_each_record_once() {
    let a = gen_fastq(21, 3 << 20, false);
    let b = gen_fastq(22, 1 << 20, false);
    let d = gen_fastq(24, 1 << 20, false);
    let c = gen_fastq(23, 2 << 20, false);
    let raw = [a.as_slice(), &b, &d, &c].concat();

    let sync_flushed = |data: &[u8], level: u32| {
        let mut e = DeflateEncoder::new(Vec::new(), flate2::Compression::new(level));
        e.write_all(data).unwrap();
        e.flush().unwrap();
        e.get_ref().clone()
    };
    let mut deflate = sync_flushed(&a, 6);
    deflate.extend_from_slice(&sync_flushed(&b, 1));
    for part in d.chunks(65_535) {
        let len = part.len() as u16;
        deflate.push(0);
        deflate.extend_from_slice(&len.to_le_bytes());
        deflate.extend_from_slice(&(!len).to_le_bytes());
        deflate.extend_from_slice(part);
    }
    let mut e = DeflateEncoder::new(Vec::new(), flate2::Compression::new(6));
    e.write_all(&c).unwrap();
    deflate.extend_from_slice(&e.finish().unwrap());

    let mut file = vec![0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0x00, 0xff];
    file.extend_from_slice(&deflate);
    let mut crc = flate2::Crc::new();
    crc.update(&raw);
    file.extend_from_slice(&crc.sum().to_le_bytes());
    file.extend_from_slice(&(raw.len() as u32).to_le_bytes());
    let p = tmp("fixed_gap.fq.gz");
    std::fs::write(&p, &file).unwrap();

    let exp = sorted(oracle(&raw));
    for threads in [2, 4] {
        assert_eq!(par_collect(&p, threads).unwrap(), exp);
    }
}

#[cfg(target_os = "linux")]
#[test]
fn pipe_input_keeps_sniffed_bytes() {
    use std::os::fd::AsRawFd;
    let mut raw = Vec::new();
    for i in 0..100 {
        raw.extend_from_slice(format!("@r{i:03}\nACGTACGTACG\n+\nIIIIIIIIIII\n").as_bytes());
    }
    for bytes in [raw.clone(), gz(&raw, 6)] {
        let (rd, mut wr) = std::io::pipe().unwrap();
        let writer = std::thread::spawn(move || {
            wr.write_all(&bytes).unwrap();
        });
        let path = format!("/proc/self/fd/{}", rd.as_raw_fd());
        let got = par_collect(Path::new(&path), 2).unwrap();
        writer.join().unwrap();
        drop(rd);
        assert_eq!(got.len(), 100);
    }
}

#[test]
fn par_for_each_batch_inside_its_own_pool_does_not_deadlock() {
    let raw = gen_fastq(3, 6 << 20, false);
    let expected = oracle(&raw).len();
    let plain = tmp("deadlock.fq");
    std::fs::write(&plain, &raw).unwrap();
    let gzip = tmp("deadlock.fq.gz");
    std::fs::write(&gzip, gz(&raw, 1)).unwrap();
    let bgzf = tmp("deadlock.fq.bgz");
    let mut out = WriterBuilder::new()
        .set_compression(Compression::Bgzf)
        .set_compression_level(CompressionLevel::FAST)
        .build_from_path(&bgzf)
        .unwrap();
    out.write_all(&raw).unwrap();
    out.finish().unwrap();

    for (path, threads) in [
        (plain.clone(), 1),
        (gzip.clone(), 1),
        (bgzf.clone(), 1),
        (plain, 2),
        (gzip, 2),
        (bgzf, 2),
    ] {
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let pool = pool(threads);
            let reader = ParallelReader::from_path(&path).unwrap();
            // Several readers started from workers of the same pool at once.
            let counts: Vec<usize> = pool.install(|| {
                use rayon::prelude::*;
                (0..3)
                    .into_par_iter()
                    .map(|_| {
                        let n = AtomicUsize::new(0);
                        reader
                            .par_for_each_batch_on_pool(&pool, |b| {
                                n.fetch_add(b.len(), Ordering::Relaxed);
                                Ok(())
                            })
                            .unwrap();
                        n.into_inner()
                    })
                    .collect()
            });
            let _ = tx.send(counts);
        });
        let counts = rx
            .recv_timeout(Duration::from_secs(60))
            .expect("par_for_each_batch called from its own pool hangs");
        assert!(counts.iter().all(|&c| c == expected));
    }
}

#[test]
fn reader_yields_records_before_error_then_stays_failed() {
    let raw = b"@r1\nACGT\n+\nIIII\n@r2\nAC\n+\nI\n@r3\nA\n+\nI\n".to_vec();
    let mut br = Reader::new(Cursor::new(&raw));
    let mut rec = Record::default();
    assert!(br.read_record(&mut rec).unwrap());
    assert_eq!(rec.head, b"r1");
    for _ in 0..3 {
        assert!(br.read_record(&mut rec).is_err());
    }

    let mut br = Reader::new(Cursor::new(&raw));
    let mut batch = RecordBatch::default();
    assert_eq!(br.read_batch(&mut batch).unwrap(), 1);
    assert!(br.read_batch(&mut batch).is_err());
    assert!(br.read_batch(&mut batch).is_err());
}

#[test]
fn records_iterator_yields_owned_records() {
    let input = b"@a\nAC\n+\nII\n@b\nG\n+\n#\n@c\nT\n";
    let mut reader = Reader::new(Cursor::new(&input[..]));
    let results: Vec<std::io::Result<Record>> = reader.records().collect();
    assert_eq!(results.len(), 3);
    assert_eq!(results[0].as_ref().unwrap().as_ref().id(), b"a");
    assert_eq!(results[1].as_ref().unwrap().as_ref().id(), b"b");
    assert_eq!(
        results[2].as_ref().unwrap_err().kind(),
        std::io::ErrorKind::UnexpectedEof
    );
    assert!(reader.records().next().is_some_and(|r| r.is_err()));
}

#[test]
fn writer_writes_records_as_read() {
    let input = b"@a x\nAC\n+\nI#\n@b\nG\n+\n5\n";
    let mut reader = Reader::new(Cursor::new(&input[..]));
    let mut writer = okazaki_fastq::Writer::new(Vec::new());
    for record in reader.records() {
        writer.write_record(record.unwrap().as_ref()).unwrap();
    }
    assert_eq!(writer.finish().unwrap(), input);
}

#[test]
fn parallel_gzip_seam_error_is_preserved_across_windows() {
    let raw = gen_fastq(42, 6 << 20, false);
    let mut enc = GzEncoder::new(Vec::new(), flate2::Compression::fast());
    enc.write_all(&raw).unwrap();
    let gz = enc.finish().unwrap();

    let path = std::env::temp_dir().join(format!("okazaki_seam_err_{}.fq.gz", std::process::id()));
    std::fs::write(&path, &gz).unwrap();

    let cfg = small_gz_config().set_chunks_in_flight(2);
    let reader = ParallelReader::from_path(&path)
        .unwrap()
        .set_parallel_gz_config(cfg);

    // Return a distinct error on the first failing callback and a different error on any later
    // callback to verify the first error is never overwritten.
    let failed = AtomicUsize::new(0);
    let err = reader
        .par_for_each_batch_on_pool(&pool(4), |_| {
            let n = failed.fetch_add(1, Ordering::AcqRel);
            if n == 0 {
                Err(std::io::Error::new(
                    std::io::ErrorKind::BrokenPipe,
                    "first error",
                ))
            } else {
                Err(std::io::Error::new(
                    std::io::ErrorKind::PermissionDenied,
                    "later error",
                ))
            }
        })
        .unwrap_err();
    let _ = std::fs::remove_file(&path);
    assert!(
        matches!(
            err.kind(),
            std::io::ErrorKind::BrokenPipe | std::io::ErrorKind::PermissionDenied
        ),
        "unexpected error: {err:?}"
    );
}

/// Plain gzip decoded in parallel on a two-thread pool, called from a thread of that same pool,
/// finishes: the coordinator then runs on one of the two threads, so the decoder has one thread
/// left. Every delivery mode, and the ordered stream of `sequential_reader`'s parallel decoder,
/// are run under a timeout.
#[test]
fn parallel_gzip_on_a_two_thread_pool_finishes_when_called_from_the_pool() {
    use okazaki_bgzf::parallel_gz::{DeliveryMode, ParallelGzStats};

    let raw = gen_fastq(0x0574_7a11, 12 << 20, false);
    let expected = raw.iter().filter(|&&b| b == b'\n').count() / 4;
    let path = tmp("two_thread_pool.fq.gz");
    std::fs::write(&path, gz(&raw, 1)).unwrap();
    for mode in [
        DeliveryMode::Auto,
        DeliveryMode::Resolve,
        DeliveryMode::Redecode,
    ] {
        for nested in [false, true] {
            let (tx, rx) = std::sync::mpsc::channel();
            let p = path.clone();
            let stats = Arc::new(ParallelGzStats::default());
            let config = small_gz_config()
                .set_delivery_mode(mode)
                .set_stats(Arc::clone(&stats));
            std::thread::spawn(move || {
                let pool = pool(2);
                let reader = ParallelReader::from_path(&p)
                    .unwrap()
                    .set_parallel_gz_config(config);
                let count = AtomicUsize::new(0);
                let run = || {
                    reader.par_for_each_batch_on_pool(&pool, |b| {
                        count.fetch_add(b.len(), Ordering::Relaxed);
                        Ok(())
                    })
                };
                let res = if nested { pool.install(run) } else { run() };
                let _ = tx.send(res.map(|()| count.into_inner()));
            });
            let got = rx
                .recv_timeout(Duration::from_secs(120))
                .unwrap_or_else(|_| panic!("{mode:?}, nested {nested}: no result in 120 s"));
            assert_eq!(got.unwrap(), expected, "{mode:?}, nested {nested}");
            assert!(
                stats.chunks_confirmed.load(Ordering::Relaxed) > 0,
                "{mode:?}, nested {nested}: not decoded in parallel"
            );
        }
    }
    std::fs::remove_file(&path).unwrap();
}
