//! Seeded differential fuzz tests for `ParallelReader::par_for_each_batch` on plain gzip
//! input, compared against a reference FASTQ parser on the decompressed text.
//!
//! Small [`ParallelGzConfig`] values make a few hundred KiB span many chunks, seams, windows,
//! and gzip members.
//!
//! Environment:
//! - `OKAZAKI_FUZZ_ITERS`: iterations per randomized scenario (default 8, or 4 in debug builds).
//! - `OKAZAKI_FUZZ_SEED`: base seed (default fixed); case seeds are printed on failure.
//! - `OKAZAKI_FUZZ_SCALE`: multiplier for generated FASTQ sizes (default 1).

mod common;

use std::collections::HashMap;
use std::io::{self, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock};
use std::time::Duration;

use common::{Rec, reference_records};
use flate2::write::{DeflateEncoder, GzEncoder};
use okazaki_bgzf::parallel_gz::{DeliveryMode, ParallelGzConfig};
use okazaki_fastq::{Compression, ParallelReader};

fn env_usize(name: &str, default: usize) -> usize {
    std::env::var(name)
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(default)
}

fn iters() -> usize {
    env_usize(
        "OKAZAKI_FUZZ_ITERS",
        if cfg!(debug_assertions) { 4 } else { 8 },
    )
}

fn scale() -> usize {
    env_usize("OKAZAKI_FUZZ_SCALE", 1).max(1)
}

fn base_seed() -> u64 {
    std::env::var("OKAZAKI_FUZZ_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(0xf457_0000)
}

/// SplitMix64.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn below(&mut self, n: u64) -> u64 {
        if n == 0 { 0 } else { self.next() % n }
    }

    fn range(&mut self, lo: usize, hi_incl: usize) -> usize {
        lo + self.below((hi_incl - lo + 1) as u64) as usize
    }

    fn chance(&mut self, num: u64, den: u64) -> bool {
        self.below(den) < num
    }

    fn pick<T: Copy>(&mut self, v: &[T]) -> T {
        v[self.below(v.len() as u64) as usize]
    }
}

fn pool(n: usize) -> Arc<rayon::ThreadPool> {
    static POOLS: OnceLock<Mutex<HashMap<usize, Arc<rayon::ThreadPool>>>> = OnceLock::new();
    let mut m = POOLS.get_or_init(Default::default).lock().unwrap();
    Arc::clone(m.entry(n).or_insert_with(|| {
        Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(n)
                .build()
                .unwrap(),
        )
    }))
}

fn tmp_path(tag: &str) -> PathBuf {
    static N: AtomicUsize = AtomicUsize::new(0);
    let dir = std::env::temp_dir().join("okazaki_fastq_gz_fuzz");
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(format!(
        "{}_{}_{tag}.fq.gz",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ))
}

/// Runs `f` on a helper thread and fails if it does not finish within `limit`.
fn with_timeout<T: Send + 'static>(
    desc: &str,
    limit: Duration,
    f: impl FnOnce() -> T + Send + 'static,
) -> T {
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let _ = tx.send(f());
    });
    match rx.recv_timeout(limit) {
        Ok(v) => v,
        Err(std::sync::mpsc::RecvTimeoutError::Timeout) => {
            panic!("case did not finish within {limit:?}: {desc}")
        },
        Err(e) => panic!("case panicked ({e}): {desc}"),
    }
}

const CASE_LIMIT: Duration = Duration::from_secs(120);

// ============================================================================
// FASTQ and gzip generation
// ============================================================================

/// Random FASTQ: short and long reads, empty reads, CRLF, `@`-leading qualities, named `+`
/// lines, `.`/digits/IUPAC codes in sequences, optional trailing blank lines or a missing
/// final newline. Every header carries a unique index.
fn gen_fastq(r: &mut Rng, target: usize) -> Vec<u8> {
    let crlf_mode = r.below(3); // 0: LF, 1: CRLF, 2: mixed per record
    let long_reads = r.chance(1, 3);
    let mut out = Vec::with_capacity(target + 1024);
    let mut i = 0u64;
    while out.len() < target {
        let crlf = match crlf_mode {
            0 => false,
            1 => true,
            _ => r.chance(1, 3),
        };
        let nl: &[u8] = if crlf { b"\r\n" } else { b"\n" };
        let len = match r.below(40) {
            0..=1 => 0,
            2 if long_reads => r.range(5_000, 120_000),
            3..=8 if long_reads => r.range(500, 20_000),
            _ => r.range(1, 300),
        };
        out.extend_from_slice(format!("@read{i}").as_bytes());
        if r.chance(1, 2) {
            out.extend_from_slice(format!(" len={len} x:{}", r.below(1000)).as_bytes());
        }
        out.extend_from_slice(nl);
        let alphabet: &[u8] = match r.below(6) {
            0 => b"ACGTN.",
            1 => b"0123.",
            2 => b"ACGTRYKMSWBDHVN",
            _ => b"ACGT",
        };
        for _ in 0..len {
            out.push(alphabet[r.below(alphabet.len() as u64) as usize]);
        }
        out.extend_from_slice(nl);
        if r.chance(1, 4) {
            out.extend_from_slice(format!("+read{i}").as_bytes());
        } else {
            out.push(b'+');
        }
        out.extend_from_slice(nl);
        let at_lead = r.chance(1, 4);
        for j in 0..len {
            let q = if j == 0 && at_lead {
                b'@'
            } else {
                b'!' + r.below(94) as u8
            };
            out.push(q);
        }
        out.extend_from_slice(nl);
        i += 1;
    }
    match r.below(6) {
        0 => {
            // Up to two trailing blank lines.
            for _ in 0..r.range(1, 2) {
                out.extend_from_slice(if r.chance(1, 2) { b"\n" } else { b"\r\n" });
            }
        },
        1 => {
            // Final record without its trailing `\n` (a CRLF record keeps its `\r`, which
            // still ends the quality line).
            if out.last() == Some(&b'\n') {
                out.pop();
            }
        },
        _ => {},
    }
    out
}

fn deflate_flushed(raw: &[u8], level: u32) -> Vec<u8> {
    let mut e = DeflateEncoder::new(Vec::new(), flate2::Compression::new(level));
    e.write_all(raw).unwrap();
    e.flush().unwrap();
    e.get_ref().clone()
}

fn stored(raw: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(raw.len() + 64);
    for part in raw.chunks(65_535) {
        let n = part.len() as u16;
        out.push(0x00);
        out.extend_from_slice(&n.to_le_bytes());
        out.extend_from_slice(&(!n).to_le_bytes());
        out.extend_from_slice(part);
    }
    out
}

/// One gzip member for `raw`: a plain `GzEncoder` stream at a random level, or sync-flushed
/// dynamic-Huffman pieces (frequent split points) mixed with stored stretches.
fn gzip_member(r: &mut Rng, raw: &[u8]) -> Vec<u8> {
    if r.chance(1, 3) {
        let mut e = GzEncoder::new(Vec::new(), flate2::Compression::new(r.range(0, 9) as u32));
        e.write_all(raw).unwrap();
        return e.finish().unwrap();
    }
    let mut out = vec![0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0, 0xff];
    let mut i = 0usize;
    while i < raw.len() {
        let n = r.range(1, 12_000).min(raw.len() - i);
        let part = &raw[i..i + n];
        if r.chance(1, 12) {
            out.extend_from_slice(&stored(part));
        } else {
            out.extend_from_slice(&deflate_flushed(part, r.range(1, 9) as u32));
        }
        i += n;
    }
    out.extend_from_slice(&[0x03, 0x00]);
    let mut c = flate2::Crc::new();
    c.update(raw);
    out.extend_from_slice(&c.sum().to_le_bytes());
    out.extend_from_slice(&(raw.len() as u32).to_le_bytes());
    out
}

/// Splits `raw` into gzip members at arbitrary byte offsets (record-agnostic), with
/// occasional empty members and zero padding.
fn gen_gzip(r: &mut Rng, raw: &[u8]) -> Vec<u8> {
    let mut cuts: Vec<usize> = (0..r.range(0, 6))
        .map(|_| r.below(raw.len() as u64 + 1) as usize)
        .collect();
    cuts.push(0);
    cuts.push(raw.len());
    cuts.sort_unstable();
    let mut out = Vec::new();
    for w in cuts.windows(2) {
        out.extend_from_slice(&gzip_member(r, &raw[w[0]..w[1]]));
    }
    if r.chance(1, 8) {
        out.resize(out.len() + r.range(1, 600), 0);
    }
    out
}

fn gen_config(r: &mut Rng) -> ParallelGzConfig {
    let mut cfg = ParallelGzConfig::default();
    cfg = cfg.set_min_parallel_bytes(0);
    cfg = cfg.set_chunk_compressed_bytes(r.pick(&[4_096usize, 6_000, 12_288, 32_768, 131_072]));
    cfg = cfg.set_min_chunk_bytes(4_096);
    let default_markers = cfg.max_marker_symbols();
    cfg = cfg.set_max_marker_symbols(r.pick(&[default_markers, 0, 4_096, 65_536]));
    cfg.set_delivery_mode(r.pick(&[
        DeliveryMode::Resolve,
        DeliveryMode::Redecode,
        DeliveryMode::Auto,
    ]))
}

fn oracle(raw: &[u8]) -> Vec<Rec> {
    let mut v = reference_records(raw);
    v.sort();
    v
}

/// Collects every delivered record; `fail_at = Some(k)` makes callback `k` (0-based) return an
/// error.
fn collect(
    reader: &ParallelReader,
    pool: &Arc<rayon::ThreadPool>,
    fail_at: Option<usize>,
) -> (io::Result<()>, Vec<Rec>) {
    let seen: Mutex<Vec<Rec>> = Mutex::new(Vec::new());
    let calls = AtomicUsize::new(0);
    let res = reader.par_for_each_batch_on_pool(pool, |b| {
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
        if fail_at.is_some_and(|k| calls.fetch_add(1, Ordering::SeqCst) == k) {
            return Err(io::Error::other("callback stops here"));
        }
        Ok(())
    });
    let mut v = seen.into_inner().unwrap();
    v.sort();
    (res, v)
}

fn has_duplicates(sorted: &[Rec]) -> bool {
    sorted.windows(2).any(|w| w[0] == w[1])
}

struct Case {
    desc: String,
    path: PathBuf,
    expected: Vec<Rec>,
    cfg: ParallelGzConfig,
}

fn gen_case(seed: u64) -> Case {
    let mut r = Rng(seed);
    let size = match r.below(6) {
        0 => r.range(0, 2_000),
        1 | 2 => r.range(2_000, 200_000),
        _ => r.range(200_000, 1_200_000 * scale()),
    };
    let raw = gen_fastq(&mut r, size);
    let gz = gen_gzip(&mut r, &raw);
    let path = tmp_path("case");
    std::fs::write(&path, &gz).unwrap();
    let cfg = gen_config(&mut r);
    Case {
        desc: format!(
            "seed={seed:#x} raw={} gz={} chunk={} max_markers={}",
            raw.len(),
            gz.len(),
            cfg.chunk_compressed_bytes(),
            cfg.max_marker_symbols()
        ),
        path,
        expected: oracle(&raw),
        cfg,
    }
}

// ============================================================================
// Scenarios
// ============================================================================

/// Every record is delivered exactly once and matches the reference parser, for 1, 2, 3, and 8
/// threads.
#[test]
fn fuzz_gzip_records_match_reference() {
    let mut failures = Vec::new();
    let mut parallel = 0usize;
    for it in 0..iters() {
        let seed = base_seed() ^ (it as u64).wrapping_mul(0xa24b_aed4_963e_e407);
        let case = Arc::new(gen_case(seed));
        for threads in [1usize, 2, 3, 8] {
            let c = Arc::clone(&case);
            let desc = format!("{} threads={threads}", case.desc);
            let (res, got) = with_timeout(&desc, CASE_LIMIT, move || {
                let reader = ParallelReader::from_path(&c.path)
                    .unwrap()
                    .set_parallel_gz_config(c.cfg.clone());
                assert_eq!(reader.compression(), Compression::Gzip);
                collect(&reader, &pool(threads), None)
            });
            match res {
                Err(e) => failures.push(format!("error {e}: {desc}")),
                Ok(()) if got != case.expected => failures.push(format!(
                    "records differ (got {}, expected {}, duplicates: {}): {desc}",
                    got.len(),
                    case.expected.len(),
                    has_duplicates(&got)
                )),
                Ok(()) => {},
            }
        }
        if parallel_path_taken(&case) {
            parallel += 1;
        }
        let _ = std::fs::remove_file(&case.path);
    }
    eprintln!(
        "fuzz_gzip_records_match_reference: {} files x 4 thread counts, {parallel} decodable on the parallel path",
        iters()
    );
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// Whether the parallel decoder (rather than the sequential fallback) handles this file.
fn parallel_path_taken(case: &Case) -> bool {
    okazaki_bgzf::parallel_gz::decompress_file_parallel_with_config(
        &case.path,
        &pool(2),
        &case.cfg,
        |_| Ok(()),
    )
    .unwrap_or(false)
}

/// A callback error is returned unchanged; records delivered before it are never repeated.
#[test]
fn fuzz_callback_errors_propagate_without_duplicates() {
    let mut failures = Vec::new();
    for it in 0..iters() {
        let seed = base_seed() ^ 0xca11 ^ (it as u64).wrapping_mul(0x9fb2_1c65_1e98_df25);
        let case = Arc::new(gen_case(seed));
        let mut r = Rng(seed ^ 1);
        let threads = r.pick(&[1usize, 2, 3, 8]);
        let fail_at = r.range(0, 8);
        let c = Arc::clone(&case);
        let desc = format!("{} threads={threads} fail_at={fail_at}", case.desc);
        let (res, got) = with_timeout(&desc, CASE_LIMIT, move || {
            let reader = ParallelReader::from_path(&c.path)
                .unwrap()
                .set_parallel_gz_config(c.cfg.clone());
            collect(&reader, &pool(threads), Some(fail_at))
        });
        if has_duplicates(&got) {
            failures.push(format!("record delivered twice: {desc}"));
        }
        // Delivered records must be a subset of the expected ones.
        let mut j = 0usize;
        for rec in &got {
            while j < case.expected.len() && case.expected[j] < *rec {
                j += 1;
            }
            if j == case.expected.len() || case.expected[j] != *rec {
                failures.push(format!("unexpected record delivered: {desc}"));
                break;
            }
        }
        match res {
            Err(e) if e.to_string() == "callback stops here" => {},
            Err(e) => failures.push(format!("unexpected error {e}: {desc}")),
            Ok(()) if got == case.expected => {
                // Fewer callbacks than `fail_at`: the error was never triggered.
            },
            Ok(()) => failures.push(format!("Ok with missing records: {desc}")),
        }
        let _ = std::fs::remove_file(&case.path);
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// `par_for_each_batch` started from workers of the pool it runs on (1 and 2 threads),
/// several readers at once.
#[test]
fn fuzz_par_for_each_batch_inside_pool_install() {
    let mut failures = Vec::new();
    for it in 0..iters().div_ceil(2) {
        let seed = base_seed() ^ 0x1257 ^ (it as u64).wrapping_mul(0xd6e8_feb8_6659_fd93);
        let case = Arc::new(gen_case(seed));
        for threads in [1usize, 2] {
            let c = Arc::clone(&case);
            let desc = format!("{} threads={threads} inside install", case.desc);
            let results = with_timeout(&desc, CASE_LIMIT, move || {
                // A private pool: the outer `install` must not share workers with other tests.
                let pool = Arc::new(
                    rayon::ThreadPoolBuilder::new()
                        .num_threads(threads)
                        .build()
                        .unwrap(),
                );
                let reader = ParallelReader::from_path(&c.path)
                    .unwrap()
                    .set_parallel_gz_config(c.cfg.clone());
                pool.install(|| {
                    use rayon::prelude::*;
                    (0..3)
                        .into_par_iter()
                        .map(|_| collect(&reader, &pool, None))
                        .collect::<Vec<_>>()
                })
            });
            for (res, got) in results {
                match res {
                    Err(e) => failures.push(format!("error {e}: {desc}")),
                    Ok(()) if got != case.expected => {
                        failures.push(format!("records differ: {desc}"));
                    },
                    Ok(()) => {},
                }
            }
        }
        let _ = std::fs::remove_file(&case.path);
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// A valid single-member gzip file: ~100 KB of FASTQ as sync-flushed level-6 pieces (split
/// points near the start of the file), followed by the first three records of the FASTQ that
/// `gen_case(0xbd39_5752_f17a_e62b)` generates, compressed at level 1 (zlib-rs emits a single
/// fixed-Huffman block for them).
///
/// A bit position inside the fixed-Huffman block parses as an empty Dynamic-Huffman block
/// (HLIT 259, HDIST 6 with all distance lengths zero, end-of-block as the first symbol), after
/// which the decoder falls in step with the real fixed-Huffman symbols, so a trial decode from
/// there succeeds. Such a position must not end up as a split point, and the file decodes on
/// the parallel path.
#[test]
fn fixed_huffman_block_with_false_split_point_decodes() {
    use std::io::Read;
    let case = gen_case(0xbd39_5752_f17a_e62b);
    let gz = std::fs::read(&case.path).unwrap();
    let _ = std::fs::remove_file(&case.path);
    let mut fastq = Vec::new();
    flate2::bufread::GzDecoder::new(&gz[..])
        .read_to_end(&mut fastq)
        .unwrap();
    // The first three records (about 37 KB; read2 is 18 514 bases long).
    let tail_end = fastq.windows(8).position(|w| w == b"\n@read3 ").unwrap() + 1;
    let tail = &fastq[..tail_end];

    // Whole records only: drop the optional trailing blank lines, end with a newline.
    let mut prelude = gen_fastq(&mut Rng(7), 100_000);
    while prelude.last().is_some_and(|&b| b == b'\n' || b == b'\r') {
        prelude.pop();
    }
    prelude.push(b'\n');
    let mut file = vec![0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0, 0xff];
    for piece in prelude.chunks(4_000) {
        file.extend_from_slice(&deflate_flushed(piece, 6));
    }
    let mut e = DeflateEncoder::new(Vec::new(), flate2::Compression::new(1));
    e.write_all(tail).unwrap();
    file.extend_from_slice(&e.finish().unwrap());
    let raw = [prelude.as_slice(), tail].concat();
    let mut crc = flate2::Crc::new();
    crc.update(&raw);
    file.extend_from_slice(&crc.sum().to_le_bytes());
    file.extend_from_slice(&(raw.len() as u32).to_le_bytes());
    let path = tmp_path("false_split");
    std::fs::write(&path, &file).unwrap();

    let mut cfg = ParallelGzConfig::default();
    cfg = cfg.set_min_parallel_bytes(0);
    cfg = cfg.set_chunk_compressed_bytes(4_096);
    cfg = cfg.set_min_chunk_bytes(4_096);
    let mut out = Vec::new();
    let res = okazaki_bgzf::parallel_gz::decompress_file_parallel_with_config(
        &path,
        &pool(4),
        &cfg,
        |c| {
            out.extend_from_slice(&c);
            Ok(())
        },
    );
    let reader = ParallelReader::from_path(&path)
        .unwrap()
        .set_parallel_gz_config(cfg);
    let (records, got) = collect(&reader, &pool(4), None);
    let _ = std::fs::remove_file(&path);

    match res {
        Ok(true) => assert!(out == raw, "parallel gzip output differs"),
        Ok(false) => panic!("parallel gzip declined a file with split points"),
        Err(e) => panic!("valid gzip rejected: {e}"),
    }
    records.expect("valid FASTQ gzip rejected");
    assert_eq!(got, oracle(&raw));
}
