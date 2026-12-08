//! Seeded differential fuzz tests for the speculative parallel plain-gzip decoder.
//!
//! Every case is compared against a member-by-member `flate2` reference decoder, in every
//! [`DeliveryMode`]; the modes must also agree with each other. The sequential `gz::Reader` is
//! checked against the same reference on every case. Small [`ParallelGzConfig`]
//! values make a few hundred KiB span many chunks.
//!
//! Environment:
//! - `OKAZAKI_FUZZ_ITERS`: iterations per randomized scenario (default 10, 3 in unoptimized
//!   builds).
//! - `OKAZAKI_FUZZ_SEED`: base seed (default fixed); case seeds are printed on failure.
//! - `OKAZAKI_FUZZ_SCALE`: multiplier for generated payload sizes (default 1).
//! - `OKAZAKI_FUZZ_VERBOSE`: prints every case the decoder declines.
//! - `OKAZAKI_FUZZ_HEAVY`: runs the large-input tests, which are skipped otherwise.
//! - `OKAZAKI_FUZZ_STORED_MIB`: size of the stored random data in the heavy false-split-point test
//!   (default 256).
#![cfg(feature = "parallel-gz")]

use std::collections::HashMap;
use std::io::{self, Read, Write};
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock};
use std::time::{Duration, Instant};

use flate2::write::DeflateEncoder;
use okazaki_bgzf::parallel_gz::{
    DeliveryMode, ParallelGzConfig, ParallelGzSink, decompress_file_parallel_streaming_with_config,
    decompress_file_parallel_with_config,
};

const MODES: [DeliveryMode; 3] = [
    DeliveryMode::Resolve,
    DeliveryMode::Redecode,
    DeliveryMode::Auto,
];

// ============================================================================
// Harness plumbing
// ============================================================================

fn env_usize(name: &str, default: usize) -> usize {
    std::env::var(name)
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(default)
}

fn iters() -> usize {
    env_usize(
        "OKAZAKI_FUZZ_ITERS",
        if cfg!(debug_assertions) { 3 } else { 10 },
    )
}

fn scale() -> usize {
    env_usize("OKAZAKI_FUZZ_SCALE", 1).max(1)
}

/// `n` bytes times `OKAZAKI_FUZZ_SCALE`, quartered in unoptimized builds.
fn sized(n: usize) -> usize {
    n * scale() / if cfg!(debug_assertions) { 4 } else { 1 }
}

fn base_seed() -> u64 {
    std::env::var("OKAZAKI_FUZZ_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(0x5eed_0000)
}

/// SplitMix64.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed)
    }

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
    let dir = std::env::temp_dir().join("okazaki_parallel_gz_fuzz");
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(format!(
        "{}_{}_{tag}.gz",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ))
}

/// Aborts the process if a case runs longer than `limit` (a hang would otherwise stall CI).
struct Watchdog(Option<std::sync::mpsc::Sender<()>>);

impl Watchdog {
    fn start(desc: String, limit: Duration) -> Self {
        let (tx, rx) = std::sync::mpsc::channel::<()>();
        std::thread::spawn(move || {
            if let Err(std::sync::mpsc::RecvTimeoutError::Timeout) = rx.recv_timeout(limit) {
                eprintln!("case exceeded {limit:?}: {desc}");
                std::process::abort();
            }
        });
        Self(Some(tx))
    }
}

impl Drop for Watchdog {
    fn drop(&mut self) {
        if let Some(tx) = self.0.take() {
            let _ = tx.send(());
        }
    }
}

const CASE_LIMIT: Duration = Duration::from_secs(120);

// ============================================================================
// Payload and gzip construction
// ============================================================================

/// FASTQ-like records (random bases and qualities) of at least `len` bytes.
fn fastq_like(r: &mut Rng, len: usize, first_id: u64) -> Vec<u8> {
    let mut out = Vec::with_capacity(len + 700);
    let mut i = first_id;
    while out.len() < len {
        let n = r.range(0, 300);
        out.extend_from_slice(format!("@r{i} {}\n", r.below(1000)).as_bytes());
        for _ in 0..n {
            out.push(b"ACGTN"[r.below(5) as usize]);
        }
        out.extend_from_slice(b"\n+\n");
        for _ in 0..n {
            out.push(b'!' + r.below(41) as u8);
        }
        out.push(b'\n');
        i += 1;
    }
    out
}

/// Mixed payload: FASTQ-like text, incompressible bytes, low-entropy text, runs, and repeats.
fn gen_payload(r: &mut Rng, len: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(len + 64);
    let mut i = 0u64;
    while out.len() < len {
        let want = (len - out.len()).min(r.range(1, 200_000));
        let start = out.len();
        match r.below(8) {
            0 | 1 => {
                out.extend_from_slice(&fastq_like(r, want, i));
                i += 1_000_000;
            },
            2 => {
                for _ in 0..want {
                    out.push(r.next() as u8);
                }
            },
            3 => {
                const WORDS: [&str; 12] = [
                    "the ", "gzip ", "member ", "window ", "chunk ", "deflate ", "block ", "\n",
                    "marker ", "seam ", "of ", "a ",
                ];
                while out.len() - start < want {
                    out.extend_from_slice(r.pick(&WORDS).as_bytes());
                }
            },
            4 => {
                let b = if r.chance(1, 2) { 0 } else { r.next() as u8 };
                out.resize(start + want, b);
            },
            5 => {
                while out.len() - start < want {
                    let b = r.next() as u8;
                    let n = r.range(1, 600);
                    out.resize(out.len() + n, b);
                }
            },
            _ => {
                // Repeat an earlier stretch, near (< 32 KiB back) or far.
                if start == 0 {
                    out.push(b'x');
                } else {
                    let from = r.below(start as u64) as usize;
                    let n = want.min(start - from);
                    out.extend_from_within(from..from + n);
                }
            },
        }
    }
    out.truncate(len);
    out
}

struct BitWriter {
    out: Vec<u8>,
    cur: u64,
    bits: u32,
}

impl BitWriter {
    fn new() -> Self {
        Self {
            out: Vec::new(),
            cur: 0,
            bits: 0,
        }
    }

    fn put(&mut self, val: u32, n: u32) {
        self.cur |= u64::from(val) << self.bits;
        self.bits += n;
        while self.bits >= 8 {
            self.out.push(self.cur as u8);
            self.cur >>= 8;
            self.bits -= 8;
        }
    }

    /// Writes a Huffman code given MSB-first.
    fn code(&mut self, code: u32, len: u32) {
        self.put(code.reverse_bits() >> (32 - len), len);
    }

    /// Ends with an empty non-final stored block so the output is byte aligned.
    fn sync_flush(mut self) -> Vec<u8> {
        self.put(0, 3);
        if self.bits > 0 {
            self.put(0, 8 - self.bits);
        }
        self.out.extend_from_slice(&[0x00, 0x00, 0xff, 0xff]);
        self.out
    }
}

/// Non-final fixed-Huffman blocks (literals plus distance-1 runs), byte aligned at the end.
fn fixed_huffman(r: &mut Rng, raw: &[u8]) -> Vec<u8> {
    let mut bw = BitWriter::new();
    let mut i = 0usize;
    while i < raw.len() {
        let block_end = (i + r.range(1, 70_000)).min(raw.len());
        bw.put(0, 1);
        bw.put(1, 2);
        while i < block_end {
            let b = raw[i];
            // Distance-1 run of the previous byte, within this block.
            let mut run = 0usize;
            if i > 0 && raw[i - 1] == b {
                while i + run < block_end && raw[i + run] == b && run < 258 {
                    run += 1;
                }
            }
            if run >= 3 {
                let (sym, extra_bits, extra) = len_code(run);
                if sym < 280 {
                    bw.code(sym - 256, 7);
                } else {
                    bw.code(0xc0 + (sym - 280), 8);
                }
                bw.put(extra, extra_bits);
                bw.code(0, 5); // distance 1
                i += run;
            } else {
                let lit = u32::from(b);
                if lit < 144 {
                    bw.code(0x30 + lit, 8);
                } else {
                    bw.code(0x190 + (lit - 144), 9);
                }
                i += 1;
            }
        }
        bw.code(0, 7); // EOB
    }
    bw.sync_flush()
}

/// RFC 1951 length symbol, extra-bit count, and extra value for a match length 3..=258.
fn len_code(len: usize) -> (u32, u32, u32) {
    const BASE: [usize; 29] = [
        3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115,
        131, 163, 195, 227, 258,
    ];
    const EXTRA: [u32; 29] = [
        0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0,
    ];
    let idx = (0..29).rev().find(|&k| BASE[k] <= len).unwrap();
    let idx = if len == 258 { 28 } else { idx.min(27) };
    (257 + idx as u32, EXTRA[idx], (len - BASE[idx]) as u32)
}

/// Non-final stored blocks of random sizes (including empty ones), byte aligned.
fn stored(r: &mut Rng, raw: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(raw.len() + 64);
    let mut i = 0usize;
    loop {
        let n = if r.chance(1, 10) {
            0
        } else {
            r.range(1, 65_535).min(raw.len() - i)
        };
        let n16 = n as u16;
        out.push(0x00);
        out.extend_from_slice(&n16.to_le_bytes());
        out.extend_from_slice(&(!n16).to_le_bytes());
        out.extend_from_slice(&raw[i..i + n]);
        i += n;
        if i >= raw.len() {
            break;
        }
    }
    out
}

/// Dynamic-Huffman pieces of 2-9 KB each, sync flushed (a block boundary every few KiB).
fn small_pieces(r: &mut Rng, raw: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    let mut i = 0usize;
    while i < raw.len() {
        let m = r.range(2_000, 9_000).min(raw.len() - i);
        out.extend_from_slice(&deflate_flushed(&raw[i..i + m], r.range(1, 9) as u32));
        i += m;
    }
    out
}

fn deflate_flushed(raw: &[u8], level: u32) -> Vec<u8> {
    let mut e = DeflateEncoder::new(Vec::new(), flate2::Compression::new(level));
    e.write_all(raw).unwrap();
    e.flush().unwrap();
    e.get_ref().clone()
}

fn deflate_final(raw: &[u8], level: u32) -> Vec<u8> {
    let mut e = DeflateEncoder::new(Vec::new(), flate2::Compression::new(level));
    e.write_all(raw).unwrap();
    e.finish().unwrap()
}

/// Raw DEFLATE stream for `raw`, built from independently encoded byte-aligned segments
/// (dynamic Huffman at random levels, stored, fixed Huffman) and a final block.
///
/// With `prelude`, the first ~100 KiB are encoded as small sync-flushed pieces so that even a
/// tiny first chunk is followed by a split point (otherwise the decoder declines up front).
fn deflate_body(r: &mut Rng, raw: &[u8], prelude: bool) -> Vec<u8> {
    let mut out = Vec::new();
    let mut i = 0usize;
    if prelude {
        let end = raw.len().min(r.range(30_000, 150_000));
        out = small_pieces(r, &raw[..end]);
        i = end;
    } else if r.chance(1, 3) {
        return deflate_final(raw, r.range(0, 9) as u32);
    }
    while i < raw.len() {
        let cap = r.pick(&[1_000, 40_000, 300_000, 2_000_000]);
        let n = r.range(1, (raw.len() - i).min(cap));
        let part = &raw[i..i + n];
        let last = i + n == raw.len();
        match r.below(6) {
            0 => out.extend_from_slice(&stored(r, part)),
            1 => out.extend_from_slice(&fixed_huffman(r, part)),
            _ if last && r.chance(1, 2) => {
                out.extend_from_slice(&deflate_final(part, r.range(1, 9) as u32));
                return out;
            },
            _ => out.extend_from_slice(&deflate_flushed(part, r.range(1, 9) as u32)),
        }
        i += n;
    }
    // Empty final block: either fixed Huffman or stored.
    if r.chance(1, 2) {
        out.extend_from_slice(&[0x03, 0x00]);
    } else {
        out.extend_from_slice(&[0x01, 0x00, 0x00, 0xff, 0xff]);
    }
    out
}

/// Random RFC 1952 header (FTEXT / FHCRC / FEXTRA / FNAME / FCOMMENT).
fn gzip_header(r: &mut Rng, allow_huge: bool) -> Vec<u8> {
    let mut flg = 0u8;
    if r.chance(1, 2) {
        flg = r.next() as u8 & 0x1f;
    }
    let mut h = vec![0x1f, 0x8b, 0x08, flg];
    h.extend_from_slice(&(r.next() as u32).to_le_bytes());
    h.push(r.pick(&[0u8, 2, 4]));
    h.push(r.pick(&[0u8, 3, 255]));
    let field_len = |r: &mut Rng| {
        if allow_huge && r.chance(1, 12) {
            r.range(30_000, 60_000)
        } else {
            r.range(0, 40)
        }
    };
    if flg & 0x04 != 0 {
        let n = field_len(r).min(65_535);
        h.extend_from_slice(&(n as u16).to_le_bytes());
        for _ in 0..n {
            h.push(r.next() as u8);
        }
    }
    for bit in [0x08u8, 0x10] {
        if flg & bit != 0 {
            let n = field_len(r);
            for _ in 0..n {
                h.push(1 + (r.below(255) as u8));
            }
            h.push(0);
        }
    }
    if flg & 0x02 != 0 {
        let mut c = flate2::Crc::new();
        c.update(&h);
        h.extend_from_slice(&(c.sum() as u16).to_le_bytes());
    }
    h
}

fn trailer(raw: &[u8]) -> [u8; 8] {
    let mut c = flate2::Crc::new();
    c.update(raw);
    let mut t = [0u8; 8];
    t[..4].copy_from_slice(&c.sum().to_le_bytes());
    t[4..].copy_from_slice(&(raw.len() as u32).to_le_bytes());
    t
}

/// One gzip member; returns `(bytes, offset of the 8-byte trailer)`.
fn gzip_member(
    r: &mut Rng,
    raw: &[u8],
    allow_huge_header: bool,
    prelude: bool,
) -> (Vec<u8>, usize) {
    let mut m = gzip_header(r, allow_huge_header);
    m.extend_from_slice(&deflate_body(r, raw, prelude));
    let t = m.len();
    m.extend_from_slice(&trailer(raw));
    (m, t)
}

/// Raw sizes spanning empty, tiny, and multi-window members.
fn member_size(r: &mut Rng) -> usize {
    match r.below(20) {
        0 | 1 => 0,
        2..=4 => r.range(1, 64),
        5..=7 => r.range(65, 4_096),
        8..=11 => r.range(4_097, 65_536),
        12..=17 => r.range(65_537, sized(400_000).max(65_538)),
        _ => r.range(65_537, sized(1_500_000).max(65_538)),
    }
}

struct GzFile {
    bytes: Vec<u8>,
    raw: Vec<u8>,
    /// Absolute offsets of every member's trailer.
    trailers: Vec<usize>,
    /// Offsets where each member starts.
    starts: Vec<usize>,
}

fn gen_file(r: &mut Rng) -> GzFile {
    let members = match r.below(4) {
        0 => 1,
        1 => r.range(2, 3),
        2 => r.range(2, 8),
        _ => r.range(1, 20),
    };
    let budget = sized(3_000_000);
    let mut f = GzFile {
        bytes: Vec::new(),
        raw: Vec::new(),
        trailers: Vec::new(),
        starts: Vec::new(),
    };
    for k in 0..members {
        let size = if k == 0 && r.chance(1, 2) {
            r.range(200_000, sized(1_500_000).max(200_000))
        } else {
            member_size(r)
        };
        let n = size.min(budget.saturating_sub(f.raw.len()));
        let prelude = k == 0 && r.chance(3, 4);
        let raw = if prelude {
            // Text that compresses with Dynamic Huffman blocks, so split points exist early.
            let lead = r.range(30_000, 150_000);
            let mut v = fastq_like(r, lead, 0);
            v.extend_from_slice(&gen_payload(r, n));
            v
        } else {
            gen_payload(r, n)
        };
        let (m, t) = gzip_member(r, &raw, k > 0, prelude);
        f.starts.push(f.bytes.len());
        f.trailers.push(f.bytes.len() + t);
        f.bytes.extend_from_slice(&m);
        f.raw.extend_from_slice(&raw);
    }
    if r.chance(1, 8) {
        let pad = r.pick(&[1usize, 7, 8, 512, 70_000]);
        f.bytes.resize(f.bytes.len() + pad, 0);
    }
    f
}

// ============================================================================
// Reference decoder and the decoder under test
// ============================================================================

/// Member-by-member `flate2` reference: every member must verify, and the only data accepted
/// after the last member is zero padding running to end of file.
fn reference(data: &[u8]) -> io::Result<Vec<u8>> {
    let mut out = Vec::new();
    let mut rest = data;
    let mut members = 0usize;
    loop {
        if members > 0 && rest.iter().all(|&b| b == 0) {
            return Ok(out);
        }
        if rest.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "no gzip member",
            ));
        }
        let mut dec = flate2::bufread::GzDecoder::new(rest);
        dec.read_to_end(&mut out)?;
        if dec.header().is_none() {
            return Err(io::Error::new(io::ErrorKind::InvalidData, "no gzip header"));
        }
        let after = dec.into_inner();
        if after.len() == rest.len() {
            return Err(io::Error::new(io::ErrorKind::InvalidData, "no progress"));
        }
        rest = after;
        members += 1;
    }
}

struct Sink {
    calls: AtomicUsize,
    fail_at_call: Option<usize>,
}

impl ParallelGzSink<Vec<u8>> for Sink {
    fn init_chunk(&self, _chunk_idx: usize, _origin: bool) -> Vec<u8> {
        Vec::new()
    }

    fn on_slab(&self, state: &mut Vec<u8>, bytes: &[u8]) -> io::Result<()> {
        let n = self.calls.fetch_add(1, Ordering::SeqCst);
        if self.fail_at_call.is_some_and(|k| n >= k) {
            return Err(io::Error::other("injected sink failure"));
        }
        state.extend_from_slice(bytes);
        Ok(())
    }
}

#[derive(Clone, Copy, Debug)]
enum Api {
    Streaming,
    Buffered,
}

struct Run {
    result: io::Result<bool>,
    output: Vec<u8>,
    callbacks: usize,
}

fn decode(
    path: &Path,
    threads: usize,
    cfg: &ParallelGzConfig,
    api: Api,
    fail_at: Option<usize>,
) -> Run {
    let pool = pool(threads);
    match api {
        Api::Streaming => {
            let sink = Sink {
                calls: AtomicUsize::new(0),
                fail_at_call: fail_at,
            };
            let mut output = Vec::new();
            let mut seams = 0usize;
            let result = decompress_file_parallel_streaming_with_config(
                path,
                &pool,
                cfg,
                &sink,
                |res, _| {
                    seams += 1;
                    for c in res {
                        output.extend_from_slice(&c);
                    }
                    Ok(())
                },
            );
            Run {
                result,
                output,
                callbacks: seams + sink.calls.load(Ordering::SeqCst),
            }
        },
        Api::Buffered => {
            let mut output = Vec::new();
            let mut calls = 0usize;
            let result = decompress_file_parallel_with_config(path, &pool, cfg, |c| {
                calls += 1;
                if fail_at.is_some_and(|k| calls > k) {
                    return Err(io::Error::other("injected sink failure"));
                }
                output.extend_from_slice(&c);
                Ok(())
            });
            Run {
                result,
                output,
                callbacks: calls,
            }
        },
    }
}

fn gen_config(r: &mut Rng) -> (usize, ParallelGzConfig) {
    let threads = r.pick(&[2usize, 2, 3, 4, 8]);
    let mut cfg = ParallelGzConfig::default();
    cfg = cfg.set_min_parallel_bytes(0);
    cfg = cfg.set_chunk_compressed_bytes(r.pick(&[
        4_096usize, 4_100, 5_000, 8_192, 16_384, 33_333, 65_536, 262_144,
    ]));
    let c = cfg.chunk_compressed_bytes();
    cfg = cfg.set_min_chunk_bytes(r.pick(&[4_096usize, 4_096, c / 2, c, 65_536]));
    let default_markers = cfg.max_marker_symbols();
    cfg = cfg.set_max_marker_symbols(r.pick(&[default_markers, 0, 1, 1_024, 40_000, 1 << 20]));
    (threads, cfg)
}

#[derive(Default)]
struct Stats {
    cases: usize,
    full: usize,
    declined: usize,
    rejected: usize,
    peak_case_ms: u128,
    failures: Vec<String>,
}

impl Stats {
    fn finish(self, name: &str) {
        eprintln!(
            "{name}: {} cases, {} decoded, {} declined, {} rejected, slowest case {} ms",
            self.cases, self.full, self.declined, self.rejected, self.peak_case_ms
        );
        assert!(
            self.failures.is_empty(),
            "{name}: {} failing cases:\n{}",
            self.failures.len(),
            self.failures.join("\n")
        );
    }
}

/// Runs the decoder on `bytes` in every delivery mode and checks each run against the reference
/// outcome. The modes must agree on accepting, declining, or rejecting the input; the error of a
/// rejection may differ between runs, since chunks finish in any order.
fn check_case(
    stats: &mut Stats,
    desc: &str,
    bytes: &[u8],
    expected: &io::Result<Vec<u8>>,
    threads: usize,
    cfg: &ParallelGzConfig,
    api: Api,
) {
    check_sequential(stats, desc, bytes, expected);
    let path = tmp_path("case");
    std::fs::write(&path, bytes).unwrap();
    let mut outcomes = Vec::new();
    for mode in MODES {
        let cfg = cfg.clone().set_delivery_mode(mode);
        outcomes.push(check_mode(
            stats,
            desc,
            &path,
            bytes.len(),
            expected,
            threads,
            &cfg,
            api,
        ));
    }
    let _ = std::fs::remove_file(&path);
    if outcomes
        .iter()
        .flatten()
        .any(|o| Some(o) != outcomes[0].as_ref())
    {
        stats.failures.push(format!(
            "delivery modes disagree ({outcomes:?}): {desc} threads={threads} api={api:?}"
        ));
    }
}

/// Decodes `bytes` with the sequential `gz::Reader`, through an input buffer whose size depends
/// on the case so that members end at every position of a read, and checks it against the
/// reference outcome. Empty input is an empty stream for `gz::Reader` and an error for the
/// reference.
fn check_sequential(stats: &mut Stats, desc: &str, bytes: &[u8], expected: &io::Result<Vec<u8>>) {
    let cap = 1 + bytes.len() % 4093;
    let mut out = Vec::new();
    let run = catch_unwind(AssertUnwindSafe(|| {
        okazaki_bgzf::gz::Reader::new(io::BufReader::with_capacity(cap, bytes))
            .read_to_end(&mut out)
    }));
    let desc = format!("{desc} gz::Reader input_buffer={cap} len={}", bytes.len());
    match (run, expected) {
        (Err(_), _) => stats.failures.push(format!("PANIC: {desc}")),
        (Ok(Ok(_)), Ok(exp)) if out != *exp => stats.failures.push(format!(
            "gz::Reader wrong output (got {} bytes, expected {}): {desc}",
            out.len(),
            exp.len()
        )),
        (Ok(Ok(_)), Err(_)) if !bytes.is_empty() => stats
            .failures
            .push(format!("gz::Reader accepted rejected input: {desc}")),
        (Ok(Err(e)), Ok(_)) => stats
            .failures
            .push(format!("gz::Reader rejected valid input ({e}): {desc}")),
        _ => {},
    }
}

/// Outcome class of one decode: accepted, declined, or rejected.
#[derive(Debug, PartialEq, Eq)]
enum Outcome {
    Decoded,
    Declined,
    Rejected,
}

/// Runs the decoder on the file at `path` and checks it against the reference outcome; returns
/// the outcome class unless the decode panicked.
#[allow(clippy::too_many_arguments)]
fn check_mode(
    stats: &mut Stats,
    desc: &str,
    path: &Path,
    len: usize,
    expected: &io::Result<Vec<u8>>,
    threads: usize,
    cfg: &ParallelGzConfig,
    api: Api,
) -> Option<Outcome> {
    let desc = format!(
        "{desc} threads={threads} api={api:?} mode={:?} chunk={} min_chunk={} max_markers={} len={len}",
        cfg.delivery_mode(),
        cfg.chunk_compressed_bytes(),
        cfg.min_chunk_bytes(),
        cfg.max_marker_symbols(),
    );
    let t0 = Instant::now();
    let wd = Watchdog::start(desc.clone(), CASE_LIMIT);
    let run = catch_unwind(AssertUnwindSafe(|| decode(path, threads, cfg, api, None)));
    drop(wd);
    stats.peak_case_ms = stats.peak_case_ms.max(t0.elapsed().as_millis());
    stats.cases += 1;
    let Ok(run) = run else {
        stats.failures.push(format!("PANIC: {desc}"));
        return None;
    };
    let fail = |why: String| format!("{why}: {desc}");
    match (&run.result, expected) {
        (Ok(true), Ok(exp)) => {
            stats.full += 1;
            if run.output != *exp {
                let at = run
                    .output
                    .iter()
                    .zip(exp)
                    .position(|(a, b)| a != b)
                    .unwrap_or(run.output.len().min(exp.len()));
                stats.failures.push(fail(format!(
                    "wrong output (got {} bytes, expected {}, first difference at {at})",
                    run.output.len(),
                    exp.len()
                )));
            }
        },
        (Ok(true), Err(e)) => {
            stats.full += 1;
            stats
                .failures
                .push(fail(format!("accepted invalid input (reference: {e})")));
        },
        (Ok(false), _) => {
            stats.declined += 1;
            if std::env::var_os("OKAZAKI_FUZZ_VERBOSE").is_some() {
                eprintln!("declined: {desc}");
            }
            if run.callbacks != 0 {
                stats
                    .failures
                    .push(fail(format!("Ok(false) after {} callbacks", run.callbacks)));
            }
        },
        (Err(e), Ok(_)) => {
            stats.rejected += 1;
            stats
                .failures
                .push(fail(format!("rejected valid input: {e}")));
        },
        (Err(_), Err(_)) => stats.rejected += 1,
    }
    Some(match run.result {
        Ok(true) => Outcome::Decoded,
        Ok(false) => Outcome::Declined,
        Err(_) => Outcome::Rejected,
    })
}

// ============================================================================
// Randomized scenarios
// ============================================================================

/// Random valid single- and multi-member files (mixed block types, empty members, all header
/// flags, zero padding) decode to exactly the reference output.
#[test]
fn fuzz_valid_files_match_reference() {
    let mut stats = Stats::default();
    for it in 0..iters() {
        let seed = base_seed() ^ (it as u64).wrapping_mul(0xa24b_aed4_963e_e407);
        let mut r = Rng::new(seed);
        let f = gen_file(&mut r);
        let expected = reference(&f.bytes);
        assert!(
            expected.as_ref().is_ok_and(|e| *e == f.raw),
            "generator produced an invalid file (seed {seed:#x})"
        );
        let (threads, cfg) = gen_config(&mut r);
        let api = if r.chance(1, 4) {
            Api::Buffered
        } else {
            Api::Streaming
        };
        check_case(
            &mut stats,
            &format!(
                "valid seed={seed:#x} members={} first_member_raw={}",
                f.starts.len(),
                f.trailers[0] - f.starts[0]
            ),
            &f.bytes,
            &expected,
            threads,
            &cfg,
            api,
        );
    }
    stats.finish("fuzz_valid_files_match_reference");
}

/// Corrupted, truncated, extended, and trailer-damaged files are either decoded exactly like
/// the reference (when still valid) or rejected; never accepted with different data.
#[test]
fn fuzz_damaged_files_never_yield_wrong_data() {
    let mut stats = Stats::default();
    for it in 0..iters() * 2 {
        let seed = base_seed() ^ 0xda4a_6e00 ^ (it as u64).wrapping_mul(0x9fb2_1c65_1e98_df25);
        let mut r = Rng::new(seed);
        let f = gen_file(&mut r);
        let mut b = f.bytes.clone();
        let what = match r.below(9) {
            0 | 1 => {
                let at = r.below(b.len() as u64) as usize;
                b[at] ^= 1 + r.below(255) as u8;
                format!("byte flip at {at}")
            },
            2 => {
                // Inside the compressed data of a member, away from headers.
                let k = r.below(f.starts.len() as u64) as usize;
                let lo = f.starts[k] + 10;
                let hi = f.trailers[k];
                if hi <= lo {
                    continue;
                }
                let at = r.range(lo, hi - 1);
                b[at] ^= 1 << r.below(8);
                format!("bit flip in member {k} at {at}")
            },
            3 | 4 => {
                let n = r.below(b.len() as u64) as usize;
                b.truncate(n);
                format!("truncated to {n}")
            },
            5 => {
                let k = r.below(f.trailers.len() as u64) as usize;
                let at = f.trailers[k] + r.below(8) as usize;
                b[at] ^= 1 + r.below(255) as u8;
                format!("trailer byte {at} of member {k}")
            },
            6 => {
                let n = r.range(1, 40);
                let mut g: Vec<u8> = (0..n).map(|_| r.next() as u8).collect();
                if r.chance(1, 2) {
                    g[0] = 0x1f;
                    if n > 1 {
                        g[1] = 0x8b;
                    }
                } else if r.chance(1, 2) {
                    g[0] = 0;
                    g[n - 1] |= 1;
                }
                b.extend_from_slice(&g);
                format!("{n} trailing garbage bytes")
            },
            7 => {
                let at = r.below(b.len() as u64) as usize;
                b.remove(at);
                format!("removed byte {at}")
            },
            _ => {
                let at = r.below(b.len() as u64 + 1) as usize;
                b.insert(at, r.next() as u8);
                format!("inserted byte at {at}")
            },
        };
        let expected = reference(&b);
        let (threads, cfg) = gen_config(&mut r);
        check_case(
            &mut stats,
            &format!("damaged seed={seed:#x} ({what})"),
            &b,
            &expected,
            threads,
            &cfg,
            Api::Streaming,
        );
    }
    stats.finish("fuzz_damaged_files_never_yield_wrong_data");
}

/// An error returned by the sink or `on_chunk` is returned unchanged and never turns into
/// `Ok` or a fallback after callbacks ran.
#[test]
fn fuzz_sink_errors_propagate() {
    let mut failures = Vec::new();
    for it in 0..iters() {
        let seed = base_seed() ^ 0x51a4 ^ (it as u64).wrapping_mul(0xd6e8_feb8_6659_fd93);
        let mut r = Rng::new(seed);
        let f = gen_file(&mut r);
        let (threads, cfg) = gen_config(&mut r);
        let api = if r.chance(1, 2) {
            Api::Buffered
        } else {
            Api::Streaming
        };
        let fail_at = r.range(0, 6);
        let path = tmp_path("sink");
        std::fs::write(&path, &f.bytes).unwrap();
        for mode in MODES {
            let cfg = cfg.clone().set_delivery_mode(mode);
            let desc = format!(
                "sink seed={seed:#x} fail_at={fail_at} threads={threads} api={api:?} mode={mode:?}"
            );
            let wd = Watchdog::start(desc.clone(), CASE_LIMIT);
            let run = decode(&path, threads, &cfg, api, Some(fail_at));
            drop(wd);
            match &run.result {
                Ok(true) if run.output == f.raw => {},
                Ok(true) => failures.push(format!("wrong output: {desc}")),
                Ok(false) if run.callbacks == 0 => {},
                Ok(false) => failures.push(format!("Ok(false) after callbacks: {desc}")),
                Err(e) if e.to_string() == "injected sink failure" => {},
                Err(e) => failures.push(format!("unexpected error {e}: {desc}")),
            }
        }
        let _ = std::fs::remove_file(&path);
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

// ============================================================================
// Targeted cases
// ============================================================================

/// Moves the end of the first chunk across every byte around a member boundary
/// (end of DEFLATE data, trailer, next header, first DEFLATE bytes of the next member).
#[test]
fn window_edge_sweeps_member_boundary() {
    let mut r = Rng::new(base_seed() ^ 0xed6e);
    let a = gen_payload(&mut r, 300_000);
    let b = gen_payload(&mut r, 300_000);
    let c = gen_payload(&mut r, 20_000);
    let mut stats = Stats::default();
    for name_len in [0usize, 1] {
        let mut file = Vec::new();
        let mut raw = Vec::new();
        let mut boundaries = Vec::new();
        for (k, part) in [&a, &b, &c].into_iter().enumerate() {
            let mut h = vec![0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0, 0xff];
            if k == 0 && name_len > 0 {
                h[3] = 0x08;
                h.extend_from_slice(b"n\0");
            }
            file.extend_from_slice(&h);
            file.extend_from_slice(&deflate_final(part, 6));
            boundaries.push(file.len());
            file.extend_from_slice(&trailer(part));
            raw.extend_from_slice(part);
        }
        let expected = Ok(raw);
        let header_len = if name_len > 0 { 12 } else { 10 };
        for &bound in &boundaries[..2] {
            for threads in [3usize, 4] {
                for d in -6i64..=24 {
                    let limit = bound as i64 + d;
                    let sw = limit - header_len;
                    if sw <= 0 || sw % threads as i64 != 0 {
                        continue;
                    }
                    let chunk = (sw / threads as i64) as usize;
                    if chunk < 4_096 {
                        continue;
                    }
                    for max_markers in [64usize << 20, 0] {
                        let mut cfg =
                            ParallelGzConfig::default().set_delivery_mode(DeliveryMode::Resolve);
                        cfg = cfg.set_min_parallel_bytes(0);
                        cfg = cfg.set_chunk_compressed_bytes(chunk);
                        cfg = cfg.set_min_chunk_bytes(4_096);
                        cfg = cfg.set_max_marker_symbols(max_markers);
                        check_case(
                            &mut stats,
                            &format!("window edge at member boundary {bound}{d:+}"),
                            &file,
                            &expected,
                            threads,
                            &cfg,
                            Api::Streaming,
                        );
                    }
                }
            }
        }
    }
    stats.finish("window_edge_sweeps_member_boundary");
}

/// Many members whose sizes put member ends inside speculatively decoded chunks
/// (shortly after a sync point, before 32 KiB of history became concrete).
#[test]
fn member_ends_during_marker_phase() {
    let mut stats = Stats::default();
    for it in 0..iters().max(2) {
        let seed = base_seed() ^ 0x3a7 ^ (it as u64) << 20;
        let mut r = Rng::new(seed);
        let mut file = Vec::new();
        let mut raw = Vec::new();
        for _ in 0..r.range(8, 30) {
            let n = r.range(30_000, 120_000);
            let mut part = Vec::new();
            while part.len() < n {
                let k = r.range(1, 300);
                for _ in 0..k {
                    part.push(b"ACGT"[r.below(4) as usize]);
                }
                part.push(b'\n');
            }
            // Small sync-flushed pieces give block boundaries every few KiB, so split points
            // exist 24-32 KiB of output before a member's end.
            file.extend_from_slice(&[0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0, 0xff]);
            file.extend_from_slice(&small_pieces(&mut r, &part));
            file.extend_from_slice(&[0x03, 0x00]);
            file.extend_from_slice(&trailer(&part));
            raw.extend_from_slice(&part);
        }
        let expected = Ok(raw);
        for threads in [3usize, 4, 8] {
            for chunk in [4_096usize, 7_000, 12_000] {
                let mut cfg = ParallelGzConfig::default().set_delivery_mode(DeliveryMode::Resolve);
                cfg = cfg.set_min_parallel_bytes(0);
                cfg = cfg.set_chunk_compressed_bytes(chunk);
                cfg = cfg.set_min_chunk_bytes(4_096);
                cfg = cfg.set_max_marker_symbols(r.pick(&[64usize << 20, 0, 50_000]));
                check_case(
                    &mut stats,
                    &format!("marker-phase member ends seed={seed:#x}"),
                    &file,
                    &expected,
                    threads,
                    &cfg,
                    Api::Streaming,
                );
            }
        }
    }
    stats.finish("member_ends_during_marker_phase");
}

/// Stored and fixed-Huffman stretches without split points force sequential continuation
/// across several windows, followed by dynamic blocks where parallel decoding resumes.
#[test]
fn sequential_continuation_hands_back_to_parallel() {
    let mut stats = Stats::default();
    for it in 0..iters().max(2) {
        let seed = base_seed() ^ 0x5e9 ^ (it as u64) << 24;
        let mut r = Rng::new(seed);
        let mut raw = Vec::new();
        let mut body = Vec::new();
        for k in 0..6 {
            let n = r.range(50_000, 250_000);
            let part = gen_payload(&mut r, n);
            match if k == 0 { 0 } else { (k + it) % 3 } {
                0 => body.extend_from_slice(&small_pieces(&mut r, &part)),
                1 => body.extend_from_slice(&stored(&mut r, &part)),
                _ => body.extend_from_slice(&fixed_huffman(&mut r, &part)),
            }
            raw.extend_from_slice(&part);
        }
        body.extend_from_slice(&[0x03, 0x00]);
        let mut file = vec![0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0, 0xff];
        file.extend_from_slice(&body);
        file.extend_from_slice(&trailer(&raw));
        let expected = Ok(raw);
        for threads in [3usize, 4, 8] {
            let mut cfg = ParallelGzConfig::default().set_delivery_mode(DeliveryMode::Resolve);
            cfg = cfg.set_min_parallel_bytes(0);
            cfg = cfg.set_chunk_compressed_bytes(r.pick(&[4_096usize, 10_000, 30_000]));
            cfg = cfg.set_min_chunk_bytes(4_096);
            cfg = cfg.set_max_marker_symbols(r.pick(&[64usize << 20, 0, 50_000]));
            check_case(
                &mut stats,
                &format!("sequential hand-off seed={seed:#x}"),
                &file,
                &expected,
                threads,
                &cfg,
                Api::Streaming,
            );
        }
    }
    stats.finish("sequential_continuation_hands_back_to_parallel");
}

/// Run-heavy data with symbol caps down to zero: chunks end early, at a cap of zero after their
/// first block or decoder pause, and the rest of their range is decoded once the preceding
/// output is known.
#[test]
fn marker_budget_pause_path() {
    let mut stats = Stats::default();
    let mut r = Rng::new(base_seed() ^ 0x9a05e);
    let mut raw = Vec::new();
    while raw.len() < sized(3_000_000) {
        let b = r.next() as u8;
        let n = r.range(1, 5_000);
        raw.resize(raw.len() + n, b);
        if r.chance(1, 4) {
            for _ in 0..r.range(1, 2_000) {
                raw.push(r.next() as u8);
            }
        }
    }
    for level in [1u32, 6, 9] {
        let mut file = vec![0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0, 0xff];
        let lead = 100_000;
        file.extend_from_slice(&small_pieces(&mut r, &raw[..lead]));
        file.extend_from_slice(&deflate_final(&raw[lead..], level));
        file.extend_from_slice(&trailer(&raw));
        let expected = Ok(raw.clone());
        for threads in [3usize, 4, 8] {
            for max_markers in [0usize, 1, 10_000] {
                let mut cfg = ParallelGzConfig::default().set_delivery_mode(DeliveryMode::Resolve);
                cfg = cfg.set_min_parallel_bytes(0);
                cfg = cfg.set_chunk_compressed_bytes(4_096);
                cfg = cfg.set_min_chunk_bytes(4_096);
                cfg = cfg.set_max_marker_symbols(max_markers);
                check_case(
                    &mut stats,
                    &format!("marker pause level={level}"),
                    &file,
                    &expected,
                    threads,
                    &cfg,
                    Api::Streaming,
                );
            }
        }
    }
    stats.finish("marker_budget_pause_path");
}

fn external_gzip(cmd: &str, args: &[&str], raw: &[u8]) -> Option<Vec<u8>> {
    let mut child = std::process::Command::new(cmd)
        .args(args)
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::null())
        .spawn()
        .ok()?;
    let mut stdin = child.stdin.take()?;
    let data = raw.to_vec();
    let writer = std::thread::spawn(move || {
        let _ = stdin.write_all(&data);
    });
    let out = child.wait_with_output().ok()?;
    writer.join().ok()?;
    out.status.success().then_some(out.stdout)
}

/// Output of the `gzip` and `pigz` command-line tools (skipped when not installed).
#[test]
fn external_gzip_and_pigz_outputs_match() {
    let mut stats = Stats::default();
    let mut r = Rng::new(base_seed() ^ 0xe47);
    let raw = gen_payload(&mut r, sized(1_500_000));
    let tools: &[(&str, &[&str])] = &[
        ("gzip", &["-c", "-1"]),
        ("gzip", &["-c", "-6"]),
        ("gzip", &["-c", "-9"]),
        ("pigz", &["-c", "-p", "4", "-0"]),
        ("pigz", &["-c", "-p", "4", "-1", "-b", "32"]),
        ("pigz", &["-c", "-p", "4", "-6"]),
        ("pigz", &["-c", "-p", "4", "-9", "-i", "-b", "64"]),
        ("pigz", &["-c", "-p", "4", "-6", "--rsyncable"]),
    ];
    for (cmd, args) in tools {
        let Some(gz) = external_gzip(cmd, args, &raw) else {
            eprintln!("skipping {cmd} {args:?}: not available");
            continue;
        };
        // Also as a multi-member file with a second, small member.
        let mut multi = gz.clone();
        multi.extend_from_slice(&gz[..]);
        let mut raw2 = raw.clone();
        raw2.extend_from_slice(&raw);
        for (bytes, exp) in [(&gz, &raw), (&multi, &raw2)] {
            let expected = reference(bytes);
            assert!(expected.as_ref().is_ok_and(|e| e == exp));
            for threads in [2usize, 4] {
                for chunk in [4_096usize, 40_000] {
                    let mut cfg = ParallelGzConfig::default();
                    cfg = cfg.set_min_parallel_bytes(0);
                    cfg = cfg.set_chunk_compressed_bytes(chunk);
                    cfg = cfg.set_min_chunk_bytes(4_096);
                    check_case(
                        &mut stats,
                        &format!("{cmd} {args:?}"),
                        bytes,
                        &expected,
                        threads,
                        &cfg,
                        Api::Streaming,
                    );
                }
            }
        }
    }
    stats.finish("external_gzip_and_pigz_outputs_match");
}

/// CRC-32 values combined across chunks, windows, and many members (including empty ones).
#[test]
fn crc_combine_across_many_members() {
    let mut stats = Stats::default();
    let mut r = Rng::new(base_seed() ^ 0xc2c);
    let mut file = Vec::new();
    let mut raw = Vec::new();
    for k in 0..sized(200) {
        let n = if k % 7 == 0 { 0 } else { r.range(1, 40_000) };
        let part = gen_payload(&mut r, n);
        let (m, _) = gzip_member(&mut r, &part, true, false);
        file.extend_from_slice(&m);
        raw.extend_from_slice(&part);
    }
    let expected = reference(&file);
    assert!(expected.as_ref().is_ok_and(|e| *e == raw));
    for threads in [3usize, 4, 8] {
        for chunk in [4_096usize, 20_000] {
            let mut cfg = ParallelGzConfig::default();
            cfg = cfg.set_min_parallel_bytes(0);
            cfg = cfg.set_chunk_compressed_bytes(chunk);
            cfg = cfg.set_min_chunk_bytes(4_096);
            check_case(
                &mut stats,
                "many members",
                &file,
                &expected,
                threads,
                &cfg,
                Api::Streaming,
            );
        }
    }
    stats.finish("crc_combine_across_many_members");
}

/// A single member of more than 4 GiB of zeros: ISIZE holds the length modulo 2^32.
/// Takes several seconds; enabled with `OKAZAKI_FUZZ_HEAVY=1`.
#[test]
fn isize_wraps_past_4_gib() {
    if std::env::var_os("OKAZAKI_FUZZ_HEAVY").is_none() {
        eprintln!("isize_wraps_past_4_gib: set OKAZAKI_FUZZ_HEAVY=1 to run");
        return;
    }
    const PIECE: usize = 64 << 20;
    const REPEAT: usize = 65; // 4.06 GiB
    let zeros = vec![0u8; PIECE];
    let seg = deflate_flushed(&zeros, 6);
    let mut crc = flate2::Crc::new();
    for _ in 0..REPEAT {
        crc.update(&zeros);
    }
    let total = (PIECE * REPEAT) as u64;
    let mut file = vec![0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0, 0xff];
    for _ in 0..REPEAT {
        file.extend_from_slice(&seg);
    }
    file.extend_from_slice(&[0x03, 0x00]);
    file.extend_from_slice(&crc.sum().to_le_bytes());
    file.extend_from_slice(&(total as u32).to_le_bytes());
    let path = tmp_path("isize");
    std::fs::write(&path, &file).unwrap();

    struct Count;
    impl ParallelGzSink<(u64, bool)> for Count {
        fn init_chunk(&self, _i: usize, _o: bool) -> (u64, bool) {
            (0, false)
        }

        fn on_slab(&self, st: &mut (u64, bool), b: &[u8]) -> io::Result<()> {
            st.0 += b.len() as u64;
            st.1 |= b.iter().any(|&x| x != 0);
            Ok(())
        }
    }
    for (threads, mode) in [3usize, 4].into_iter().flat_map(|t| MODES.map(|m| (t, m))) {
        std::fs::write(&path, &file).unwrap();
        let mut cfg = ParallelGzConfig::default();
        cfg = cfg.set_delivery_mode(mode);
        cfg = cfg.set_min_parallel_bytes(0);
        cfg = cfg.set_chunk_compressed_bytes(256 << 10);
        cfg = cfg.set_min_chunk_bytes(4_096);
        let mut n = 0u64;
        let mut nonzero = false;
        let wd = Watchdog::start("isize wrap".into(), Duration::from_secs(600));
        let ok = decompress_file_parallel_streaming_with_config(
            &path,
            &pool(threads),
            &cfg,
            &Count,
            |res, _| {
                for c in res {
                    n += c.0;
                    nonzero |= c.1;
                }
                Ok(())
            },
        );
        drop(wd);
        assert!(ok.unwrap(), "declined");
        assert_eq!(n, total);
        assert!(!nonzero);

        // Wrong ISIZE (off by exactly 2^32 is indistinguishable; off by one must fail).
        let mut bad = file.clone();
        let l = bad.len();
        bad[l - 4..].copy_from_slice(&((total as u32).wrapping_add(1)).to_le_bytes());
        std::fs::write(&path, &bad).unwrap();
        let r = decompress_file_parallel_streaming_with_config(
            &path,
            &pool(threads),
            &cfg,
            &Count,
            |_, _| Ok(()),
        );
        assert!(r.is_err(), "wrong ISIZE accepted");
    }
    let _ = std::fs::remove_file(&path);
}

/// Incompressible data stored verbatim offers no true split points, so every candidate the
/// sync-point finder accepts there is a false positive. Large inputs; enabled with
/// `OKAZAKI_FUZZ_HEAVY=1` (size in MiB via `OKAZAKI_FUZZ_STORED_MIB`, default 256).
#[test]
fn stored_random_data_yields_no_false_split_points() {
    if std::env::var_os("OKAZAKI_FUZZ_HEAVY").is_none() {
        eprintln!(
            "stored_random_data_yields_no_false_split_points: set OKAZAKI_FUZZ_HEAVY=1 to run"
        );
        return;
    }
    let mib = env_usize("OKAZAKI_FUZZ_STORED_MIB", 256);
    let mut r = Rng::new(base_seed() ^ 0x5701ed);
    let mut raw = fastq_like(&mut r, 200_000, 0);
    let lead = raw.len();
    raw.extend((0..mib << 20).map(|_| r.next() as u8));
    let mid = raw.len();
    raw.extend_from_slice(&fastq_like(&mut r, 200_000, 0));
    let mut file = vec![0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0, 0xff];
    file.extend_from_slice(&small_pieces(&mut r, &raw[..lead]));
    file.extend_from_slice(&stored(&mut r, &raw[lead..mid]));
    file.extend_from_slice(&deflate_final(&raw[mid..], 6));
    file.extend_from_slice(&trailer(&raw));
    let expected = Ok(raw);
    let mut stats = Stats::default();
    for (threads, chunk) in [
        (8usize, 4_096usize),
        (8, 65_536),
        (16, 1 << 20),
        (4, 300_000),
    ] {
        let mut cfg = ParallelGzConfig::default();
        cfg = cfg.set_min_parallel_bytes(0);
        cfg = cfg.set_chunk_compressed_bytes(chunk);
        cfg = cfg.set_min_chunk_bytes(4_096);
        check_case(
            &mut stats,
            "stored random",
            &file,
            &expected,
            threads,
            &cfg,
            Api::Streaming,
        );
    }
    stats.finish("stored_random_data_yields_no_false_split_points");
}

/// Peak resident memory stays bounded when a member is followed by a long run of zero
/// padding: a 400 KB single-member file followed by 512 MiB of zero padding.
///
/// The measurement runs in a child process executing only this test, so that the process
/// high-water mark is not shared with concurrently running tests.
#[cfg(target_os = "linux")]
#[test]
fn long_zero_padding_memory() {
    const CHILD: &str = "OKAZAKI_ZERO_PADDING_CHILD";
    if std::env::var_os(CHILD).is_none() {
        let status = std::process::Command::new(std::env::current_exe().unwrap())
            .args(["--exact", "long_zero_padding_memory", "--test-threads=1"])
            .env(CHILD, "1")
            .status()
            .unwrap();
        assert!(status.success(), "child process failed: {status}");
        return;
    }
    fn hwm_kib() -> u64 {
        let s = std::fs::read_to_string("/proc/self/status").unwrap();
        s.lines()
            .find_map(|l| l.strip_prefix("VmHWM:"))
            .and_then(|v| v.trim().trim_end_matches("kB").trim().parse().ok())
            .unwrap()
    }
    let mut r = Rng::new(base_seed() ^ 0x2e40);
    let raw = fastq_like(&mut r, 400_000, 0);
    let mut file = vec![0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0, 0xff];
    file.extend_from_slice(&small_pieces(&mut r, &raw));
    file.extend_from_slice(&[0x03, 0x00]);
    file.extend_from_slice(&trailer(&raw));
    let path = tmp_path("zero_pad");
    {
        let mut f = std::fs::File::create(&path).unwrap();
        f.write_all(&file).unwrap();
        f.set_len(file.len() as u64 + (512 << 20)).unwrap();
    }
    drop(file);
    let before = hwm_kib();
    let mut cfg = ParallelGzConfig::default();
    cfg = cfg.set_min_parallel_bytes(0);
    cfg = cfg.set_chunk_compressed_bytes(16_384);
    cfg = cfg.set_min_chunk_bytes(4_096);
    let mut n = 0usize;
    let ok = decompress_file_parallel_with_config(&path, &pool(4), &cfg, |c| {
        n += c.len();
        Ok(())
    });
    let after = hwm_kib();
    let _ = std::fs::remove_file(&path);
    eprintln!("zero padding 512 MiB: result {ok:?}, peak RSS {before} KiB -> {after} KiB");
    assert!(ok.unwrap());
    assert_eq!(n, raw.len());
    assert!(
        after.saturating_sub(before) < 64 << 10,
        "peak RSS grew by {} KiB",
        after - before
    );
}
