//! Correctness tests for the speculative parallel plain-gzip decoder.
//!
//! A small [`ParallelGzConfig`] makes every scenario span many chunks on a few MiB. Every decode
//! runs in each [`DeliveryMode`]; the modes must agree on the result, the error, and the output.
#![cfg(feature = "parallel-gz")]

use std::io::{self, Write};
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

use flate2::write::{DeflateEncoder, GzEncoder};
use okazaki_bgzf::parallel_gz::{
    DeliveryMode, ParallelGzConfig, ParallelGzSink, decompress_file_parallel_streaming_with_config,
    decompress_file_parallel_with_config,
};

const MODES: [DeliveryMode; 3] = [
    DeliveryMode::Resolve,
    DeliveryMode::Redecode,
    DeliveryMode::Auto,
];

/// Asserts that two decodes of the same file agree: the same result or error, and the same
/// output.
fn assert_same_outcome(a: &io::Result<bool>, a_out: &[u8], b: &io::Result<bool>, b_out: &[u8]) {
    match (a, b) {
        (Ok(x), Ok(y)) => {
            assert_eq!(x, y, "modes disagree on the result");
            assert!(a_out == b_out, "modes disagree on the output");
        },
        (Err(x), Err(y)) => {
            assert_eq!(x.kind(), y.kind(), "{x} / {y}");
            assert_eq!(x.to_string(), y.to_string(), "modes disagree on the error");
        },
        (x, y) => panic!("modes disagree: {x:?} / {y:?}"),
    }
}

/// Small chunks, in `Resolve` unless a test sets another mode: the default `Auto` would pick
/// `Redecode` for some test data and leave `Resolve` without coverage.
fn small_config() -> ParallelGzConfig {
    let mut cfg = ParallelGzConfig::default().set_delivery_mode(DeliveryMode::Resolve);
    cfg = cfg.set_min_parallel_bytes(0);
    cfg = cfg.set_chunk_compressed_bytes(256 << 10);
    cfg = cfg.set_min_chunk_bytes(64 << 10);
    cfg
}

fn pool(n: usize) -> Arc<rayon::ThreadPool> {
    Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap(),
    )
}

/// Pseudo-random FASTQ text (random bases and qualities compress with Dynamic Huffman blocks).
fn fastq_text(seed: u64, target: usize) -> Vec<u8> {
    let mut x = seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1;
    let mut next = move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x
    };
    let mut out = Vec::with_capacity(target + 512);
    let mut i = 0u64;
    while out.len() < target {
        let len = 100 + (next() % 200) as usize;
        out.extend_from_slice(format!("@read{seed}_{i}\n").as_bytes());
        for _ in 0..len {
            out.push(b"ACGT"[(next() & 3) as usize]);
        }
        out.extend_from_slice(b"\n+\n");
        for _ in 0..len {
            out.push(b'!' + (next() % 41) as u8);
        }
        out.push(b'\n');
        i += 1;
    }
    out
}

fn gz_member(raw: &[u8], level: u32) -> Vec<u8> {
    let mut e = GzEncoder::new(Vec::new(), flate2::Compression::new(level));
    e.write_all(raw).unwrap();
    e.finish().unwrap()
}

/// Raw DEFLATE data for `raw` ending in a sync flush (non-final, byte aligned).
fn deflate_sync_flushed(raw: &[u8], level: u32) -> Vec<u8> {
    let mut e = DeflateEncoder::new(Vec::new(), flate2::Compression::new(level));
    e.write_all(raw).unwrap();
    e.flush().unwrap();
    e.get_ref().clone()
}

/// Non-final stored DEFLATE blocks (byte aligned) carrying `raw`.
fn stored_blocks(raw: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(raw.len() + raw.len() / 65_535 * 5 + 5);
    for part in raw.chunks(65_535) {
        let len = part.len() as u16;
        out.push(0x00);
        out.extend_from_slice(&len.to_le_bytes());
        out.extend_from_slice(&(!len).to_le_bytes());
        out.extend_from_slice(part);
    }
    out
}

/// Wraps already-encoded DEFLATE data into one gzip member.
fn gzip_wrap(deflate: &[u8], raw: &[u8]) -> Vec<u8> {
    let mut out = vec![0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0x00, 0xff];
    out.extend_from_slice(deflate);
    let mut crc = flate2::Crc::new();
    crc.update(raw);
    out.extend_from_slice(&crc.sum().to_le_bytes());
    out.extend_from_slice(&(raw.len() as u32).to_le_bytes());
    out
}

fn tmp_file(name: &str, bytes: &[u8]) -> PathBuf {
    let dir = std::env::temp_dir().join("okazaki_parallel_gz_tests");
    std::fs::create_dir_all(&dir).unwrap();
    let p = dir.join(name);
    std::fs::write(&p, bytes).unwrap();
    p
}

/// Sink that keeps every chunk's bytes so the stream can be reassembled in `on_seams`.
struct CollectSink {
    slabs: AtomicUsize,
    /// Number of `on_seams` calls so far.
    windows: AtomicUsize,
    /// Reject every slab once this many slabs have been accepted.
    fail_from_slab: Option<usize>,
}

impl ParallelGzSink<Vec<u8>> for CollectSink {
    fn init_chunk(&self, _chunk_idx: usize, _origin: bool) -> Vec<u8> {
        Vec::new()
    }

    fn on_slab(&self, state: &mut Vec<u8>, bytes: &[u8]) -> io::Result<()> {
        let seen = self.slabs.fetch_add(1, Ordering::SeqCst);
        if self.fail_from_slab.is_some_and(|k| seen >= k) {
            return Err(io::Error::other("sink rejected slab"));
        }
        state.extend_from_slice(bytes);
        Ok(())
    }
}

struct StreamingRun {
    result: io::Result<bool>,
    output: Vec<u8>,
    slab_calls: usize,
    seam_calls: usize,
}

/// Runs [`run_streaming_in`] in every delivery mode, checks that the modes agree, and returns
/// the run of the first mode.
fn run_streaming(
    path: &PathBuf,
    threads: usize,
    cfg: &ParallelGzConfig,
    fail_from_slab: Option<usize>,
) -> StreamingRun {
    let mut runs = MODES.map(|mode| {
        let cfg = cfg.clone().set_delivery_mode(mode);
        run_streaming_in(path, threads, &cfg, fail_from_slab)
    });
    for run in &runs[1..] {
        assert_same_outcome(&runs[0].result, &runs[0].output, &run.result, &run.output);
        if matches!(run.result, Ok(false)) {
            assert_eq!(
                run.slab_calls + run.seam_calls,
                0,
                "Ok(false) after callbacks"
            );
        }
    }
    std::mem::replace(
        &mut runs[0],
        StreamingRun {
            result: Ok(false),
            output: Vec::new(),
            slab_calls: 0,
            seam_calls: 0,
        },
    )
}

fn run_streaming_in(
    path: &PathBuf,
    threads: usize,
    cfg: &ParallelGzConfig,
    fail_from_slab: Option<usize>,
) -> StreamingRun {
    let sink = CollectSink {
        slabs: AtomicUsize::new(0),
        windows: AtomicUsize::new(0),
        fail_from_slab,
    };
    let mut output = Vec::new();
    let mut seam_calls = 0usize;
    let result = decompress_file_parallel_streaming_with_config(
        path,
        &pool(threads),
        cfg,
        &sink,
        |res, _| {
            seam_calls += 1;
            sink.windows.fetch_add(1, Ordering::SeqCst);
            for r in res {
                output.extend_from_slice(&r);
            }
            Ok(())
        },
    );
    StreamingRun {
        result,
        output,
        slab_calls: sink.slabs.load(Ordering::SeqCst),
        seam_calls,
    }
}

/// Decodes into one buffer in every delivery mode, checks that the modes agree, and returns
/// the outcome.
fn run_buffered(
    path: &PathBuf,
    threads: usize,
    cfg: &ParallelGzConfig,
) -> (io::Result<bool>, Vec<u8>) {
    let mut runs = MODES.map(|mode| {
        let cfg = cfg.clone().set_delivery_mode(mode);
        let mut out = Vec::new();
        let r = decompress_file_parallel_with_config(path, &pool(threads), &cfg, |c| {
            out.extend_from_slice(&c);
            Ok(())
        });
        (r, out)
    });
    for (r, out) in &runs[1..] {
        assert_same_outcome(&runs[0].0, &runs[0].1, r, out);
    }
    std::mem::replace(&mut runs[0], (Ok(false), Vec::new()))
}

/// Asserts the decoder either produced exactly `expected` or declined before any callback.
fn assert_exact_or_untouched(run: &StreamingRun, expected: &[u8], what: &str) {
    match &run.result {
        Ok(true) => assert!(run.output == expected, "{what}: output differs from input"),
        Ok(false) => assert_eq!(
            run.slab_calls + run.seam_calls,
            0,
            "{what}: Ok(false) after callbacks were invoked"
        ),
        Err(e) => panic!("{what}: valid gzip rejected: {e}"),
    }
}

#[test]
fn single_member_spanning_many_windows_matches_input() {
    let raw = fastq_text(1, 6 << 20);
    let path = tmp_file("single.gz", &gz_member(&raw, 6));
    let run = run_streaming(&path, 4, &small_config(), None);
    assert!(run.result.unwrap());
    assert!(run.seam_calls > 2, "expected several chunks");
    assert!(run.output == raw);
    let (r, out) = run_buffered(&path, 4, &small_config());
    assert!(r.unwrap());
    assert!(out == raw);
}

#[test]
fn tiny_fixed_huffman_trailing_member_is_decoded() {
    let raw = fastq_text(2, 4 << 20);
    let tail = b"@t\nA\n+\nI\n";
    let mut file = gz_member(&raw, 6);
    file.extend_from_slice(&gz_member(tail, 6));
    let path = tmp_file("tiny_tail.gz", &file);
    let mut expected = raw;
    expected.extend_from_slice(tail);
    for threads in [3, 4] {
        let run = run_streaming(&path, threads, &small_config(), None);
        assert_exact_or_untouched(&run, &expected, "tiny trailing member");
        assert!(
            run.result.unwrap(),
            "multi-member file left the parallel path"
        );
        let (r, out) = run_buffered(&path, threads, &small_config());
        assert!(r.unwrap());
        assert!(out == expected);
    }
}

#[test]
fn zero_padding_after_last_member_is_accepted() {
    let raw = fastq_text(3, 4 << 20);
    let mut file = gz_member(&raw, 6);
    file.extend_from_slice(&[0u8; 16]);
    let path = tmp_file("zero_pad.gz", &file);
    let run = run_streaming(&path, 4, &small_config(), None);
    assert_exact_or_untouched(&run, &raw, "zero padding");
    assert!(run.result.unwrap());
}

/// A member followed by bytes that the file ends in: the parallel decoder reports the same
/// error kind as the sequential `gz::Reader`, `UnexpectedEof` for the start of a valid gzip
/// header cut short, including inside an optional field, and `InvalidData` for other bytes,
/// which both detect as zlib does: the magic bytes once both are read, and the compression
/// method with the flags once both are read.
#[test]
fn bytes_after_last_member_error_like_sequential_reader() {
    let raw = fastq_text(81, 6 << 20);
    let member = gz_member(&raw, 6);
    let tails: [(&str, &[u8], io::ErrorKind); 8] = [
        ("magic", &[0x1f], io::ErrorKind::UnexpectedEof),
        ("method", &[0x1f, 0x8b, 0x07], io::ErrorKind::UnexpectedEof),
        (
            "fixed_header",
            &[0x1f, 0x8b, 0x08, 0, 0],
            io::ErrorKind::UnexpectedEof,
        ),
        ("short_garbage", &[0x1f, 0x8c], io::ErrorKind::InvalidData),
        (
            "short_flags",
            &[0x1f, 0x8b, 0x08, 0x20],
            io::ErrorKind::InvalidData,
        ),
        (
            "name",
            &[0x1f, 0x8b, 0x08, 0x08, 0, 0, 0, 0, 0, 0xff, b'n'],
            io::ErrorKind::UnexpectedEof,
        ),
        ("garbage", b"not a gzip member", io::ErrorKind::InvalidData),
        (
            "reserved_flags",
            &[0x1f, 0x8b, 0x08, 0xe0, 0, 0, 0, 0, 0, 0xff, 0, 0],
            io::ErrorKind::InvalidData,
        ),
    ];
    for (name, tail, kind) in tails {
        let file = [member.as_slice(), tail].concat();
        let path = tmp_file(&format!("tail_{name}.gz"), &file);
        let mut sequential =
            okazaki_bgzf::gz::Reader::new(io::BufReader::new(std::fs::File::open(&path).unwrap()));
        let seq_err = io::Read::read_to_end(&mut sequential, &mut Vec::new()).unwrap_err();
        assert_eq!(seq_err.kind(), kind, "{name}: sequential {seq_err}");
        let (r, _) = run_buffered(&path, 4, &small_config());
        let err = r.unwrap_err();
        assert_eq!(err.kind(), kind, "{name}: parallel {err}");
        let _ = std::fs::remove_file(&path);
    }
}

#[test]
fn trailing_garbage_after_last_member_is_an_error() {
    let raw = fastq_text(4, 2 << 20);
    let mut file = gz_member(&raw, 6);
    file.extend_from_slice(b"garbage!");
    let path = tmp_file("garbage.gz", &file);
    let run = run_streaming(&path, 4, &small_config(), None);
    assert!(run.result.is_err());
}

#[test]
fn member_boundaries_after_first_window_stay_parallel() {
    let parts: Vec<Vec<u8>> = (0..4).map(|i| fastq_text(10 + i, 2 << 20)).collect();
    let mut file = Vec::new();
    for p in &parts {
        file.extend_from_slice(&gz_member(p, 6));
    }
    let expected = parts.concat();
    let path = tmp_file("multi.gz", &file);
    for threads in [3, 4] {
        let run = run_streaming(&path, threads, &small_config(), None);
        assert!(run.result.unwrap(), "valid multi-member gzip rejected");
        assert!(run.output == expected);
        let (r, out) = run_buffered(&path, threads, &small_config());
        assert!(r.unwrap());
        assert!(out == expected);
    }
}

#[test]
fn corrupt_crc_of_inner_member_is_an_error() {
    let a = fastq_text(20, 2 << 20);
    let b = fastq_text(21, 2 << 20);
    let mut file = gz_member(&a, 6);
    let crc_at = file.len() - 8;
    file[crc_at] ^= 0xff;
    file.extend_from_slice(&gz_member(&b, 6));
    let path = tmp_file("bad_inner_crc.gz", &file);
    for threads in [3, 4] {
        let run = run_streaming(&path, threads, &small_config(), None);
        let e = run
            .result
            .expect_err("corrupt inner member CRC-32 accepted");
        assert!(e.to_string().contains("CRC-32 mismatch"), "{e}");
        let (r, _) = run_buffered(&path, threads, &small_config());
        assert!(r.is_err());
    }
}

#[test]
fn corrupt_isize_of_last_member_is_an_error() {
    let a = fastq_text(23, 2 << 20);
    let b = fastq_text(24, 2 << 20);
    let mut file = gz_member(&a, 6);
    file.extend_from_slice(&gz_member(&b, 6));
    let n = file.len();
    file[n - 4] ^= 0x01;
    let path = tmp_file("bad_last_isize.gz", &file);
    for threads in [3, 4] {
        let run = run_streaming(&path, threads, &small_config(), None);
        let e = run.result.expect_err("corrupt ISIZE accepted");
        assert!(e.to_string().contains("ISIZE mismatch"), "{e}");
    }
}

#[test]
fn truncated_file_is_an_error() {
    let raw = fastq_text(22, 3 << 20);
    let file = gz_member(&raw, 6);
    for cut in [4096, 5] {
        let path = tmp_file("truncated.gz", &file[..file.len() - cut]);
        for threads in [3, 4] {
            let run = run_streaming(&path, threads, &small_config(), None);
            assert!(
                run.result.is_err() || matches!(run.result, Ok(false)) && run.slab_calls == 0,
                "truncated gzip accepted"
            );
        }
    }
}

/// One member whose middle part uses stored blocks (no Dynamic-Huffman split points) after
/// several splittable windows: decoding must continue sequentially from the exact position
/// instead of reporting a fallback after output was delivered.
#[test]
fn unsplittable_region_after_first_window_continues() {
    let a = fastq_text(30, 3 << 20);
    let b = fastq_text(31, 2 << 20);
    let c = fastq_text(32, 3 << 20);
    let mut deflate = deflate_sync_flushed(&a, 6);
    deflate.extend_from_slice(&stored_blocks(&b));
    deflate.extend_from_slice(&deflate_sync_flushed(&c[..c.len() / 2], 1));
    let mut e = DeflateEncoder::new(Vec::new(), flate2::Compression::new(6));
    e.write_all(&c[c.len() / 2..]).unwrap();
    deflate.extend_from_slice(&e.finish().unwrap());
    let raw = [a, b, c].concat();
    let path = tmp_file("stored_gap.gz", &gzip_wrap(&deflate, &raw));
    for threads in [3, 4] {
        let run = run_streaming(&path, threads, &small_config(), None);
        assert!(run.result.unwrap());
        assert!(run.output == raw);
        let (r, out) = run_buffered(&path, threads, &small_config());
        assert!(r.unwrap());
        assert!(out == raw);
    }
}

#[test]
fn unsplittable_first_window_declines_without_callbacks() {
    let raw = fastq_text(40, 2 << 20);
    let path = tmp_file("stored_only.gz", &gz_member(&raw, 0));
    let run = run_streaming(&path, 4, &small_config(), None);
    assert!(matches!(run.result, Ok(false)));
    assert_eq!(run.slab_calls + run.seam_calls, 0);
}

#[test]
fn sink_error_is_returned_unchanged() {
    let raw = fastq_text(50, 4 << 20);
    let path = tmp_file("sink_err.gz", &gz_member(&raw, 6));
    // The output spans more than three slabs, so both cases reach a rejecting sink call.
    for fail_from_slab in [0, 3] {
        let run = run_streaming(&path, 4, &small_config(), Some(fail_from_slab));
        let err = run.result.expect_err("sink error swallowed");
        assert_eq!(err.to_string(), "sink rejected slab");
    }
}

#[test]
fn seam_callback_error_is_returned_unchanged() {
    let raw = fastq_text(51, 4 << 20);
    let path = tmp_file("seam_err.gz", &gz_member(&raw, 6));
    for mode in MODES {
        let sink = CollectSink {
            slabs: AtomicUsize::new(0),
            windows: AtomicUsize::new(0),
            fail_from_slab: None,
        };
        let mut calls = 0;
        let r = decompress_file_parallel_streaming_with_config(
            &path,
            &pool(4),
            &small_config().set_delivery_mode(mode),
            &sink,
            |_, _| {
                calls += 1;
                if calls == 2 {
                    return Err(io::Error::other("stop at second window"));
                }
                Ok(())
            },
        );
        assert_eq!(r.unwrap_err().to_string(), "stop at second window");
    }
}

#[test]
fn long_header_name_declines_or_decodes() {
    let raw = fastq_text(60, 2 << 20);
    let gz = gz_member(&raw, 6);
    // Rebuild the member with FNAME (100 KiB) and a valid FHCRC.
    let mut file = vec![0x1f, 0x8b, 0x08, 0x08 | 0x02, 0, 0, 0, 0, 0x00, 0xff];
    file.extend(std::iter::repeat_n(b'n', 100 << 10));
    file.push(0);
    let mut crc = flate2::Crc::new();
    crc.update(&file);
    file.extend_from_slice(&((crc.sum() & 0xffff) as u16).to_le_bytes());
    file.extend_from_slice(&gz[10..]);
    let path = tmp_file("long_name.gz", &file);
    let run = run_streaming(&path, 4, &small_config(), None);
    assert_exact_or_untouched(&run, &raw, "long FNAME");

    // A short name with a valid header CRC decodes on the parallel path.
    let mut file = vec![0x1f, 0x8b, 0x08, 0x08 | 0x02, 0, 0, 0, 0, 0x00, 0xff];
    file.extend_from_slice(b"reads.fq\0");
    let mut crc = flate2::Crc::new();
    crc.update(&file);
    file.extend_from_slice(&((crc.sum() & 0xffff) as u16).to_le_bytes());
    file.extend_from_slice(&gz[10..]);
    let path = tmp_file("short_name.gz", &file);
    let run = run_streaming(&path, 4, &small_config(), None);
    assert!(run.result.unwrap());
    assert!(run.output == raw);
}

/// Long zero runs expand about a thousandfold, so the symbol cap ends chunks early.
#[test]
fn run_heavy_data_decodes_with_bounded_markers() {
    let mut raw = vec![0u8; 24 << 20];
    raw.extend_from_slice(&fastq_text(70, 1 << 20));
    let path = tmp_file("runs.gz", &gz_member(&raw, 6));
    let mut cfg = small_config();
    cfg = cfg.set_chunk_compressed_bytes(16 << 10);
    cfg = cfg.set_min_chunk_bytes(4 << 10);
    cfg = cfg.set_max_marker_symbols(1 << 16);
    let run = run_streaming(&path, 4, &cfg, None);
    assert_exact_or_untouched(&run, &raw, "run-heavy data");
    assert!(run.result.unwrap());
}

/// The coordinating thread may itself be a worker of the pool, even of the smallest pool
/// decoded in parallel (two threads).
#[test]
fn decode_from_inside_the_pool() {
    let raw = fastq_text(80, 6 << 20);
    let path = tmp_file("inside_pool.gz", &gz_member(&raw, 6));
    for (threads, mode) in [2, 3, 4].into_iter().flat_map(|t| MODES.map(|m| (t, m))) {
        let pool = pool(threads);
        let inner = Arc::clone(&pool);
        let cfg = small_config().set_delivery_mode(mode);
        let (r, out) = pool.install(|| {
            let mut out = Vec::new();
            let r = decompress_file_parallel_with_config(&path, &inner, &cfg, |c| {
                out.extend_from_slice(&c);
                Ok(())
            });
            (r, out)
        });
        assert!(r.unwrap(), "{threads} threads, {mode:?}");
        assert!(out == raw, "{threads} threads, {mode:?}");
    }
}

#[test]
fn reader_decodes_in_parallel_or_falls_back_to_sequential() {
    let raw = fastq_text(41, 3 << 20);
    let mut gz = gz_member(&raw[..1 << 20], 6);
    gz.extend_from_slice(&gz_member(&raw[1 << 20..], 1));
    gz.extend_from_slice(&[0; 7]);
    let path = tmp_file("reader_parallel_or_sequential.gz", &gz);

    for mode in MODES {
        let cfg = small_config().set_delivery_mode(mode);
        for (threads, parallel) in [(4, true), (2, true), (1, false)] {
            let mut reader = okazaki_bgzf::parallel_gz::Reader::from_path_with_config(
                &path,
                &pool(threads),
                &cfg,
            )
            .unwrap();
            assert_eq!(reader.is_parallel(), parallel, "{threads} threads");
            let mut out = Vec::new();
            io::Read::read_to_end(&mut reader, &mut out).unwrap();
            assert!(out == raw, "{threads} threads, {mode:?}: output differs");
        }
    }

    let mut corrupt = gz.clone();
    let n = corrupt.len();
    corrupt[n - 12] ^= 1; // CRC-32 of the second member
    let path = tmp_file("reader_corrupt.gz", &corrupt);
    for mode in MODES {
        let cfg = small_config().set_delivery_mode(mode);
        let mut reader =
            okazaki_bgzf::parallel_gz::Reader::from_path_with_config(&path, &pool(4), &cfg)
                .unwrap();
        let mut out = Vec::new();
        let err = io::Read::read_to_end(&mut reader, &mut out).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{mode:?}");
        assert!(io::Read::read(&mut reader, &mut [0; 8]).is_err());
    }
}

#[test]
fn reader_used_concurrently_from_inside_its_own_pool_does_not_deadlock() {
    use rayon::prelude::*;

    let raw = fastq_text(91, 2 << 20);
    let gz = gz_member(&raw, 6);
    let paths: Vec<_> = (0..6)
        .map(|i| tmp_file(&format!("reader_in_pool_{i}.gz"), &gz))
        .collect();

    let (tx, rx) = std::sync::mpsc::channel();
    let expected_len = raw.len();
    std::thread::spawn(move || {
        for threads in [1usize, 2, 3] {
            let pool = pool(threads);
            let cfg = small_config();
            let results: Vec<(bool, usize)> = pool.install(|| {
                paths
                    .par_iter()
                    .enumerate()
                    .map(|(idx, path)| {
                        let mut reader = okazaki_bgzf::parallel_gz::Reader::from_path_with_config(
                            path, &pool, &cfg,
                        )
                        .unwrap();
                        let parallel = reader.is_parallel();
                        if idx % 3 == 0 {
                            // Exercise early drop while tasks are still running on the pool.
                            let mut head = [0u8; 64];
                            io::Read::read_exact(&mut reader, &mut head).unwrap();
                            drop(reader);
                            (parallel, expected_len)
                        } else {
                            let mut out = Vec::new();
                            io::Read::read_to_end(&mut reader, &mut out).unwrap();
                            assert_eq!(out, raw);
                            (parallel, out.len())
                        }
                    })
                    .collect()
            });
            for (parallel, len) in results {
                assert_eq!(len, expected_len);
                assert_eq!(parallel, threads >= 2);
            }
        }
        let _ = tx.send(());
    });
    rx.recv_timeout(std::time::Duration::from_secs(30))
        .expect("parallel_gz::Reader deadlocked when used inside its own Rayon pool");
}

#[test]
fn truncated_small_first_header_is_reported_as_unexpected_eof() {
    // 32-byte file whose FNAME is never NUL-terminated: the whole file fits in the 64 KiB probe.
    let mut bad = vec![0x1f, 0x8b, 0x08, 0x08, 0, 0, 0, 0, 0, 0xff];
    bad.extend_from_slice(b"unterminated-filename-without-nul");
    let path = tmp_file("truncated_first_header.gz", &bad);
    let cfg = ParallelGzConfig::default().set_min_parallel_bytes(0);
    let err = decompress_file_parallel_with_config(&path, &pool(4), &cfg, |_| Ok(())).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
}

#[test]
fn non_regular_path_is_declined_early() {
    let dir = std::env::temp_dir();
    let cfg = ParallelGzConfig::default().set_min_parallel_bytes(0);
    let res = decompress_file_parallel_with_config(&dir, &pool(4), &cfg, |_| Ok(()));
    // A directory opens on Unix and is declined as not a regular file; elsewhere opening it fails.
    if cfg!(unix) {
        assert!(matches!(res, Ok(false)), "{res:?}");
    } else {
        assert!(res.is_err());
    }
}

#[test]
fn on_seams_panic_propagates_and_cancels_workers() {
    let raw = fastq_text(97, 4 << 20);
    let path = tmp_file("on_seams_panic.gz", &gz_member(&raw, 6));
    let cfg = small_config();
    let pool = pool(4);
    let res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        struct Collect;
        impl ParallelGzSink<Vec<u8>> for Collect {
            fn init_chunk(&self, _: usize, _: bool) -> Vec<u8> {
                Vec::new()
            }

            fn on_slab(&self, s: &mut Vec<u8>, bytes: &[u8]) -> io::Result<()> {
                s.extend_from_slice(bytes);
                Ok(())
            }
        }
        let _ =
            decompress_file_parallel_streaming_with_config(&path, &pool, &cfg, &Collect, |_, _| {
                panic!("on_seams boom")
            });
    }));
    assert!(res.is_err());
}
