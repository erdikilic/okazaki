//! Tests of the sync-point finder, the marker decoder, and whole-file parallel decoding.

use std::io;
use std::path::Path;
use std::sync::Arc;

use zlib_rs::crc32;

use super::bits::{BitReader, BitWriter};
use super::huffman::{CL_ORDER, DIST_EXTRA, HuffTable, LEN_BASE, LEN_EXTRA, reverse_bits};
use super::inflate::{decode_one_block_markers, decode_one_block_markers_reference};
use super::sync::{find_deflate_block_start, quick_dynamic_header_check, verify_sync_candidate};
use super::{
    DeliveryMode, ParallelGzConfig, ParallelGzSink, WINDOW_SIZE,
    decompress_file_parallel_streaming, decompress_file_parallel_streaming_with_config,
    decompress_file_parallel_with_config,
};

/// Delivery modes every whole-file test runs in.
const MODES: [DeliveryMode; 3] = [
    DeliveryMode::Resolve,
    DeliveryMode::Redecode,
    DeliveryMode::Auto,
];

/// FASTQ-like, random, and highly repetitive payloads mixed in one buffer.
fn marker_test_payload(seed: u64, len: usize) -> Vec<u8> {
    let mut x = seed | 1;
    let mut next = move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x
    };
    let mut out = Vec::with_capacity(len + 512);
    let mut read = 0u64;
    while out.len() < len {
        match next() % 4 {
            0 | 1 => {
                let n = 50 + (next() % 250) as usize;
                out.extend_from_slice(format!("@read{read} sample=x\n").as_bytes());
                read += 1;
                out.extend((0..n).map(|_| b"ACGT"[(next() % 4) as usize]));
                out.extend_from_slice(b"\n+\n");
                out.extend((0..n).map(|_| {
                    if next() % 5 == 0 {
                        b'#'
                    } else {
                        b'F' + (next() % 4) as u8
                    }
                }));
                out.push(b'\n');
            },
            2 => out.extend((0..(next() % 400) as usize).map(|_| next() as u8)),
            _ => out.extend(std::iter::repeat_n(b'~', (next() % 3000) as usize)),
        }
    }
    out
}

#[test]
fn table_marker_decoder_matches_reference_from_split_points() {
    let mut checked_blocks = 0usize;
    for (seed, level) in [(1u64, 1u32), (2, 6), (3, 9), (4, 2), (5, 6)] {
        let payload = marker_test_payload(seed, 3 << 20);
        let mut enc =
            flate2::write::DeflateEncoder::new(Vec::new(), flate2::Compression::new(level));
        io::Write::write_all(&mut enc, &payload).unwrap();
        let data = enc.finish().unwrap();
        let end_bit = data.len() << 3;
        for frac in [3usize, 5, 7] {
            let abort = std::sync::atomic::AtomicBool::new(false);
            let Some(start) = find_deflate_block_start(&data, end_bit * frac / 10, end_bit, &abort)
            else {
                continue;
            };
            // Pre-existing literals exercise copies of symbols decoded by earlier blocks.
            let prefix: Vec<u16> = (0..300u16).map(|i| i & 0xff).collect();
            let mut br_ref = BitReader::from_bit_offset(&data, start);
            let mut br_new = BitReader::from_bit_offset(&data, start);
            let (mut out_ref, mut out_new) = (prefix.clone(), prefix);
            loop {
                let r = decode_one_block_markers_reference(&mut br_ref, &mut out_ref, 0, true);
                let n = decode_one_block_markers(&mut br_new, &mut out_new, 0, true);
                let Some(bfinal) = r else {
                    assert!(n.is_none(), "reference failed, table decoder did not");
                    break;
                };
                assert_eq!(n, Some(bfinal), "block result, seed {seed} level {level}");
                assert_eq!(out_new, out_ref, "symbols, seed {seed} level {level}");
                assert_eq!(
                    br_new.bit_pos(),
                    br_ref.bit_pos(),
                    "end bit, seed {seed} level {level}"
                );
                checked_blocks += 1;
                if bfinal {
                    break;
                }
            }
        }
    }
    assert!(
        checked_blocks > 100,
        "only {checked_blocks} blocks compared"
    );
}

fn gzip(raw: &[u8], level: i32) -> Vec<u8> {
    let mut def = zlib_rs::Deflate::new(level, true, 16 + 15);
    let mut gz = vec![0u8; zlib_rs::compress_bound(raw.len()) + 64];
    let st = def
        .compress(raw, &mut gz, zlib_rs::DeflateFlush::Finish)
        .unwrap();
    assert_eq!(st, zlib_rs::Status::StreamEnd);
    gz.truncate(def.total_out() as usize);
    gz
}

fn tmp_file(name: &str, bytes: &[u8]) -> std::path::PathBuf {
    let p = std::env::temp_dir().join(format!("okazaki_pgz_unit_{}_{name}", std::process::id()));
    std::fs::write(&p, bytes).unwrap();
    p
}

/// Small chunks, in `Resolve` unless a test sets another mode: the default `Auto` would pick
/// `Redecode` for some test data and leave `Resolve` without coverage.
fn small_config() -> ParallelGzConfig {
    ParallelGzConfig {
        min_parallel_bytes: 0,
        chunk_compressed_bytes: 256 << 10,
        min_chunk_bytes: 64 << 10,
        delivery_mode: DeliveryMode::Resolve,
        ..ParallelGzConfig::default()
    }
}

fn pool(n: usize) -> Arc<rayon::ThreadPool> {
    Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap(),
    )
}

#[test]
fn sync_finder_and_parallel_decode_match_input() {
    let mut raw = Vec::with_capacity(10 << 20);
    let mut x: u64 = 0x517c_c1b7_2722_0a95;
    for i in 0..500usize {
        raw.extend_from_slice(format!("@r{i}\n").as_bytes());
        for _ in 0..10_000 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            raw.push(b"ACGT"[(x & 3) as usize]);
        }
        raw.extend_from_slice(b"\n+\n");
        raw.resize(raw.len() + 10_000, b'I');
        raw.push(b'\n');
    }
    for level in [6, 2] {
        let gz = gzip(&raw, level);
        let mid_bit = (gz.len() / 2) << 3;
        let abort = std::sync::atomic::AtomicBool::new(false);
        assert!(
            find_deflate_block_start(&gz, mid_bit, (gz.len() - 8) << 3, &abort).is_some(),
            "L{level}: no sync point near the middle"
        );
        let path = tmp_file(&format!("sync_l{level}.gz"), &gz);
        let (r, pieces) = decode_pieces(&path, &small_config(), 4);
        let _ = std::fs::remove_file(&path);
        assert!(r.unwrap(), "L{level}: parallel path not taken");
        assert!(
            pieces.concat() == raw,
            "L{level}: output differs from input"
        );
    }
}

/// Long zero runs expand about a thousandfold; the symbol cap bounds every chunk.
#[test]
fn marker_prefix_is_bounded_on_runs() {
    let raw = vec![0u8; 32 << 20];
    let gz = gzip(&raw, 6);
    let path = tmp_file("runs_chunk.gz", &gz);
    let max_markers = 1 << 16;
    let cfg = ParallelGzConfig {
        chunk_compressed_bytes: 4 << 10,
        min_chunk_bytes: 4 << 10,
        max_marker_symbols: max_markers,
        ..small_config()
    };
    for mode in MODES {
        let mut total = 0usize;
        let mut nonzero = false;
        let cfg = cfg.clone().set_delivery_mode(mode);
        let ok = decompress_file_parallel_with_config(&path, &pool(4), &cfg, |c| {
            total += c.len();
            nonzero |= c.iter().any(|&b| b != 0);
            Ok(())
        });
        assert!(ok.unwrap(), "{mode:?}");
        assert_eq!(total, raw.len(), "{mode:?}");
        assert!(!nonzero, "{mode:?}");
    }
    let _ = std::fs::remove_file(&path);
}

/// Pseudo-random FASTQ with random bases and qualities.
fn random_fastq(len: usize, seed: u64) -> Vec<u8> {
    let mut x = seed | 1;
    let mut next = move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x
    };
    let mut raw = Vec::with_capacity(len + 1024);
    let mut i = 0u64;
    while raw.len() < len {
        let n = 50 + (next() % 300) as usize;
        raw.extend_from_slice(format!("@read{i}\n").as_bytes());
        raw.extend((0..n).map(|_| b"ACGT"[(next() & 3) as usize]));
        raw.extend_from_slice(b"\n+\n");
        raw.extend((0..n).map(|_| 33 + (next() % 42) as u8));
        raw.push(b'\n');
        i += 1;
    }
    raw
}

/// Raw DEFLATE stream of `raw`.
fn deflate_raw(raw: &[u8], level: i32, strategy: zlib_rs::Strategy) -> Vec<u8> {
    let mut out = vec![0u8; zlib_rs::compress_bound(raw.len()) + 64];
    let config = zlib_rs::DeflateConfig {
        level,
        method: zlib_rs::Method::Deflated,
        window_bits: -15,
        mem_level: 8,
        strategy,
    };
    let (deflated, rc) = zlib_rs::compress_slice(&mut out, raw, config);
    assert_eq!(rc, zlib_rs::ReturnCode::Ok);
    deflated.to_vec()
}

/// Wraps a raw DEFLATE stream of `raw` into a gzip member.
fn gzip_member(deflated: &[u8], raw: &[u8]) -> Vec<u8> {
    let mut gz = vec![0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0, 0xff];
    gz.extend_from_slice(deflated);
    gz.extend_from_slice(&crc32::crc32(0, raw).to_le_bytes());
    gz.extend_from_slice(&(raw.len() as u32).to_le_bytes());
    gz
}

/// Bit offsets of every block start of a raw DEFLATE stream.
fn block_starts(deflated: &[u8]) -> Vec<usize> {
    let mut starts = Vec::new();
    let mut br = BitReader::from_bit_offset(deflated, 0);
    let mut out = Vec::new();
    loop {
        starts.push(br.bit_pos());
        out.clear();
        match decode_one_block_markers(&mut br, &mut out, 0, true) {
            Some(true) => return starts,
            Some(false) => {},
            None => panic!("invalid test stream"),
        }
    }
}

/// Prepends an empty, non-final Dynamic-Huffman block to `deflated`. Its literal/length
/// code is complete (literal 0 and end-of-block, one bit each), its distance code has a
/// single one-bit code. Returns the stream and the bit offset where `deflated` starts.
fn with_empty_dynamic_block(deflated: &[u8]) -> (Vec<u8>, usize) {
    let mut bw = BitWriter::new();
    // BFINAL=0, BTYPE=10, HLIT=257, HDIST=1, HCLEN=18.
    bw.write_bits(0, 1);
    bw.write_bits(2, 2);
    bw.write_bits(0, 5);
    bw.write_bits(0, 5);
    bw.write_bits(14, 4);
    // Code-length code: symbol 1 -> `0`, symbol 0 -> `10`, symbol 18 -> `11`.
    for &sym in &CL_ORDER[..18] {
        let len = match sym {
            1 => 1,
            0 | 18 => 2,
            _ => 0,
        };
        bw.write_bits(len, 3);
    }
    let one = |bw: &mut BitWriter| bw.write_bits(0, 1);
    let zeros = |bw: &mut BitWriter, n: u32| {
        bw.write_bits(reverse_bits(0b11, 2), 2);
        bw.write_bits(n - 11, 7);
    };
    one(&mut bw); // literal 0: length 1
    zeros(&mut bw, 138); // literals 1..=138
    zeros(&mut bw, 117); // literals 139..=255
    one(&mut bw); // end-of-block: length 1
    one(&mut bw); // distance 0: length 1
    // Body: the end-of-block code (literal 0 is `0`, end-of-block is `1`).
    bw.write_bits(1, 1);
    let shift = bw.bytes.len() * 8 + bw.bits as usize;
    for &b in deflated {
        bw.write_bits(u32::from(b), 8);
    }
    if bw.bits > 0 {
        let cur = bw.cur as u8;
        bw.bytes.push(cur);
    }
    (bw.bytes, shift)
}

#[test]
fn sync_candidates_vouch_for_the_next_dynamic_block() {
    let raw = random_fastq(1 << 20, 0x5eed);
    let deflated = deflate_raw(&raw, 6, zlib_rs::Strategy::Default);
    let starts = block_starts(&deflated);
    assert!(starts.len() > 4, "need several blocks");
    let mut data = deflated.clone();
    data.extend_from_slice(&[0u8; 8]);
    let end = data.len() << 3;
    let abort = std::sync::atomic::AtomicBool::new(false);
    // A genuine block start vouches for the start of the block after it.
    assert_eq!(
        verify_sync_candidate(&data, starts[1], end, &abort),
        Some(starts[2])
    );
    assert_eq!(
        verify_sync_candidate(&data, starts[1] + 1, end, &abort),
        None
    );

    // An empty dynamic block in front of genuine blocks is no candidate, while the genuine
    // block right after it still is.
    let (mut data, shift) = with_empty_dynamic_block(&deflated);
    data.extend_from_slice(&[0u8; 8]);
    let end = data.len() << 3;
    let mut br = BitReader::from_bit_offset(&data, 0);
    let mut out = Vec::new();
    assert_eq!(
        decode_one_block_markers(&mut br, &mut out, 0, true),
        Some(false)
    );
    assert!(out.is_empty());
    assert_eq!(br.bit_pos(), shift);
    assert!(quick_dynamic_header_check(&data, 0));
    assert_eq!(verify_sync_candidate(&data, 0, end, &abort), None);
    assert_eq!(
        verify_sync_candidate(&data, shift, end, &abort),
        Some(shift + starts[1])
    );
}

/// Decodes `path` with the given split points and checks the output.
fn decode_with_splits(path: &Path, raw: &[u8], splits: &[u64], threads: usize) {
    let cfg = ParallelGzConfig {
        chunk_compressed_bytes: 1 << 30,
        split_points: Some(splits.to_vec()),
        ..small_config()
    };
    let (ok, pieces) = decode_pieces(path, &cfg, threads);
    assert!(
        matches!(ok, Ok(true)),
        "splits {splits:?}, {threads} threads: {ok:?}"
    );
    assert!(
        pieces.concat() == raw,
        "splits {splits:?}, {threads} threads: output differs"
    );
}

/// Split points that are not block boundaries are recovered from, whether the speculative
/// chunk starting there fails at once or decodes for a long time.
#[test]
fn false_split_points_are_recovered() {
    // FASTQ interleaved with stretches of incompressible text: in the latter a speculative
    // chunk's window becomes concrete, so it streams output before its start is checked.
    let mut raw = Vec::new();
    for k in 0..24u64 {
        raw.extend_from_slice(&random_fastq(100_000, 0xfa15e + k));
        raw.extend(random_fastq(80_000, !k).iter().map(|&b| b'a' + b % 26));
    }
    let deflated = deflate_raw(&raw, 6, zlib_rs::Strategy::Fixed);
    let starts: std::collections::HashSet<usize> = block_starts(&deflated).into_iter().collect();
    let gz = gzip_member(&deflated, &raw);
    let path = tmp_file("false_splits.gz", &gz);
    let header_bits = 10 << 3;

    // Classify interior bit positions by how far a parse starting there gets.
    let (mut long, mut short) = (Vec::new(), Vec::new());
    let span = deflated.len() << 3;
    let mut bit = span / 8;
    while bit < span * 7 / 8 && (long.len() < 4 || short.len() < 4) {
        bit += 9973;
        if starts.contains(&bit) {
            continue;
        }
        let mut br = BitReader::from_bit_offset(&deflated, bit);
        let mut out = Vec::new();
        let mut blocks = 0;
        let mut last = None;
        while blocks < 1000 {
            last = decode_one_block_markers(&mut br, &mut out, 0, true);
            if last != Some(false) {
                break;
            }
            blocks += 1;
            out.clear();
        }
        if last == Some(true) && blocks > 0 {
            // Parses in step with the stream up to its end.
            long.push((header_bits + bit) as u64);
        } else if blocks == 0 {
            short.push((header_bits + bit) as u64);
        }
    }
    assert!(long.len() >= 4 && short.len() >= 4);
    let quarter = (gz.len() as u64 / 4) << 3;
    for (&l, &s) in long.iter().zip(&short) {
        for splits in [
            vec![l],
            vec![s],
            vec![s.min(l), s.max(l)],
            vec![quarter, l, l + quarter],
        ] {
            for threads in [3, 4] {
                decode_with_splits(&path, &raw, &splits, threads);
            }
        }
    }
    let _ = std::fs::remove_file(&path);
}

#[test]
#[ignore]
fn profile_real_hg002_gz() {
    let p_buf = std::path::PathBuf::from(std::env::var_os("OKAZAKI_TEST_GZ").unwrap_or_default());
    let p = p_buf.as_path();
    if !p.exists() {
        return;
    }
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(8)
            .build()
            .unwrap(),
    );
    struct NullSink;
    impl ParallelGzSink<u64> for NullSink {
        fn init_chunk(&self, _idx: usize, _origin: bool) -> u64 {
            0
        }

        fn on_slab(&self, st: &mut u64, b: &[u8]) -> io::Result<()> {
            *st += b.len() as u64;
            Ok(())
        }
    }
    let t0 = std::time::Instant::now();
    let mut total = 0u64;
    let ok = decompress_file_parallel_streaming(p, &pool, &NullSink, |seams, _| {
        for s in seams {
            total += s;
        }
        Ok(())
    })
    .unwrap();
    let dt = t0.elapsed();
    eprintln!(
        "Streaming parallel_gz (8T, NullSink): ok={ok}, total={:.1} MiB, wall={:.3}s \
         ({:.1} MiB/s)",
        total as f64 / 1048576.0,
        dt.as_secs_f64(),
        (total as f64 / 1048576.0) / dt.as_secs_f64()
    );
}

/// Bit offset and output offset of every symbol in the leading fixed-Huffman and stored
/// blocks of a raw DEFLATE stream, up to its first Dynamic-Huffman block.
fn fixed_symbol_starts(deflated: &[u8]) -> Vec<(usize, usize)> {
    let mut starts = Vec::new();
    let mut br = BitReader::from_bit_offset(deflated, 0);
    let mut out = 0usize;
    loop {
        let bfinal = br.read_bits(1).unwrap();
        match br.read_bits(2).unwrap() {
            0 => {
                br.align_to_byte();
                let len = br.read_u16_aligned().unwrap();
                let _ = br.read_u16_aligned().unwrap();
                let next = br.bit_pos() + (usize::from(len) << 3);
                br = BitReader::from_bit_offset(deflated, next);
                out += usize::from(len);
            },
            1 => {
                let (litlen, dist) = (HuffTable::fixed_litlen(), HuffTable::fixed_dist());
                loop {
                    starts.push((br.bit_pos(), out));
                    let sym = litlen.decode(&mut br).unwrap();
                    if sym < 256 {
                        out += 1;
                    } else if sym == 256 {
                        break;
                    } else {
                        let l = usize::from(sym - 257);
                        out += usize::from(LEN_BASE[l])
                            + br.read_bits(u32::from(LEN_EXTRA[l])).unwrap() as usize;
                        let d = usize::from(dist.decode(&mut br).unwrap());
                        br.read_bits(u32::from(DIST_EXTRA[d])).unwrap();
                    }
                }
            },
            _ => return starts,
        }
        if bfinal == 1 {
            return starts;
        }
    }
}

/// Raw DEFLATE stream of `fixed` in fixed-Huffman blocks followed by `dynamic` in
/// default-strategy blocks, with back-references across the switch.
fn deflate_fixed_then_default(fixed: &[u8], dynamic: &[u8]) -> Vec<u8> {
    let config = |strategy| zlib_rs::DeflateConfig {
        level: 6,
        method: zlib_rs::Method::Deflated,
        window_bits: -15,
        mem_level: 8,
        strategy,
    };
    let mut out = vec![0u8; zlib_rs::compress_bound(fixed.len() + dynamic.len()) + 64];
    let mut first = zlib_rs::Deflate::new_with_config(config(zlib_rs::Strategy::Fixed));
    first
        .compress(fixed, &mut out, zlib_rs::DeflateFlush::SyncFlush)
        .unwrap();
    let mut len = first.total_out() as usize;
    let mut second = zlib_rs::Deflate::new_with_config(config(zlib_rs::Strategy::Default));
    second
        .set_dictionary(&fixed[fixed.len().saturating_sub(WINDOW_SIZE)..])
        .unwrap();
    let st = second
        .compress(dynamic, &mut out[len..], zlib_rs::DeflateFlush::Finish)
        .unwrap();
    assert_eq!(st, zlib_rs::Status::StreamEnd);
    len += second.total_out() as usize;
    out.truncate(len);
    out
}

/// Decodes `path` once per split point with two threads; every decode must reproduce `raw`.
fn decode_each_split(path: &Path, raw: &[u8], splits: &[u64]) {
    struct Collect;
    impl ParallelGzSink<Vec<u8>> for Collect {
        fn init_chunk(&self, _idx: usize, _origin: bool) -> Vec<u8> {
            Vec::new()
        }

        fn on_slab(&self, st: &mut Vec<u8>, b: &[u8]) -> io::Result<()> {
            st.extend_from_slice(b);
            Ok(())
        }
    }
    for (&split, mode) in splits
        .iter()
        .flat_map(|s| MODES.iter().map(move |&m| (s, m)))
    {
        let cfg = ParallelGzConfig {
            chunk_compressed_bytes: 1 << 30,
            split_points: Some(vec![split]),
            delivery_mode: mode,
            ..small_config()
        };
        let mut out = Vec::new();
        let res = decompress_file_parallel_streaming_with_config(
            path,
            &pool(3),
            &cfg,
            &Collect,
            |results, _| {
                for r in results {
                    out.extend_from_slice(&r);
                }
                Ok(())
            },
        );
        assert!(matches!(res, Ok(true)), "split {split}, {mode:?}: {res:?}");
        assert!(out == raw, "split {split}, {mode:?}: output differs");
    }
}

/// Repeats `s` with `gap` filler bytes from `filler` after each copy.
fn repeated_string(
    raw: &mut Vec<u8>,
    s: &[u8],
    copies: usize,
    gap: usize,
    mut filler: impl FnMut() -> u8,
) {
    for _ in 0..copies {
        raw.extend_from_slice(s);
        raw.extend((0..gap).map(|_| filler()));
    }
}

fn xorshift(seed: u64) -> impl FnMut() -> u64 {
    let mut x = seed;
    move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x
    }
}

/// False split points inside a string whose copies chain through the rest of the stream.
/// A parse from such a point emits wrong bytes before it falls in step with the stream, and
/// the chain carries them forward; none of them may reach the output.
#[test]
fn false_split_in_repeated_string_decodes_exactly() {
    let mut rnd = xorshift(0x1234_5678_9abc_def1);
    // Byte values below 144 have 8-bit fixed-Huffman codes, so the fixed encoding is chosen
    // over a stored block.
    let mut raw: Vec<u8> = (0..(64 << 10)).map(|_| (rnd() % 144) as u8).collect();
    let s_at = raw.len();
    let s: Vec<u8> = (0..32).map(|_| b'a' + (rnd() % 26) as u8).collect();
    repeated_string(&mut raw, &s, 2000, 200, || (rnd() % 144) as u8);
    let deflated = deflate_raw(&raw, 6, zlib_rs::Strategy::Fixed);
    let syms = fixed_symbol_starts(&deflated);
    let lo = syms.iter().find(|&&(_, o)| o >= s_at).unwrap().0;
    let hi = syms.iter().find(|&&(_, o)| o >= s_at + s.len()).unwrap().0;
    let gz = gzip_member(&deflated, &raw);
    let path = tmp_file("false_split_repeated.gz", &gz);
    let splits: Vec<u64> = (lo..hi).map(|b| (10 << 3) + b as u64).collect();
    decode_each_split(&path, &raw, &splits);
    let _ = std::fs::remove_file(&path);
}

/// As above, with Dynamic-Huffman blocks after the fixed-Huffman region, so that a parse
/// from a false split point that falls in step reaches genuine block boundaries.
#[test]
fn false_split_before_dynamic_blocks_decodes_exactly() {
    let mut rnd = xorshift(0x0bad_cafe_f00d_1234);
    let mut fixed: Vec<u8> = (0..(64 << 10)).map(|_| (rnd() % 144) as u8).collect();
    let s_at = fixed.len();
    let s: Vec<u8> = (0..32).map(|_| b'a' + (rnd() % 26) as u8).collect();
    repeated_string(&mut fixed, &s, 1000, 200, || (rnd() % 144) as u8);
    let mut dynamic = Vec::new();
    // Filler from byte values that do not occur earlier, so that only the copies of `s`
    // refer back past the switch.
    let mut filler = || 0xc8 + (rnd() & 3) as u8;
    repeated_string(&mut dynamic, &s, 300, 200, &mut filler);
    dynamic.extend((0..(256 << 10)).map(|_| filler()));
    let deflated = deflate_fixed_then_default(&fixed, &dynamic);
    let raw = [fixed, dynamic].concat();
    let syms = fixed_symbol_starts(&deflated);
    let lo = syms.iter().find(|&&(_, o)| o >= s_at).unwrap().0;
    let hi = syms.iter().find(|&&(_, o)| o >= s_at + s.len()).unwrap().0;
    let gz = gzip_member(&deflated, &raw);
    let path = tmp_file("false_split_dynamic.gz", &gz);
    let splits: Vec<u64> = (lo..hi).map(|b| (10 << 3) + b as u64).collect();
    decode_each_split(&path, &raw, &splits);
    let _ = std::fs::remove_file(&path);
}

/// Result and delivered pieces of one decode.
type Outcome = (io::Result<bool>, Vec<Vec<u8>>);

/// Decodes `path` with `cfg` on `threads` threads in every delivery mode, checks that the modes
/// agree (same result or error, same output), and returns each mode's result and pieces.
fn decode_modes(path: &Path, cfg: &ParallelGzConfig, threads: usize) -> Vec<Outcome> {
    let runs: Vec<Outcome> = MODES
        .iter()
        .map(|&mode| {
            let cfg = cfg.clone().set_delivery_mode(mode);
            let mut pieces = Vec::new();
            let r = decompress_file_parallel_with_config(path, &pool(threads), &cfg, |c| {
                pieces.push(c);
                Ok(())
            });
            (r, pieces)
        })
        .collect();
    let (first, rest) = runs.split_first().unwrap();
    for (mode, run) in MODES[1..].iter().zip(rest) {
        match (&first.0, &run.0) {
            (Ok(a), Ok(b)) => {
                assert_eq!(a, b, "{mode:?}: result differs");
                assert!(
                    first.1.concat() == run.1.concat(),
                    "{mode:?}: output differs"
                );
            },
            (Err(a), Err(b)) => {
                assert_eq!(a.kind(), b.kind(), "{mode:?}: {a} / {b}");
                assert_eq!(a.to_string(), b.to_string(), "{mode:?}: error differs");
            },
            (a, b) => panic!("{mode:?}: outcomes differ: {a:?} / {b:?}"),
        }
    }
    runs
}

/// Decodes `path` with `cfg` on `threads` threads in every delivery mode (see
/// [`decode_modes`]); returns the result and every delivered piece of the first.
fn decode_pieces(path: &Path, cfg: &ParallelGzConfig, threads: usize) -> Outcome {
    decode_modes(path, cfg, threads).swap_remove(0)
}

/// Appends `deflated` to the bits already in `bw` and returns the byte-padded stream.
fn finish_with(mut bw: BitWriter, deflated: &[u8]) -> Vec<u8> {
    for &b in deflated {
        bw.write_bits(u32::from(b), 8);
    }
    if bw.bits > 0 {
        let cur = bw.cur as u8;
        bw.bytes.push(cur);
    }
    bw.bytes
}

/// A final Dynamic-Huffman block that expands `runs` two-bit length/distance pairs into
/// `1 + 258 * runs` bytes `A`: the literal/length code gives length 258 a one-bit code and the
/// distance code has a single one-bit code (distance 1).
fn run_bomb_block(runs: usize) -> (Vec<u8>, Vec<u8>) {
    let mut bw = BitWriter::new();
    // BFINAL=1, BTYPE=10, HLIT=286, HDIST=1, HCLEN=18.
    bw.write_bits(1, 1);
    bw.write_bits(2, 2);
    bw.write_bits(29, 5);
    bw.write_bits(0, 5);
    bw.write_bits(14, 4);
    // Code-length code: symbol 18 -> `0`, symbol 1 -> `10`, symbol 2 -> `11`.
    for &sym in &CL_ORDER[..18] {
        let len = match sym {
            18 => 1,
            1 | 2 => 2,
            _ => 0,
        };
        bw.write_bits(len, 3);
    }
    let zeros = |bw: &mut BitWriter, n: u32| {
        bw.write_bits(0, 1);
        bw.write_bits(n - 11, 7);
    };
    let one = |bw: &mut BitWriter| bw.write_bits(reverse_bits(0b10, 2), 2);
    let two = |bw: &mut BitWriter| bw.write_bits(reverse_bits(0b11, 2), 2);
    zeros(&mut bw, 65); // literals 0..=64
    two(&mut bw); // literal `A`: length 2
    zeros(&mut bw, 138); // literals 66..=203
    zeros(&mut bw, 52); // literals 204..=255
    two(&mut bw); // end-of-block: length 2
    zeros(&mut bw, 28); // lengths 257..=284
    one(&mut bw); // length 258: length 1
    one(&mut bw); // distance 1: length 1
    // Codes: length 258 -> `0`, `A` -> `10`, end-of-block -> `11`; distance 1 -> `0`.
    bw.write_bits(reverse_bits(0b10, 2), 2);
    for _ in 0..runs {
        bw.write_bits(0, 2);
    }
    bw.write_bits(reverse_bits(0b11, 2), 2);
    let raw = vec![b'A'; 1 + 258 * runs];
    (finish_with(bw, &[]), raw)
}

/// A single Dynamic-Huffman block can expand a few compressed bytes into an unbounded
/// output; the symbol cap must bound every chunk inside such a block as well.
#[test]
fn symbol_cap_bounds_chunks_inside_one_dynamic_block() {
    let (bomb, bomb_raw) = run_bomb_block(260_000);
    let head = random_fastq(1 << 20, 0xb0b);
    let tail = random_fastq(1 << 20, 0xb0c);
    let gz = [
        gzip(&head, 6),
        gzip_member(&bomb, &bomb_raw),
        gzip(&tail, 6),
    ]
    .concat();
    let raw = [head, bomb_raw, tail].concat();
    let path = tmp_file("bomb_block.gz", &gz);
    let cap = 1 << 20;
    let cfg = ParallelGzConfig {
        max_marker_symbols: cap,
        ..small_config()
    };
    for threads in [3, 4] {
        for (mode, (r, pieces)) in MODES.iter().zip(decode_modes(&path, &cfg, threads)) {
            assert!(matches!(r, Ok(true)), "{threads} threads, {mode:?}: {r:?}");
            let largest = pieces.iter().map(Vec::len).max().unwrap_or(0);
            assert!(
                largest <= cap + (256 << 10),
                "{threads} threads, {mode:?}: a chunk held {largest} symbols"
            );
            assert!(
                pieces.concat() == raw,
                "{threads} threads, {mode:?}: output differs"
            );
        }
    }
    let _ = std::fs::remove_file(&path);
}

/// Prepends a non-final Dynamic-Huffman block whose literal/length code is the end-of-block
/// code alone (a single one-bit code, which zlib accepts) and whose distance code is
/// empty.
fn with_eob_only_dynamic_block(deflated: &[u8]) -> (Vec<u8>, usize) {
    let mut bw = BitWriter::new();
    // BFINAL=0, BTYPE=10, HLIT=257, HDIST=1, HCLEN=18.
    bw.write_bits(0, 1);
    bw.write_bits(2, 2);
    bw.write_bits(0, 5);
    bw.write_bits(0, 5);
    bw.write_bits(14, 4);
    // Code-length code: symbol 1 -> `0`, symbol 0 -> `10`, symbol 18 -> `11`.
    for &sym in &CL_ORDER[..18] {
        let len = match sym {
            1 => 1,
            0 | 18 => 2,
            _ => 0,
        };
        bw.write_bits(len, 3);
    }
    let zeros = |bw: &mut BitWriter, n: u32| {
        bw.write_bits(reverse_bits(0b11, 2), 2);
        bw.write_bits(n - 11, 7);
    };
    zeros(&mut bw, 138); // literals 0..=137
    zeros(&mut bw, 118); // literals 138..=255
    bw.write_bits(0, 1); // end-of-block: length 1
    bw.write_bits(reverse_bits(0b10, 2), 2); // distance 0: length 0
    // Body: the end-of-block code `0`.
    bw.write_bits(0, 1);
    let shift = bw.bytes.len() * 8 + bw.bits as usize;
    (finish_with(bw, deflated), shift)
}

/// An empty Dynamic-Huffman block whose literal/length code holds only the end-of-block code
/// is valid DEFLATE (zlib accepts it) and decodes to nothing.
#[test]
fn eob_only_dynamic_block_is_decoded() {
    let body = random_fastq(64 << 10, 0xe0b);
    let (deflated, shift) =
        with_eob_only_dynamic_block(&deflate_raw(&body, 6, zlib_rs::Strategy::Fixed));
    let mut br = BitReader::from_bit_offset(&deflated, 0);
    let mut out = Vec::new();
    assert_eq!(
        decode_one_block_markers(&mut br, &mut out, 0, true),
        Some(false)
    );
    assert!(out.is_empty());
    assert_eq!(br.bit_pos(), shift);

    let member = gzip_member(&deflated, &body);
    let mut zlib = Vec::new();
    io::Read::read_to_end(
        &mut flate2::read::MultiGzDecoder::new(&member[..]),
        &mut zlib,
    )
    .unwrap();
    assert!(zlib == body, "zlib disagrees with the test stream");

    let head = random_fastq(1 << 20, 0xe0c);
    let tail = random_fastq(1 << 20, 0xe0d);
    let gz = [gzip(&head, 6), member.clone(), gzip(&tail, 6)].concat();
    let raw = [head, body.clone(), tail].concat();
    for (name, gz, raw) in [
        ("eob_only.gz", gz, raw),
        ("eob_only_single.gz", member, body),
    ] {
        let path = tmp_file(name, &gz);
        let (r, pieces) = decode_pieces(&path, &small_config(), 4);
        let _ = std::fs::remove_file(&path);
        assert!(matches!(r, Ok(true)), "{name}: {r:?}");
        assert!(pieces.concat() == raw, "{name}: output differs");
    }
}

/// A final Dynamic-Huffman block of `len` literals: bytes `0..=253` have eight-bit codes, and
/// bytes 254 and 255, end-of-block and length 3 nine-bit codes. There is no distance code.
fn literal_block(len: usize, seed: u64) -> (Vec<u8>, Vec<u8>) {
    let mut rnd = xorshift(seed);
    let raw: Vec<u8> = (0..len).map(|_| (rnd() % 254) as u8).collect();
    let mut bw = BitWriter::new();
    // BFINAL=1, BTYPE=10, HLIT=258, HDIST=1, HCLEN=7.
    bw.write_bits(1, 1);
    bw.write_bits(2, 2);
    bw.write_bits(1, 5);
    bw.write_bits(0, 5);
    bw.write_bits(3, 4);
    // Code-length code: symbol 8 -> `0`, symbol 0 -> `10`, symbol 9 -> `11`.
    for &sym in &CL_ORDER[..7] {
        let len = match sym {
            8 => 1,
            0 | 9 => 2,
            _ => 0,
        };
        bw.write_bits(len, 3);
    }
    for _ in 0..254 {
        bw.write_bits(0, 1);
    }
    for _ in 0..4 {
        bw.write_bits(reverse_bits(0b11, 2), 2);
    }
    bw.write_bits(reverse_bits(0b10, 2), 2); // distance 0: length 0
    for &b in &raw {
        bw.write_bits(reverse_bits(u32::from(b), 8), 8);
    }
    bw.write_bits(reverse_bits(510, 9), 9);
    (finish_with(bw, &[]), raw)
}

/// RFC 1951 sets no size limit on a block; one larger than any read-ahead decodes.
#[test]
fn dynamic_block_over_64_mib_compressed_is_decoded() {
    let (block, raw) = literal_block(66 << 20, 0x1a76e);
    let gz = gzip_member(&block, &raw);
    let path = tmp_file("huge_block.gz", &gz);
    // One chunk, so that no sync point is searched for inside the block.
    let cfg = ParallelGzConfig {
        max_marker_symbols: 8 << 20,
        chunk_compressed_bytes: 1 << 30,
        split_points: Some(Vec::new()),
        ..small_config()
    };
    let (r, pieces) = decode_pieces(&path, &cfg, 3);
    let _ = std::fs::remove_file(&path);
    assert!(matches!(r, Ok(true)), "{r:?}");
    assert!(pieces.concat() == raw, "output differs");
}

/// A gzip member of one fixed-Huffman block holding `raw` (bytes below 144, eight-bit codes).
fn fixed_member(raw: &[u8]) -> Vec<u8> {
    let mut bw = BitWriter::new();
    bw.write_bits(1, 1);
    bw.write_bits(1, 2);
    for &b in raw {
        bw.write_bits(reverse_bits(0x30 + u32::from(b), 8), 8);
    }
    bw.write_bits(0, 7);
    gzip_member(&finish_with(bw, &[]), raw)
}

/// A gzip header with an FEXTRA field of `xlen` bytes and an FNAME of `name_len` bytes.
fn long_header(xlen: u16, name_len: usize) -> Vec<u8> {
    let mut h = vec![0x1f, 0x8b, 0x08, 0x04 | 0x08, 0, 0, 0, 0, 0, 0xff];
    h.extend_from_slice(&xlen.to_le_bytes());
    h.extend(std::iter::repeat_n(b'x', usize::from(xlen)));
    h.extend(std::iter::repeat_n(b'n', name_len));
    h.push(0);
    h
}

/// A later member's header may be longer than the bytes read ahead past the previous member,
/// wherever that member ends.
#[test]
fn later_member_with_long_header_is_decoded() {
    let mut rnd = xorshift(0x4ead);
    let second = random_fastq(256 << 10, 0x4eae);
    let second_gz = gzip(&second, 6);
    let cfg = ParallelGzConfig {
        chunk_compressed_bytes: 1 << 30,
        ..small_config()
    };
    for (xlen, name_len) in [(65_535u16, 0usize), (0, 100 << 10)] {
        for short in [8 << 10, 30 << 10, 60 << 10] {
            // The first member ends `short` bytes before 1 MiB past its body start.
            let first: Vec<u8> = (0..(1 << 20) - short)
                .map(|_| (rnd() % 144) as u8)
                .collect();
            let gz = [
                fixed_member(&first),
                long_header(xlen, name_len),
                second_gz[10..].to_vec(),
            ]
            .concat();
            let raw = [first, second.clone()].concat();
            let path = tmp_file("long_later_header.gz", &gz);
            let (r, pieces) = decode_pieces(&path, &cfg, 3);
            let _ = std::fs::remove_file(&path);
            let what = format!("XLEN {xlen}, FNAME {name_len}, {short} bytes short");
            assert!(matches!(r, Ok(true)), "{what}: {r:?}");
            assert!(pieces.concat() == raw, "{what}: output differs");
        }
    }
}

/// Pools of fewer than two threads are declined before any callback runs.
#[test]
fn small_pools_decline_without_callbacks() {
    let raw = random_fastq(4 << 20, 0x7e0);
    let path = tmp_file("small_pool.gz", &gzip(&raw, 6));
    let (r, pieces) = decode_pieces(&path, &small_config(), 1);
    assert!(matches!(r, Ok(false)), "1 thread: {r:?}");
    assert!(pieces.is_empty());
    for threads in [2, 3] {
        let (r, pieces) = decode_pieces(&path, &small_config(), threads);
        assert!(matches!(r, Ok(true)), "{threads} threads: {r:?}");
        assert!(pieces.concat() == raw);
    }
    let _ = std::fs::remove_file(&path);
}

/// One chunk in flight still decodes: a confirmed chunk waits for its successor, so the pipeline
/// keeps room for two.
#[test]
fn one_chunk_in_flight_decodes() {
    let raw = random_fastq(4 << 20, 0x1f1);
    let path = tmp_file("one_in_flight.gz", &gzip(&raw, 6));
    let cfg = ParallelGzConfig {
        chunks_in_flight: 1,
        ..small_config()
    };
    let (tx, rx) = std::sync::mpsc::channel();
    let p = path.clone();
    std::thread::spawn(move || {
        let _ = tx.send(decode_pieces(&p, &cfg, 3));
    });
    let (r, pieces) = rx
        .recv_timeout(std::time::Duration::from_secs(60))
        .expect("decoding with one chunk in flight did not finish");
    let _ = std::fs::remove_file(&path);
    assert!(matches!(r, Ok(true)), "{r:?}");
    assert!(pieces.concat() == raw, "output differs");
}

/// A later member whose file name never ends is rejected once the header exceeds the limit,
/// instead of reading the rest of the file into memory.
#[test]
fn unterminated_later_member_name_is_rejected() {
    let first = random_fastq(1 << 20, 0x1f2);
    let mut gz = gzip(&first, 6);
    gz.extend_from_slice(&[0x1f, 0x8b, 8, 0x08, 0, 0, 0, 0, 0, 0xff]);
    gz.resize(gz.len() + (17 << 20), b'a');
    let path = tmp_file("unterminated_name.gz", &gz);
    let (r, _) = decode_pieces(&path, &small_config(), 3);
    let _ = std::fs::remove_file(&path);
    let e = r.expect_err("unterminated member header must be an error");
    assert_eq!(e.kind(), io::ErrorKind::InvalidData, "{e}");
}

/// Attached counters add up to the decoded output and the chunks planned.
#[test]
fn stats_count_chunks_and_bytes() {
    let raw = random_fastq(4 << 20, 0x1f3);
    let path = tmp_file("stats.gz", &gzip(&raw, 6));
    for mode in MODES {
        let stats = Arc::new(super::ParallelGzStats::default());
        let cfg = small_config()
            .set_delivery_mode(mode)
            .set_stats(Arc::clone(&stats));
        let mut pieces = Vec::new();
        let r = decompress_file_parallel_with_config(&path, &pool(3), &cfg, |c| {
            pieces.push(c);
            Ok(())
        });
        assert!(matches!(r, Ok(true)), "{mode:?}: {r:?}");
        assert!(pieces.concat() == raw, "{mode:?}: output differs");
        let get = |c: &std::sync::atomic::AtomicU64| c.load(std::sync::atomic::Ordering::Relaxed);
        assert_eq!(get(&stats.runs), 1);
        assert_eq!(get(&stats.delivered_bytes), raw.len() as u64);
        assert!(get(&stats.chunks_planned) > 1);
        assert_eq!(
            get(&stats.chunks_planned),
            get(&stats.spec_decoded) + get(&stats.spec_failed) + get(&stats.spec_no_start)
        );
        let reinflated = get(&stats.reinflate_chunks);
        match mode {
            DeliveryMode::Redecode => {
                assert!(reinflated > 0);
                assert!(get(&stats.reinflated_bytes) > 0);
            },
            // `Auto` keeps `Resolve` here: 3 threads times a ratio below 4 is far below 110.
            DeliveryMode::Resolve | DeliveryMode::Auto => assert_eq!(reinflated, 0),
        }
        assert!(!stats.summary().is_empty());
    }
    let _ = std::fs::remove_file(&path);
}

/// Raw DEFLATE stream of `first` and then `second` with a preset dictionary, flushed in
/// between, so that `second` refers to dictionary bytes before the stream start. Returns the
/// stream and the byte offset of the block after the flush.
fn deflate_with_dictionary(dict: &[u8], first: &[u8], second: &[u8]) -> (Vec<u8>, usize) {
    let config = zlib_rs::DeflateConfig {
        level: 6,
        method: zlib_rs::Method::Deflated,
        window_bits: -15,
        mem_level: 8,
        strategy: zlib_rs::Strategy::Default,
    };
    let mut out = vec![0u8; zlib_rs::compress_bound(first.len() + second.len()) + 64];
    let mut d = zlib_rs::Deflate::new_with_config(config);
    d.set_dictionary(dict).unwrap();
    d.compress(first, &mut out, zlib_rs::DeflateFlush::SyncFlush)
        .unwrap();
    let flushed = d.total_out() as usize;
    let st = d
        .compress(second, &mut out[flushed..], zlib_rs::DeflateFlush::Finish)
        .unwrap();
    assert_eq!(st, zlib_rs::Status::StreamEnd);
    out.truncate(d.total_out() as usize);
    (out, flushed)
}

/// A chunk that starts shortly after a member start may not refer to bytes of the member
/// before it; delivery rejects such a reference in every mode with the same error.
#[test]
fn reference_into_previous_member_is_rejected() {
    let a = random_fastq(1 << 20, 0x1f4);
    let dict = &a[a.len() - WINDOW_SIZE..];
    // Bytes that do not occur in `a`, so that the first block refers to nothing before it.
    let first: Vec<u8> = (0..2000u32).map(|i| 0xc0 + (i % 50) as u8).collect();
    let mut second = dict[..WINDOW_SIZE - 4096].to_vec();
    second.extend_from_slice(&random_fastq(256 << 10, 0x1f5));
    let (deflated, flushed) = deflate_with_dictionary(dict, &first, &second);
    let raw_b = [first, second].concat();
    let member_a = gzip(&a, 6);
    let gz = [member_a.clone(), gzip_member(&deflated, &raw_b)].concat();
    let path = tmp_file("reference_into_previous.gz", &gz);
    // Split at the block after the flush, inside the second member.
    let split = ((member_a.len() + 10 + flushed) as u64) << 3;
    let cfg = ParallelGzConfig {
        chunk_compressed_bytes: 1 << 30,
        split_points: Some(vec![split]),
        ..small_config()
    };
    for threads in [3, 4] {
        let (r, _) = decode_pieces(&path, &cfg, threads);
        let e = r.expect_err("reference into the previous member accepted");
        assert_eq!(e.kind(), io::ErrorKind::InvalidData, "{e}");
        assert!(e.to_string().contains("too far back"), "{e}");
    }
    let _ = std::fs::remove_file(&path);
    let mut zlib = Vec::new();
    assert!(
        io::Read::read_to_end(&mut flate2::read::MultiGzDecoder::new(&gz[..]), &mut zlib).is_err(),
        "zlib accepted the test stream"
    );
}

/// A re-inflation that does not end like the speculative decode of the same chunk is an error,
/// not a panic or silently different output.
#[test]
fn reinflation_mismatch_is_an_error() {
    use std::sync::atomic::AtomicBool;

    use super::chunk::{
        BufPool, ByteBufPool, ChunkInput, DecodedData, End, Pos, Stop, decode_range, reinflate,
    };

    let raw = random_fastq(2 << 20, 0x1f6);
    let path = tmp_file("reinflate_mismatch.gz", &gzip(&raw, 6));
    let file = std::fs::File::open(&path).unwrap();
    let len = file.metadata().unwrap().len();
    let (abort, bufs, byte_bufs) = (
        AtomicBool::new(false),
        BufPool::default(),
        ByteBufPool::default(),
    );
    let mut input = ChunkInput::new(&file, len, 10);
    let start = Pos::Block(10 << 3);
    let stop = Stop::AtOrAfter(u64::MAX);
    let mut d = decode_range(
        &mut input,
        start,
        None,
        true,
        stop,
        usize::MAX,
        0,
        true,
        &abort,
        &bufs,
        &byte_bufs,
        &mut None,
        None,
    )
    .unwrap();
    assert!(d.is_reinflate());
    match &d.data {
        DecodedData::Sliding { tail, dropped } => {
            assert!(*dropped > 0 && tail.len() < 1 << 20);
        },
        _ => panic!("expected sliding payload"),
    }
    assert_eq!(d.len(), raw.len());
    assert_eq!(d.end, End::FileEnd);
    let window = [0u8; WINDOW_SIZE];
    let mut buf = Vec::new();
    let mut run = |d: &super::chunk::Decoded| {
        let mut out = Vec::new();
        let r = reinflate(
            &file,
            len,
            d,
            None,
            &window,
            0,
            &abort,
            &mut buf,
            &mut |b| {
                out.extend_from_slice(b);
                Ok(())
            },
        );
        (r, out)
    };
    let (r, out) = run(&d);
    r.unwrap();
    assert!(out == raw, "re-inflated output differs");

    let member_ends = std::mem::take(&mut d.member_ends);
    let (r, _) = run(&d);
    assert!(r.is_err(), "missing member end accepted");
    d.member_ends = member_ends;
    for delta in [1isize, -1] {
        if let DecodedData::Sliding { dropped, .. } = &mut d.data {
            *dropped = dropped.wrapping_add_signed(delta);
        }
        let (r, _) = run(&d);
        assert!(r.is_err(), "length off by {delta} accepted");
        if let DecodedData::Sliding { dropped, .. } = &mut d.data {
            *dropped = dropped.wrapping_add_signed(-delta);
        }
    }
    let _ = std::fs::remove_file(&path);
}

#[test]
fn extreme_config_values_saturate_without_overflow() {
    let raw = random_fastq(256 << 10, 0x999);
    let path = tmp_file("extreme_cfg.gz", &gzip(&raw, 6));
    let cfg = ParallelGzConfig::default()
        .set_min_parallel_bytes(0)
        .set_chunks_in_flight(usize::MAX)
        .set_chunk_compressed_bytes(usize::MAX)
        .set_min_chunk_bytes(usize::MAX)
        .set_max_marker_symbols(usize::MAX)
        .set_ratio_sample_bytes(u64::MAX)
        .set_tail_chunks_per_thread(u64::MAX);
    let (r, pieces) = decode_pieces(&path, &cfg, 3);
    let _ = std::fs::remove_file(&path);
    match r {
        Ok(true) => assert!(pieces.concat() == raw),
        Ok(false) => assert!(pieces.is_empty()),
        Err(e) => panic!("unexpected error with extreme config: {e}"),
    }
}

#[test]
fn small_max_marker_symbols_bounds_tail_and_gap_fill_preserves_speculation() {
    use std::sync::atomic::Ordering;

    let raw = random_fastq(2 << 20, 0xa11);
    let gz = gzip(&raw, 6);
    let starts = block_starts(&gz[10..gz.len() - 8]);
    assert!(starts.len() > 10, "need several dynamic blocks");
    // Place a forced split point far into the file with a small symbol cap so gap-fill hits `cap`
    // multiple times before reaching the worker's split point.
    let split = 80 + starts[starts.len() * 2 / 3] as u64;
    let stats = Arc::new(super::ParallelGzStats::default());
    let cfg = ParallelGzConfig {
        chunk_compressed_bytes: 1 << 30,
        max_marker_symbols: 64 << 10,
        stats: Some(Arc::clone(&stats)),
        split_points: Some(vec![split]),
        ..small_config()
    };
    let path = tmp_file("small_cap_gap_fill.gz", &gz);
    let (r, pieces) = decode_pieces(&path, &cfg, 3);
    let _ = std::fs::remove_file(&path);
    assert!(r.unwrap(), "parallel decode should succeed");
    assert!(pieces.concat() == raw);
    assert!(
        stats.redecode_runs.load(Ordering::Relaxed) >= 2,
        "expected multi-step gap-fill"
    );
    // The exact count depends on the deflate block layout; what matters is that the worker's
    // speculative chunk past the gap-fill is confirmed rather than discarded.
    assert!(
        stats.chunks_confirmed.load(Ordering::Relaxed) >= 1,
        "worker speculation after multi-step gap-fill must still be confirmed"
    );
    assert!(
        stats.max_chunk_symbols.load(Ordering::Relaxed) <= (64 << 10) + (80 << 10),
        "tail_cap and chunk cap must stay bounded by max_marker_symbols"
    );
}

#[test]
fn verify_sync_candidate_respects_abort_and_symbol_budget() {
    use std::sync::atomic::AtomicBool;

    // 1. Pre-set abort flag immediately aborts verification.
    let raw = random_fastq(256 << 10, 0xabc);
    let deflated = deflate_raw(&raw, 6, zlib_rs::Strategy::Default);
    let starts = block_starts(&deflated);
    let mut data = deflated;
    data.extend_from_slice(&[0u8; 8]);
    let end = data.len() << 3;
    let aborted = AtomicBool::new(true);
    assert_eq!(verify_sync_candidate(&data, starts[1], end, &aborted), None);

    // 2. A run-bomb block exceeding the step budget without a second dynamic block returns None. In
    //    `run_bomb_block`, every `00` bit pair is a 258-byte match, so appending 150 KiB of zeros
    //    produces 600,000+ tokens without allocating the expanded output.
    let (mut bomb, _) = run_bomb_block(64);
    bomb.truncate(bomb.len() - 1);
    bomb.resize(bomb.len() + 150_000, 0);
    let no_abort = AtomicBool::new(false);
    assert_eq!(
        verify_sync_candidate(&bomb, 0, bomb.len() << 3, &no_abort),
        None
    );
}

#[test]
fn multi_member_header_heavy_stream_bounds_chunk_input() {
    // Many members with large FEXTRA headers totaling > 2.5 MiB compressed bytes with tiny output,
    // exercising `ChunkInput::discard_before`.
    let member_payload = b"ACGT";
    let base = gzip(member_payload, 6);
    let header_body = vec![b'x'; 32 << 10];
    let mut member = vec![0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff];
    member.extend_from_slice(&(header_body.len() as u16).to_le_bytes());
    member.extend_from_slice(&header_body);
    member.extend_from_slice(&base[10..]);

    let count = 90usize; // ~2.9 MiB compressed, 360 bytes uncompressed
    let mut gz = Vec::with_capacity(member.len() * count);
    let mut expected = Vec::with_capacity(member_payload.len() * count);
    for _ in 0..count {
        gz.extend_from_slice(&member);
        expected.extend_from_slice(member_payload);
    }
    let path = tmp_file("header_heavy_members.gz", &gz);
    let file = std::fs::File::open(&path).unwrap();
    let len = file.metadata().unwrap().len();
    let (abort, bufs, byte_bufs) = (
        std::sync::atomic::AtomicBool::new(false),
        super::chunk::BufPool::default(),
        super::chunk::ByteBufPool::default(),
    );
    let first_hdr = super::parse_gzip_header(&gz).unwrap() as u64;
    let mut input = super::chunk::ChunkInput::new(&file, len, first_hdr);
    let d = super::chunk::decode_range(
        &mut input,
        super::chunk::Pos::Block(first_hdr << 3),
        None,
        true,
        super::chunk::Stop::AtOrAfter(u64::MAX),
        usize::MAX,
        0,
        false,
        &abort,
        &bufs,
        &byte_bufs,
        &mut None,
        None,
    )
    .unwrap();
    let _ = std::fs::remove_file(&path);
    assert!(
        input.buffered_len() < (2 << 20),
        "input buffer grew to {} bytes",
        input.buffered_len()
    );
    assert_eq!(d.len(), expected.len());
    let super::chunk::DecodedData::Palette(pb) = &d.data else {
        panic!("expected palette payload");
    };
    assert_eq!(pb.tiles.len(), 1);
    assert_eq!(pb.tiles[0].kind, super::palette::TileKind::AsciiLiteral);
    assert_eq!(
        &pb.data[pb.tiles[0].data_start..pb.tiles[0].data_end],
        &expected[..]
    );
}

#[test]
fn validate_kraft_handles_complete_oversubscribed_undersubscribed_and_single() {
    use super::huffman::validate_kraft;

    // Complete 2-symbol tree: two 1-bit codes.
    assert!(validate_kraft(&[1, 1], false));
    assert!(validate_kraft(&[1, 1], true));
    // Complete 3-symbol tree: 1, 2, 2.
    assert!(validate_kraft(&[1, 2, 2], false));
    // Oversubscribed: three 1-bit codes.
    assert!(!validate_kraft(&[1, 1, 1], false));
    assert!(!validate_kraft(&[1, 1, 1], true));
    // Undersubscribed: two 2-bit codes.
    assert!(!validate_kraft(&[2, 2], false));
    assert!(!validate_kraft(&[2, 2], true));
    // Empty and single 1-bit code: allowed only with `allow_incomplete_single`.
    assert!(!validate_kraft(&[0, 0, 0], false));
    assert!(validate_kraft(&[0, 0, 0], true));
    assert!(!validate_kraft(&[0, 1, 0], false));
    assert!(validate_kraft(&[0, 1, 0], true));
    // Single 2-bit code is rejected even when `allow_incomplete_single` is true.
    assert!(!validate_kraft(&[0, 2, 0], true));
    // Code length > 15 is always rejected.
    assert!(!validate_kraft(&[16], true));
}

#[test]
fn inflate_fast_loop_edge_cases_match_reference() {
    // Exercises RLE dist=1, short periods dist=2..15, non-overlapping dist>=16, overlapping
    // matches, 32 KiB window boundary copies, short tails, and table reuse across dynamic, fixed,
    // and stored blocks.
    let mut payload = Vec::new();
    // 1. RLE runs (dist=1) of varying lengths including 3..=258 and >3000.
    for len in [3usize, 4, 7, 8, 15, 16, 17, 63, 258, 1024] {
        payload.extend(std::iter::repeat_n(b'~', len));
        payload.push(b'!');
    }
    // 2. Short-period repeating patterns for every distance in 2..=15.
    for period in 2usize..=15 {
        let pat: Vec<u8> = (0..period).map(|k| b'A' + (k as u8)).collect();
        for _ in 0..40 {
            payload.extend_from_slice(&pat);
        }
        payload.push(b'\n');
    }
    // 3. Exact 32 KiB boundary echo: emit 32 KiB of distinct patterned bytes, then repeat.
    let mut rnd = xorshift(0x3232_3232);
    let block32k: Vec<u8> = (0..WINDOW_SIZE)
        .map(|_| b'a' + (rnd() % 26) as u8)
        .collect();
    payload.extend_from_slice(&block32k);
    payload.extend_from_slice(&block32k[..4096]);
    payload.extend_from_slice(&block32k[WINDOW_SIZE - 4096..]);
    // 4. Short tail literals at the very end of the block.
    payload.extend_from_slice(b"XYZ");

    for (level, strategy) in [
        (1, zlib_rs::Strategy::Default),
        (6, zlib_rs::Strategy::Default),
        (9, zlib_rs::Strategy::Default),
        (6, zlib_rs::Strategy::Fixed),
        (6, zlib_rs::Strategy::HuffmanOnly),
        (6, zlib_rs::Strategy::Rle),
    ] {
        let deflated = deflate_raw(&payload, level, strategy);
        let mut br_ref = BitReader::from_bit_offset(&deflated, 0);
        let mut br_fast = BitReader::from_bit_offset(&deflated, 0);
        let (mut out_ref, mut out_fast) = (Vec::new(), Vec::new());
        loop {
            let r = decode_one_block_markers_reference(&mut br_ref, &mut out_ref, 0, false);
            let f = decode_one_block_markers(&mut br_fast, &mut out_fast, 0, false);
            assert_eq!(f, r, "level {level} strategy {strategy:?}");
            assert_eq!(out_fast, out_ref, "level {level} strategy {strategy:?}");
            assert_eq!(br_fast.bit_pos(), br_ref.bit_pos());
            if r == Some(true) {
                break;
            }
        }
        let decoded_bytes: Vec<u8> = out_fast.iter().map(|&s| s as u8).collect();
        assert_eq!(
            decoded_bytes, payload,
            "level {level} strategy {strategy:?}"
        );
    }
}

#[test]
fn sync_finder_progressive_read_and_swar_scan_across_sizes() {
    use std::sync::atomic::AtomicBool;

    let abort = AtomicBool::new(false);
    // Small (~128 KiB compressed), medium (~400 KiB compressed), and large (~1.5 MiB compressed)
    // dynamic-block streams exercising 64 KiB, 256 KiB, and 768 KiB progressive sync stages.
    for (idx, raw_len) in [512usize << 10, 2 << 20, 6 << 20].into_iter().enumerate() {
        let raw = random_fastq(raw_len, 0x51a0 + idx as u64);
        let gz = gzip(&raw, 6);
        let path = tmp_file(&format!("sync_prog_{idx}.gz"), &gz);
        let file = std::fs::File::open(&path).unwrap();
        let file_len = file.metadata().unwrap().len();
        let from_byte = (file_len / 3).max(16);
        let cell = super::sync::SyncCell::new(from_byte, None);
        let pos = cell.get(&file, file_len, &abort);
        let _ = std::fs::remove_file(&path);
        assert!(
            matches!(pos, Some(super::chunk::Pos::Block(_))),
            "size {raw_len}: expected verified Dynamic block sync point, got {pos:?}"
        );
        // Verify SWAR scan finds the exact same split point as scalar `quick_dynamic_header_check`.
        let split =
            find_deflate_block_start(&gz, (from_byte as usize) << 3, (gz.len() - 8) << 3, &abort);
        assert_eq!(
            split.map(|b| super::chunk::Pos::Block(b as u64)),
            pos,
            "size {raw_len}: SyncCell and find_deflate_block_start disagree"
        );
    }
}

#[test]
fn palette_bytes_round_trip_and_simd_vs_scalar_equivalence() {
    use super::inflate::MARKER;
    use super::palette::{
        PALETTE_MAX_MARKERS, PaletteBytes, TileKind, fill_palette_lut, init_ascii_lut,
        resolve_palette_escaped, resolve_palette_no_escape, resolve_palette_no_escape_scalar,
        resolve_raw_u16_bytes, with_encoder_scratch,
    };

    let mut rnd = xorshift(0x9a1e_77e5);
    let mut window = [0u8; WINDOW_SIZE];
    for b in &mut window {
        *b = (rnd() & 0xff) as u8;
    }

    let reference_resolve = |syms: &[u16]| -> Vec<u8> {
        syms.iter()
            .map(|&s| {
                if s & MARKER != 0 {
                    window[usize::from(s & !MARKER)]
                } else {
                    s as u8
                }
            })
            .collect()
    };

    let encode_and_resolve = |syms: &[u16], expected_kind: TileKind| -> Vec<u8> {
        let mut pb = PaletteBytes::new(Vec::new());
        with_encoder_scratch(|enc| pb.push_syms(syms, enc));
        assert_eq!(pb.total_syms, syms.len());
        assert_eq!(pb.tiles.len(), 1);
        assert_eq!(pb.tiles[0].kind, expected_kind);

        let tile = pb.tiles[0];
        let src = &pb.data[tile.data_start..tile.data_end];
        let mut out = vec![0u8; syms.len()];
        let mut lut = init_ascii_lut();
        match tile.kind {
            TileKind::AsciiLiteral => out.copy_from_slice(src),
            TileKind::PaletteNoEscape => {
                let ps = tile.pal_start as usize;
                let pal = &pb.palettes[ps..ps + usize::from(tile.pal_len)];
                fill_palette_lut(&mut lut, pal, &window);
                resolve_palette_no_escape(&mut out, src, &lut);
                let mut scalar = vec![0u8; syms.len()];
                resolve_palette_no_escape_scalar(&mut scalar, src, &lut);
                assert_eq!(out, scalar, "SIMD and scalar disagree on PaletteNoEscape");
            },
            TileKind::PaletteEscaped => {
                let ps = tile.pal_start as usize;
                let pal = &pb.palettes[ps..ps + usize::from(tile.pal_len)];
                fill_palette_lut(&mut lut, pal, &window);
                let written = resolve_palette_escaped(&mut out, src, &lut, &window);
                assert_eq!(written, syms.len());
            },
            TileKind::RawU16 => {
                resolve_raw_u16_bytes(&mut out, src, &window);
            },
        }
        out
    };

    // 1. Pure ASCII (< 0x80).
    let ascii: Vec<u16> = (0..2048).map(|i| (i % 128) as u16).collect();
    assert_eq!(
        encode_and_resolve(&ascii, TileKind::AsciiLiteral),
        reference_resolve(&ascii)
    );

    // 2. ASCII + <= 127 distinct markers (PaletteNoEscape).
    let mut with_markers = Vec::with_capacity(4096);
    for i in 0..4096usize {
        if i % 5 == 0 {
            with_markers.push(MARKER | ((i * 37) % PALETTE_MAX_MARKERS) as u16);
        } else {
            with_markers.push(u16::from(b"ACGT\n"[i % 5]));
        }
    }
    assert_eq!(
        encode_and_resolve(&with_markers, TileKind::PaletteNoEscape),
        reference_resolve(&with_markers)
    );

    // 3. > 127 distinct markers + occasional non-ASCII bytes 0x80..=0xFF (PaletteEscaped).
    let mut escaped = Vec::with_capacity(4096);
    for i in 0..4096usize {
        if i < 200 {
            // 200 distinct markers: first 127 fit in palette, remaining 73 use 0xFF escapes.
            escaped.push(MARKER | (i * 100) as u16);
        } else if i % 64 == 0 {
            escaped.push(0x80 + (i % 128) as u16);
        } else {
            escaped.push(u16::from(b'A') + (i % 4) as u16);
        }
    }
    assert_eq!(
        encode_and_resolve(&escaped, TileKind::PaletteEscaped),
        reference_resolve(&escaped)
    );

    // 4. Dense non-ASCII binary data triggers clean fallback to RawU16.
    let binary: Vec<u16> = (0..1024).map(|i| (i % 256) as u16).collect();
    assert_eq!(
        encode_and_resolve(&binary, TileKind::RawU16),
        reference_resolve(&binary)
    );

    // 5. Exhaustive SIMD vs scalar equivalence across all lengths 0..=4096.
    let mut lut = init_ascii_lut();
    let pal: Vec<u16> = (0..PALETTE_MAX_MARKERS as u16).map(|i| i * 251).collect();
    fill_palette_lut(&mut lut, &pal, &window);
    let mut src = vec![0u8; 4096];
    for (i, b) in src.iter_mut().enumerate() {
        *b = if i % 19 == 0 {
            0x80 + ((i / 19) % PALETTE_MAX_MARKERS) as u8
        } else {
            (i % 128) as u8
        };
    }
    let mut simd_out = vec![0u8; 4096];
    let mut scalar_out = vec![0u8; 4096];
    for len in 0..=4096usize {
        resolve_palette_no_escape(&mut simd_out[..len], &src[..len], &lut);
        resolve_palette_no_escape_scalar(&mut scalar_out[..len], &src[..len], &lut);
        assert_eq!(
            &simd_out[..len],
            &scalar_out[..len],
            "SIMD vs scalar mismatch at len={len}"
        );
    }
}

#[test]
fn auto_policy_and_chunk0_direct_match_reference_across_workloads() {
    use std::sync::atomic::Ordering;

    // 0. Auto is the default delivery mode.
    assert_eq!(DeliveryMode::default(), DeliveryMode::Auto);
    assert_eq!(
        ParallelGzConfig::default().delivery_mode(),
        DeliveryMode::Auto
    );

    // 1. Unit-test the static one-shot analytical rule `select_redecode`.
    assert!(!super::pipeline::select_redecode(
        DeliveryMode::Resolve,
        32,
        1,
        100,
        110.0
    ));
    assert!(super::pipeline::select_redecode(
        DeliveryMode::Redecode,
        2,
        100,
        100,
        110.0
    ));
    assert!(!super::pipeline::select_redecode(
        DeliveryMode::Auto,
        8,
        100,
        400,
        110.0
    )); // 8 * 4 = 32 < 110
    assert!(super::pipeline::select_redecode(
        DeliveryMode::Auto,
        16,
        100,
        800,
        110.0
    )); // 16 * 8 = 128 >= 110
    assert!(!super::pipeline::select_redecode(
        DeliveryMode::Auto,
        16,
        0,
        0,
        110.0
    ));

    // 2. End-to-end equivalence across Auto (both below and above threshold), Resolve, and Redecode
    //    against flate2 across FASTQ, highly compressible, incompressible, and multi-member
    //    workloads.
    let fastq = random_fastq(3 << 20, 0xaa01);
    let compressible = vec![b'~'; 6 << 20];
    let mut rnd = xorshift(0xbb02);
    let incompressible: Vec<u8> = (0..(2 << 20)).map(|_| (rnd() & 0xff) as u8).collect();
    let multi_gz = [gzip(&fastq[..1 << 20], 6), gzip(&fastq[1 << 20..], 2)].concat();

    let cases: [(&str, Vec<u8>, Vec<u8>); 4] = [
        ("auto_fastq.gz", gzip(&fastq, 6), fastq.clone()),
        ("auto_comp.gz", gzip(&compressible, 6), compressible),
        ("auto_incomp.gz", gzip(&incompressible, 6), incompressible),
        ("auto_multi.gz", multi_gz, fastq),
    ];

    for (name, gz, expected) in cases {
        let mut reference = Vec::new();
        io::Read::read_to_end(
            &mut flate2::read::MultiGzDecoder::new(&gz[..]),
            &mut reference,
        )
        .unwrap();
        assert_eq!(reference, expected, "{name}: reference sanity");

        let path = tmp_file(name, &gz);
        for (mode, thresh) in [
            (DeliveryMode::Resolve, 110.0),
            (DeliveryMode::Redecode, 110.0),
            (DeliveryMode::Auto, 1000.0), // Forces Resolve via Auto
            (DeliveryMode::Auto, 1.0),    // Forces Redecode via Auto
        ] {
            let stats = Arc::new(super::ParallelGzStats::default());
            let cfg = small_config()
                .set_delivery_mode(mode)
                .set_redecode_threshold(thresh)
                .set_stats(Arc::clone(&stats));
            let mut out = Vec::new();
            let res = decompress_file_parallel_with_config(&path, &pool(4), &cfg, |c| {
                out.extend_from_slice(&c);
                Ok(())
            })
            .unwrap();
            if res {
                assert!(
                    out == reference,
                    "{name} ({mode:?}, thresh={thresh}): output differs"
                );
                if mode == DeliveryMode::Auto && thresh == 1000.0 {
                    assert_eq!(
                        stats.reinflate_chunks.load(Ordering::Relaxed),
                        0,
                        "{name}: high threshold Auto should stay in Resolve"
                    );
                }
                if mode == DeliveryMode::Auto
                    && thresh == 1.0
                    && stats.chunks_confirmed.load(Ordering::Relaxed) > 1
                {
                    assert!(
                        stats.reinflate_chunks.load(Ordering::Relaxed) > 0,
                        "{name}: low threshold Auto should choose Redecode"
                    );
                }
            }
        }
        let _ = std::fs::remove_file(&path);
    }
}

/// Decodes `path` with a sink that counts the bytes handed to `on_slab` but not yet to
/// `on_seams`, which is what the collecting sink of `decompress_file_parallel` buffers, and an
/// `on_seams` that takes `seam_delay` per call. Returns the result, the output and the peak of
/// that count.
fn decode_counting_undelivered(
    path: &Path,
    cfg: &ParallelGzConfig,
    threads: usize,
    seam_delay: std::time::Duration,
) -> (io::Result<bool>, Vec<u8>, usize) {
    use std::sync::atomic::AtomicUsize;
    use std::sync::atomic::Ordering::SeqCst;

    struct Live {
        live: AtomicUsize,
        peak: AtomicUsize,
    }
    impl ParallelGzSink<Vec<u8>> for Live {
        fn init_chunk(&self, _idx: usize, _origin: bool) -> Vec<u8> {
            Vec::new()
        }

        fn on_slab(&self, st: &mut Vec<u8>, b: &[u8]) -> io::Result<()> {
            st.extend_from_slice(b);
            let now = self.live.fetch_add(b.len(), SeqCst) + b.len();
            self.peak.fetch_max(now, SeqCst);
            Ok(())
        }
    }
    let sink = Live {
        live: AtomicUsize::new(0),
        peak: AtomicUsize::new(0),
    };
    let mut out = Vec::new();
    let r = decompress_file_parallel_streaming_with_config(
        path,
        &pool(threads),
        cfg,
        &sink,
        |states, _| {
            std::thread::sleep(seam_delay);
            for s in states {
                sink.live.fetch_sub(s.len(), SeqCst);
                out.extend_from_slice(&s);
            }
            Ok(())
        },
    );
    (r, out, sink.peak.load(SeqCst))
}

/// On run-heavy input (500:1 to 1000:1) every chunk reaches the symbol cap and the rest of its
/// range is decoded sequentially in capped pieces. Those pieces wait for room among the deliveries
/// in flight, so the output buffered by the sink stays within a few pieces per chunk in flight.
#[test]
fn highly_compressible_input_bounds_undelivered_output() {
    let n = 64 << 20;
    let mut rnd = xorshift(0x5eed_f00d_d15c);
    let disk_image: Vec<u8> = (0..(64 << 10))
        .map(|_| rnd() as u8)
        .chain(std::iter::repeat_n(0, n))
        .collect();
    let inputs: [(&str, Vec<u8>, i32); 4] = [
        ("zeros", vec![0u8; n], 6),
        ("n_run", vec![b'N'; n], 6),
        ("acgt_repeat", b"ACGT".repeat(n / 4), 9),
        ("random_then_zeros", disk_image, 6),
    ];
    let (in_flight, cap) = (4usize, 64usize << 10);
    // A piece holds at most the symbol cap plus one block's overshoot (see
    // `max_marker_symbols`); deliveries in flight are bounded by the chunks in flight, with gap
    // pieces counted against the same bound.
    let piece = cap + (64 << 10);
    let bound = (2 * in_flight + 2) * piece;
    for (name, raw, level) in &inputs {
        let gz = gzip(raw, *level);
        assert!(
            raw.len() / gz.len() > 400,
            "{name}: ratio {} too low",
            raw.len() / gz.len()
        );
        let path = tmp_file(&format!("compressible_{name}.gz"), &gz);
        for mode in MODES {
            let cfg = ParallelGzConfig {
                min_parallel_bytes: 0,
                min_chunk_bytes: 4 << 10,
                max_marker_symbols: cap,
                chunks_in_flight: in_flight,
                delivery_mode: mode,
                ..ParallelGzConfig::default()
            };
            let (r, out, peak) =
                decode_counting_undelivered(&path, &cfg, 4, std::time::Duration::ZERO);
            assert!(matches!(r, Ok(true)), "{name}, {mode:?}: {r:?}");
            assert!(out == *raw, "{name}, {mode:?}: output differs");
            assert!(
                peak <= bound,
                "{name}, {mode:?}: {peak} undelivered bytes, bound {bound}"
            );
        }
        let _ = std::fs::remove_file(&path);
    }
}

/// With re-decoding delivery, chunks keep their decompressed output from delivery until it is
/// collected, so the chunks that may hold memory times the output each aims for stay within
/// `symbol_memory_bytes`, at any thread count.
#[test]
fn redecode_limits_fit_symbol_memory() {
    for budget in [64usize << 20, 1 << 30] {
        let cfg = ParallelGzConfig {
            symbol_memory_bytes: budget,
            ..ParallelGzConfig::default()
        };
        for threads in [2usize, 3, 4, 8, 16, 32, 64, 128] {
            let (max_active, max_mem_chunks, _, chunk_output, _) =
                super::pipeline::pipeline_limits(&cfg, threads, true);
            assert!(
                max_mem_chunks >= max_active,
                "{threads} threads: {max_mem_chunks}"
            );
            if chunk_output > 1 << 20 {
                assert!(
                    max_mem_chunks * chunk_output <= budget,
                    "{threads} threads, budget {budget}: {max_mem_chunks} x {chunk_output}"
                );
            }
        }
    }
}

/// `DeliveryMode::Auto` choosing `Redecode` with a slow consumer: the output waiting for
/// `on_seams` stays within `symbol_memory_bytes` (plus the chunks' deviation from their planned
/// size).
#[test]
fn auto_redecode_bounds_output_waiting_for_a_slow_consumer() {
    let raw = random_fastq(64 << 20, 0x3e3e);
    let path = tmp_file("auto_redecode_budget.gz", &gzip(&raw, 1));
    let budget = 24usize << 20;
    let cfg = ParallelGzConfig {
        min_parallel_bytes: 0,
        min_chunk_bytes: 4 << 10,
        symbol_memory_bytes: budget,
        delivery_mode: DeliveryMode::Auto,
        redecode_threshold: 1.0,
        ..ParallelGzConfig::default()
    };
    let stats = Arc::new(super::ParallelGzStats::default());
    let cfg = cfg.set_stats(Arc::clone(&stats));
    let (r, out, peak) =
        decode_counting_undelivered(&path, &cfg, 4, std::time::Duration::from_millis(20));
    let _ = std::fs::remove_file(&path);
    assert!(matches!(r, Ok(true)), "{r:?}");
    assert!(out == raw, "output differs");
    assert!(
        stats
            .reinflate_chunks
            .load(std::sync::atomic::Ordering::Relaxed)
            > 0,
        "Auto should choose Redecode"
    );
    assert!(
        peak <= budget + budget / 2,
        "{peak} undelivered bytes, budget {budget}"
    );
}

/// The collecting sink reserves each chunk's buffer for the chunk size of the delivery mode
/// `DeliveryMode::Auto` decides on, not the size planned for `Resolve`.
#[test]
fn chunk_output_is_reported_after_the_auto_decision() {
    let raw = random_fastq(4 << 20, 0x7a7a);
    let path = tmp_file("auto_chunk_output.gz", &gzip(&raw, 6));
    let threads = 4;
    let base = ParallelGzConfig {
        min_parallel_bytes: 0,
        symbol_memory_bytes: 64 << 20,
        delivery_mode: DeliveryMode::Auto,
        ..ParallelGzConfig::default()
    };
    for (threshold, sliding) in [(1.0, true), (1e12, false)] {
        let cfg = base.clone().set_redecode_threshold(threshold);
        let expected = super::pipeline::pipeline_limits(&cfg, threads, sliding).3;
        let mut reported = None;
        let file = std::fs::File::open(&path).unwrap();
        let mut out = Vec::new();
        let r = super::pipeline::run_file(
            &file,
            &pool(threads),
            &cfg,
            &CollectSink,
            |c| reported = Some(c),
            |states: Vec<Vec<u8>>, _| {
                for s in states {
                    out.extend_from_slice(&s);
                }
                Ok(())
            },
        );
        assert!(matches!(r, Ok(true)), "{r:?}");
        assert!(out == raw);
        assert_eq!(reported, Some(expected), "threshold {threshold}");
    }
    let _ = std::fs::remove_file(&path);
    // The budget gives the two modes different chunk sizes.
    assert_ne!(
        super::pipeline::pipeline_limits(&base, threads, true).3,
        super::pipeline::pipeline_limits(&base, threads, false).3
    );
}

/// Collects each chunk's bytes.
struct CollectSink;

impl ParallelGzSink<Vec<u8>> for CollectSink {
    fn init_chunk(&self, _idx: usize, _origin: bool) -> Vec<u8> {
        Vec::new()
    }

    fn on_slab(&self, st: &mut Vec<u8>, b: &[u8]) -> io::Result<()> {
        st.extend_from_slice(b);
        Ok(())
    }
}
