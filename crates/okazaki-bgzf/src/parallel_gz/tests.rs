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
const MODES: [DeliveryMode; 2] = [DeliveryMode::Resolve, DeliveryMode::Redecode];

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

fn small_config() -> ParallelGzConfig {
    ParallelGzConfig {
        min_parallel_bytes: 0,
        chunk_compressed_bytes: 256 << 10,
        min_chunk_bytes: 64 << 10,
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

/// Pools of fewer than three threads are declined before any callback runs.
#[test]
fn small_pools_decline_without_callbacks() {
    let raw = random_fastq(4 << 20, 0x7e0);
    let path = tmp_file("small_pool.gz", &gzip(&raw, 6));
    for threads in [1, 2] {
        let (r, pieces) = decode_pieces(&path, &small_config(), threads);
        assert!(matches!(r, Ok(false)), "{threads} threads: {r:?}");
        assert!(pieces.is_empty());
    }
    let (r, pieces) = decode_pieces(&path, &small_config(), 3);
    let _ = std::fs::remove_file(&path);
    assert!(matches!(r, Ok(true)), "3 threads: {r:?}");
    assert!(pieces.concat() == raw);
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
            _ => assert_eq!(reinflated, 0),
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

    use super::chunk::{BufPool, ChunkInput, End, Pos, Stop, decode_range, reinflate};

    let raw = random_fastq(2 << 20, 0x1f6);
    let path = tmp_file("reinflate_mismatch.gz", &gzip(&raw, 6));
    let file = std::fs::File::open(&path).unwrap();
    let len = file.metadata().unwrap().len();
    let (abort, bufs) = (AtomicBool::new(false), BufPool::default());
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
        &mut None,
        None,
    )
    .unwrap();
    assert!(d.reinflate && d.dropped > 0 && d.syms.len() < 1 << 20);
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
        d.dropped = d.dropped.wrapping_add_signed(delta);
        let (r, _) = run(&d);
        assert!(r.is_err(), "length off by {delta} accepted");
        d.dropped = d.dropped.wrapping_add_signed(-delta);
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
    let (abort, bufs) = (
        std::sync::atomic::AtomicBool::new(false),
        super::chunk::BufPool::default(),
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
    let decoded_bytes: Vec<u8> = d.syms.iter().map(|&s| s as u8).collect();
    assert_eq!(decoded_bytes, expected);
}

/// Decodes `path` with a sink that counts the bytes handed to `on_slab` but not yet to
/// `on_seams`, which is what the collecting sink of `decompress_file_parallel` buffers. Returns
/// the result, the output and the peak of that count.
fn decode_counting_undelivered(
    path: &Path,
    cfg: &ParallelGzConfig,
    threads: usize,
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
            let (r, out, peak) = decode_counting_undelivered(&path, &cfg, 4);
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
