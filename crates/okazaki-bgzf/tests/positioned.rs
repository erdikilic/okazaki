//! Positioned reads of regular files checked against streaming reads: data, block metadata and
//! errors agree for valid, corrupted, truncated and adversarial input, at any range size and
//! thread count.
#![cfg(unix)]

use std::fs::{File, OpenOptions};
use std::io::{self, Cursor, Seek, SeekFrom, Write};
use std::num::NonZeroUsize;
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

use okazaki_bgzf::{
    BatchReader, BatchScanner, CompressionLevel, EOF_BLOCK, ReaderBuilder, encode_block,
    encode_blocks,
};

/// Range sizes forced on positioned reads; `None` sizes ranges from the compression ratio.
const RANGES: [Option<u64>; 4] = [Some(17), Some(1024), Some(4096), None];

/// The forced range sizes worth testing on a file of `len` bytes: a range can read up to 64 KiB
/// past its end, so tiny ranges on large files only repeat the same work.
fn ranges_for(len: usize) -> impl Iterator<Item = Option<u64>> {
    RANGES
        .into_iter()
        .filter(move |r| r.is_none_or(|r| len as u64 <= r * 4096))
}

/// Largest payload of a BGZF block written by this crate.
const FULL: usize = 0xff00;

static FILE_ID: AtomicUsize = AtomicUsize::new(0);

/// Writes `bytes` to a uniquely named file in the test scratch directory.
fn temp_file(bytes: &[u8]) -> PathBuf {
    let id = FILE_ID.fetch_add(1, Ordering::Relaxed);
    let path = PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("positioned-{}-{id}.bgz", std::process::id()));
    std::fs::write(&path, bytes).unwrap();
    path
}

/// Deterministic xorshift generator.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

/// `len` bytes mixing DNA-like runs and noise, so blocks compress to varying sizes.
fn payload(rng: &mut Rng, len: usize) -> Vec<u8> {
    let noisy = rng.below(3) == 0;
    (0..len)
        .map(|i| {
            if noisy {
                rng.next() as u8
            } else {
                b"ACGTACGGTTNA"[(i * 7 + i / 13) % 12]
            }
        })
        .collect()
}

/// `n` blocks of random payload sizes up to `max_len` (including empty blocks), without the EOF
/// block.
fn random_blocks(seed: u64, n: usize, max_len: usize) -> Vec<u8> {
    let mut rng = Rng(seed);
    let mut out = Vec::new();
    for _ in 0..n {
        let len = match rng.below(6) {
            0 => 0,
            1 => rng.below(64),
            2 => max_len,
            _ => rng.below(max_len),
        };
        let level = CompressionLevel::new([0u8, 1, 6][rng.below(3)]).unwrap();
        encode_block(level, &payload(&mut rng, len), &mut out).unwrap();
    }
    out
}

fn with_eof(mut blocks: Vec<u8>) -> Vec<u8> {
    blocks.extend_from_slice(&EOF_BLOCK);
    blocks
}

/// CRC-32 of `data`.
fn crc32(data: &[u8]) -> u32 {
    let mut c = flate2::Crc::new();
    c.update(data);
    c.sum()
}

/// A stored block whose compressed size is the BGZF maximum, 65536 bytes.
fn max_size_stored_block(fill: u8) -> Vec<u8> {
    let n = 65536 - 18 - 8 - 5;
    let data = vec![fill; n];
    let mut out = vec![
        0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0, 0xff, 0xff,
    ];
    out.push(1);
    out.extend_from_slice(&(n as u16).to_le_bytes());
    out.extend_from_slice(&(!(n as u16)).to_le_bytes());
    out.extend_from_slice(&data);
    out.extend_from_slice(&crc32(&data).to_le_bytes());
    out.extend_from_slice(&(n as u32).to_le_bytes());
    assert_eq!(out.len(), 65536);
    out
}

/// A block holding `data` whose header carries an extra subfield of `extra` bytes before `BC`.
fn extended_header_block(data: &[u8], extra: usize) -> Vec<u8> {
    let mut plain = Vec::new();
    encode_block(CompressionLevel::FAST, data, &mut plain).unwrap();
    let cdata = &plain[18..];
    let xlen = 4 + extra + 6;
    let total = 12 + xlen + cdata.len();
    let mut out = vec![0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff];
    out.extend_from_slice(&(xlen as u16).to_le_bytes());
    out.extend_from_slice(b"XY");
    out.extend_from_slice(&(extra as u16).to_le_bytes());
    out.extend((0..extra).map(|i| i as u8));
    out.extend_from_slice(&[b'B', b'C', 2, 0]);
    out.extend_from_slice(&((total - 1) as u16).to_le_bytes());
    out.extend_from_slice(cdata);
    out
}

/// What a reader delivered: inflated bytes, block metadata, the error that ended reading, and
/// the error of the following call.
#[derive(Debug, PartialEq)]
struct Run {
    data: Vec<u8>,
    blocks: Vec<(u64, u32, u32)>,
    err: Option<(io::ErrorKind, String)>,
    after: Option<(io::ErrorKind, String)>,
}

fn collect<R: io::Read + Send + 'static>(mut r: BatchReader<R>) -> Run {
    let mut data = Vec::new();
    let mut blocks = Vec::new();
    let err = loop {
        match r.next_batch() {
            Ok(Some(b)) => {
                assert!(!b.is_empty());
                let mut next_start = 0;
                for m in b.blocks() {
                    assert_eq!(m.data_start, next_start);
                    next_start += m.data_len;
                    blocks.push((m.compressed_offset, m.compressed_size, m.data_len));
                }
                assert_eq!(next_start as usize, b.data().len());
                data.extend_from_slice(b.data());
            },
            Ok(None) => break None,
            Err(e) => break Some((e.kind(), e.to_string())),
        }
    };
    let after = match r.next_batch() {
        Ok(Some(_)) => panic!("batch after the end"),
        Ok(None) => None,
        Err(e) => Some((e.kind(), e.to_string())),
    };
    // Empty blocks appear only in batches that also hold data, which depends on batch bounds.
    blocks.retain(|b| b.2 != 0);
    Run {
        data,
        blocks,
        err,
        after,
    }
}

fn base_builder(threads: usize, blocks_per_batch: usize, require_eof: bool) -> ReaderBuilder {
    ReaderBuilder::new()
        .set_worker_count(NonZeroUsize::new(threads).unwrap())
        .set_blocks_per_batch(blocks_per_batch)
        .set_require_eof_block(require_eof)
}

/// Reads `path` from `offset` by streaming, one block per batch, so every block before an error
/// is delivered.
fn streaming(path: &PathBuf, offset: u64, require_eof: bool) -> Run {
    let mut f = File::open(path).unwrap();
    f.seek(SeekFrom::Start(offset)).unwrap();
    let r = base_builder(2, 1, require_eof)
        .set_positioned_reads(false)
        .build_batch_reader(f)
        .unwrap();
    assert!(!r.uses_positioned_reads());
    collect(r)
}

fn positioned_with(path: &PathBuf, offset: u64, builder: ReaderBuilder) -> Run {
    let mut f = File::open(path).unwrap();
    f.seek(SeekFrom::Start(offset)).unwrap();
    let r = builder.build_batch_reader(f).unwrap();
    assert!(r.uses_positioned_reads());
    collect(r)
}

/// Builders covering dedicated workers and pools of 1 and 2 threads.
fn engines(blocks_per_batch: usize, require_eof: bool, range: Option<u64>) -> Vec<ReaderBuilder> {
    let mut base = base_builder(3, blocks_per_batch, require_eof);
    if let Some(r) = range {
        base = base.set_range_bytes(r);
    }
    #[cfg(not(feature = "rayon"))]
    {
        vec![base]
    }
    #[cfg(feature = "rayon")]
    {
        let mut out = vec![base.clone()];
        for threads in [1, 2] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            out.push(base.clone().set_rayon_pool(Arc::new(pool)));
        }
        out
    }
}

/// Asserts positioned reads of `bytes` (from `offset`) match streaming reads, for every range
/// size, batch size and engine, and returns the streaming result.
fn assert_matches_streaming(bytes: &[u8], offset: u64, require_eof: bool) -> Run {
    let path = temp_file(bytes);
    let expected = streaming(&path, offset, require_eof);
    for range in ranges_for(bytes.len()) {
        for bpb in [1, 3, 8] {
            for b in engines(bpb, require_eof, range) {
                let got = positioned_with(&path, offset, b.clone());
                assert_eq!(
                    got, expected,
                    "range {range:?}, blocks per batch {bpb}, builder {b:?}"
                );
            }
        }
    }
    std::fs::remove_file(path).unwrap();
    expected
}

#[test]
fn random_block_sizes_match_streaming() {
    for seed in 1..4 {
        let bytes = with_eof(random_blocks(seed, 40, if seed == 1 { FULL } else { 1500 }));
        let run = assert_matches_streaming(&bytes, 0, true);
        assert!(run.err.is_none());
        assert!(!run.data.is_empty());
    }
}

#[test]
fn max_size_and_extended_header_blocks_match_streaming() {
    let mut bytes = Vec::new();
    for i in 0..5u8 {
        bytes.extend_from_slice(&max_size_stored_block(b'a' + i));
        bytes.extend_from_slice(&extended_header_block(&[i; 3000], usize::from(i) * 37));
        encode_block(CompressionLevel::FAST, &[], &mut bytes).unwrap();
    }
    let run = assert_matches_streaming(&with_eof(bytes), 0, true);
    assert!(run.err.is_none());
    assert_eq!(run.data.len(), 5 * (65505 + 3000));
}

#[test]
fn concatenated_files_and_nonzero_base_offset() {
    let a = with_eof(random_blocks(7, 12, 900));
    let b = with_eof(random_blocks(8, 9, FULL));
    let mut bytes = b"not BGZF: bytes before the reader's start position".to_vec();
    let offset = bytes.len() as u64;
    bytes.extend_from_slice(&a);
    bytes.extend_from_slice(&b);
    let run = assert_matches_streaming(&bytes, offset, true);
    assert!(run.err.is_none());
    assert_eq!(run.blocks.first().map(|b| b.0), Some(0));
}

#[test]
fn bgzf_inside_stored_bgzf_is_read_exactly() {
    // A level-0 BGZF file of a BGZF file holds the inner blocks literally: every range of the
    // outer file is full of well-formed fake block chains.
    // Small inner blocks put several fake blocks between two true boundaries, so jobs claim
    // fake starts that are rejected and read again from the confirmed boundary.
    for inner in [
        with_eof(random_blocks(11, 30, 2000)),
        with_eof(random_blocks(12, 600, 24)),
        with_eof(random_blocks(13, 3000, 40)),
    ] {
        let mut outer = Vec::new();
        encode_blocks(CompressionLevel::NONE, &inner, &mut outer).unwrap();
        let outer = with_eof(outer);
        let run = assert_matches_streaming(&outer, 0, true);
        assert_eq!(run.data, inner);
        assert!(run.err.is_none());
    }
}

#[test]
fn truncation_at_every_offset_matches_streaming() {
    let mut rng = Rng(5);
    let mut full = Vec::new();
    for len in [300, 0, 120, 700] {
        encode_block(CompressionLevel::FAST, &payload(&mut rng, len), &mut full).unwrap();
    }
    let full = with_eof(full);
    let all_data = assert_matches_streaming(&full, 0, true).data;
    assert!(!all_data.is_empty());
    let path = temp_file(&full);
    let mut builders = Vec::new();
    for range in [Some(17), Some(64), None] {
        for b in engines(2, true, range) {
            builders.push(b);
        }
    }
    for cut in 0..=full.len() {
        std::fs::write(&path, &full[..cut]).unwrap();
        for require in [true, false] {
            let expected = streaming(&path, 0, require);
            assert_eq!(expected.data, all_data[..expected.data.len()]);
            if cut == full.len() {
                assert_eq!(expected.data, all_data);
                assert_eq!(expected.err, None);
            }
            for b in &builders {
                let got = positioned_with(&path, 0, b.clone().set_require_eof_block(require));
                assert_eq!(got, expected, "cut {cut}, require {require}, {b:?}");
            }
        }
    }
    std::fs::remove_file(path).unwrap();
}

#[test]
fn empty_eof_only_and_trailing_garbage() {
    let run = assert_matches_streaming(&[], 0, true);
    assert_eq!(run.err, None);
    let run = assert_matches_streaming(&EOF_BLOCK, 0, true);
    assert_eq!(run.err, None);
    for garbage in [
        &b"\x1f"[..],
        b"\x1f\x8b\x08\x04",
        b"0123456789abcdefghij",
        &[0u8; 40],
    ] {
        let mut bytes = with_eof(random_blocks(3, 4, 500));
        bytes.extend_from_slice(garbage);
        for require in [true, false] {
            let run = assert_matches_streaming(&bytes, 0, require);
            assert!(run.err.is_some(), "garbage {garbage:?}");
            assert!(run.after.is_some());
        }
    }
}

/// Offsets of the blocks in `bytes`.
fn block_offsets(bytes: &[u8]) -> Vec<usize> {
    let mut out = Vec::new();
    let mut p = 0;
    while p < bytes.len() {
        out.push(p);
        p += usize::from(u16::from_le_bytes([bytes[p + 16], bytes[p + 17]])) + 1;
    }
    out
}

/// A named change to a valid file.
type Corruption = (&'static str, Box<dyn Fn(&mut Vec<u8>)>);

#[test]
fn corruption_fails_in_stream_order_after_earlier_blocks() {
    let clean = with_eof(random_blocks(21, 24, 3000));
    let offsets = block_offsets(&clean);
    let good = assert_matches_streaming(&clean, 0, true);
    for (k, at) in offsets.iter().copied().enumerate().skip(1).step_by(5) {
        let end = offsets.get(k + 1).copied().unwrap_or(clean.len());
        let corruptions: [Corruption; 5] = [
            (
                "BSIZE too small",
                Box::new(move |b| b[at + 16..at + 18].copy_from_slice(&[3, 0])),
            ),
            (
                "BSIZE off by one",
                Box::new(move |b| b[at + 16] = b[at + 16].wrapping_add(1)),
            ),
            ("CRC", Box::new(move |b| b[end - 8] ^= 0x55)),
            ("ISIZE too large", Box::new(move |b| b[end - 2] = 0x7f)),
            ("ISIZE off by one", Box::new(move |b| b[end - 4] ^= 1)),
        ];
        for (name, corrupt) in &corruptions {
            let mut bytes = clean.clone();
            corrupt(&mut bytes);
            let run = assert_matches_streaming(&bytes, 0, true);
            assert!(run.err.is_some(), "{name} at block {k}");
            // Later reads repeat the error that stopped the reader.
            assert_eq!(run.after, run.err, "{name} at block {k}");
            // Every block before the corrupted one was delivered.
            let before: usize = good
                .blocks
                .iter()
                .take_while(|b| (b.0 as usize) < at)
                .map(|b| b.2 as usize)
                .sum();
            assert!(run.data.len() >= before, "{name} at block {k}");
            assert_eq!(run.data[..before], good.data[..before]);
        }
    }
}

#[test]
fn zero_blocks_continue_across_batches() {
    let zeros = vec![0u8; FULL];
    let mut bytes = Vec::new();
    for _ in 0..150 {
        encode_block(CompressionLevel::DEFAULT, &zeros, &mut bytes).unwrap();
    }
    let run = assert_matches_streaming(&with_eof(bytes), 0, true);
    assert_eq!(run.data.len(), 150 * FULL);
}

#[test]
fn appended_file_is_read_to_its_new_end() {
    let first = random_blocks(31, 60, FULL);
    let second = with_eof(random_blocks(32, 10, FULL));
    let path = temp_file(&first);
    let reader = base_builder(2, 2, true)
        .set_range_bytes(4096)
        .build_batch_reader(File::open(&path).unwrap())
        .unwrap();
    OpenOptions::new()
        .append(true)
        .open(&path)
        .unwrap()
        .write_all(&second)
        .unwrap();
    let got = collect(reader);
    let mut all = first;
    all.extend_from_slice(&second);
    let expected = collect(
        ReaderBuilder::new()
            .set_blocks_per_batch(1)
            .build_batch_reader(Cursor::new(all))
            .unwrap(),
    );
    assert_eq!(got, expected);
    std::fs::remove_file(path).unwrap();
}

#[test]
fn non_files_use_streaming_reads() {
    let bytes = with_eof(random_blocks(41, 10, FULL));
    let expected = collect(
        ReaderBuilder::new()
            .build_batch_reader(Cursor::new(bytes.clone()))
            .unwrap(),
    );
    let r = ReaderBuilder::new()
        .build_batch_reader(Cursor::new(bytes.clone()))
        .unwrap();
    assert!(!r.uses_positioned_reads());

    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR"));
    let fifo = dir.join(format!("positioned-fifo-{}", std::process::id()));
    let _ = std::fs::remove_file(&fifo);
    let status = std::process::Command::new("mkfifo")
        .arg(&fifo)
        .status()
        .unwrap();
    assert!(status.success());
    let writer = {
        let fifo = fifo.clone();
        std::thread::spawn(move || {
            File::options()
                .write(true)
                .open(fifo)
                .unwrap()
                .write_all(&bytes)
                .unwrap();
        })
    };
    let r = ReaderBuilder::new()
        .build_batch_reader(File::open(&fifo).unwrap())
        .unwrap();
    assert!(!r.uses_positioned_reads());
    assert_eq!(collect(r), expected);
    writer.join().unwrap();
    std::fs::remove_file(fifo).unwrap();
}

#[test]
fn drop_and_finish_mid_stream() {
    let bytes = with_eof(random_blocks(51, 80, 4000));
    let path = temp_file(&bytes);
    for range in ranges_for(bytes.len()) {
        for b in engines(2, true, range) {
            // Drop after a few batches, while jobs are in flight.
            let mut r = b
                .clone()
                .build_batch_reader(File::open(&path).unwrap())
                .unwrap();
            for _ in 0..3 {
                r.next_batch().unwrap();
            }
            let held = r.next_owned_batch().unwrap();
            drop(r);
            drop(held);

            // Finish returns the file at the position it was built at.
            let mut f = File::open(&path).unwrap();
            f.seek(SeekFrom::Start(0)).unwrap();
            let mut r = b.clone().build_batch_reader(f).unwrap();
            r.next_batch().unwrap();
            let held = r.next_owned_batch().unwrap();
            let mut f = r.finish();
            assert_eq!(f.stream_position().unwrap(), 0);
            drop(held);

            // Drop right after building.
            drop(b.build_batch_reader(File::open(&path).unwrap()).unwrap());
        }
    }
    std::fs::remove_file(path).unwrap();
}

#[test]
fn scanner_panic_fails_the_read() {
    let bytes = with_eof(random_blocks(61, 40, 4000));
    let path = temp_file(&bytes);
    let calls = Arc::new(AtomicUsize::new(0));
    for range in ranges_for(bytes.len()) {
        for b in engines(2, true, range) {
            let calls = Arc::clone(&calls);
            calls.store(0, Ordering::Relaxed);
            let scanner: BatchScanner = Arc::new(move |data: &[u8], marks: &mut Vec<u32>| {
                assert!(calls.fetch_add(1, Ordering::Relaxed) < 2, "scanner failure");
                marks.push(data.len() as u32);
            });
            let mut r = b
                .set_batch_scanner(scanner)
                .build_batch_reader(File::open(&path).unwrap())
                .unwrap();
            let err = loop {
                match r.next_batch() {
                    Ok(Some(batch)) => assert_eq!(batch.scan_marks(), [batch.data().len() as u32]),
                    Ok(None) => panic!("the scanner panic was not reported"),
                    Err(e) => break e,
                }
            };
            assert_eq!(err.to_string(), "BGZF batch scanner panicked");
            assert!(r.next_batch().is_err());
        }
    }
    std::fs::remove_file(path).unwrap();
}

#[test]
fn consumer_holding_owned_batches() {
    let bytes = with_eof(random_blocks(71, 120, FULL));
    let path = temp_file(&bytes);
    let expected = streaming(&path, 0, true);
    for range in [Some(4096), None] {
        for b in engines(2, true, range) {
            let mut r = b.build_batch_reader(File::open(&path).unwrap()).unwrap();
            let mut held = std::collections::VecDeque::new();
            let mut data = Vec::new();
            while let Some(batch) = r.next_owned_batch().unwrap() {
                held.push_back(batch);
                if held.len() > 4 {
                    data.extend_from_slice(held.pop_front().unwrap().data());
                }
            }
            for batch in held {
                data.extend_from_slice(batch.data());
            }
            assert_eq!(data, expected.data);
        }
    }
    std::fs::remove_file(path).unwrap();
}

#[cfg(feature = "rayon")]
#[test]
fn consumer_on_pool_threads() {
    let bytes = with_eof(random_blocks(81, 60, FULL));
    let path = temp_file(&bytes);
    let expected = streaming(&path, 0, true);
    for threads in [1, 2] {
        let pool = Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap(),
        );
        for range in [Some(1024), None] {
            let mut b = base_builder(threads, 2, true).set_rayon_pool(Arc::clone(&pool));
            if let Some(r) = range {
                b = b.set_range_bytes(r);
            }
            let r = b.build_batch_reader(File::open(&path).unwrap()).unwrap();
            let got = pool.install(|| collect(r));
            assert_eq!(got, expected);
        }
    }
    std::fs::remove_file(path).unwrap();
}

#[test]
fn holding_owned_batches_on_highly_compressible_file_makes_progress() {
    let raw = vec![0u8; 80 * FULL];
    let mut bytes = Vec::new();
    encode_blocks(CompressionLevel::DEFAULT, &raw, &mut bytes).unwrap();
    bytes.extend_from_slice(&EOF_BLOCK);
    assert!(raw.len() / bytes.len() > 10, "expected >10:1 compression");
    let path = temp_file(&bytes);

    let (tx, rx) = std::sync::mpsc::channel();
    let path_clone = path.clone();
    std::thread::spawn(move || {
        for blocks_per_batch in [1usize, 8] {
            for workers in [1usize, 2] {
                let mut r = ReaderBuilder::new()
                    .set_worker_count(NonZeroUsize::new(workers).unwrap())
                    .set_blocks_per_batch(blocks_per_batch)
                    .build_batch_reader(File::open(&path_clone).unwrap())
                    .unwrap();
                assert!(r.uses_positioned_reads());
                let mut held = std::collections::VecDeque::new();
                let mut total = 0usize;
                while let Some(batch) = r.next_owned_batch().unwrap() {
                    held.push_back(batch);
                    if held.len() == 4 {
                        let oldest = held.pop_front().unwrap();
                        assert!(oldest.data().iter().all(|&b| b == 0));
                        total += oldest.data().len();
                    }
                }
                for batch in held {
                    assert!(batch.data().iter().all(|&b| b == 0));
                    total += batch.data().len();
                }
                assert_eq!(total, raw.len());
            }
        }
        let _ = tx.send(());
    });
    rx.recv_timeout(std::time::Duration::from_secs(20))
        .expect("positioned reader stalled while holding 4 OwnedBatches");
    std::fs::remove_file(path).unwrap();
}
