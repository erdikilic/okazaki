//! Reads fuzzer input written to a file with positioned reads and checks it against streaming
//! reads of the same bytes.
//!
//! The first input byte selects how the remaining bytes become the file: used directly, or
//! BGZF-compressed in blocks of a size chosen by the input, optionally wrapped once more in
//! stored (level 0) BGZF blocks so that the file is full of literal block headers, with one byte
//! flipped or the end cut off. The second byte selects the range size of the positioned reader
//! (down to 17 bytes), its blocks per batch, and whether both readers require the BGZF
//! end-of-file block. Streaming with one block per batch delivers every block before the first
//! error, so both readers must return the same bytes, the same blocks holding data, and the
//! same error.
#![no_main]

use std::fs::File;
use std::io::{self, Cursor, Read};
use std::path::PathBuf;
use std::sync::{Arc, OnceLock};

use libfuzzer_sys::fuzz_target;
use okazaki_bgzf::{BatchReader, CompressionLevel, EOF_BLOCK, ReaderBuilder, encode_block};

fn pool() -> Arc<rayon::ThreadPool> {
    static POOL: OnceLock<Arc<rayon::ThreadPool>> = OnceLock::new();
    Arc::clone(POOL.get_or_init(|| {
        Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(2)
                .build()
                .expect("build thread pool"),
        )
    }))
}

fn path() -> &'static PathBuf {
    static PATH: OnceLock<PathBuf> = OnceLock::new();
    PATH.get_or_init(|| {
        std::env::temp_dir().join(format!(
            "okazaki-fuzz-positioned-{}.bgz",
            std::process::id()
        ))
    })
}

fn compress(data: &[u8], block: usize, level: CompressionLevel) -> Option<Vec<u8>> {
    let mut out = Vec::new();
    for chunk in data.chunks(block) {
        encode_block(level, chunk, &mut out).ok()?;
    }
    Some(out)
}

fn build_input(mode: u8, rest: &[u8]) -> Option<Vec<u8>> {
    if mode & 1 == 0 {
        return Some(rest.to_vec());
    }
    let block = usize::from(mode >> 4) * 97 + 1;
    let mut out = compress(rest, block, CompressionLevel::FAST)?;
    out.extend_from_slice(&EOF_BLOCK);
    if mode & 8 == 8 {
        out = compress(&out, block * 3 + 50, CompressionLevel::NONE)?;
        out.extend_from_slice(&EOF_BLOCK);
    }
    if mode & 2 == 2 && !out.is_empty() {
        let at = usize::from(mode) * 131 % out.len();
        out[at] ^= mode | 1;
    }
    if mode & 4 == 4 {
        out.truncate(out.len().saturating_sub(usize::from(mode >> 3)));
    }
    Some(out)
}

#[derive(Debug, PartialEq)]
struct Run {
    data: Vec<u8>,
    blocks: Vec<(u64, u32, u32)>,
    err: Option<(io::ErrorKind, String)>,
}

fn collect<R: Read + Send + 'static>(mut r: BatchReader<R>) -> Run {
    let mut run = Run {
        data: Vec::new(),
        blocks: Vec::new(),
        err: None,
    };
    loop {
        match r.next_batch() {
            Ok(Some(b)) => {
                run.data.extend_from_slice(b.data());
                run.blocks.extend(
                    b.blocks()
                        .iter()
                        .filter(|m| m.data_len != 0)
                        .map(|m| (m.compressed_offset, m.compressed_size, m.data_len)),
                );
            },
            Ok(None) => break,
            Err(e) => {
                run.err = Some((e.kind(), e.to_string()));
                assert!(r.next_batch().is_err(), "errors are sticky");
                break;
            },
        }
    }
    run
}

fuzz_target!(|data: &[u8]| {
    let [mode, knob, rest @ ..] = data else {
        return;
    };
    let Some(input) = build_input(*mode, rest) else {
        return;
    };
    std::fs::write(path(), &input).expect("write the fuzz input file");
    let require_eof = knob & 0x80 == 0;
    let base = ReaderBuilder::new()
        .set_rayon_pool(pool())
        .set_require_eof_block(require_eof);

    let expected = collect(
        base.clone()
            .set_blocks_per_batch(1)
            .set_positioned_reads(false)
            .build_batch_reader(Cursor::new(input))
            .expect("spawn the BGZF threads"),
    );
    let range = [17, 64, 300, 1024, 4096, 65536][usize::from(knob & 7) % 6];
    let reader = base
        .set_blocks_per_batch(usize::from(knob >> 3 & 3) + 1)
        .set_range_bytes(range)
        .build_batch_reader(File::open(path()).expect("open the fuzz input file"))
        .expect("spawn the BGZF threads");
    assert!(reader.uses_positioned_reads());
    let got = collect(reader);
    assert_eq!(got, expected);
});
