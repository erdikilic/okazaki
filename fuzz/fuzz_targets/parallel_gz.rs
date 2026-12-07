//! Decompresses fuzzer input through the public parallel gzip API on a temporary file.
//!
//! The first input byte selects the mode: odd values gzip-compress the remaining bytes (as two
//! members if bit 1 is set, otherwise one) and, if bit 2 is set, flip one byte chosen by the
//! mode byte; even values use the remaining bytes as the file content directly. Bits 3 and 4
//! select the delivery mode (bit 4 set: auto; otherwise bit 3 set: re-decode, clear: resolve).
//! A successful parallel decode must match a sequential `flate2` decode.
#![no_main]

use std::io::{Read, Write};
use std::path::PathBuf;
use std::sync::{Arc, OnceLock};

use flate2::Compression;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use libfuzzer_sys::fuzz_target;
use okazaki_bgzf::parallel_gz::{
    DeliveryMode, ParallelGzConfig, decompress_file_parallel_with_config,
};

fn pool() -> &'static Arc<rayon::ThreadPool> {
    static POOL: OnceLock<Arc<rayon::ThreadPool>> = OnceLock::new();
    POOL.get_or_init(|| {
        Arc::new(
            rayon::ThreadPoolBuilder::new()
                // A small pool the parallel decoder does not decline.
                .num_threads(3)
                .build()
                .expect("build thread pool"),
        )
    })
}

fn temp_path() -> &'static PathBuf {
    static PATH: OnceLock<PathBuf> = OnceLock::new();
    PATH.get_or_init(|| {
        std::env::temp_dir().join(format!(
            "okazaki-fuzz-parallel-gz-{}.gz",
            std::process::id()
        ))
    })
}

fn gzip(data: &[u8]) -> Vec<u8> {
    let mut enc = GzEncoder::new(Vec::new(), Compression::fast());
    enc.write_all(data).expect("write to Vec");
    enc.finish().expect("finish gzip member")
}

fuzz_target!(|data: &[u8]| {
    let Some((&mode, rest)) = data.split_first() else {
        return;
    };
    let file = if mode & 1 == 1 {
        let (a, b) = rest.split_at(rest.len() / 2);
        let mut gz = gzip(a);
        if mode & 2 == 2 {
            gz.extend_from_slice(&gzip(b));
        }
        if mode & 4 == 4 && !gz.is_empty() {
            let at = usize::from(mode) * 31 % gz.len();
            gz[at] ^= mode | 1;
        }
        gz
    } else {
        rest.to_vec()
    };

    let path = temp_path();
    std::fs::write(path, &file).expect("write temp file");

    let mut cfg = ParallelGzConfig::default();
    cfg = cfg.set_min_parallel_bytes(0);
    cfg = cfg.set_chunk_compressed_bytes(1);
    cfg = cfg.set_min_chunk_bytes(1);
    cfg = cfg.set_delivery_mode(if mode & 16 == 16 {
        DeliveryMode::Auto
    } else if mode & 8 == 8 {
        DeliveryMode::Redecode
    } else {
        DeliveryMode::Resolve
    });

    let mut out = Vec::new();
    let res = decompress_file_parallel_with_config(path, pool(), &cfg, |piece| {
        out.extend_from_slice(&piece);
        Ok(())
    });
    if let Ok(true) = res {
        let mut expected = Vec::new();
        if MultiGzDecoder::new(file.as_slice())
            .read_to_end(&mut expected)
            .is_ok()
        {
            assert_eq!(out, expected);
        }
    }
});
