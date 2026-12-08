//! Reads fuzzer bytes as BAM records through the parallel zero-copy reader and checks it against
//! the sequential reader.
//!
//! The first input byte sets the BGZF block length (1 to 64 bytes, so records straddle many
//! batches) and the number of blocks per batch; the remaining bytes follow an empty BAM header.
//! Record boundaries are partly found by the speculative walk on the inflate threads. A complete
//! sequential read must match the parallel one as a multiset of records; on error, both report
//! the same error kind and the parallel reader visits only records the sequential one reads.
#![no_main]

use std::io::{self, Cursor};
use std::num::NonZeroUsize;
use std::sync::{Mutex, OnceLock};

use libfuzzer_sys::fuzz_target;
use okazaki_bam::{Reader, Record};
use okazaki_bgzf::{CompressionLevel, EOF_BLOCK, ReaderBuilder, encode_blocks};

fn pool() -> &'static rayon::ThreadPool {
    static POOL: OnceLock<rayon::ThreadPool> = OnceLock::new();
    POOL.get_or_init(|| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .expect("build thread pool")
    })
}

fn sequential(bgzf: &[u8]) -> (Vec<Vec<u8>>, Option<io::ErrorKind>) {
    let mut reader = Reader::new(Cursor::new(bgzf));
    reader.read_header().expect("valid header");
    let mut out = Vec::new();
    let mut rec = Record::default();
    loop {
        match reader.read_record(&mut rec) {
            Ok(true) => out.push(rec.as_bytes().to_vec()),
            Ok(false) => return (out, None),
            Err(e) => return (out, Some(e.kind())),
        }
    }
}

fuzz_target!(|data: &[u8]| {
    let Some((&knobs, body)) = data.split_first() else {
        return;
    };
    let block_len = usize::from(knobs & 0x3f) + 1;
    let blocks_per_batch = usize::from(knobs >> 7) + 1;

    let mut stream = b"BAM\x01\0\0\0\0\0\0\0\0".to_vec();
    stream.extend_from_slice(body);
    let mut bgzf = Vec::new();
    encode_blocks(CompressionLevel::FAST, &stream[..12], &mut bgzf).unwrap();
    for chunk in stream[12..].chunks(block_len) {
        encode_blocks(CompressionLevel::FAST, chunk, &mut bgzf).unwrap();
    }
    bgzf.extend_from_slice(&EOF_BLOCK);

    let (mut expected, seq_err) = sequential(&bgzf);

    let bgzf_reader = ReaderBuilder::new()
        .set_worker_count(NonZeroUsize::MIN)
        .set_blocks_per_batch(blocks_per_batch)
        .build_from_reader(Cursor::new(bgzf))
        .expect("spawn the BGZF threads");
    let mut reader = Reader::from_decompressed(bgzf_reader);
    reader.read_header().expect("valid header");
    let seen = Mutex::new(Vec::new());
    let res = reader.into_par_for_each_zero_copy_on_pool(pool(), |batch| {
        let recs: Vec<Vec<u8>> = batch.iter().map(|r| r.as_bytes().to_vec()).collect();
        assert_eq!(recs.len(), batch.len());
        seen.lock().unwrap().extend(recs);
        Ok(())
    });
    let mut seen = seen.into_inner().unwrap();
    seen.sort_unstable();
    expected.sort_unstable();
    match seq_err {
        None => {
            res.expect("parallel read fails where the sequential one succeeds");
            assert!(seen == expected);
        },
        Some(kind) => {
            assert_eq!(res.expect_err("parallel read succeeds").kind(), kind);
            let mut rest = expected.iter().peekable();
            for r in &seen {
                while rest.next_if(|e| *e < r).is_some() {}
                assert_eq!(rest.next(), Some(r), "record not read sequentially");
            }
        },
    }
});
