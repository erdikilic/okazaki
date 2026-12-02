//! Reads fuzzer bytes as BGZF-compressed FASTQ in parallel, with record boundaries located on the
//! inflate threads and on the coordinating thread only, and checks both against the sequential
//! reader.
//!
//! The first input byte sets the BGZF block length (1 to 64 bytes, so records straddle many
//! batches) and the number of blocks per batch; the remaining bytes are the FASTQ text. Both
//! parallel passes must cut the same batches, or fail with the same error; their records are
//! those of the sequential reader, which fails with the same error.
#![no_main]

use std::io::{self, Cursor};
use std::sync::{Arc, Mutex, OnceLock};

use libfuzzer_sys::fuzz_target;
use okazaki_bgzf::{CompressionLevel, EOF_BLOCK, encode_blocks};
use okazaki_fastq::{ParallelReader, Reader, Record};

/// A record as `(head, sequence, quality)`.
type Fields = (Vec<u8>, Vec<u8>, Vec<u8>);

fn pool() -> &'static Arc<rayon::ThreadPool> {
    static POOL: OnceLock<Arc<rayon::ThreadPool>> = OnceLock::new();
    POOL.get_or_init(|| {
        Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(2)
                .build()
                .expect("build thread pool"),
        )
    })
}

fn sequential(text: &[u8]) -> (Vec<Fields>, Option<String>) {
    let mut reader = Reader::new(Cursor::new(text));
    let mut rec = Record::default();
    let mut out = Vec::new();
    loop {
        match reader.read_record(&mut rec) {
            Ok(true) => {
                let r = rec.as_ref();
                out.push((
                    r.head().to_vec(),
                    r.sequence().to_vec(),
                    r.quality_scores().to_vec(),
                ));
            },
            Ok(false) => return (out, None),
            Err(e) => return (out, Some(format!("{:?}: {e}", e.kind()))),
        }
    }
}

/// Sorted batches of records, and the error.
fn parallel(
    bgzf: &[u8],
    blocks_per_batch: usize,
    scan: bool,
) -> (Vec<Vec<Fields>>, Option<String>) {
    let reader = ParallelReader::from_reader(Cursor::new(bgzf.to_vec()))
        .expect("detect")
        .set_bgzf_blocks_per_batch(blocks_per_batch)
        .set_bgzf_record_scan(scan);
    let batches = Mutex::new(Vec::new());
    let res = reader.par_for_each_batch_on_pool(pool(), |batch| {
        let recs: Vec<Fields> = batch
            .iter()
            .map(|r| {
                (
                    r.head().to_vec(),
                    r.sequence().to_vec(),
                    r.quality_scores().to_vec(),
                )
            })
            .collect();
        assert_eq!(recs.len(), batch.len());
        batches.lock().unwrap().push(recs);
        Ok::<(), io::Error>(())
    });
    let mut batches = batches.into_inner().unwrap();
    batches.sort_unstable();
    (batches, res.err().map(|e| format!("{:?}: {e}", e.kind())))
}

fuzz_target!(|data: &[u8]| {
    let Some((&knobs, text)) = data.split_first() else {
        return;
    };
    let block_len = usize::from(knobs & 0x3f) + 1;
    let blocks_per_batch = usize::from(knobs >> 6) + 1;

    let mut bgzf = Vec::new();
    for chunk in text.chunks(block_len) {
        encode_blocks(CompressionLevel::FAST, chunk, &mut bgzf).unwrap();
    }
    bgzf.extend_from_slice(&EOF_BLOCK);

    let (mut expected, seq_err) = sequential(text);
    let (with_scan, scan_err) = parallel(&bgzf, blocks_per_batch, true);
    let (without_scan, plain_err) = parallel(&bgzf, blocks_per_batch, false);
    assert_eq!(scan_err, plain_err);
    assert_eq!(scan_err, seq_err);
    expected.sort_unstable();
    for batches in [&with_scan, &without_scan] {
        let mut seen: Vec<&Fields> = batches.iter().flatten().collect();
        seen.sort_unstable();
        if seq_err.is_none() {
            assert!(seen.iter().copied().eq(expected.iter()));
        } else {
            // Batches before the error may be skipped once it is found.
            let mut rest = expected.iter().peekable();
            for r in seen {
                while rest.next_if(|e| *e < r).is_some() {}
                assert_eq!(rest.next(), Some(r), "record not read sequentially");
            }
        }
    }
    if seq_err.is_none() {
        assert!(with_scan == without_scan);
    }
});
