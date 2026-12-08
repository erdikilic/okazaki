//! Batch scanners: marks travel with their batch on both engines, a scanner can be set once, and
//! a panicking scanner fails its batch in stream order without aborting the process.

use std::io::{self, Cursor};
use std::num::NonZeroUsize;
use std::sync::Arc;

use okazaki_bgzf::{
    BatchReader, BatchScanner, CompressionLevel, EOF_BLOCK, ReaderBuilder, encode_blocks,
};

/// Stream of `n` blocks of 1000 bytes; every byte of block `i` is `i`.
fn tagged_blocks(n: u8) -> Vec<u8> {
    let mut out = Vec::new();
    for i in 0..n {
        encode_blocks(CompressionLevel::FAST, &[i; 1000], &mut out).unwrap();
    }
    out.extend_from_slice(&EOF_BLOCK);
    out
}

/// Marks: the batch length, then the value of every block's first byte.
fn summary(data: &[u8], marks: &mut Vec<u32>) {
    marks.push(data.len() as u32);
    marks.extend(data.iter().step_by(1000).map(|&b| u32::from(b)));
}

fn builders() -> Vec<ReaderBuilder> {
    let base = ReaderBuilder::new()
        .set_worker_count(NonZeroUsize::new(2).unwrap())
        .set_blocks_per_batch(3);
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

/// Data and marks of each delivered batch.
type Batches = Vec<(Vec<u8>, Vec<u32>)>;

/// Reads every batch, returning their data and marks, and the error that ended reading.
fn read_all<R: io::Read + Send + 'static>(mut r: BatchReader<R>) -> (Batches, Option<io::Error>) {
    let mut out = Vec::new();
    loop {
        match r.next_owned_batch() {
            Ok(Some(b)) => out.push((b.data().to_vec(), b.scan_marks().to_vec())),
            Ok(None) => return (out, None),
            Err(e) => return (out, Some(e)),
        }
    }
}

#[test]
fn marks_belong_to_their_batch_on_every_engine() {
    let input = tagged_blocks(40);
    for builder in builders() {
        let scanner: BatchScanner = Arc::new(summary);
        let r = builder
            .clone()
            .set_batch_scanner(scanner)
            .build_batch_reader(Cursor::new(input.clone()))
            .unwrap();
        let (batches, err) = read_all(r);
        assert!(err.is_none());
        assert!(batches.len() > 1);
        for (data, marks) in &batches {
            let mut expected = Vec::new();
            summary(data, &mut expected);
            assert_eq!(marks, &expected);
        }
        let all: Vec<u8> = batches.iter().flat_map(|(d, _)| d.clone()).collect();
        assert_eq!(all.len(), 40 * 1000);

        // Without a scanner every batch has empty marks.
        let (plain, err) = read_all(
            builder
                .build_batch_reader(Cursor::new(input.clone()))
                .unwrap(),
        );
        assert!(err.is_none());
        assert!(plain.iter().all(|(_, m)| m.is_empty()));
        let plain_all: Vec<u8> = plain.into_iter().flat_map(|(d, _)| d).collect();
        assert_eq!(plain_all, all);
    }
}

#[test]
fn scanner_is_set_at_most_once() {
    let input = tagged_blocks(200);
    let r = ReaderBuilder::new()
        .set_worker_count(NonZeroUsize::new(2).unwrap())
        .set_blocks_per_batch(1)
        .set_batch_scanner(Arc::new(summary))
        .build_batch_reader(Cursor::new(input.clone()))
        .unwrap();
    assert!(r.set_batch_scanner(Arc::new(|_, _| {})).is_err());

    let r = ReaderBuilder::new()
        .set_worker_count(NonZeroUsize::new(2).unwrap())
        .set_blocks_per_batch(1)
        .build_batch_reader(Cursor::new(input))
        .unwrap();
    assert!(r.set_batch_scanner(Arc::new(summary)).is_ok());
    assert!(r.set_batch_scanner(Arc::new(|_, _| {})).is_err());
    // Batches inflated before the call may be unmarked; the others carry the scanner's marks.
    let (batches, err) = read_all(r);
    assert!(err.is_none());
    assert_eq!(batches.len(), 200);
    for (data, marks) in &batches {
        if !marks.is_empty() {
            let mut expected = Vec::new();
            summary(data, &mut expected);
            assert_eq!(marks, &expected);
        }
    }
    assert!(!batches.last().unwrap().1.is_empty());
}

#[test]
fn scanner_panic_fails_its_batch_in_order() {
    let input = tagged_blocks(30);
    for builder in builders() {
        let scanner: BatchScanner = Arc::new(|data, marks| {
            assert!(!data.contains(&17), "scanner rejects block 17");
            marks.push(1);
        });
        let mut r = builder
            .set_blocks_per_batch(1)
            .set_batch_scanner(scanner)
            .build_batch_reader(Cursor::new(input.clone()))
            .unwrap();
        let mut delivered = Vec::new();
        let err = loop {
            match r.next_batch() {
                Ok(Some(b)) => delivered.push(b.data()[0]),
                Ok(None) => panic!("the panicking batch must fail"),
                Err(e) => break e,
            }
        };
        assert_eq!(delivered, (0..17).collect::<Vec<u8>>());
        assert_eq!(err.to_string(), "BGZF batch scanner panicked");
        assert!(r.next_batch().is_err());
    }
}

#[cfg(feature = "rayon")]
#[test]
fn streaming_rayon_scanner_can_join_on_shared_pool() {
    let input = tagged_blocks(60);
    for threads in [1usize, 2] {
        let pool = Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap(),
        );
        let scanner: BatchScanner = Arc::new(|data, marks| {
            let (left, right) = rayon::join(
                || {
                    data.iter()
                        .take(data.len() / 2)
                        .filter(|&&b| b < 100)
                        .count()
                },
                || {
                    data.iter()
                        .skip(data.len() / 2)
                        .filter(|&&b| b < 100)
                        .count()
                },
            );
            marks.push((left + right) as u32);
        });
        let r = ReaderBuilder::new()
            .set_rayon_pool(pool)
            .set_positioned_reads(false)
            .set_blocks_per_batch(1)
            .set_batch_scanner(scanner)
            .build_batch_reader(Cursor::new(input.clone()))
            .unwrap();
        assert!(!r.uses_positioned_reads());
        let (batches, err) = read_all(r);
        assert!(err.is_none(), "unexpected error: {err:?}");
        assert_eq!(batches.len(), 60);
        for (data, marks) in &batches {
            assert_eq!(marks, &[data.len() as u32]);
        }
    }
}
