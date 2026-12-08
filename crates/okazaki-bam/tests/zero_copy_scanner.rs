//! Parallel zero-copy reading and transforming with record boundaries found on the BGZF inflate
//! threads: small batches, pools of one and two threads, and BGZF readers that already carry a
//! batch scanner of their own.

use std::io::{self, Cursor, Read};
use std::num::NonZeroUsize;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

use okazaki_bam::{Reader, Record, RecordBuilder, Writer};
use okazaki_bgzf::{BatchScanner, CompressionLevel, Reader as BgzfReader, ReaderBuilder};
use okazaki_sam::{Flags, Header};

fn pool(n: usize) -> rayon::ThreadPool {
    rayon::ThreadPoolBuilder::new()
        .num_threads(n)
        .build()
        .unwrap()
}

/// Short and long unmapped records, some longer than a two-block batch.
fn records(n: usize) -> Vec<Record> {
    let mut x = 0x2545_f491_4f6c_dd1du64;
    (0..n)
        .map(|i| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            let len = if i % 211 == 5 {
                140_000
            } else {
                20 + (x % 300) as usize
            };
            let seq: Vec<u8> = (0..len).map(|k| b"ACGT"[(k * 3 + i) % 4]).collect();
            RecordBuilder::new()
                .set_name(format!("read{i}"))
                .set_flags(Flags::UNMAPPED)
                .set_sequence(seq)
                .set_quality_scores(vec![(i % 40) as u8; len])
                .build()
                .unwrap()
        })
        .collect()
}

fn bam(recs: &[Record]) -> (Header, Vec<u8>) {
    let header = Header::parse_sam_text(b"@HD\tVN:1.6\tSO:unknown\n").unwrap();
    let mut out = Vec::new();
    let mut w = Writer::from_uncompressed(okazaki_bgzf::Writer::with_level(
        &mut out,
        CompressionLevel::FAST,
    ));
    w.write_header(&header).unwrap();
    for r in recs {
        w.write_record(r.as_ref()).unwrap();
    }
    w.into_inner().finish().unwrap();
    (header, out)
}

/// A scanner whose marks would describe nonsense record boundaries if read as BAM marks.
fn foreign_scanner() -> BatchScanner {
    Arc::new(|data: &[u8], marks: &mut Vec<u32>| {
        marks.extend([1, 0, 3, 5, data.len() as u32]);
    })
}

fn reader(
    bytes: &[u8],
    blocks_per_batch: usize,
    scanner: Option<BatchScanner>,
) -> Reader<okazaki_bgzf::MultithreadedReader<Cursor<Vec<u8>>>> {
    let mut builder = ReaderBuilder::new()
        .set_worker_count(NonZeroUsize::new(2).unwrap())
        .set_blocks_per_batch(blocks_per_batch);
    if let Some(s) = scanner {
        builder = builder.set_batch_scanner(s);
    }
    let mut r = Reader::from_decompressed(
        builder
            .build_from_reader(Cursor::new(bytes.to_vec()))
            .unwrap(),
    );
    r.read_header().unwrap();
    r
}

#[test]
fn zero_copy_visits_every_record_once_with_small_batches() {
    let recs = records(4000);
    let (_, bytes) = bam(&recs);
    let mut expected: Vec<Vec<u8>> = recs.iter().map(|r| r.as_bytes().to_vec()).collect();
    expected.sort_unstable();

    for threads in [1, 2, 4] {
        let pool = pool(threads);
        for bpb in [1, 2] {
            for scanner in [None, Some(foreign_scanner())] {
                let seen = Mutex::new(Vec::new());
                reader(&bytes, bpb, scanner)
                    .into_par_for_each_zero_copy_on_pool(&pool, |batch| {
                        let recs: Vec<Vec<u8>> =
                            batch.iter().map(|r| r.as_bytes().to_vec()).collect();
                        assert_eq!(recs.len(), batch.len());
                        seen.lock().unwrap().extend(recs);
                        Ok(())
                    })
                    .unwrap();
                let mut seen = seen.into_inner().unwrap();
                seen.sort_unstable();
                assert!(
                    seen == expected,
                    "{threads} threads, {bpb} blocks per batch"
                );
            }
        }
    }
}

#[test]
fn transform_keeps_order_with_small_batches() {
    let recs = records(3000);
    let (header, bytes) = bam(&recs);
    let mut expected = Vec::new();
    okazaki_bam::write_header(&mut expected, &header).unwrap();
    for r in &recs {
        r.as_ref().write_framed_into(&mut expected);
    }
    let pool = pool(4);
    for bpb in [1, 2] {
        let out = reader(&bytes, bpb, None)
            .into_par_transform_on_pool(
                &pool,
                &header,
                CompressionLevel::FAST,
                Vec::new(),
                |batch, out| {
                    for rec in batch.iter() {
                        rec.write_framed_into(out);
                    }
                    Ok(())
                },
            )
            .unwrap();
        let mut decoded = Vec::new();
        BgzfReader::new(Cursor::new(out))
            .read_to_end(&mut decoded)
            .unwrap();
        assert!(decoded == expected, "{bpb} blocks per batch");
    }
}

#[test]
fn panicking_scanner_is_an_error() {
    let recs = records(2000);
    let (_, bytes) = bam(&recs);
    // Panics from the fifth batch scanned on, after the header has been read.
    let scanned = AtomicUsize::new(0);
    let scanner: BatchScanner = Arc::new(move |_: &[u8], _: &mut Vec<u32>| {
        assert!(
            scanned.fetch_add(1, Ordering::Relaxed) < 4,
            "scanner gives up"
        );
    });
    let pool = pool(2);
    let err = reader(&bytes, 2, Some(scanner))
        .into_par_for_each_zero_copy_on_pool(&pool, |_| Ok(()))
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::Other);
    assert_eq!(err.to_string(), "BGZF batch scanner panicked");
}

/// Records read from `path` in order by `Reader::records`, and the records visited by the
/// parallel zero-copy reader (sorted), or the errors that ended them.
type Visit = (Result<Vec<Vec<u8>>, String>, Result<Vec<Vec<u8>>, String>);

fn visit_file(path: &std::path::Path, builder: &ReaderBuilder, pool: &rayon::ThreadPool) -> Visit {
    let open = || {
        let r = builder
            .clone()
            .build_from_reader(std::fs::File::open(path).unwrap())
            .unwrap();
        Reader::from_decompressed(r)
    };
    let mut r = open();
    let serial = r.read_header().map_err(|e| e.to_string()).and_then(|_| {
        r.records()
            .map(|rec| rec.map(|rec| rec.as_bytes().to_vec()))
            .collect::<io::Result<Vec<_>>>()
            .map_err(|e| e.to_string())
    });
    let mut r = open();
    r.read_header().unwrap();
    let seen = Mutex::new(Vec::new());
    let parallel = r
        .into_par_for_each_zero_copy_on_pool(pool, |batch| {
            seen.lock()
                .unwrap()
                .extend(batch.iter().map(|r| r.as_bytes().to_vec()));
            Ok(())
        })
        .map(|()| {
            let mut v = seen.into_inner().unwrap();
            v.sort_unstable();
            v
        })
        .map_err(|e| e.to_string());
    (serial, parallel)
}

/// Zero-copy and record-by-record reading of a BAM file give the same records and errors with
/// positioned reads as with streaming reads.
#[test]
fn positioned_and_streaming_reads_agree() {
    let recs = records(3000);
    let (header, _) = bam(&recs);
    let mut plain = Vec::new();
    okazaki_bam::write_header(&mut plain, &header).unwrap();
    let mut starts = Vec::new();
    for r in &recs {
        starts.push(plain.len());
        r.as_ref().write_framed_into(&mut plain);
    }
    // An invalid record in the middle: `l_read_name` of 0.
    let mut corrupt = plain.clone();
    corrupt[starts[1700] + 12] = 0;
    let dir = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR"));
    for (name, data) in [("valid", plain), ("corrupt", corrupt)] {
        let mut bytes = Vec::new();
        okazaki_bgzf::encode_blocks(CompressionLevel::FAST, &data, &mut bytes).unwrap();
        bytes.extend_from_slice(&okazaki_bgzf::EOF_BLOCK);
        let path = dir.join(format!(
            "zero_copy_positioned_{}_{name}.bam",
            std::process::id()
        ));
        std::fs::write(&path, &bytes).unwrap();
        for threads in [1, 2, 4] {
            let pool = Arc::new(pool(threads));
            for bpb in [1, 2, 8] {
                let base = ReaderBuilder::new()
                    .set_rayon_pool(Arc::clone(&pool))
                    .set_blocks_per_batch(bpb);
                let expected = visit_file(&path, &base.clone().set_positioned_reads(false), &pool);
                assert_eq!(expected.0.is_ok(), name == "valid");
                assert_eq!(expected.1.is_ok(), name == "valid");
                for range in [Some(4096), None] {
                    let mut b = base.clone();
                    if let Some(r) = range {
                        b = b.set_range_bytes(r);
                    }
                    let got = visit_file(&path, &b, &pool);
                    assert!(
                        got == expected,
                        "{name}, {threads} threads, {bpb} blocks per batch, range {range:?}"
                    );
                }
            }
        }
        std::fs::remove_file(&path).unwrap();
    }
}
