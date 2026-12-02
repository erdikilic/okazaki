//! BGZF input: a missing end-of-file block (unless not required) and plain gzip members after
//! BGZF are errors, and regular files, streams, and record scanning on the inflate threads yield
//! the same records.

use std::io::{self, Write};
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

use okazaki_bgzf::{CompressionLevel, EOF_BLOCK, encode_blocks};
use okazaki_fastq::{ParallelReader, Record};

fn fastq(n: usize) -> Vec<u8> {
    let mut out = Vec::new();
    for i in 0..n {
        writeln!(out, "@r{i}\nACGTACGTAC\n+\nIIIIIIIIII").unwrap();
    }
    out
}

fn tmp(name: &str, bytes: &[u8]) -> PathBuf {
    let p = std::env::temp_dir().join(format!("okazaki_bgzf_in_{}_{name}", std::process::id()));
    std::fs::write(&p, bytes).unwrap();
    p
}

/// Reads `path` sequentially and in parallel; returns both outcomes as record counts.
fn read_both(path: &PathBuf) -> (io::Result<usize>, io::Result<usize>) {
    let reader = ParallelReader::from_path(path).unwrap();
    let sequential = (|| {
        let mut r = reader.sequential_reader()?;
        let mut rec = Record::default();
        let mut n = 0;
        while r.read_record(&mut rec)? {
            n += 1;
        }
        Ok(n)
    })();
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap(),
    );
    let count = AtomicUsize::new(0);
    let parallel = reader
        .par_for_each_batch_on_pool(&pool, |b| {
            count.fetch_add(b.len(), Ordering::Relaxed);
            Ok(())
        })
        .map(|()| count.into_inner());
    // The same pass on a pool created for the call.
    let count = AtomicUsize::new(0);
    let default_pool = reader
        .par_for_each_batch(|b| {
            count.fetch_add(b.len(), Ordering::Relaxed);
            Ok(())
        })
        .map(|()| count.into_inner());
    assert_eq!(
        default_pool.as_ref().ok(),
        parallel.as_ref().ok(),
        "{default_pool:?} {parallel:?}"
    );
    (sequential, parallel)
}

#[test]
fn bgzf_without_eof_block_is_an_error() {
    // One block per 1,000 records, so every block ends on a record boundary.
    let text = fastq(10_000);
    let mut blocks = Vec::new();
    let mut block_ends = Vec::new();
    let mut start = 0;
    let mut n = 0;
    for (i, line) in text.split_inclusive(|&b| b == b'\n').enumerate() {
        n += line.len();
        if (i + 1) % 4_000 == 0 {
            encode_blocks(CompressionLevel::FAST, &text[start..n], &mut blocks).unwrap();
            block_ends.push(blocks.len());
            start = n;
        }
    }
    assert!(start == text.len() && block_ends.len() == 10);
    let complete = tmp("complete.fq.gz", &[blocks.as_slice(), &EOF_BLOCK].concat());
    let (s, p) = read_both(&complete);
    assert_eq!((s.unwrap(), p.unwrap()), (10_000, 10_000));

    // Drop the EOF block and the last data block: the records left are all complete.
    let truncated = tmp("truncated.fq.gz", &blocks[..block_ends[8]]);
    let (s, p) = read_both(&truncated);
    assert_eq!(s.unwrap_err().kind(), io::ErrorKind::UnexpectedEof);
    assert_eq!(p.unwrap_err().kind(), io::ErrorKind::UnexpectedEof);
    let _ = std::fs::remove_file(&complete);
    let _ = std::fs::remove_file(&truncated);
}

#[test]
fn bgzf_followed_by_plain_gzip_is_an_error() {
    let text = fastq(2_000);
    let mut w = okazaki_bgzf::Writer::new(Vec::new());
    w.write_all(&text).unwrap();
    let mut mixed = w.finish().unwrap();
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    gz.write_all(&text).unwrap();
    mixed.extend_from_slice(&gz.finish().unwrap());
    let path = tmp("mixed.fq.gz", &mixed);
    let (s, p) = read_both(&path);
    assert_eq!(s.unwrap_err().kind(), io::ErrorKind::InvalidData);
    assert_eq!(p.unwrap_err().kind(), io::ErrorKind::InvalidData);
    let _ = std::fs::remove_file(&path);
}

/// With the end-of-file block not required, BGZF input that ends at a block boundary is read to
/// that point by every reader.
#[test]
fn missing_eof_block_is_accepted_when_not_required() {
    let text = fastq(5_000);
    let mut blocks = Vec::new();
    encode_blocks(CompressionLevel::FAST, &text, &mut blocks).unwrap();
    let path = tmp("no_eof_lenient.fq.gz", &blocks);

    let mut reader = okazaki_fastq::ReaderBuilder::new()
        .set_require_eof_block(false)
        .build_from_path(&path)
        .unwrap();
    let mut rec = Record::default();
    let mut n = 0;
    while reader.read_record(&mut rec).unwrap() {
        n += 1;
    }
    assert_eq!(n, 5_000);

    let mut threaded = okazaki_fastq::ReaderBuilder::new()
        .set_require_eof_block(false)
        .set_worker_count(std::num::NonZeroUsize::new(2).unwrap())
        .build_from_path(&path)
        .unwrap();
    assert_eq!(threaded.records().count(), 5_000);

    let strict = okazaki_fastq::ReaderBuilder::new()
        .build_from_path(&path)
        .unwrap()
        .records()
        .collect::<io::Result<Vec<_>>>();
    assert_eq!(strict.unwrap_err().kind(), io::ErrorKind::UnexpectedEof);

    let parallel = ParallelReader::from_path(&path)
        .unwrap()
        .set_require_eof_block(false);
    let count = AtomicUsize::new(0);
    parallel
        .par_for_each_batch(|b| {
            count.fetch_add(b.len(), Ordering::Relaxed);
            Ok(())
        })
        .unwrap();
    assert_eq!(count.into_inner(), 5_000);
    let mut seq = parallel.sequential_reader().unwrap();
    let mut n = 0;
    while seq.read_record(&mut rec).unwrap() {
        n += 1;
    }
    assert_eq!(n, 5_000);
    let _ = std::fs::remove_file(&path);
}

/// A record as `(head, sequence, quality)`.
type Fields = (Vec<u8>, Vec<u8>, Vec<u8>);

/// Every record of `reader`, sorted by head, or the error.
fn parallel_records(reader: &ParallelReader) -> io::Result<Vec<Fields>> {
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(3)
            .build()
            .unwrap(),
    );
    let out = std::sync::Mutex::new(Vec::new());
    reader.par_for_each_batch_on_pool(&pool, |b| {
        let mut v: Vec<_> = b
            .iter()
            .map(|r| {
                (
                    r.head().to_vec(),
                    r.sequence().to_vec(),
                    r.quality_scores().to_vec(),
                )
            })
            .collect();
        out.lock().unwrap().append(&mut v);
        Ok(())
    })?;
    let mut v = out.into_inner().unwrap();
    v.sort();
    Ok(v)
}

/// A regular file, read with positioned BGZF reads, yields the same records and errors as the
/// same bytes streamed from a non-seekable reader.
#[test]
fn regular_file_and_stream_read_the_same_bgzf_records() {
    let mut text = Vec::new();
    for i in 0..30_000usize {
        let len = 20 + (i * 7919) % 300;
        let seq: Vec<u8> = (0..len).map(|j| b"ACGT"[(i + j * j) % 4]).collect();
        writeln!(
            text,
            "@read{i:06} x\n{}\n+\n{}",
            String::from_utf8_lossy(&seq),
            "F".repeat(len)
        )
        .unwrap();
    }
    // Blocks split at uneven offsets, so records span blocks and batches.
    let mut blocks = Vec::new();
    let mut block_starts = Vec::new();
    let mut start = 0;
    let mut k = 0usize;
    while start < text.len() {
        block_starts.push(blocks.len());
        let len = (1000 + (k * 104_729) % 60_000).min(text.len() - start);
        okazaki_bgzf::encode_block(
            CompressionLevel::FAST,
            &text[start..start + len],
            &mut blocks,
        )
        .unwrap();
        start += len;
        k += 1;
    }
    let complete = [blocks.as_slice(), &EOF_BLOCK].concat();
    let mut cut_inside = complete.clone();
    cut_inside.truncate(complete.len() / 2);
    let mut bad_crc = complete.clone();
    // A byte inside the DEFLATE data of a block, away from any header.
    let mid = block_starts[block_starts.len() / 3] + 40;
    bad_crc[mid] ^= 0x40;
    for (name, bytes) in [
        ("complete", complete),
        ("cut", cut_inside),
        ("crc", bad_crc),
    ] {
        let path = tmp(&format!("same_{name}.fq.gz"), &bytes);
        let positioned = parallel_records(&ParallelReader::from_path(&path).unwrap());
        let streamed =
            parallel_records(&ParallelReader::from_reader(io::Cursor::new(bytes)).unwrap());
        match (&positioned, &streamed) {
            (Ok(a), Ok(b)) => {
                assert_eq!(a, b, "{name}");
                assert_eq!(a.len(), 30_000);
            },
            (Err(a), Err(b)) => {
                assert_eq!(a.kind(), b.kind(), "{name}");
                assert_eq!(a.to_string(), b.to_string(), "{name}");
            },
            _ => panic!("{name}: {positioned:?} vs {streamed:?}"),
        }
        assert_eq!(positioned.is_ok(), name == "complete");
        let _ = std::fs::remove_file(&path);
    }
}

/// Records found on the inflate threads are those found on the coordinating thread, from files
/// and streams, with many small batches.
#[test]
fn record_scan_on_inflate_threads_reads_the_same_records() {
    let mut text = Vec::new();
    for i in 0..5_000usize {
        let len = 1 + (i * 7919) % 400;
        let seq: Vec<u8> = (0..len).map(|j| b"ACGT"[(i + j * j) % 4]).collect();
        let qual: Vec<u8> = (0..len).map(|j| b"@+IF#"[(i + j) % 5]).collect();
        let nl = if i % 7 == 0 { "\r\n" } else { "\n" };
        write!(text, "@q{i}{nl}").unwrap();
        text.extend_from_slice(&seq);
        write!(text, "{nl}+{nl}").unwrap();
        text.extend_from_slice(&qual);
        text.extend_from_slice(nl.as_bytes());
    }
    let mut bgzf = Vec::new();
    for (k, chunk) in text.chunks(5_003).enumerate() {
        // Alternate long and short blocks.
        let split = if k % 2 == 0 { chunk.len() } else { 17 };
        for part in [&chunk[..split], &chunk[split..]] {
            if !part.is_empty() {
                okazaki_bgzf::encode_block(CompressionLevel::FAST, part, &mut bgzf).unwrap();
            }
        }
    }
    bgzf.extend_from_slice(&EOF_BLOCK);
    let path = tmp("record_scan.fq.gz", &bgzf);
    let mut outcomes = Vec::new();
    for blocks in [1, 2] {
        for scan in [false, true] {
            let from_file = ParallelReader::from_path(&path)
                .unwrap()
                .set_bgzf_blocks_per_batch(blocks)
                .set_bgzf_record_scan(scan);
            let from_stream = ParallelReader::from_reader(io::Cursor::new(bgzf.clone()))
                .unwrap()
                .set_bgzf_blocks_per_batch(blocks)
                .set_bgzf_record_scan(scan);
            outcomes.push(parallel_records(&from_file).unwrap());
            outcomes.push(parallel_records(&from_stream).unwrap());
        }
    }
    assert_eq!(outcomes[0].len(), 5_000);
    assert!(outcomes.iter().all(|o| *o == outcomes[0]));
    let _ = std::fs::remove_file(&path);
}
