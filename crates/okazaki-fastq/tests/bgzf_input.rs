//! BGZF input: a missing end-of-file block is read and reported (an error when required), plain
//! gzip members after BGZF are errors, and regular files, streams, and record scanning on the
//! inflate threads yield the same records.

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

/// Outcome of a read: the record count and `eof_block_missing()` after it, or the error.
type Outcome = io::Result<(usize, bool)>;

/// Reads `path` sequentially and in parallel, with the end-of-file block required or not.
fn read_both(path: &PathBuf, require: bool) -> (Outcome, Outcome) {
    let reader = ParallelReader::from_path(path)
        .unwrap()
        .set_require_eof_block(require);
    let sequential = (|| {
        let mut r = reader.sequential_reader()?;
        let mut rec = Record::default();
        let mut n = 0;
        while r.read_record(&mut rec)? {
            n += 1;
        }
        assert_eq!(r.eof_block_missing(), reader.eof_block_missing());
        Ok((n, r.eof_block_missing()))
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
        .map(|()| (count.into_inner(), reader.eof_block_missing()));
    // The same pass on a pool created for the call.
    let count = AtomicUsize::new(0);
    let default_pool = reader
        .par_for_each_batch(|b| {
            count.fetch_add(b.len(), Ordering::Relaxed);
            Ok(())
        })
        .map(|()| (count.into_inner(), reader.eof_block_missing()));
    assert_eq!(
        default_pool.as_ref().ok(),
        parallel.as_ref().ok(),
        "{default_pool:?} {parallel:?}"
    );
    (sequential, parallel)
}

/// BGZF that ends at a block boundary without the end-of-file block, as some sequencers write
/// it, is read to that point and reported, as htslib reads it with a warning; with the block
/// required it is an error. Input cut inside a block is an error either way.
#[test]
fn bgzf_without_eof_block_is_read_and_reported() {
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
    for require in [false, true] {
        let (s, p) = read_both(&complete, require);
        assert_eq!((s.unwrap(), p.unwrap()), ((10_000, false), (10_000, false)));
    }

    // Drop the EOF block and the last data block: the records left are all complete.
    let truncated = tmp("truncated.fq.gz", &blocks[..block_ends[8]]);
    let (s, p) = read_both(&truncated, false);
    assert_eq!((s.unwrap(), p.unwrap()), ((9_000, true), (9_000, true)));
    let (s, p) = read_both(&truncated, true);
    assert_eq!(s.unwrap_err().kind(), io::ErrorKind::UnexpectedEof);
    assert_eq!(p.unwrap_err().kind(), io::ErrorKind::UnexpectedEof);

    // Cut inside the ninth block.
    let torn = tmp("torn.fq.gz", &blocks[..block_ends[8] - 5]);
    for require in [false, true] {
        let (s, p) = read_both(&torn, require);
        assert_eq!(s.unwrap_err().kind(), io::ErrorKind::UnexpectedEof);
        assert_eq!(p.unwrap_err().kind(), io::ErrorKind::UnexpectedEof);
    }
    for path in [complete, truncated, torn] {
        let _ = std::fs::remove_file(&path);
    }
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
    let (s, p) = read_both(&path, false);
    assert_eq!(s.unwrap_err().kind(), io::ErrorKind::InvalidData);
    assert_eq!(p.unwrap_err().kind(), io::ErrorKind::InvalidData);
    let _ = std::fs::remove_file(&path);
}

/// BGZF input that ends at a block boundary is read to that point by every reader, which then
/// reports the missing end-of-file block; requiring the block makes it an error.
#[test]
fn missing_eof_block_is_read_and_reported_by_every_reader() {
    let text = fastq(5_000);
    let mut blocks = Vec::new();
    encode_blocks(CompressionLevel::FAST, &text, &mut blocks).unwrap();
    let path = tmp("no_eof_lenient.fq.gz", &blocks);
    let complete = tmp(
        "eof_lenient.fq.gz",
        &[blocks.as_slice(), &EOF_BLOCK].concat(),
    );

    let mut reader = okazaki_fastq::Reader::from_path(&path).unwrap();
    let mut rec = Record::default();
    let mut n = 0;
    while reader.read_record(&mut rec).unwrap() {
        assert!(!reader.eof_block_missing());
        n += 1;
    }
    assert_eq!(n, 5_000);
    assert!(reader.eof_block_missing());
    let status = reader.eof_block_status();
    drop(reader.into_inner());
    assert!(status.eof_block_missing());

    let mut threaded = okazaki_fastq::ReaderBuilder::default()
        .set_worker_count(std::num::NonZeroUsize::new(2).unwrap())
        .build_from_path(&path)
        .unwrap();
    assert_eq!(threaded.records().count(), 5_000);
    assert!(threaded.eof_block_missing());

    for workers in [None, std::num::NonZeroUsize::new(2)] {
        let mut builder = okazaki_fastq::ReaderBuilder::new().set_require_eof_block(true);
        if let Some(w) = workers {
            builder = builder.set_worker_count(w);
        }
        let strict = builder
            .build_from_path(&path)
            .unwrap()
            .records()
            .collect::<io::Result<Vec<_>>>();
        assert_eq!(strict.unwrap_err().kind(), io::ErrorKind::UnexpectedEof);
    }

    let mut plain = okazaki_fastq::Reader::from_path(&complete).unwrap();
    assert_eq!(plain.records().count(), 5_000);
    assert!(!plain.eof_block_missing());

    let parallel = ParallelReader::from_path(&path).unwrap();
    let count = AtomicUsize::new(0);
    parallel
        .par_for_each_batch(|b| {
            count.fetch_add(b.len(), Ordering::Relaxed);
            Ok(())
        })
        .unwrap();
    assert_eq!(count.into_inner(), 5_000);
    assert!(parallel.eof_block_missing());
    let mut seq = parallel.sequential_reader().unwrap();
    assert!(!parallel.eof_block_missing());
    let mut n = 0;
    while seq.read_record(&mut rec).unwrap() {
        n += 1;
    }
    assert_eq!(n, 5_000);
    assert!(seq.eof_block_missing() && parallel.eof_block_missing());

    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap(),
    );
    for pool in [None, Some(&pool)] {
        let paired = okazaki_fastq::PairedReader::from_paths(&complete, &path).unwrap();
        match pool {
            Some(pool) => paired.par_for_each_batch_on_pool(pool, |_| Ok(())).unwrap(),
            None => assert_eq!(paired.pairs().unwrap().count(), 5_000),
        }
        assert!(paired.eof_block_missing());
    }
    for (second, missing) in [(&complete, false), (&path, true)] {
        let mut multi = okazaki_fastq::MultiReader::from_paths(&[&complete, second]).unwrap();
        let mut tuple = vec![Record::default(), Record::default()];
        let mut n = 0;
        while multi.read_tuple(&mut tuple).unwrap() {
            n += 1;
        }
        assert_eq!((n, multi.eof_block_missing()), (5_000, missing));
    }
    for p in [path, complete] {
        let _ = std::fs::remove_file(&p);
    }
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
