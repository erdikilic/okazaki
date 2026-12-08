//! Tests for the FASTQ readers, writers, and SIMD kernels, checked against a reference FASTQ
//! parser, `flate2`, and the scalar reference kernels.

mod common;

use std::io::{Cursor, Write};
use std::sync::{Arc, Mutex};

use flate2::write::GzEncoder;
use okazaki_bgzf::{CompressionLevel, Writer as BgzfWriter};
use okazaki_fastq::{
    Compression, ParallelReader, Reader, Record, RecordBatch, append_fastq_ascii,
    append_fastq_phred, append_fastq_segment_phred, detect_compression, simd,
};
use okazaki_sam::{AuxArrayBuf, AuxValueBuf, Tag};

#[test]
fn simd_phred33_and_gc_match_scalar_at_all_lengths_and_error_positions() {
    for len in 0..=260 {
        let raw: Vec<u8> = (0..len).map(|i| ((i * 7 + 3) % 94) as u8).collect();
        let ascii: Vec<u8> = raw.iter().map(|&q| q + 33).collect();

        assert_eq!(simd::validate_phred33(&ascii), Ok(()));

        let mut decoded = vec![0u8; len];
        assert_eq!(simd::phred33_to_raw_validate(&ascii, &mut decoded), Ok(()));
        assert_eq!(decoded, raw);

        // Scores above 93 are clamped.
        let raw_over: Vec<u8> = (0..len).map(|i| ((i * 13) % 200) as u8).collect();
        let mut encoded_simd = vec![0u8; len];
        let mut encoded_scalar = vec![0u8; len];
        simd::raw_to_phred33_clamped(&raw_over, &mut encoded_simd);
        simd::raw_to_phred33_clamped_scalar(&raw_over, &mut encoded_scalar);
        assert_eq!(encoded_simd, encoded_scalar);

        // Error positions of bytes below 33 and above 126.
        if len > 0 {
            for &pos in &[0, len / 2, len - 1] {
                for &bad in &[0u8, 32, 127, 255] {
                    let mut poisoned = ascii.clone();
                    poisoned[pos] = bad;
                    assert_eq!(
                        simd::validate_phred33(&poisoned),
                        Err(pos),
                        "validate error mismatch len={len} pos={pos} bad={bad}"
                    );
                    let mut dst = vec![0u8; len];
                    assert_eq!(
                        simd::phred33_to_raw_validate(&poisoned, &mut dst),
                        Err(pos),
                        "decode error mismatch len={len} pos={pos} bad={bad}"
                    );
                }
            }
        }

        // GC count across mixed case and IUPAC letters.
        let alphabet = b"ACGTacgtNnRrYySsWwKkMmBbDdHhVv";
        let seq: Vec<u8> = (0..len)
            .map(|i| alphabet[(i * 5 + 1) % alphabet.len()])
            .collect();
        assert_eq!(
            simd::count_gc_ascii(&seq),
            simd::count_gc_ascii_scalar(&seq),
            "GC mismatch at len={len}"
        );
    }
}

#[test]
fn compression_detection_distinguishes_plain_bgzf_and_gzip() {
    let payload = b"@r1\nACGT\n+\nIIII\n";
    assert_eq!(detect_compression(payload), Compression::Plain);

    let mut bgzf = Vec::new();
    {
        let mut w = BgzfWriter::with_level(&mut bgzf, CompressionLevel::FAST);
        w.write_all(payload).unwrap();
        w.finish().unwrap();
    }
    assert_eq!(detect_compression(&bgzf), Compression::Bgzf);

    let mut gz = Vec::new();
    {
        let mut w = GzEncoder::new(&mut gz, flate2::Compression::fast());
        w.write_all(payload).unwrap();
        w.finish().unwrap();
    }
    assert_eq!(detect_compression(&gz), Compression::Gzip);
}

#[test]
fn sam_tagged_fastq_header_and_segment_formatting() {
    let mut fq = Vec::new();
    append_fastq_segment_phred(
        &mut fq,
        b"read1\tMM:Z:C+m,1;\tML:B:C,200,7\tMN:i:4\tqs:f:24.5",
        b"ACGT",
        &[30, 40, 93, 120],
        2,
        1,
    );
    assert_eq!(
        fq,
        b"@read1_segment_2\tMM:Z:C+m,1;\tML:B:C,200,7\tMN:i:4\tqs:f:24.5\nACGT\n+\n?I~~\n"
    );

    let mut r = Reader::new(Cursor::new(&fq));
    let mut rec = Record::default();
    assert!(r.read_record(&mut rec).unwrap());
    let rr = rec.as_ref();
    assert_eq!(rr.id(), b"read1_segment_2");
    assert!(rr.has_sam_tags());
    let tags = rr.parse_sam_tags().unwrap();
    assert_eq!(tags.len(), 4);
    assert_eq!(
        tags[0],
        (
            Tag::BASE_MODIFICATIONS,
            AuxValueBuf::String(b"C+m,1;".to_vec())
        )
    );
    assert_eq!(
        tags[1],
        (
            Tag::BASE_MODIFICATION_PROBABILITIES,
            AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![200, 7]))
        )
    );
    assert_eq!(
        tags[2],
        (
            Tag::BASE_MODIFICATION_SEQUENCE_LENGTH,
            AuxValueBuf::UInt8(4)
        )
    );
    assert_eq!(tags[3], (Tag::new(b'q', b's'), AuxValueBuf::Float(24.5)));
}

#[test]
fn plain_bgzf_and_gzip_parallel_readers_match_reference_including_mega_read_and_crlf() {
    // CRLF lines, an empty read, repeated `+id` lines, SAM tags, and a 1.4 MiB read that
    // straddles several 1 MiB slabs and BGZF blocks.
    let mut raw_fq = Vec::new();
    raw_fq.extend_from_slice(b"@empty_read\r\n\r\n+\r\n\r\n");
    for i in 0..200 {
        let head = format!("read_{i} desc=foo\tRG:Z:grp{i}");
        let seq = b"ACGTNacgtG".repeat(50 + (i % 37));
        let qual = vec![b'!' + (i % 70) as u8; seq.len()];
        append_fastq_ascii(&mut raw_fq, head.as_bytes(), &seq, &qual);
    }
    // A 700 kbp read (a FASTQ record of about 1.4 MiB).
    let mega_seq: Vec<u8> = (0..700_000).map(|i| b"ACGT"[(i * 7 + i / 5) & 3]).collect();
    let mega_qual: Vec<u8> = (0..700_000).map(|i| b'!' + ((i * 3) % 90) as u8).collect();
    raw_fq.extend_from_slice(b"@mega_read with desc\n");
    raw_fq.extend_from_slice(&mega_seq);
    raw_fq.extend_from_slice(b"\n+mega_read with desc\n");
    raw_fq.extend_from_slice(&mega_qual);
    raw_fq.push(b'\n');
    // Trailing records; the last one lacks its final newline in every format.
    for i in 0..20 {
        let head = format!("tail_{i}");
        let seq = b"GGCCAA".repeat(10 + i);
        let qual = vec![b'I'; seq.len()];
        append_fastq_phred(
            &mut raw_fq,
            head.as_bytes(),
            &seq,
            &qual.iter().map(|&b| b - 33).collect::<Vec<_>>(),
        );
    }
    raw_fq.pop(); // the final record ends without a newline

    let expected = common::reference_records(&raw_fq);
    assert_eq!(expected.len(), 222);

    // Streaming `Reader` with `RecordBatch`.
    {
        let mut br = Reader::with_capacity(Cursor::new(&raw_fq), 64 * 1024);
        let mut batch = RecordBatch::default();
        let mut got = Vec::new();
        while br.read_batch(&mut batch).unwrap() > 0 {
            for r in batch.iter() {
                got.push((
                    r.head().to_vec(),
                    r.sequence().to_vec(),
                    r.quality_scores().to_vec(),
                ));
            }
        }
        assert_eq!(got, expected, "Reader::read_batch mismatch vs reference");
    }

    // Plain, BGZF and gzip files through `ParallelReader`.
    let tmp_dir = std::env::temp_dir().join(format!("okazaki_fq_test_{}", std::process::id()));
    std::fs::create_dir_all(&tmp_dir).unwrap();

    let plain_path = tmp_dir.join("test.fastq");
    let bgzf_path = tmp_dir.join("test.fastq.bgz");
    let gz_path = tmp_dir.join("test.fastq.gz");

    std::fs::write(&plain_path, &raw_fq).unwrap();
    {
        let mut out = okazaki_fastq::WriterBuilder::new()
            .set_compression_level(CompressionLevel::FAST)
            .build_from_path(&bgzf_path)
            .unwrap();
        out.write_all(&raw_fq).unwrap();
        out.finish().unwrap();
    }
    {
        let mut out = okazaki_fastq::WriterBuilder::new()
            .set_compression(Compression::Gzip)
            .set_compression_level(CompressionLevel::FAST)
            .build_from_path(&gz_path)
            .unwrap();
        out.write_all(&raw_fq).unwrap();
        out.finish().unwrap();
    }

    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap(),
    );

    let mut expected_sorted = expected;
    expected_sorted.sort_by(|a, b| a.0.cmp(&b.0));

    for (path, exp_comp) in [
        (&plain_path, Compression::Plain),
        (&bgzf_path, Compression::Bgzf),
        (&gz_path, Compression::Gzip),
    ] {
        let reader = ParallelReader::from_path(path).unwrap();
        assert_eq!(reader.compression(), exp_comp);

        type RecordTuple = (Vec<u8>, Vec<u8>, Vec<u8>);
        let seen: Mutex<Vec<RecordTuple>> = Mutex::new(Vec::new());
        reader
            .par_for_each_batch_on_pool(&pool, |batch| {
                let mut local = Vec::new();
                for r in batch.iter() {
                    r.validate_quality_scores().unwrap();
                    local.push((
                        r.head().to_vec(),
                        r.sequence().to_vec(),
                        r.quality_scores().to_vec(),
                    ));
                }
                seen.lock().unwrap().extend(local);
                Ok(())
            })
            .unwrap();

        let mut actual = seen.into_inner().unwrap();
        actual.sort_by(|a, b| a.0.cmp(&b.0));
        assert_eq!(
            actual.len(),
            expected_sorted.len(),
            "count mismatch for {exp_comp:?}"
        );
        assert_eq!(
            actual, expected_sorted,
            "records mismatch vs reference for {exp_comp:?}"
        );
    }

    let _ = std::fs::remove_dir_all(&tmp_dir);
}

#[test]
fn malformed_fastq_errors_are_rejected() {
    for bad in [
        b">not_fastq\nACGT\n+\nIIII\n".as_slice(),
        b"@r1\nACGT\n-\nIIII\n".as_slice(),
        b"@r1\nACGT\n+\nIII\n".as_slice(),
        b"@r1\nACGT\n+\n".as_slice(),
    ] {
        let mut r = Reader::new(Cursor::new(bad));
        let mut rec = Record::default();
        assert!(
            r.read_record(&mut rec).is_err(),
            "expected error for {bad:?}"
        );
    }
}

#[test]
fn parallel_plain_gz_decompressor_matches_flate2_on_large_single_multimember_and_corrupt() {
    use std::io::Read as _;

    use flate2::read::MultiGzDecoder;

    let tmp_dir = std::env::temp_dir().join(format!("okazaki_pargz_test_{}", std::process::id()));
    std::fs::create_dir_all(&tmp_dir).unwrap();

    // About 22 MiB of FASTQ, about 5.5 MiB compressed at level 6: above the 4 MiB minimum of
    // `parallel_gz`.
    let mut raw_fq = Vec::with_capacity(22 << 20);
    let mut x: u64 = 0x517c_c1b7_2722_0a95;
    for i in 0..1100usize {
        let len = 10_000 + (i % 137);
        let head = format!("longread_{i} ch={}", i % 512);
        let mut seq = Vec::with_capacity(len);
        let mut qual = Vec::with_capacity(len);
        for _ in 0..len {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            seq.push(b"ACGT"[(x & 3) as usize]);
            qual.push(b'!' + (((x >> 8) % 45) as u8));
        }
        append_fastq_ascii(&mut raw_fq, head.as_bytes(), &seq, &qual);
    }

    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap(),
    );

    // L2 and L6 use Dynamic-Huffman blocks; `zlib-rs` writes L1 as a few huge fixed-Huffman
    // blocks, which are split at symbol boundaries. All three must decode in parallel.
    for (level, expect_parallel) in [(2u32, true), (6u32, true), (1u32, true)] {
        let gz_path = tmp_dir.join(format!("large_l{level}.fastq.gz"));
        {
            let f = std::fs::File::create(&gz_path).unwrap();
            let mut enc = GzEncoder::new(f, flate2::Compression::new(level));
            enc.write_all(&raw_fq).unwrap();
            enc.finish().unwrap();
        }
        let gz_size = std::fs::metadata(&gz_path).unwrap().len();
        assert!(
            gz_size >= (4 << 20),
            "fixture should be >= 4 MiB compressed, got {gz_size}"
        );

        // Byte-exact output of `okazaki_bgzf::parallel_gz::decompress_file_parallel`.
        let mut out = Vec::with_capacity(raw_fq.len());
        let used_parallel =
            okazaki_bgzf::parallel_gz::decompress_file_parallel(&gz_path, &pool, |c| {
                out.extend_from_slice(&c);
                Ok(())
            })
            .unwrap();
        assert_eq!(
            used_parallel, expect_parallel,
            "parallel_gz engagement mismatch on L{level} ({gz_size} bytes)"
        );
        if expect_parallel {
            assert_eq!(out.len(), raw_fq.len(), "length mismatch on L{level}");
            assert_eq!(out, raw_fq, "byte mismatch on L{level}");
        }

        // Records through `ParallelReader::par_for_each_batch_on_pool`.
        let fr = ParallelReader::from_path(&gz_path).unwrap();
        assert_eq!(fr.compression(), Compression::Gzip);
        let count = std::sync::atomic::AtomicUsize::new(0);
        let bases = std::sync::atomic::AtomicUsize::new(0);
        fr.par_for_each_batch_on_pool(&pool, |batch| {
            for r in batch.iter() {
                r.validate_quality_scores().unwrap();
                count.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                bases.fetch_add(r.len(), std::sync::atomic::Ordering::Relaxed);
            }
            Ok(())
        })
        .unwrap();
        assert_eq!(count.load(std::sync::atomic::Ordering::Relaxed), 1100);
        assert!(bases.load(std::sync::atomic::Ordering::Relaxed) > 11_000_000);
    }

    // Two gzip members, each ending on a record boundary: the records match the output of
    // `MultiGzDecoder`.
    let multi_path = tmp_dir.join("multi.fastq.gz");
    {
        let split = raw_fq[..raw_fq.len() / 2]
            .windows(10)
            .rposition(|w| w == b"\n@longread")
            .map(|i| i + 1)
            .unwrap();
        let part = &raw_fq[..split];
        let mut bytes = Vec::new();
        for _ in 0..2 {
            let mut enc = GzEncoder::new(&mut bytes, flate2::Compression::new(6));
            enc.write_all(part).unwrap();
            enc.finish().unwrap();
        }
        std::fs::write(&multi_path, &bytes).unwrap();
    }
    let mut expected_multi = Vec::new();
    MultiGzDecoder::new(std::fs::File::open(&multi_path).unwrap())
        .read_to_end(&mut expected_multi)
        .unwrap();
    let fr_multi = ParallelReader::from_path(&multi_path).unwrap();
    let multi_bases = std::sync::atomic::AtomicUsize::new(0);
    fr_multi
        .par_for_each_batch_on_pool(&pool, |batch| {
            for r in batch.iter() {
                multi_bases.fetch_add(r.len(), std::sync::atomic::Ordering::Relaxed);
            }
            Ok(())
        })
        .unwrap();
    let reference_bases: usize = common::reference_records(&expected_multi)
        .iter()
        .map(|r| r.1.len())
        .sum();
    assert_eq!(
        multi_bases.load(std::sync::atomic::Ordering::Relaxed),
        reference_bases
    );

    // A corrupt CRC-32 in the trailer is an error.
    let corrupt_path = tmp_dir.join("corrupt.fastq.gz");
    let mut gz_bytes = std::fs::read(tmp_dir.join("large_l6.fastq.gz")).unwrap();
    let len = gz_bytes.len();
    gz_bytes[len - 7] ^= 0xff; // a byte of the CRC-32
    std::fs::write(&corrupt_path, &gz_bytes).unwrap();
    let err_res =
        okazaki_bgzf::parallel_gz::decompress_file_parallel(&corrupt_path, &pool, |_| Ok(()));
    assert!(err_res.is_err(), "corrupt gzip CRC-32 must be detected");

    let _ = std::fs::remove_dir_all(&tmp_dir);
}
