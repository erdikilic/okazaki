//! BGZF readers and writers checked against `flate2` multi-member gzip decoding (round trips,
//! block limits, CRC-32 errors, virtual-position seeking, and GZI queries).

use std::io::{Cursor, Read, Write};
use std::num::NonZeroUsize;

use okazaki_bgzf::{
    CompressionLevel, EOF_BLOCK, MAX_BLOCK_PAYLOAD, MultithreadedReader, Reader, ReaderBuilder,
    VirtualPosition, Writer, WriterBuilder, encode_blocks, is_bgzf,
};

fn deterministic_data(len: usize) -> Vec<u8> {
    // Mix of repetitive DNA-like regions and higher-entropy quality/signal bytes.
    let mut out = Vec::with_capacity(len);
    let mut x: u64 = 0x9e37_79b9_7f4a_7c15;
    for i in 0..len {
        if (i / 1024) % 3 == 0 {
            out.push(b"ACGTACGTNN"[(i * 7 + i / 17) % 10]);
        } else {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            out.push((x as u8) & 0x3f);
        }
    }
    out
}

fn compress(data: &[u8]) -> Vec<u8> {
    let mut w = Writer::new(Vec::new());
    w.write_all(data).unwrap();
    w.finish().unwrap()
}

/// Decompresses BGZF as concatenated gzip members with `flate2`.
fn gzip_decompress(bgzf: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    flate2::read::MultiGzDecoder::new(bgzf)
        .read_to_end(&mut out)
        .unwrap();
    out
}

#[test]
fn eof_block_matches_specification() {
    // The 28-byte end-of-file marker given in the SAM/BAM specification, section 4.1.2.
    let spec: [u8; 28] = [
        0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02,
        0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    ];
    assert_eq!(EOF_BLOCK.as_slice(), spec.as_slice());
    assert!(is_bgzf(&EOF_BLOCK));
    assert_eq!(Writer::new(Vec::new()).finish().unwrap(), spec);
    assert!(gzip_decompress(&EOF_BLOCK).is_empty());
}

#[test]
fn empty_and_boundary_sizes_roundtrip() {
    for len in [
        0usize,
        1,
        17,
        MAX_BLOCK_PAYLOAD - 1,
        MAX_BLOCK_PAYLOAD,
        MAX_BLOCK_PAYLOAD + 1,
        MAX_BLOCK_PAYLOAD * 3 + 777,
        MAX_BLOCK_PAYLOAD * 20 + 13,
    ] {
        let data = deterministic_data(len);

        // 1. Default writer -> single, MT streaming, and batch readers
        let nb = compress(&data);
        assert_eq!(
            gzip_decompress(&nb),
            data,
            "gzip decode mismatch at len={len}"
        );
        let mut out_single = Vec::new();
        Reader::new(Cursor::new(nb.clone()))
            .read_to_end(&mut out_single)
            .unwrap();
        assert_eq!(out_single, data, "single reader mismatch at len={len}");

        let mut out_mt = Vec::new();
        MultithreadedReader::with_worker_count(
            NonZeroUsize::new(4).unwrap(),
            Cursor::new(nb.clone()),
        )
        .unwrap()
        .read_to_end(&mut out_mt)
        .unwrap();
        assert_eq!(out_mt, data, "MT reader mismatch at len={len}");

        let mut br = ReaderBuilder::new()
            .set_worker_count(NonZeroUsize::new(4).unwrap())
            .set_blocks_per_batch(3)
            .build_batch_reader(Cursor::new(nb))
            .unwrap();
        let mut out_batch = Vec::new();
        while let Some(batch) = br.next_batch().unwrap() {
            out_batch.extend_from_slice(batch.data());
        }
        assert_eq!(out_batch, data, "BatchReader mismatch at len={len}");

        // 2. Single writer at each level -> flate2
        for level in [0u8, 1, 6] {
            let lvl = CompressionLevel::new(level).unwrap();
            let mut w = Writer::with_level(Vec::new(), lvl);
            // Write in awkward chunk sizes to exercise staging logic.
            for chunk in data.chunks(13_337) {
                w.write_all(chunk).unwrap();
            }
            let compressed = w.finish().unwrap();
            assert!(compressed.ends_with(&EOF_BLOCK));
            assert_eq!(
                gzip_decompress(&compressed),
                data,
                "single writer mismatch at len={len}, level={level}"
            );

            // 3. MT writer at each level -> flate2
            let mut mtw = WriterBuilder::new()
                .set_worker_count(NonZeroUsize::new(4).unwrap())
                .set_blocks_per_batch(3)
                .set_compression_level(lvl)
                .build_from_writer(Vec::new())
                .unwrap();
            for chunk in data.chunks(19_991) {
                mtw.write_all(chunk).unwrap();
            }
            let mt_compressed = mtw.finish().unwrap();
            assert!(mt_compressed.ends_with(&EOF_BLOCK));
            assert_eq!(
                gzip_decompress(&mt_compressed),
                data,
                "MT writer mismatch at len={len}, level={level}"
            );
        }
    }
}

#[test]
fn concatenated_bgzf_with_interior_eof_blocks() {
    let a = deterministic_data(100_000);
    let b = deterministic_data(50_000);
    let mut combined = compress(&a);
    combined.extend_from_slice(&EOF_BLOCK); // extra interior empty block
    combined.extend_from_slice(&compress(&b));

    let mut expected = a;
    expected.extend_from_slice(&b);

    let mut out1 = Vec::new();
    Reader::new(Cursor::new(combined.clone()))
        .read_to_end(&mut out1)
        .unwrap();
    assert_eq!(out1, expected);

    let mut out2 = Vec::new();
    ReaderBuilder::new()
        .set_worker_count(NonZeroUsize::new(4).unwrap())
        .set_blocks_per_batch(2)
        .build_from_reader(Cursor::new(combined))
        .unwrap()
        .read_to_end(&mut out2)
        .unwrap();
    assert_eq!(out2, expected);
}

#[test]
fn incompressible_random_data_fits_bgzf_block_limit() {
    // High-entropy pseudo-random bytes that cannot compress.
    let mut x: u64 = 0x1234_5678_9abc_def0;
    let data: Vec<u8> = (0..MAX_BLOCK_PAYLOAD * 3 + 500)
        .map(|_| {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (x >> 56) as u8
        })
        .collect();

    let mut blocks = Vec::new();
    encode_blocks(CompressionLevel::FAST, &data, &mut blocks).unwrap();
    blocks.extend_from_slice(&EOF_BLOCK);
    assert_eq!(gzip_decompress(&blocks), data);
}

#[test]
fn corrupt_crc_is_detected() {
    let data = deterministic_data(200_000);
    let mut compressed = compress(&data);
    // Flip a bit in the first block's CRC-32 trailer.
    let first_bsize = usize::from(u16::from_le_bytes([compressed[16], compressed[17]])) + 1;
    compressed[first_bsize - 8] ^= 0x01;

    let mut out = Vec::new();
    assert!(
        Reader::new(Cursor::new(compressed.clone()))
            .read_to_end(&mut out)
            .is_err()
    );

    let mut out2 = Vec::new();
    assert!(
        MultithreadedReader::with_worker_count(
            NonZeroUsize::new(2).unwrap(),
            Cursor::new(compressed)
        )
        .unwrap()
        .read_to_end(&mut out2)
        .is_err()
    );
}

#[test]
fn virtual_position_seek_matches_offsets() {
    let data = deterministic_data(MAX_BLOCK_PAYLOAD * 4 + 1234);
    let compressed = compress(&data);

    // Collect block offsets via BatchReader.
    let mut br = ReaderBuilder::new()
        .set_worker_count(NonZeroUsize::new(2).unwrap())
        .set_blocks_per_batch(2)
        .build_batch_reader(Cursor::new(compressed.clone()))
        .unwrap();
    let mut blocks = Vec::new();
    let mut running_plain = 0usize;
    while let Some(batch) = br.next_batch().unwrap() {
        for m in batch.blocks() {
            if m.data_len > 0 {
                blocks.push((m.compressed_offset, running_plain, m.data_len as usize));
                running_plain += m.data_len as usize;
            }
        }
    }
    assert!(blocks.len() >= 4);

    let mut reader = Reader::new(Cursor::new(compressed));
    for &(cpos, plain_start, block_len) in &blocks {
        let in_block = (block_len / 2).min(1000) as u16;
        let vpos = VirtualPosition::new(cpos, in_block).unwrap();
        reader.seek_to_virtual_position(vpos).unwrap();
        assert_eq!(reader.virtual_position(), vpos);
        let mut buf = [0u8; 64];
        reader.read_exact(&mut buf).unwrap();
        let start = plain_start + usize::from(in_block);
        assert_eq!(&buf, &data[start..start + 64]);
    }
}

#[test]
fn extra_gzip_subfields_before_bc_are_accepted() {
    // Construct a valid BGZF block with an extra dummy subfield ("XX", len 2) before "BC".
    let payload = b"hello extended bgzf header!";
    let canonical = compress(payload);
    // Extract cdata + trailer from first block (canonical header is 18 bytes).
    let first_bsize = usize::from(u16::from_le_bytes([canonical[16], canonical[17]])) + 1;
    let body_and_trailer = &canonical[18..first_bsize];

    let xlen: u16 = 6 + 6; // XX subfield (4 + 2) + BC subfield (4 + 2)
    let new_block_size = 12 + usize::from(xlen) + body_and_trailer.len();
    let bsize = (new_block_size - 1) as u16;

    let mut extended = Vec::new();
    extended.extend_from_slice(&[0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff]);
    extended.extend_from_slice(&xlen.to_le_bytes());
    extended.extend_from_slice(&[b'X', b'X', 0x02, 0x00, 0xaa, 0xbb]);
    extended.extend_from_slice(&[b'B', b'C', 0x02, 0x00]);
    extended.extend_from_slice(&bsize.to_le_bytes());
    extended.extend_from_slice(body_and_trailer);
    extended.extend_from_slice(&EOF_BLOCK);

    assert!(is_bgzf(&extended));
    let mut out = Vec::new();
    Reader::new(Cursor::new(extended.clone()))
        .read_to_end(&mut out)
        .unwrap();
    assert_eq!(out, payload);

    let mut out_mt = Vec::new();
    MultithreadedReader::with_worker_count(NonZeroUsize::new(2).unwrap(), Cursor::new(extended))
        .unwrap()
        .read_to_end(&mut out_mt)
        .unwrap();
    assert_eq!(out_mt, payload);
}

#[test]
fn real_bam_decompresses_like_flate2() {
    let sample_buf = std::env::var_os("OKAZAKI_TEST_BAM").map_or_default(std::path::PathBuf::from);
    let sample = sample_buf.as_path();
    if !sample.exists() {
        return;
    }

    let raw = std::fs::read(sample).unwrap();
    let expected = gzip_decompress(&raw);

    let mut out_single = Vec::new();
    Reader::new(Cursor::new(raw.clone()))
        .read_to_end(&mut out_single)
        .unwrap();
    assert_eq!(out_single, expected);

    let mut out_mt = Vec::new();
    MultithreadedReader::with_worker_count(NonZeroUsize::new(4).unwrap(), Cursor::new(raw.clone()))
        .unwrap()
        .read_to_end(&mut out_mt)
        .unwrap();
    assert_eq!(out_mt, expected);

    let mut br = ReaderBuilder::new()
        .set_worker_count(NonZeroUsize::new(4).unwrap())
        .build_batch_reader(Cursor::new(raw))
        .unwrap();
    let mut out_batch = Vec::new();
    while let Some(b) = br.next_batch().unwrap() {
        out_batch.extend_from_slice(b.data());
    }
    assert_eq!(out_batch, expected);
}

#[test]
fn gzi_index_seeks_to_uncompressed_offsets() {
    use okazaki_bgzf::gzi;

    let data = deterministic_data(400_000);
    for compressed in [compress(&data), {
        let mut w = Writer::with_level(Vec::new(), CompressionLevel::FAST);
        w.write_all(&data).unwrap();
        w.finish().unwrap()
    }] {
        let gzi = gzi::Index::build(compressed.as_slice()).unwrap();

        // Every data block after the first has an entry holding its compressed and uncompressed
        // start offsets; empty blocks such as the EOF block have none (as with `bgzip -i`).
        let mut starts = Vec::new();
        let mut seen_data = false;
        let (mut c, mut u) = (0usize, 0usize);
        while c < compressed.len() {
            let bsize =
                usize::from(u16::from_le_bytes([compressed[c + 16], compressed[c + 17]])) + 1;
            let isize_at = c + bsize - 4;
            let isize = u32::from_le_bytes(compressed[isize_at..isize_at + 4].try_into().unwrap());
            if isize > 0 {
                if seen_data {
                    starts.push((c as u64, u as u64));
                }
                seen_data = true;
            }
            c += bsize;
            u += isize as usize;
        }
        let pairs: Vec<(u64, u64)> = gzi
            .entries
            .iter()
            .map(|e| (e.compressed, e.uncompressed))
            .collect();
        assert_eq!(pairs, starts);

        // The serialized form is a little-endian entry count followed by the offset pairs.
        let mut bytes = Vec::new();
        gzi.write(&mut bytes).unwrap();
        let mut expected = (starts.len() as u64).to_le_bytes().to_vec();
        for (c, u) in &starts {
            expected.extend_from_slice(&c.to_le_bytes());
            expected.extend_from_slice(&u.to_le_bytes());
        }
        assert_eq!(bytes, expected);

        let mut reader = Reader::new(Cursor::new(&compressed));
        for offset in [0u64, 17, 65_279, 65_280, 131_000, 399_990] {
            let vpos = gzi.query(offset).unwrap();
            reader.seek_to_virtual_position(vpos).unwrap();
            let mut a = [0u8; 10];
            reader.read_exact(&mut a).unwrap();
            assert_eq!(
                &a[..],
                &data[offset as usize..offset as usize + 10],
                "offset {offset}"
            );
        }
    }
}
