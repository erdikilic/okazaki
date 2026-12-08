//! BGZF streams that end without the end-of-file marker block: read and reported by default,
//! rejected with `set_require_eof_block(true)`.

use std::io::{self, Cursor, Read};
use std::num::NonZeroUsize;
#[cfg(feature = "rayon")]
use std::sync::Arc;

use okazaki_bgzf::{
    BatchReader, CompressionLevel, EOF_BLOCK, MAX_BLOCK_PAYLOAD, Reader, ReaderBuilder,
    encode_blocks,
};

fn sample(len: usize) -> Vec<u8> {
    (0..len)
        .map(|i| b"ACGTNacgtn\n"[(i * 7 + i / 5) % 11])
        .collect()
}

/// Four full data blocks without an EOF block, and the data they hold.
fn blocks_without_eof() -> (Vec<u8>, Vec<u8>) {
    let data = sample(4 * MAX_BLOCK_PAYLOAD);
    let mut compressed = Vec::new();
    encode_blocks(CompressionLevel::FAST, &data, &mut compressed).unwrap();
    (data, compressed)
}

fn with_eof(blocks: &[u8]) -> Vec<u8> {
    let mut v = blocks.to_vec();
    v.extend_from_slice(&EOF_BLOCK);
    v
}

fn assert_missing_eof<T: std::fmt::Debug>(res: io::Result<T>) {
    let err = res.expect_err("a stream without the EOF block must fail");
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof, "{err}");
}

/// Reads `input` to its end; returns the data and `eof_block_missing()` at the end.
fn read_sync(input: &[u8], require: bool) -> io::Result<(Vec<u8>, bool)> {
    let mut r = Reader::new(Cursor::new(input.to_vec()));
    r.set_require_eof_block(require);
    let mut out = Vec::new();
    r.read_to_end(&mut out)?;
    Ok((out, r.eof_block_missing()))
}

fn read_batches<R: Read + Send + 'static>(mut r: BatchReader<R>) -> io::Result<(Vec<u8>, bool)> {
    let mut out = Vec::new();
    assert!(!r.eof_block_missing());
    while let Some(b) = r.next_batch()? {
        out.extend_from_slice(b.data());
        assert!(!r.eof_block_missing());
    }
    Ok((out, r.eof_block_missing()))
}

fn builders() -> Vec<ReaderBuilder> {
    let base = ReaderBuilder::new()
        .set_worker_count(NonZeroUsize::new(2).unwrap())
        .set_blocks_per_batch(2);
    #[cfg(feature = "rayon")]
    {
        let pool = Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(2)
                .build()
                .unwrap(),
        );
        vec![base.clone(), base.set_rayon_pool(pool)]
    }
    #[cfg(not(feature = "rayon"))]
    vec![base]
}

#[test]
fn reader_reads_a_missing_eof_block_by_default_and_reports_it() {
    let (data, blocks) = blocks_without_eof();
    assert_eq!(read_sync(&blocks, false).unwrap(), (data.clone(), true));
    assert_eq!(
        read_sync(&with_eof(&blocks), false).unwrap(),
        (data.clone(), false)
    );

    // The default reads it too; the flag is set only once the end has been reached.
    let mut r = Reader::new(Cursor::new(blocks.clone()));
    let status = r.eof_block_status();
    let mut out = vec![0u8; data.len()];
    r.read_exact(&mut out).unwrap();
    assert_eq!(out, data);
    assert!(!r.eof_block_missing());
    assert_eq!(r.read(&mut out).unwrap(), 0);
    assert!(r.eof_block_missing());
    drop(r.into_inner());
    assert!(status.eof_block_missing());
    assert!(!okazaki_bgzf::EofBlockStatus::default().eof_block_missing());

    // Empty input, a marker alone and an interior empty block report nothing.
    assert_eq!(read_sync(&[], false).unwrap(), (Vec::new(), false));
    assert_eq!(read_sync(&EOF_BLOCK, false).unwrap(), (Vec::new(), false));
    let mut interior = EOF_BLOCK.to_vec();
    interior.extend_from_slice(&with_eof(&blocks));
    assert_eq!(read_sync(&interior, false).unwrap(), (data.clone(), false));
    let mut interior = with_eof(&blocks);
    interior.extend_from_slice(&blocks);
    assert_eq!(
        read_sync(&interior, false).unwrap(),
        ([data.as_slice(), data.as_slice()].concat(), true)
    );
}

#[test]
fn reader_rejects_missing_eof_block_when_required() {
    let (data, blocks) = blocks_without_eof();
    assert_eq!(
        read_sync(&with_eof(&blocks), true).unwrap(),
        (data.clone(), false)
    );
    assert_missing_eof(read_sync(&blocks, true));

    // The error comes after the data and stays.
    let mut r = Reader::new(Cursor::new(blocks.clone()));
    r.set_require_eof_block(true);
    let mut out = vec![0u8; data.len()];
    r.read_exact(&mut out).unwrap();
    assert_eq!(out, data);
    assert_missing_eof(r.read(&mut out));
    assert_missing_eof(r.read(&mut out));
    assert!(!r.eof_block_missing());

    // Empty input and an interior empty block are fine.
    assert!(read_sync(&[], true).unwrap().0.is_empty());
    assert!(read_sync(&EOF_BLOCK, true).unwrap().0.is_empty());
    let mut interior = EOF_BLOCK.to_vec();
    interior.extend_from_slice(&with_eof(&blocks));
    assert_eq!(read_sync(&interior, true).unwrap().0, data);
}

/// Input cut inside a block, or with a corrupt block, is an error whether the marker is
/// required or not.
#[test]
fn truncated_or_corrupt_blocks_are_errors_in_both_modes() {
    let (_, blocks) = blocks_without_eof();
    let full = with_eof(&blocks);
    let first = usize::from(u16::from_le_bytes([blocks[16], blocks[17]])) + 1;
    let mut bad_crc = full.clone();
    bad_crc[first - 8] ^= 1;
    for require in [false, true] {
        for cut in [1, 17, first - 1, first + 10, full.len() - 1] {
            let err = read_sync(&full[..cut], require).unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof, "cut {cut}: {err}");
        }
        let err = read_sync(&bad_crc, require).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{err}");
        for builder in builders() {
            let builder = builder.set_require_eof_block(require);
            let err = read_batches(
                builder
                    .clone()
                    .build_batch_reader(Cursor::new(full[..first + 10].to_vec()))
                    .unwrap(),
            )
            .unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof, "{err}");
            let err = read_batches(
                builder
                    .build_batch_reader(Cursor::new(bad_crc.clone()))
                    .unwrap(),
            )
            .unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{err}");
        }
    }
}

#[test]
fn reader_handles_stream_cut_after_a_data_block() {
    let (data, blocks) = blocks_without_eof();
    let first = usize::from(u16::from_le_bytes([blocks[16], blocks[17]])) + 1;
    assert_missing_eof(read_sync(&blocks[..first], true));
    assert_eq!(
        read_sync(&blocks[..first], false).unwrap(),
        (data[..MAX_BLOCK_PAYLOAD].to_vec(), true)
    );
}

#[test]
fn reader_accepts_end_after_seek_to_end() {
    let (_, blocks) = blocks_without_eof();
    for input in [with_eof(&blocks), blocks] {
        let mut r = Reader::new(Cursor::new(input.clone()));
        r.set_require_eof_block(true);
        r.seek_to_virtual_position(
            okazaki_bgzf::VirtualPosition::new(input.len() as u64, 0).unwrap(),
        )
        .unwrap();
        let mut out = Vec::new();
        r.read_to_end(&mut out).unwrap();
        assert!(out.is_empty());
        assert!(!r.eof_block_missing());
    }
}

#[test]
fn batch_and_multithreaded_readers_follow_the_eof_rule() {
    let (data, blocks) = blocks_without_eof();
    let full = with_eof(&blocks);
    for builder in builders() {
        let batch = |input: &[u8], b: ReaderBuilder| {
            read_batches(b.build_batch_reader(Cursor::new(input.to_vec())).unwrap())
        };
        assert_eq!(
            batch(&full, builder.clone()).unwrap(),
            (data.clone(), false)
        );
        assert_eq!(
            batch(&blocks, builder.clone()).unwrap(),
            (data.clone(), true)
        );
        assert_eq!(batch(&[], builder.clone()).unwrap(), (Vec::new(), false));
        let strict = builder.clone().set_require_eof_block(true);
        assert_eq!(batch(&full, strict.clone()).unwrap(), (data.clone(), false));
        assert_missing_eof(batch(&blocks, strict.clone()));
        assert!(batch(&[], strict.clone()).unwrap().0.is_empty());

        let mut out = Vec::new();
        let mut reader = builder
            .build_from_reader(Cursor::new(blocks.clone()))
            .unwrap();
        let status = reader.eof_block_status();
        assert!(!status.eof_block_missing());
        reader.read_to_end(&mut out).unwrap();
        assert_eq!(out, data);
        assert!(reader.eof_block_missing());
        drop(reader);
        assert!(status.eof_block_missing());
        let mut out = Vec::new();
        assert_missing_eof(
            strict
                .clone()
                .build_from_reader(Cursor::new(blocks.clone()))
                .unwrap()
                .read_to_end(&mut out),
        );

        // After the error, later calls repeat it rather than a generic failure.
        let mut r = strict
            .build_batch_reader(Cursor::new(blocks.clone()))
            .unwrap();
        let err = loop {
            match r.next_batch() {
                Ok(Some(_)) => {},
                Ok(None) => panic!("a stream without the EOF block must fail"),
                Err(e) => break e,
            }
        };
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
        assert_missing_eof(r.next_batch().map(|b| b.is_some()));
    }
}

/// Positioned reads of a regular file follow the same rule as streaming reads.
#[test]
fn positioned_reads_follow_the_eof_rule() {
    let (data, blocks) = blocks_without_eof();
    let dir = std::env::temp_dir();
    for (name, input, missing) in [
        ("with", with_eof(&blocks), false),
        ("without", blocks, true),
    ] {
        let path = dir.join(format!(
            "okazaki-bgzf-eof-{name}-{}.bgz",
            std::process::id()
        ));
        std::fs::write(&path, &input).unwrap();
        for builder in builders() {
            let reader = builder
                .clone()
                .build_batch_reader(std::fs::File::open(&path).unwrap())
                .unwrap();
            assert!(reader.uses_positioned_reads() || !cfg!(any(unix, windows)));
            assert_eq!(read_batches(reader).unwrap(), (data.clone(), missing));
            let strict = builder
                .set_require_eof_block(true)
                .build_batch_reader(std::fs::File::open(&path).unwrap())
                .unwrap();
            if missing {
                assert_missing_eof(read_batches(strict));
            } else {
                assert_eq!(read_batches(strict).unwrap(), (data.clone(), false));
            }
        }
        std::fs::remove_file(&path).unwrap();
    }
}

/// A status handed to the builder reports for the reader built from it, also when the reader
/// is consumed, and is reset when a reader is built.
#[test]
fn builder_reports_through_a_given_status() {
    let (data, blocks) = blocks_without_eof();
    let path = std::env::temp_dir().join(format!(
        "okazaki-bgzf-eof-status-{}.bgz",
        std::process::id()
    ));
    std::fs::write(&path, &blocks).unwrap();
    for builder in builders() {
        let status = okazaki_bgzf::EofBlockStatus::default();
        let reader = builder
            .clone()
            .set_eof_block_status(status.clone())
            .build_batch_reader(Cursor::new(blocks.clone()))
            .unwrap();
        assert_eq!(read_batches(reader).unwrap(), (data.clone(), true));
        assert!(status.eof_block_missing());

        let mut reader = builder
            .clone()
            .set_eof_block_status(status.clone())
            .build_from_reader(std::fs::File::open(&path).unwrap())
            .unwrap();
        assert!(!status.eof_block_missing());
        let mut out = Vec::new();
        reader.read_to_end(&mut out).unwrap();
        drop(reader);
        assert_eq!(out, data);
        assert!(status.eof_block_missing());

        let reader = builder
            .set_eof_block_status(status.clone())
            .build_batch_reader(Cursor::new(with_eof(&blocks)))
            .unwrap();
        assert_eq!(read_batches(reader).unwrap(), (data.clone(), false));
        assert!(!status.eof_block_missing());
    }
    std::fs::remove_file(&path).unwrap();
}

#[cfg(feature = "async")]
#[tokio::test(flavor = "current_thread")]
async fn async_reader_follows_the_eof_rule() {
    use tokio::io::AsyncReadExt;
    let (data, blocks) = blocks_without_eof();
    let mut r = okazaki_bgzf::r#async::Reader::new(blocks.as_slice());
    let mut out = Vec::new();
    r.read_to_end(&mut out).await.unwrap();
    assert_eq!(out, data);
    assert!(r.eof_block_missing());

    let mut r = okazaki_bgzf::r#async::Reader::new(blocks.as_slice());
    r.set_require_eof_block(true);
    let mut out = Vec::new();
    assert_missing_eof(r.read_to_end(&mut out).await);

    let full = with_eof(&blocks);
    let mut r = okazaki_bgzf::r#async::Reader::new(full.as_slice());
    let mut out = Vec::new();
    r.read_to_end(&mut out).await.unwrap();
    assert_eq!(out, data);
    assert!(!r.eof_block_missing());
}

/// A status handed to a single-threaded reader takes over its report, and the indexed reader
/// hands out a status like every other BGZF reader.
#[test]
fn reader_and_indexed_reader_report_through_a_status() {
    let (data, blocks) = blocks_without_eof();
    let status = okazaki_bgzf::EofBlockStatus::default();
    let mut r = Reader::new(Cursor::new(blocks.clone()));
    r.set_eof_block_status(status.clone());
    let mut out = Vec::new();
    r.read_to_end(&mut out).unwrap();
    drop(r);
    assert_eq!(out, data);
    assert!(status.eof_block_missing());

    let mut r = Reader::new(Cursor::new(with_eof(&blocks)));
    r.set_eof_block_status(status.clone());
    assert!(!status.eof_block_missing());
    r.read_to_end(&mut Vec::new()).unwrap();
    assert!(!status.eof_block_missing());

    let index = okazaki_bgzf::gzi::Index::build(Cursor::new(&blocks)).unwrap();
    let mut r = okazaki_bgzf::gzi::IndexedReader::new(Cursor::new(blocks), index).unwrap();
    let status = r.eof_block_status();
    r.read_to_end(&mut Vec::new()).unwrap();
    drop(r);
    assert!(status.eof_block_missing());
}
