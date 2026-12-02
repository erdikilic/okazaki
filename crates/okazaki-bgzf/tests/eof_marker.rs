//! Detection of BGZF streams that end without the end-of-file marker block.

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

fn read_sync(input: &[u8], require: bool) -> io::Result<Vec<u8>> {
    let mut r = Reader::new(Cursor::new(input.to_vec()));
    r.set_require_eof_block(require);
    let mut out = Vec::new();
    r.read_to_end(&mut out)?;
    Ok(out)
}

fn read_batches(mut r: BatchReader<Cursor<Vec<u8>>>) -> io::Result<Vec<u8>> {
    let mut out = Vec::new();
    while let Some(b) = r.next_batch()? {
        out.extend_from_slice(b.data());
    }
    Ok(out)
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
fn reader_rejects_missing_eof_block() {
    let (data, blocks) = blocks_without_eof();
    assert_eq!(read_sync(&with_eof(&blocks), true).unwrap(), data);
    assert_missing_eof(read_sync(&blocks, true));
    assert_eq!(read_sync(&blocks, false).unwrap(), data);

    // The error comes after the data and stays.
    let mut r = Reader::new(Cursor::new(blocks));
    let mut out = vec![0u8; data.len()];
    r.read_exact(&mut out).unwrap();
    assert_eq!(out, data);
    assert_missing_eof(r.read(&mut out));
    assert_missing_eof(r.read(&mut out));

    // Empty input and an interior empty block are fine.
    assert!(read_sync(&[], true).unwrap().is_empty());
    assert!(read_sync(&EOF_BLOCK, true).unwrap().is_empty());
    let mut interior = EOF_BLOCK.to_vec();
    interior.extend_from_slice(&with_eof(&blocks_without_eof().1));
    assert_eq!(read_sync(&interior, true).unwrap(), data);
}

#[test]
fn reader_rejects_stream_cut_after_a_data_block() {
    let (data, blocks) = blocks_without_eof();
    let first = usize::from(u16::from_le_bytes([blocks[16], blocks[17]])) + 1;
    assert_missing_eof(read_sync(&blocks[..first], true));
    assert_eq!(
        read_sync(&blocks[..first], false).unwrap(),
        data[..MAX_BLOCK_PAYLOAD]
    );
}

#[test]
fn reader_accepts_end_after_seek_to_end() {
    let (_, blocks) = blocks_without_eof();
    let full = with_eof(&blocks);
    let mut r = Reader::new(Cursor::new(full.clone()));
    r.seek_to_virtual_position(okazaki_bgzf::VirtualPosition::new(full.len() as u64, 0).unwrap())
        .unwrap();
    let mut out = Vec::new();
    r.read_to_end(&mut out).unwrap();
    assert!(out.is_empty());
}

#[test]
fn batch_and_multithreaded_readers_reject_missing_eof_block() {
    let (data, blocks) = blocks_without_eof();
    for builder in builders() {
        let full = with_eof(&blocks);
        assert_eq!(
            read_batches(builder.clone().build_batch_reader(Cursor::new(full))).unwrap(),
            data
        );
        assert_missing_eof(read_batches(
            builder
                .clone()
                .build_batch_reader(Cursor::new(blocks.clone())),
        ));
        assert_eq!(
            read_batches(
                builder
                    .clone()
                    .set_require_eof_block(false)
                    .build_batch_reader(Cursor::new(blocks.clone()))
            )
            .unwrap(),
            data
        );

        let mut out = Vec::new();
        assert_missing_eof(
            builder
                .clone()
                .build_from_reader(Cursor::new(blocks.clone()))
                .read_to_end(&mut out),
        );
        assert!(
            read_batches(builder.build_batch_reader(Cursor::new(Vec::new())))
                .unwrap()
                .is_empty()
        );
    }
}

#[cfg(feature = "async")]
#[tokio::test(flavor = "current_thread")]
async fn async_reader_rejects_missing_eof_block() {
    use tokio::io::AsyncReadExt;
    let (data, blocks) = blocks_without_eof();
    let mut out = Vec::new();
    let res = okazaki_bgzf::r#async::Reader::new(blocks.as_slice())
        .read_to_end(&mut out)
        .await;
    assert_missing_eof(res);

    let mut r = okazaki_bgzf::r#async::Reader::new(blocks.as_slice());
    r.set_require_eof_block(false);
    let mut out = Vec::new();
    r.read_to_end(&mut out).await.unwrap();
    assert_eq!(out, data);

    let full = with_eof(&blocks);
    let mut out = Vec::new();
    okazaki_bgzf::r#async::Reader::new(full.as_slice())
        .read_to_end(&mut out)
        .await
        .unwrap();
    assert_eq!(out, data);
}
