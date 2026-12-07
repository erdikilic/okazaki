//! Tests of the asynchronous BGZF reader against the blocking reader.
#![cfg(feature = "async")]

use std::io::{self, Read, Write};
use std::pin::Pin;
use std::task::{Context, Poll};

use okazaki_bgzf::r#async::Reader as AsyncReader;
use okazaki_bgzf::{CompressionLevel, EOF_BLOCK, Reader, Writer, encode_block};
use tokio::io::{AsyncBufReadExt, AsyncRead, AsyncReadExt, ReadBuf};

/// Deterministic, moderately compressible test data.
fn payload(len: usize) -> Vec<u8> {
    let mut x = 0x2545_f491_u32;
    (0..len)
        .map(|i| {
            x ^= x << 13;
            x ^= x >> 17;
            x ^= x << 5;
            if i % 7 == 0 {
                b'\n'
            } else {
                b"ACGT"[(x & 3) as usize]
            }
        })
        .collect()
}

fn bgzf(data: &[u8]) -> Vec<u8> {
    let mut writer = Writer::new(Vec::new());
    writer.write_all(data).unwrap();
    writer.finish().unwrap()
}

/// Returns at most one byte per successful poll and `Pending` on every other poll.
struct Trickle<'a> {
    data: &'a [u8],
    ready: bool,
}

impl AsyncRead for Trickle<'_> {
    fn poll_read(
        mut self: Pin<&mut Self>,
        cx: &mut Context<'_>,
        buf: &mut ReadBuf<'_>,
    ) -> Poll<io::Result<()>> {
        if !self.ready {
            self.ready = true;
            cx.waker().wake_by_ref();
            return Poll::Pending;
        }
        self.ready = false;
        if let Some((&b, rest)) = self.data.split_first()
            && buf.remaining() > 0
        {
            buf.put_slice(&[b]);
            self.data = rest;
        }
        Poll::Ready(Ok(()))
    }
}

async fn read_all<R: AsyncRead + Unpin>(reader: R) -> io::Result<Vec<u8>> {
    let mut out = Vec::new();
    AsyncReader::new(reader).read_to_end(&mut out).await?;
    Ok(out)
}

#[tokio::test(flavor = "current_thread")]
async fn round_trips_multi_block_data() {
    let data = payload(300_000);
    assert_eq!(read_all(bgzf(&data).as_slice()).await.unwrap(), data);
}

#[tokio::test(flavor = "current_thread")]
async fn empty_input_and_eof_block_only_are_empty() {
    assert!(read_all(&[][..]).await.unwrap().is_empty());
    assert!(read_all(&EOF_BLOCK[..]).await.unwrap().is_empty());
}

#[tokio::test(flavor = "current_thread")]
async fn resumes_partial_frames_across_pending() {
    let data = payload(150_000);
    let compressed = bgzf(&data);
    let trickle = Trickle {
        data: &compressed,
        ready: false,
    };
    assert_eq!(read_all(trickle).await.unwrap(), data);
}

#[tokio::test(flavor = "current_thread")]
async fn reads_header_with_extra_subfield_before_bc() {
    let data = payload(1_000);
    let mut block = Vec::new();
    encode_block(CompressionLevel::default(), &data, &mut block).unwrap();
    // Canonical layout: 12-byte gzip header with XLEN, 6-byte BC subfield, DEFLATE, trailer.
    // Insert a 6-byte `XY` subfield in front of BC and adjust XLEN and BSIZE to match.
    let mut extended = block[..10].to_vec();
    extended.extend_from_slice(&12u16.to_le_bytes());
    extended.extend_from_slice(b"XY\x02\x00ab");
    extended.extend_from_slice(b"BC\x02\x00");
    let bsize = u16::try_from(block.len() + 6 - 1).unwrap();
    extended.extend_from_slice(&bsize.to_le_bytes());
    extended.extend_from_slice(&block[18..]);
    extended.extend_from_slice(&EOF_BLOCK);

    let mut expected = Vec::new();
    Reader::new(extended.as_slice())
        .read_to_end(&mut expected)
        .unwrap();
    assert_eq!(expected, data);
    assert_eq!(read_all(extended.as_slice()).await.unwrap(), data);
}

#[tokio::test(flavor = "current_thread")]
async fn rejects_truncated_and_corrupt_input() {
    let data = payload(100_000);
    let compressed = bgzf(&data);

    let truncated = &compressed[..compressed.len() - EOF_BLOCK.len() - 5];
    let err = read_all(truncated).await.unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);

    let mut corrupt = compressed.clone();
    let isize_at = corrupt.len() - EOF_BLOCK.len() - 4;
    corrupt[isize_at] ^= 0xff;
    let err = read_all(corrupt.as_slice()).await.unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);

    let err = read_all(&b"not a bgzf file at all"[..]).await.unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
}

#[tokio::test(flavor = "current_thread")]
async fn skips_crc_check_when_disabled() {
    let data = payload(10_000);
    let mut compressed = bgzf(&data);
    let crc_at = compressed.len() - EOF_BLOCK.len() - 8;
    compressed[crc_at] ^= 0xff;

    assert!(read_all(compressed.as_slice()).await.is_err());
    let mut reader = AsyncReader::new(compressed.as_slice());
    reader.set_verify_crc(false);
    let mut out = Vec::new();
    reader.read_to_end(&mut out).await.unwrap();
    assert_eq!(out, data);
}

#[tokio::test(flavor = "current_thread")]
async fn buffered_lines_and_virtual_positions_match_blocking_reader() {
    let data = payload(120_000);
    let compressed = bgzf(&data);

    let mut sync_reader = Reader::new(compressed.as_slice());
    let mut async_reader = AsyncReader::new(compressed.as_slice());
    let (mut a, mut b) = (Vec::new(), Vec::new());
    loop {
        a.clear();
        b.clear();
        let n = io::BufRead::read_until(&mut sync_reader, b'\n', &mut a).unwrap();
        let m = async_reader.read_until(b'\n', &mut b).await.unwrap();
        assert_eq!((n, &a), (m, &b));
        assert_eq!(
            sync_reader.virtual_position(),
            async_reader.virtual_position()
        );
        if n == 0 {
            break;
        }
    }
}

#[tokio::test(flavor = "current_thread")]
async fn errors_are_sticky() {
    let block = okazaki_bgzf::MAX_BLOCK_PAYLOAD;
    let data = payload(3 * block);
    let mut compressed = Vec::new();
    okazaki_bgzf::encode_blocks(CompressionLevel::FAST, &data, &mut compressed).unwrap();
    compressed.extend_from_slice(&EOF_BLOCK);
    let first = usize::from(u16::from_le_bytes([compressed[16], compressed[17]])) + 1;
    let second = usize::from(u16::from_le_bytes([
        compressed[first + 16],
        compressed[first + 17],
    ])) + 1;
    compressed[first + second - 8] ^= 0x01;

    let mut reader = AsyncReader::new(compressed.as_slice());
    let mut buf = vec![0u8; block];
    reader.read_exact(&mut buf).await.unwrap();
    assert_eq!(buf, data[..block]);
    let at_error = okazaki_bgzf::VirtualPosition::new(first as u64, 0).unwrap();
    for _ in 0..3 {
        let err = reader.read(&mut buf).await.unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert_eq!(reader.virtual_position(), at_error);
    }
}

#[tokio::test(flavor = "current_thread")]
async fn rejects_unsupported_flags_and_trailing_xlen_bytes() {
    let mut block = Vec::new();
    encode_block(CompressionLevel::FAST, b"hello", &mut block).unwrap();

    for bad_flg in [0x06u8, 0x0c, 0x14, 0x24, 0x84] {
        let mut bad = block.clone();
        bad[3] = bad_flg;
        bad.extend_from_slice(&EOF_BLOCK);
        let err = read_all(bad.as_slice()).await.unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }

    for stray in 1usize..=3 {
        let mut bad = block[..10].to_vec();
        bad.extend_from_slice(&((6 + stray) as u16).to_le_bytes());
        bad.extend_from_slice(b"BC\x02\x00");
        bad.extend_from_slice(&((block.len() + stray - 1) as u16).to_le_bytes());
        bad.extend(std::iter::repeat_n(0u8, stray));
        bad.extend_from_slice(&block[18..]);
        bad.extend_from_slice(&EOF_BLOCK);
        let err = read_all(bad.as_slice()).await.unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }
}

#[tokio::test(flavor = "current_thread")]
async fn seek_out_of_bounds_latches_error_and_preserves_position() {
    let mut stream = Vec::new();
    okazaki_bgzf::encode_blocks(CompressionLevel::FAST, b"first", &mut stream).unwrap();
    okazaki_bgzf::encode_blocks(CompressionLevel::FAST, b"second", &mut stream).unwrap();
    stream.extend_from_slice(&EOF_BLOCK);

    let mut reader = AsyncReader::new(io::Cursor::new(stream));
    let err = reader
        .seek_to_virtual_position(okazaki_bgzf::VirtualPosition::new(0, 100).unwrap())
        .await
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    assert_eq!(
        reader.virtual_position(),
        okazaki_bgzf::VirtualPosition::new(0, 0).unwrap()
    );

    let mut buf = [0u8; 16];
    let err = reader.read(&mut buf).await.unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);

    reader
        .seek_to_virtual_position(okazaki_bgzf::VirtualPosition::new(0, 0).unwrap())
        .await
        .unwrap();
    let mut out = Vec::new();
    reader.read_to_end(&mut out).await.unwrap();
    assert_eq!(out, b"firstsecond");
}
