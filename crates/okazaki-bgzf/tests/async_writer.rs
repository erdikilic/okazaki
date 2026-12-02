//! Asynchronous BGZF writer checked against the blocking writer and reader.
#![cfg(feature = "async")]

use std::io::{Read, Write};

use okazaki_bgzf::r#async::Writer;
use okazaki_bgzf::{CompressionLevel, EOF_BLOCK, Reader, Writer as BlockingWriter};
use tokio::io::AsyncWriteExt;

fn payload(len: usize) -> Vec<u8> {
    let mut x = 0x2545_f491_4f6c_dd1du64;
    (0..len)
        .map(|i| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            if i % 97 < 60 {
                b"ACGT"[(x & 3) as usize]
            } else {
                x as u8
            }
        })
        .collect()
}

fn decompress(bytes: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    Reader::new(bytes).read_to_end(&mut out).unwrap();
    out
}

#[tokio::test(flavor = "current_thread")]
async fn output_matches_blocking_writer() {
    let data = payload(1 << 20);
    for level in [CompressionLevel::FAST, CompressionLevel::DEFAULT] {
        let mut blocking = BlockingWriter::with_level(Vec::new(), level);
        blocking.write_all(&data).unwrap();
        let expected = blocking.finish().unwrap();

        let mut writer = Writer::with_level(Vec::new(), level);
        for piece in data.chunks(7_919) {
            writer.write_all(piece).await.unwrap();
        }
        let out = writer.finish().await.unwrap();
        assert_eq!(out, expected);
    }
}

#[tokio::test(flavor = "current_thread")]
async fn flush_and_shutdown_produce_a_valid_stream() {
    let data = payload(300_000);
    let mut writer = Writer::new(Vec::new());
    for (i, piece) in data.chunks(50_000).enumerate() {
        writer.write_all(piece).await.unwrap();
        if i % 2 == 0 {
            writer.flush().await.unwrap();
        }
    }
    writer.shutdown().await.unwrap();
    // A second shutdown writes nothing more.
    writer.shutdown().await.unwrap();
    let out = writer.into_inner();
    assert!(out.ends_with(&EOF_BLOCK));
    assert_eq!(
        out.windows(EOF_BLOCK.len())
            .filter(|w| *w == EOF_BLOCK)
            .count(),
        1
    );
    assert_eq!(decompress(&out), data);
}

#[tokio::test(flavor = "current_thread")]
async fn empty_stream_is_just_the_eof_marker() {
    let out = Writer::new(Vec::new()).finish().await.unwrap();
    assert_eq!(out, EOF_BLOCK);
}

/// A sink that accepts at most a few bytes per call exercises partial writes of pending blocks.
#[tokio::test(flavor = "current_thread")]
async fn partial_writes_of_the_inner_writer_are_resumed() {
    struct Trickle(Vec<u8>);
    impl tokio::io::AsyncWrite for Trickle {
        fn poll_write(
            mut self: std::pin::Pin<&mut Self>,
            _cx: &mut std::task::Context<'_>,
            buf: &[u8],
        ) -> std::task::Poll<std::io::Result<usize>> {
            let n = buf.len().min(13);
            self.0.extend_from_slice(&buf[..n]);
            std::task::Poll::Ready(Ok(n))
        }

        fn poll_flush(
            self: std::pin::Pin<&mut Self>,
            _cx: &mut std::task::Context<'_>,
        ) -> std::task::Poll<std::io::Result<()>> {
            std::task::Poll::Ready(Ok(()))
        }

        fn poll_shutdown(
            self: std::pin::Pin<&mut Self>,
            _cx: &mut std::task::Context<'_>,
        ) -> std::task::Poll<std::io::Result<()>> {
            std::task::Poll::Ready(Ok(()))
        }
    }
    let data = payload(200_000);
    let mut writer = Writer::new(Trickle(Vec::new()));
    writer.write_all(&data).await.unwrap();
    let out = writer.finish().await.unwrap().0;
    assert_eq!(decompress(&out), data);
}
