//! Asynchronous FASTQ writer round trips through the blocking and asynchronous readers.
#![cfg(feature = "async")]

use okazaki_bgzf::CompressionLevel;
use okazaki_fastq::r#async::{Reader, Writer, WriterBuilder};
use okazaki_fastq::{Compression, Record};

fn records(n: usize) -> Vec<(Vec<u8>, Vec<u8>, Vec<u8>)> {
    (0..n)
        .map(|i| {
            let len = 20 + i % 180;
            let seq: Vec<u8> = (0..len).map(|k| b"ACGTN"[(k * 3 + i) % 5]).collect();
            let qual: Vec<u8> = (0..len).map(|k| b'!' + ((k + i) % 42) as u8).collect();
            (format!("read{i} sample=s1").into_bytes(), seq, qual)
        })
        .collect()
}

async fn read_back(bytes: Vec<u8>) -> Vec<(Vec<u8>, Vec<u8>, Vec<u8>)> {
    let mut reader = Reader::from_compressed(std::io::Cursor::new(bytes))
        .await
        .unwrap();
    let mut rec = Record::default();
    let mut out = Vec::new();
    while reader.read_record(&mut rec).await.unwrap() {
        let r = rec.as_ref();
        out.push((
            r.head().to_vec(),
            r.sequence().to_vec(),
            r.quality_scores().to_vec(),
        ));
    }
    out
}

#[tokio::test(flavor = "current_thread")]
async fn every_compression_round_trips() {
    let recs = records(20_000);
    let mut kinds = vec![Compression::Plain, Compression::Bgzf, Compression::Gzip];
    if cfg!(feature = "zstd") {
        kinds.push(Compression::Zstd);
    }
    for kind in kinds {
        let mut writer = WriterBuilder::new()
            .set_compression(kind)
            .set_compression_level(CompressionLevel::FAST)
            .build_from_writer(Vec::new())
            .unwrap();
        for (h, s, q) in &recs {
            writer.write_record_ascii(h, s, q).await.unwrap();
        }
        let bytes = writer.finish().await.unwrap();
        assert_eq!(read_back(bytes).await, recs, "{kind:?}");
    }
}

#[tokio::test(flavor = "current_thread")]
async fn plain_output_matches_blocking_writer() {
    let recs = records(3_000);
    let mut blocking = okazaki_fastq::Writer::new(Vec::new());
    let mut writer = Writer::new(Vec::new());
    for (i, (h, s, q)) in recs.iter().enumerate() {
        if i % 2 == 0 {
            blocking.write_record_ascii(h, s, q).unwrap();
            writer.write_record_ascii(h, s, q).await.unwrap();
        } else {
            let phred: Vec<u8> = q.iter().map(|&c| c - b'!').collect();
            blocking.write_record_phred(h, s, &phred).unwrap();
            writer.write_record_phred(h, s, &phred).await.unwrap();
        }
    }
    assert_eq!(writer.finish().await.unwrap(), blocking.finish().unwrap());
}

#[cfg(not(feature = "zstd"))]
#[test]
fn zstd_output_needs_the_feature() {
    let err = WriterBuilder::new()
        .set_compression(Compression::Zstd)
        .set_compression_level(CompressionLevel::FAST)
        .build_from_writer(Vec::<u8>::new())
        .unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::Unsupported);
}

#[tokio::test(flavor = "current_thread")]
async fn cancelled_and_partial_writes_do_not_duplicate_bytes() {
    use std::future::Future;
    use std::io;
    use std::pin::Pin;
    use std::task::{Context, Poll, Waker};

    use tokio::io::AsyncWrite;

    /// Writer accepting at most `chunk` bytes per write, returning `Pending` once on the 3rd call
    /// and a transient error once on the 6th call.
    struct FlakyWriter {
        out: Vec<u8>,
        chunk: usize,
        calls: usize,
    }

    impl AsyncWrite for FlakyWriter {
        fn poll_write(
            mut self: Pin<&mut Self>,
            cx: &mut Context<'_>,
            buf: &[u8],
        ) -> Poll<io::Result<usize>> {
            self.calls += 1;
            if self.calls == 3 {
                cx.waker().wake_by_ref();
                return Poll::Pending;
            }
            if self.calls == 6 {
                return Poll::Ready(Err(io::Error::new(
                    io::ErrorKind::WouldBlock,
                    "transient error",
                )));
            }
            let n = buf.len().min(self.chunk);
            self.out.extend_from_slice(&buf[..n]);
            Poll::Ready(Ok(n))
        }

        fn poll_flush(self: Pin<&mut Self>, _cx: &mut Context<'_>) -> Poll<io::Result<()>> {
            Poll::Ready(Ok(()))
        }

        fn poll_shutdown(self: Pin<&mut Self>, _cx: &mut Context<'_>) -> Poll<io::Result<()>> {
            Poll::Ready(Ok(()))
        }
    }

    let recs = records(600);
    let mut expected_writer = okazaki_fastq::Writer::new(Vec::new());
    for (h, s, q) in &recs {
        expected_writer.write_record_ascii(h, s, q).unwrap();
    }
    let expected = expected_writer.finish().unwrap();
    assert!(expected.len() > 64 * 1024);

    let mut writer = Writer::new(FlakyWriter {
        out: Vec::new(),
        chunk: 4096,
        calls: 0,
    });
    let mut cancelled = false;
    let mut errored = false;
    let waker = Waker::noop();
    let mut cx = Context::from_waker(waker);

    for (h, s, q) in &recs {
        let mut fut = Box::pin(writer.write_record_ascii(h, s, q));
        match fut.as_mut().poll(&mut cx) {
            Poll::Ready(Ok(())) => {},
            Poll::Ready(Err(e)) => {
                assert_eq!(e.kind(), io::ErrorKind::WouldBlock);
                errored = true;
            },
            Poll::Pending => {
                // Cancel (drop) the in-flight write future mid-buffer drain.
                drop(fut);
                cancelled = true;
            },
        }
    }

    let inner = writer.finish().await.unwrap();
    assert!(cancelled, "expected a mid-drain cancellation");
    assert!(errored, "expected a mid-drain transient error");
    assert_eq!(inner.out, expected);
}
