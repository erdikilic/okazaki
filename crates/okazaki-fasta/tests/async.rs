//! Asynchronous FASTA reader and writer checked against the blocking ones.
#![cfg(feature = "async")]

use std::io::{Cursor, Write};

use okazaki_bgzf::{CompressionLevel, Writer as BgzfWriter};
use okazaki_fasta::r#async::{
    Reader as AsyncReader, Writer as AsyncWriter, WriterBuilder as AsyncWriterBuilder,
};
use okazaki_fasta::{Reader, Record, RecordRef, WriterBuilder};

fn text() -> Vec<u8> {
    let mut out = Vec::new();
    for i in 0..2_000usize {
        let seq: Vec<u8> = (0..(i * 37) % 900).map(|k| b"ACGTN"[(k + i) % 5]).collect();
        let eol: &[u8] = if i % 5 == 0 { b"\r\n" } else { b"\n" };
        out.extend_from_slice(format!(">seq{i} d").as_bytes());
        out.extend_from_slice(eol);
        for line in seq.chunks(1 + i % 70) {
            out.extend_from_slice(line);
            out.extend_from_slice(eol);
        }
        if i % 9 == 0 {
            out.extend_from_slice(eol);
        }
    }
    out
}

fn blocking(text: &[u8]) -> Vec<Record> {
    let mut reader = Reader::new(Cursor::new(text));
    let mut out = Vec::new();
    let mut rec = Record::default();
    while reader.read_record(&mut rec).unwrap() {
        out.push(rec.clone());
    }
    out
}

async fn read_async<R: tokio::io::AsyncBufRead + Unpin>(mut reader: AsyncReader<R>) -> Vec<Record> {
    let mut out = Vec::new();
    let mut rec = Record::default();
    while reader.read_record(&mut rec).await.unwrap() {
        out.push(rec.clone());
    }
    out
}

#[tokio::test(flavor = "current_thread")]
async fn reader_matches_blocking_reader_for_plain_bgzf_and_gzip() {
    let text = text();
    let expected = blocking(&text);
    assert_eq!(
        read_async(AsyncReader::new(text.as_slice())).await,
        expected
    );

    let mut bgzf = BgzfWriter::with_level(Vec::new(), CompressionLevel::FAST);
    bgzf.write_all(&text).unwrap();
    let bgzf = bgzf.finish().unwrap();
    let mut gz = Vec::new();
    for part in [&text[..text.len() / 3], &text[text.len() / 3..]] {
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        e.write_all(part).unwrap();
        gz.extend_from_slice(&e.finish().unwrap());
    }
    for input in [text.clone(), bgzf, gz] {
        let reader = AsyncReader::from_compressed(Cursor::new(input))
            .await
            .unwrap();
        assert_eq!(read_async(reader).await, expected);
    }
}

#[tokio::test(flavor = "current_thread")]
async fn writer_matches_blocking_writer() {
    let records = blocking(&text());
    for width in [None, Some(1), Some(60)] {
        let mut sync = WriterBuilder::new()
            .set_line_width(width)
            .build_from_writer(Vec::new());
        let mut writer = AsyncWriterBuilder::new()
            .set_line_width(width)
            .build_from_writer(Vec::new());
        for r in &records {
            sync.write_record(r.as_ref()).unwrap();
            writer.write_record(r.as_ref()).await.unwrap();
        }
        assert_eq!(
            writer.finish().await.unwrap(),
            sync.into_inner(),
            "{width:?}"
        );
    }
    let mut writer = AsyncWriter::new(Vec::new());
    writer
        .write_record(RecordRef::new(b"empty", b""))
        .await
        .unwrap();
    assert_eq!(writer.finish().await.unwrap(), b">empty\n");
}

#[tokio::test(flavor = "current_thread")]
async fn cancelled_and_partial_writes_do_not_duplicate_bytes() {
    use std::future::Future;
    use std::io;
    use std::pin::Pin;
    use std::task::{Context, Poll, Waker};

    use tokio::io::AsyncWrite;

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

    let records = blocking(&text());
    let mut sync = WriterBuilder::new().build_from_writer(Vec::new());
    for r in &records {
        sync.write_record(r.as_ref()).unwrap();
    }
    let expected = sync.into_inner();
    assert!(expected.len() > 64 * 1024);

    let mut writer = AsyncWriter::new(FlakyWriter {
        out: Vec::new(),
        chunk: 4096,
        calls: 0,
    });
    let mut cancelled = false;
    let mut errored = false;
    let waker = Waker::noop();
    let mut cx = Context::from_waker(waker);

    for r in &records {
        let mut fut = Box::pin(writer.write_record(r.as_ref()));
        match fut.as_mut().poll(&mut cx) {
            Poll::Ready(Ok(())) => {},
            Poll::Ready(Err(e)) => {
                assert_eq!(e.kind(), io::ErrorKind::WouldBlock);
                errored = true;
            },
            Poll::Pending => {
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

#[tokio::test(flavor = "current_thread")]
async fn detects_bgzf_with_extra_subfield_beyond_18_bytes() {
    let fasta = b">chr1\nACGTACGT\n";
    let mut bgzf = BgzfWriter::with_level(Vec::new(), CompressionLevel::FAST);
    bgzf.write_all(fasta).unwrap();
    let base = bgzf.finish().unwrap();

    let first_block_len = base.len() - okazaki_bgzf::EOF_BLOCK.len();
    let new_xlen = 18u16; // 12 (custom) + 6 (BC)
    let new_bsize = (first_block_len + 12 - 1) as u16;

    let mut extended = Vec::new();
    extended.extend_from_slice(&base[..10]);
    extended.extend_from_slice(&new_xlen.to_le_bytes());
    extended.extend_from_slice(b"XX");
    extended.extend_from_slice(&8u16.to_le_bytes());
    extended.extend_from_slice(&[0u8; 8]);
    extended.extend_from_slice(b"BC");
    extended.extend_from_slice(&2u16.to_le_bytes());
    extended.extend_from_slice(&new_bsize.to_le_bytes());
    extended.extend_from_slice(&base[18..]);

    let reader = AsyncReader::from_compressed(Cursor::new(extended))
        .await
        .unwrap();
    assert_eq!(read_async(reader).await, blocking(fasta));
}

#[tokio::test(flavor = "current_thread")]
async fn async_reader_builder_enforces_missing_bgzf_eof_block() {
    use okazaki_fasta::r#async::ReaderBuilder as AsyncReaderBuilder;

    let fasta = b">chr1\nACGTACGT\n";
    let mut bgzf = BgzfWriter::with_level(Vec::new(), CompressionLevel::FAST);
    bgzf.write_all(fasta).unwrap();
    let full = bgzf.finish().unwrap();
    let truncated = full[..full.len() - okazaki_bgzf::EOF_BLOCK.len()].to_vec();

    let mut lenient = AsyncReaderBuilder::new()
        .build_from_reader(Cursor::new(truncated.clone()))
        .await
        .unwrap();
    let status = lenient.eof_block_status();
    let mut rec = Record::default();
    assert!(lenient.read_record(&mut rec).await.unwrap());
    assert!(!lenient.read_record(&mut rec).await.unwrap());
    assert!(lenient.eof_block_missing());
    assert!(status.eof_block_missing());

    let mut strict = AsyncReaderBuilder::new()
        .set_require_eof_block(true)
        .build_from_reader(Cursor::new(truncated))
        .await
        .unwrap();
    let mut rec = Record::default();
    let err = loop {
        match strict.read_record(&mut rec).await {
            Ok(true) => {},
            Ok(false) => panic!("expected UnexpectedEof"),
            Err(e) => break e,
        }
    };
    assert_eq!(err.kind(), std::io::ErrorKind::UnexpectedEof);
}
