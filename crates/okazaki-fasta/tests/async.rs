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
