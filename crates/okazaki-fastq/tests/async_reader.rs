//! Tests of the asynchronous FASTQ reader against the blocking reader, for plain, BGZF, gzip
//! and Zstandard input.
#![cfg(feature = "async")]

use std::io::{self, Cursor, Write};
use std::path::PathBuf;

use flate2::write::GzEncoder;
use okazaki_fastq::r#async::Reader as AsyncReader;
use okazaki_fastq::{Compression, Reader, Record, RecordBatch};

type Rec = (Vec<u8>, Vec<u8>, Vec<u8>);

/// Deterministic FASTQ text with `n` records.
fn fastq(n: usize) -> Vec<u8> {
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let mut text = Vec::new();
    for i in 0..n {
        let len = 1 + (next() % 300) as usize;
        let seq: Vec<u8> = (0..len).map(|_| b"ACGTN"[(next() % 5) as usize]).collect();
        let qual: Vec<u8> = (0..len).map(|_| b'!' + (next() % 42) as u8).collect();
        text.extend_from_slice(format!("@read{i:07} desc\n").as_bytes());
        text.extend_from_slice(&seq);
        text.extend_from_slice(b"\n+\n");
        text.extend_from_slice(&qual);
        text.push(b'\n');
    }
    text
}

fn read_sync(text: &[u8]) -> (Vec<Rec>, Option<io::ErrorKind>) {
    let mut reader = Reader::new(Cursor::new(text));
    let mut rec = Record::default();
    let mut out = Vec::new();
    loop {
        match reader.read_record(&mut rec) {
            Ok(true) => out.push((
                rec.head.clone(),
                rec.sequence.clone(),
                rec.quality_scores.clone(),
            )),
            Ok(false) => return (out, None),
            Err(e) => return (out, Some(e.kind())),
        }
    }
}

async fn read_async<R>(mut reader: AsyncReader<R>) -> (Vec<Rec>, Option<io::ErrorKind>)
where
    R: tokio::io::AsyncRead + Unpin,
{
    let mut rec = Record::default();
    let mut out = Vec::new();
    loop {
        match reader.read_record(&mut rec).await {
            Ok(true) => out.push((
                rec.head.clone(),
                rec.sequence.clone(),
                rec.quality_scores.clone(),
            )),
            Ok(false) => return (out, None),
            Err(e) => {
                let again = reader.read_record(&mut rec).await.unwrap_err();
                assert_eq!(again.kind(), e.kind(), "errors are repeated");
                return (out, Some(e.kind()));
            },
        }
    }
}

fn gzip_members(text: &[u8], members: usize) -> Vec<u8> {
    let mut out = Vec::new();
    for part in text.chunks(text.len().div_ceil(members).max(1)) {
        let mut enc = GzEncoder::new(Vec::new(), flate2::Compression::default());
        enc.write_all(part).unwrap();
        out.extend_from_slice(&enc.finish().unwrap());
    }
    out
}

/// Two concatenated Zstandard frames holding `text`, when the `zstd` feature is enabled.
#[cfg(feature = "zstd")]
fn zstd_frames(text: &[u8]) -> Option<Vec<u8>> {
    let mut frames = zstd::encode_all(&text[..text.len() / 2], 3).unwrap();
    frames.extend_from_slice(&zstd::encode_all(&text[text.len() / 2..], 3).unwrap());
    Some(frames)
}

#[cfg(not(feature = "zstd"))]
fn zstd_frames(_text: &[u8]) -> Option<Vec<u8>> {
    None
}

fn bgzf(text: &[u8]) -> Vec<u8> {
    let mut writer = okazaki_bgzf::Writer::new(Vec::new());
    writer.write_all(text).unwrap();
    writer.finish().unwrap()
}

#[tokio::test(flavor = "current_thread")]
async fn plain_input_matches_blocking_reader() {
    let text = fastq(3_000);
    let expected = read_sync(&text);
    assert_eq!(expected.0.len(), 3_000);
    let got = read_async(AsyncReader::with_capacity(text.as_slice(), 0)).await;
    assert_eq!(got, expected);
}

#[tokio::test(flavor = "current_thread")]
async fn compressed_input_is_detected_and_decoded() {
    let text = fastq(2_000);
    let expected = read_sync(&text);
    let mut cases = vec![
        (Compression::Plain, text.clone()),
        (Compression::Bgzf, bgzf(&text)),
        (Compression::Gzip, gzip_members(&text, 1)),
        (Compression::Gzip, gzip_members(&text, 3)),
    ];
    cases.extend(zstd_frames(&text).map(|frames| (Compression::Zstd, frames)));
    for (compression, data) in cases {
        assert_eq!(okazaki_fastq::detect_compression(&data), compression);
        let reader = AsyncReader::from_compressed(Cursor::new(data))
            .await
            .unwrap();
        assert_eq!(read_async(reader).await, expected, "{compression:?}");
    }
}

#[tokio::test(flavor = "current_thread")]
async fn zstd_needs_feature() {
    let frame = [0x28, 0xb5, 0x2f, 0xfd, 0, 0, 0, 0];
    let res = AsyncReader::from_compressed(Cursor::new(frame.to_vec())).await;
    if cfg!(feature = "zstd") {
        assert!(res.is_ok());
    } else {
        assert_eq!(res.err().unwrap().kind(), io::ErrorKind::Unsupported);
    }
}

#[tokio::test(flavor = "current_thread")]
async fn opens_files() {
    let dir = std::env::temp_dir().join(format!("okazaki-fastq-async-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let text = fastq(500);
    let expected = read_sync(&text);
    let files: [(PathBuf, Vec<u8>); 3] = [
        (dir.join("a.fastq"), text.clone()),
        (dir.join("a.fastq.gz"), gzip_members(&text, 2)),
        (dir.join("a.fastq.bgz"), bgzf(&text)),
    ];
    for (path, data) in &files {
        std::fs::write(path, data).unwrap();
        let reader = AsyncReader::from_path(path).await.unwrap();
        assert_eq!(read_async(reader).await, expected, "{}", path.display());
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

#[tokio::test(flavor = "current_thread")]
async fn batches_match_records() {
    let text = fastq(5_000);
    let expected = read_sync(&text).0;
    let mut reader = AsyncReader::with_capacity(text.as_slice(), 0);
    let mut batch = RecordBatch::default();
    let mut got = Vec::new();
    while reader.read_batch(&mut batch).await.unwrap() > 0 {
        got.extend(batch.iter().map(|r| {
            (
                r.head().to_vec(),
                r.sequence().to_vec(),
                r.quality_scores().to_vec(),
            )
        }));
    }
    assert_eq!(got, expected);
}

#[tokio::test(flavor = "current_thread")]
async fn malformed_input_reports_the_same_error_after_the_same_records() {
    let text = fastq(50);
    let cases: Vec<Vec<u8>> = vec![
        [&text[..], b"@bad\nACGT\n+\nII\n"].concat(),
        [&text[..], b"bad\nACGT\n+\nIIII\n"].concat(),
        [&text[..], b"@trunc\nACGT\n"].concat(),
        text[..text.len() - 3].to_vec(),
    ];
    for case in cases {
        let expected = read_sync(&case);
        assert!(expected.1.is_some());
        let got = read_async(AsyncReader::new(case.as_slice())).await;
        assert_eq!(got, expected);
    }

    let mut corrupt = gzip_members(&text, 1);
    let mid = corrupt.len() / 2;
    corrupt[mid] ^= 0x55;
    let reader = AsyncReader::from_compressed(Cursor::new(corrupt))
        .await
        .unwrap();
    assert!(read_async(reader).await.1.is_some());
}
