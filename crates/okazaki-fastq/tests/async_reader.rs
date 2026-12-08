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

#[tokio::test(flavor = "current_thread")]
async fn duplex_stream_returns_records_immediately() {
    use tokio::io::AsyncWriteExt;

    let (mut writer, reader) = tokio::io::duplex(4096);
    let mut fq = AsyncReader::new(reader);
    let mut rec = Record::default();

    writer.write_all(b"@r1\nACGT\n+\nIIII\n").await.unwrap();
    assert!(fq.read_record(&mut rec).await.unwrap());
    assert_eq!(rec.as_ref().id(), b"r1");
    assert_eq!(rec.as_ref().sequence(), b"ACGT");

    writer.write_all(b"@r2\nTT\n+\nII\n").await.unwrap();
    assert!(fq.read_record(&mut rec).await.unwrap());
    assert_eq!(rec.as_ref().id(), b"r2");

    drop(writer);
    assert!(!fq.read_record(&mut rec).await.unwrap());
}

#[tokio::test(flavor = "current_thread")]
async fn yields_records_before_inner_io_error() {
    use std::pin::Pin;
    use std::task::{Context, Poll};

    use tokio::io::{AsyncRead, ReadBuf};

    struct ChunkThenError {
        chunks: Vec<io::Result<Vec<u8>>>,
        idx: usize,
    }

    impl AsyncRead for ChunkThenError {
        fn poll_read(
            mut self: Pin<&mut Self>,
            _cx: &mut Context<'_>,
            buf: &mut ReadBuf<'_>,
        ) -> Poll<io::Result<()>> {
            if self.idx >= self.chunks.len() {
                return Poll::Ready(Ok(()));
            }
            let idx = self.idx;
            let item = std::mem::replace(&mut self.chunks[idx], Ok(Vec::new()));
            self.idx += 1;
            match item {
                Ok(bytes) => {
                    buf.put_slice(&bytes);
                    Poll::Ready(Ok(()))
                },
                Err(e) => Poll::Ready(Err(e)),
            }
        }
    }

    let inner = ChunkThenError {
        chunks: vec![
            Ok(b"@r1\nACGT\n+\nIIII\n@r2\nGG\n+\nII\n".to_vec()),
            Err(io::Error::new(io::ErrorKind::BrokenPipe, "stream broken")),
        ],
        idx: 0,
    };
    let mut reader = AsyncReader::new(inner);
    let mut rec = Record::default();

    assert!(reader.read_record(&mut rec).await.unwrap());
    assert_eq!(rec.as_ref().id(), b"r1");
    assert!(reader.read_record(&mut rec).await.unwrap());
    assert_eq!(rec.as_ref().id(), b"r2");

    let err = reader.read_record(&mut rec).await.unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::BrokenPipe);
    let again = reader.read_record(&mut rec).await.unwrap_err();
    assert_eq!(again.kind(), io::ErrorKind::BrokenPipe);
}

#[tokio::test(flavor = "current_thread")]
async fn detects_bgzf_with_extra_subfield_beyond_18_bytes() {
    // Wrap a valid BGZF block with an extra 12-byte subfield before BC so BC sits past byte 18
    // (within the 64-byte magic probe).
    let payload = b"@r1\nACGT\n+\nIIII\n";
    let base = bgzf(payload);
    // Standard BGZF block starts with 10-byte gzip header, XLEN=6 (2 bytes), BC subfield (6 bytes),
    // then deflate payload + 8-byte trailer, followed by the 28-byte EOF block.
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
    let (recs, err) = read_async(reader).await;
    assert_eq!(err, None);
    assert_eq!(recs.len(), 1);
    assert_eq!(recs[0].0, b"r1");
    assert_eq!(recs[0].1, b"ACGT");
}

/// Delivers its input a few bytes per read, as decompressors and sockets often do.
struct Trickle {
    data: Vec<u8>,
    pos: usize,
}

impl tokio::io::AsyncRead for Trickle {
    fn poll_read(
        mut self: std::pin::Pin<&mut Self>,
        _: &mut std::task::Context<'_>,
        buf: &mut tokio::io::ReadBuf<'_>,
    ) -> std::task::Poll<io::Result<()>> {
        let n = buf.remaining().min(7).min(self.data.len() - self.pos);
        let start = self.pos;
        buf.put_slice(&self.data[start..start + n]);
        self.pos += n;
        std::task::Poll::Ready(Ok(()))
    }
}

#[test]
fn read_batch_fills_from_short_reads_like_the_sync_reader() {
    let mut text = Vec::new();
    for i in 0..200 {
        writeln!(text, "@r{i}\nACGTACGT\n+\nIIIIIIII").unwrap();
    }
    let mut sync = Reader::new(Cursor::new(text.clone()));
    let mut expected = RecordBatch::default();
    let n_sync = sync.read_batch(&mut expected).unwrap();

    let rt = tokio::runtime::Builder::new_current_thread()
        .build()
        .unwrap();
    let n_async = rt.block_on(async {
        let mut reader = AsyncReader::new(Trickle { data: text, pos: 0 });
        let mut batch = RecordBatch::default();
        reader.read_batch(&mut batch).await.unwrap()
    });
    assert_eq!(n_sync, 200);
    assert_eq!(n_async, n_sync);
}

/// Line-wrapped FASTQ with CRLF lines, empty sequences and quality lines starting with `@` or
/// `+`, then `tail`.
fn multiline_fastq(tail: &[u8]) -> Vec<u8> {
    let mut text = Vec::new();
    for i in 0..300 {
        match i % 4 {
            0 => writeln!(text, "@w{i} d\nACGT\nTGCA\nGG\n+\nIIII\n@III\n+!").unwrap(),
            1 => write!(text, "@c{i}\r\nAA\r\nCC\r\n+\r\n@#\r\nII\r\n").unwrap(),
            2 => writeln!(text, "@e{i}\n+\n").unwrap(),
            _ => writeln!(text, "@s{i}\nACGTACGT\n+\nIIIIIIII").unwrap(),
        }
    }
    text.extend_from_slice(tail);
    text
}

fn read_sync_multiline(text: &[u8]) -> (Vec<Rec>, Option<String>) {
    let mut reader = Reader::new(Cursor::new(text));
    reader.set_multiline(true);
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
            Err(e) => return (out, Some(e.to_string())),
        }
    }
}

#[test]
fn multiline_matches_the_sync_reader_on_short_reads() {
    let rt = tokio::runtime::Builder::new_current_thread()
        .build()
        .unwrap();
    for tail in [&b""[..], b"@bad\nAC\n+\nI\n@x\n", b"@cut\nACGT\n+\nII"] {
        let text = multiline_fastq(tail);
        let (expected, expected_err) = read_sync_multiline(&text);
        assert!(expected.len() >= 300);

        let (got, err) = rt.block_on(async {
            let mut reader = AsyncReader::new(Trickle {
                data: text.clone(),
                pos: 0,
            });
            reader.set_multiline(true);
            assert!(reader.multiline());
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
                    Err(e) => return (out, Some(e.to_string())),
                }
            }
        });
        assert_eq!(got, expected);
        assert_eq!(err, expected_err);

        let (batched, batch_err) = rt.block_on(async {
            let mut reader = AsyncReader::new(Trickle {
                data: text.clone(),
                pos: 0,
            });
            reader.set_multiline(true);
            let mut batch = RecordBatch::default();
            let mut out = Vec::new();
            loop {
                match reader.read_batch(&mut batch).await {
                    Ok(0) => return (out, None),
                    Ok(_) => out.extend(batch.iter().map(|r| {
                        (
                            r.head().to_vec(),
                            r.sequence().to_vec(),
                            r.quality_scores().to_vec(),
                        )
                    })),
                    Err(e) => return (out, Some(e.to_string())),
                }
            }
        });
        assert_eq!(batched, expected);
        assert_eq!(batch_err, expected_err);
    }
}

#[tokio::test(flavor = "current_thread")]
async fn set_multiline_mid_stream_continues_after_buffered_records() {
    let text = b"@r1\nACGT\n+\nIIII\n@r2\nAC\nGT\n+\nIIII\n@r3\nA\n+\n@\n";
    let mut reader = AsyncReader::new(&text[..]);
    let mut rec = Record::default();
    assert!(reader.read_record(&mut rec).await.unwrap());
    assert_eq!(rec.as_ref().id(), b"r1");
    reader.set_multiline(true);
    assert!(reader.read_record(&mut rec).await.unwrap());
    assert_eq!(
        (rec.as_ref().sequence(), rec.as_ref().quality_scores()),
        (&b"ACGT"[..], &b"IIII"[..])
    );
    assert!(reader.read_record(&mut rec).await.unwrap());
    assert_eq!(rec.as_ref().quality_scores(), b"@");
    assert!(!reader.read_record(&mut rec).await.unwrap());
}

/// BGZF input without the end-of-file marker is read and reported by default, and is an
/// `UnexpectedEof` error after the records with `set_require_eof_block(true)`.
#[tokio::test(flavor = "current_thread")]
async fn missing_bgzf_eof_block_is_reported_or_required() {
    let text = fastq(2_000);
    let full = bgzf(&text);
    let cut = full[..full.len() - okazaki_bgzf::EOF_BLOCK.len()].to_vec();
    let expected = read_sync(&text);

    let reader = AsyncReader::from_compressed(Cursor::new(cut.clone()))
        .await
        .unwrap();
    let status = reader.eof_block_status();
    assert_eq!(read_async(reader).await, expected);
    assert!(status.eof_block_missing());

    let reader = okazaki_fastq::r#async::ReaderBuilder::new()
        .set_require_eof_block(true)
        .build_from_reader(Cursor::new(cut))
        .await
        .unwrap();
    let (records, err) = read_async(reader).await;
    assert_eq!(records, expected.0);
    assert_eq!(err, Some(io::ErrorKind::UnexpectedEof));

    let reader = okazaki_fastq::r#async::ReaderBuilder::new()
        .set_require_eof_block(true)
        .build_from_reader(Cursor::new(full))
        .await
        .unwrap();
    let status = reader.eof_block_status();
    assert_eq!(read_async(reader).await, expected);
    assert!(!status.eof_block_missing());
}
