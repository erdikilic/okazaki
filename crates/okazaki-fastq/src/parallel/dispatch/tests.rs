//! The batches a [`Splitter`] cuts from a real BGZF batch reader are identical with and without
//! the marks of the inflate threads, including errors, for both read engines.

use std::io::{self, Cursor, Read};
use std::path::PathBuf;
use std::sync::Arc;

use okazaki_bgzf::{CompressionLevel, EOF_BLOCK, ReaderBuilder, encode_block};

use super::{BatchBacking, QualityLines, Splitter, ZeroCopyBatch, batch_scanner};
use crate::{Compression, Reader, Record, WriterBuilder};

/// A record as `(head, sequence, quality)`.
type Fields = (Vec<u8>, Vec<u8>, Vec<u8>);

/// Batches of records, the error that ended reading, and the number of records taken from
/// marks.
type Outcome = (Vec<Vec<Fields>>, Option<String>, usize);

/// How the compressed bytes are read.
#[derive(Clone, Copy, Debug)]
enum Engine {
    Streaming,
    /// Positioned reads, with a fixed compressed range size if set.
    Positioned(Option<u64>),
}

fn pool(threads: usize) -> Arc<rayon::ThreadPool> {
    Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap(),
    )
}

/// A temporary file holding `bytes`, removed on drop.
struct TempFile(PathBuf);

impl TempFile {
    fn new(bytes: &[u8]) -> Self {
        use std::sync::atomic::{AtomicUsize, Ordering};
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let n = NEXT.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "okazaki_fq_split_{}_{n}.fq.bgz",
            std::process::id()
        ));
        std::fs::write(&path, bytes).unwrap();
        Self(path)
    }
}

impl Drop for TempFile {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

fn fields(batch: &ZeroCopyBatch) -> Vec<Fields> {
    let recs: Vec<Fields> = batch
        .iter()
        .map(|r| {
            (
                r.head().to_vec(),
                r.sequence().to_vec(),
                r.quality_scores().to_vec(),
            )
        })
        .collect();
    assert_eq!(recs.len(), batch.len());
    recs
}

fn split_all<R: Read + Send + 'static>(
    input: R,
    engine: Engine,
    threads: usize,
    blocks_per_batch: usize,
    marks: bool,
) -> Outcome {
    let mut builder = ReaderBuilder::new()
        .set_rayon_pool(pool(threads))
        .set_blocks_per_batch(blocks_per_batch)
        .set_positioned_reads(matches!(engine, Engine::Positioned(_)));
    if let Engine::Positioned(Some(bytes)) = engine {
        builder = builder.set_range_bytes(bytes);
    }
    if marks {
        builder = builder.set_batch_scanner(batch_scanner(QualityLines::Scan));
    }
    let mut reader = builder.build_batch_reader(input).unwrap();
    let mut splitter = Splitter::new(marks, QualityLines::Scan);

    let mut batches = Vec::new();
    let mut chained = 0;
    let mut push = |b: ZeroCopyBatch| {
        chained += b.backing.as_ref().map_or(0, BatchBacking::chain_len);
        batches.push(fields(&b));
    };
    let err = |e: io::Error| Some(format!("{:?}: {e}", e.kind()));
    loop {
        match reader.next_owned_batch() {
            Ok(Some(batch)) => {
                let backing = BatchBacking::Bgzf { batch, chain: 0..0 };
                match splitter.split(backing) {
                    Ok(Some(b)) => push(b),
                    Ok(None) => {},
                    Err(e) => return (batches, err(e), chained),
                }
            },
            Ok(None) => break,
            Err(e) => return (batches, err(e), chained),
        }
    }
    match splitter.finish() {
        Ok(Some(b)) => push(b),
        Ok(None) => {},
        Err(e) => return (batches, err(e), chained),
    }
    (batches, None, chained)
}

/// Records and error of the sequential reader.
fn sequential(text: &[u8]) -> (Vec<Fields>, Option<String>) {
    let mut reader = Reader::new(Cursor::new(text.to_vec()));
    let mut rec = Record::default();
    let mut out = Vec::new();
    loop {
        match reader.read_record(&mut rec) {
            Ok(true) => out.push((
                rec.as_ref().head().to_vec(),
                rec.as_ref().sequence().to_vec(),
                rec.as_ref().quality_scores().to_vec(),
            )),
            Ok(false) => return (out, None),
            Err(e) => return (out, Some(format!("{:?}: {e}", e.kind()))),
        }
    }
}

/// Asserts that every engine, pool size and batch size cuts the same batches with and without
/// marks, and that they hold the records of the sequential reader and end with its error;
/// returns the outcome with marks of the streaming engine on a pool of 1 at 1 block per batch.
fn check_bgzf(bgzf: &[u8], text: &[u8]) -> Outcome {
    let file = TempFile::new(bgzf);
    let mut first = None;
    for engine in [
        Engine::Streaming,
        Engine::Positioned(None),
        Engine::Positioned(Some(300)),
    ] {
        for threads in [1, 2] {
            for bpb in [1, 2] {
                let run = |marks| match engine {
                    Engine::Streaming => {
                        split_all(Cursor::new(bgzf.to_vec()), engine, threads, bpb, marks)
                    },
                    Engine::Positioned(_) => split_all(
                        std::fs::File::open(&file.0).unwrap(),
                        engine,
                        threads,
                        bpb,
                        marks,
                    ),
                };
                let off = run(false);
                assert_eq!(off.2, 0);
                let on = run(true);
                let ctx = format!("{engine:?}, {threads} threads, {bpb} blocks per batch");
                assert_eq!(on.0, off.0, "{ctx}");
                assert_eq!(on.1, off.1, "{ctx}");
                let (seq_records, seq_err) = sequential(text);
                let got: Vec<Fields> = on.0.iter().flatten().cloned().collect();
                if on.1.is_none() {
                    assert_eq!(got, seq_records, "{ctx}");
                    assert_eq!(seq_err, None, "{ctx}");
                } else {
                    assert_eq!(on.1, seq_err, "{ctx}");
                    assert!(got.len() <= seq_records.len(), "{ctx}");
                    assert_eq!(got, seq_records[..got.len()], "{ctx}");
                }
                if first.is_none() {
                    first = Some(on);
                }
            }
        }
    }
    first.unwrap()
}

/// BGZF with blocks of the given text lengths, cycling through them, and the EOF block.
fn bgzf_with_blocks(text: &[u8], lens: &[usize]) -> Vec<u8> {
    let mut out = Vec::new();
    let mut pos = 0;
    let mut i = 0;
    while pos < text.len() {
        let len = lens[i % lens.len()].clamp(1, 65_280).min(text.len() - pos);
        encode_block(CompressionLevel::FAST, &text[pos..pos + len], &mut out).unwrap();
        pos += len;
        i += 1;
    }
    out.extend_from_slice(&EOF_BLOCK);
    out
}

/// Offsets of the records of `short_reads` text.
fn starts_of(text: &[u8]) -> Vec<usize> {
    memchr::memchr_iter(b'@', text)
        .filter(|&p| (p == 0 || text[p - 1] == b'\n') && text[p + 1] == b'r')
        .collect()
}

/// Uneven block lengths, so records straddle blocks at every line position.
const UNEVEN: [usize; 7] = [977, 61, 4093, 1, 12_289, 389, 30_011];

fn short_reads(n: usize, nl: &str) -> Vec<u8> {
    let mut out = Vec::new();
    for i in 0..n {
        let len = 30 + (i * 7919) % 120;
        let seq: String = (0..len)
            .map(|j| ['A', 'C', 'G', 'T'][(i + j * j) % 4])
            .collect();
        let qual: String = (0..len)
            .map(|j| char::from(b"@+I#F5"[(i * 3 + j) % 6]))
            .collect();
        let plus = if i % 3 == 0 {
            format!("+r{i}")
        } else {
            "+".into()
        };
        out.extend_from_slice(format!("@r{i} x{nl}{seq}{nl}{plus}{nl}{qual}{nl}").as_bytes());
    }
    out
}

#[test]
fn okazaki_written_bgzf_reads_the_same_with_marks() {
    let text = short_reads(4000, "\n");
    let mut writer = WriterBuilder::new()
        .set_compression(Compression::Bgzf)
        .build_from_writer(Vec::new())
        .unwrap();
    let (records, _) = sequential(&text);
    for (head, seq, qual) in &records {
        writer.write_record_ascii(head, seq, qual).unwrap();
    }
    let bgzf = writer.finish().unwrap();
    let (batches, err, chained) = check_bgzf(&bgzf, &text);
    assert_eq!(err, None);
    assert!(batches.len() > 1);
    // Most records come from the marks.
    assert!(chained > records.len() / 2, "{chained}");
}

#[test]
fn block_aligned_and_uneven_blocks_read_the_same_with_marks() {
    let text = short_reads(3000, "\n");
    let (records, _) = sequential(&text);
    // Blocks ending at record boundaries, 100 records each.
    let mut aligned = Vec::new();
    let mut block_start = 0;
    for (i, nl) in memchr::memchr_iter(b'\n', &text).enumerate() {
        if (i + 1) % 400 == 0 || nl + 1 == text.len() {
            encode_block(
                CompressionLevel::FAST,
                &text[block_start..=nl],
                &mut aligned,
            )
            .unwrap();
            block_start = nl + 1;
        }
    }
    aligned.extend_from_slice(&EOF_BLOCK);
    let (batches, err, chained) = check_bgzf(&aligned, &text);
    assert_eq!(err, None);
    assert_eq!(batches.iter().map(Vec::len).sum::<usize>(), records.len());
    assert!(chained > records.len() / 2, "{chained}");

    let (_, err, _) = check_bgzf(&bgzf_with_blocks(&text, &UNEVEN), &text);
    assert_eq!(err, None);
    // Tiny blocks: almost every record straddles batches.
    let head = &text[..starts_of(&text)[150]];
    let (_, err, _) = check_bgzf(&bgzf_with_blocks(head, &[37, 5, 101]), head);
    assert_eq!(err, None);
}

#[test]
fn crlf_records_read_the_same_with_marks() {
    let text = short_reads(2000, "\r\n");
    let (_, err, chained) = check_bgzf(&bgzf_with_blocks(&text, &UNEVEN), &text);
    assert_eq!(err, None);
    assert!(chained > 0);
}

#[test]
fn records_larger_than_a_batch_read_the_same_with_marks() {
    let mut text = short_reads(50, "\n");
    for (i, len) in [70_000usize, 200_000, 64 * 1024, 150_001]
        .into_iter()
        .enumerate()
    {
        let seq: Vec<u8> = (0..len).map(|j| b"ACGT"[j % 4]).collect();
        text.extend_from_slice(format!("@long{i}\n").as_bytes());
        text.extend_from_slice(&seq);
        text.extend_from_slice(b"\n+\n");
        text.extend((0..len).map(|j| if j % 50 == 0 { b'@' } else { b'I' }));
        text.push(b'\n');
        text.extend(short_reads(20, "\n"));
    }
    let (_, err, _) = check_bgzf(&bgzf_with_blocks(&text, &[65_280, 9_999]), &text);
    assert_eq!(err, None);
}

#[test]
fn blank_lines_read_the_same_with_marks() {
    let base = short_reads(1500, "\n");
    // Blank tail, also spanning several blocks.
    for tail in [&b"\n"[..], b"\r\n\n", &[b'\n'; 3000]] {
        let mut text = base.clone();
        text.extend_from_slice(tail);
        let (_, err, _) = check_bgzf(&bgzf_with_blocks(&text, &[1000, 7, 333]), &text);
        assert_eq!(err, None);
    }
    // A blank line followed by more records, at a block boundary and inside a block.
    for at in [400, 1000] {
        let mut text = short_reads(at, "\n");
        let blank_at = text.len();
        text.push(b'\n');
        text.extend(short_reads(800, "\n"));
        for lens in [[blank_at, 1000], [blank_at + 1, 999], [blank_at - 3, 4096]] {
            let (_, err, _) = check_bgzf(&bgzf_with_blocks(&text, &lens), &text);
            assert!(err.unwrap().contains("blank line"));
        }
    }
}

#[test]
fn invalid_records_fail_the_same_with_marks() {
    let text = short_reads(2000, "\n");
    let starts = starts_of(&text);
    // Corruptions: a header without `@`, a separator without `+`, a quality line too short.
    let corrupt = |text: &mut Vec<u8>, record: usize, kind: usize| {
        let s = starts[record];
        let lines: Vec<usize> = memchr::memchr_iter(b'\n', &text[s..])
            .take(4)
            .map(|p| s + p)
            .collect();
        match kind {
            0 => text[s] = b'X',
            1 => text[lines[1] + 1] = b'-',
            _ => {
                text.remove(lines[3] - 1);
            },
        }
    };
    for record in [0, 1, 37, 500, 1999] {
        for kind in 0..3 {
            let mut bad = text.clone();
            corrupt(&mut bad, record, kind);
            let s = starts[record];
            // Blocks starting at the record (batch start), just before it (seam), and around it
            // (middle of a batch).
            for lens in [
                vec![s.max(1), 50_000],
                vec![s.saturating_sub(5).max(1), 3000],
                vec![4093],
            ] {
                let (_, err, _) = check_bgzf(&bgzf_with_blocks(&bad, &lens), &bad);
                let err = err.expect("invalid record");
                assert!(err.contains(&format!("record {}", record + 1)), "{err}");
            }
        }
    }
}

#[test]
fn truncated_final_record_fails_the_same_with_marks() {
    let text = short_reads(1200, "\n");
    let last = *starts_of(&text).last().unwrap();
    // Cuts inside the header, the sequence and the separator line of the final record.
    for cut in [last + 1, last + 6, last + 20, text.len() - 60] {
        let bad = &text[..cut];
        let (_, err, _) = check_bgzf(&bgzf_with_blocks(bad, &UNEVEN), bad);
        assert!(err.unwrap().starts_with("UnexpectedEof"));
    }
    // A cut inside the quality line leaves it shorter than the sequence.
    let bad = &text[..text.len() - 3];
    let (_, err, _) = check_bgzf(&bgzf_with_blocks(bad, &UNEVEN), bad);
    assert!(err.unwrap().contains("differs from quality length"));
    // A final quality line without its newline is a complete record.
    let ok = &text[..text.len() - 1];
    let (_, err, _) = check_bgzf(&bgzf_with_blocks(ok, &UNEVEN), ok);
    assert_eq!(err, None);
}

#[test]
fn splitter_rejects_oversized_carried_records() {
    use crate::{ParseError, ParseErrorKind};

    // Accumulation across buffers exceeds the record size limit.
    let mut s = Splitter::with_max_record_bytes(false, QualityLines::Scan, 40);
    assert!(
        s.split(BatchBacking::BorrowedCopy(
            b"@r1\nAAAAAAAAAAAAAAAAAAAA".to_vec()
        ))
        .unwrap()
        .is_none()
    );
    let err = s
        .split(BatchBacking::BorrowedCopy(
            b"AAAAAAAAAAAAAAAAAAAAAAAAA".to_vec(),
        ))
        .unwrap_err();
    let pe = ParseError::from_io_error(&err).expect("ParseError payload");
    assert_eq!(pe.kind(), ParseErrorKind::RecordTooLarge);
    assert_eq!(pe.record(), Some(1));

    // Seam record completes past the record size limit.
    let mut s = Splitter::with_max_record_bytes(false, QualityLines::Scan, 30);
    assert!(
        s.split(BatchBacking::BorrowedCopy(
            b"@r1\nAAAAAAAAAAAA\n+\n".to_vec()
        ))
        .unwrap()
        .is_none()
    );
    let err = s
        .split(BatchBacking::BorrowedCopy(
            b"IIIIIIIIIIII\n@r2\nA\n+\nI\n".to_vec(),
        ))
        .unwrap_err();
    let pe = ParseError::from_io_error(&err).expect("ParseError payload");
    assert_eq!(pe.kind(), ParseErrorKind::RecordTooLarge);

    // Carry exceeding the limit at finish.
    let mut s = Splitter::with_max_record_bytes(false, QualityLines::Scan, 30);
    s.carry = b"@r1\nAAAAAAAAAAAA\n+\nIIIIIIIIIIII".to_vec();
    let err = s.finish().unwrap_err();
    let pe = ParseError::from_io_error(&err).expect("ParseError payload");
    assert_eq!(pe.kind(), ParseErrorKind::RecordTooLarge);
}

/// With qualities taken by length, a record split across buffers is completed up to the line end
/// after its sequence-length bytes, also when they hold a line break, and with every split point.
#[test]
fn splitter_completes_seam_records_by_quality_length() {
    let text = b"@r\nACGTA\n+\nII\nII\n@s\r\nACG\r\n+\r\nI\rI\r\n@t\nG\n+t\nI\n";
    let expected: Vec<Fields> = vec![
        (b"r".to_vec(), b"ACGTA".to_vec(), b"II\nII".to_vec()),
        (b"s".to_vec(), b"ACG".to_vec(), b"I\rI".to_vec()),
        (b"t".to_vec(), b"G".to_vec(), b"I".to_vec()),
    ];
    for a in 0..=text.len() {
        for b in a..=text.len() {
            let mut s = Splitter::new(false, QualityLines::Skip);
            let mut got = Vec::new();
            for part in [&text[..a], &text[a..b], &text[b..]] {
                if let Some(batch) = s.split(BatchBacking::BorrowedCopy(part.to_vec())).unwrap() {
                    got.extend(fields(&batch));
                }
            }
            if let Some(batch) = s.finish().unwrap() {
                got.extend(fields(&batch));
            }
            assert_eq!(got, expected, "split at {a} and {b}");

            let mut s = Splitter::new(false, QualityLines::Scan);
            let failed = [&text[..a], &text[a..b], &text[b..]]
                .into_iter()
                .any(|part| s.split(BatchBacking::BorrowedCopy(part.to_vec())).is_err())
                || s.finish().is_err();
            assert!(failed, "split at {a} and {b}");
        }
    }
}

/// With qualities taken by length, a short quality in a record split across buffers is reported
/// at that record, before any later record is returned, wherever the buffers are cut.
#[test]
fn splitter_reports_short_seam_quality_at_its_record() {
    use crate::ParseError;

    let text = b"@r\nACGTA\n+\nII\n@r2\nAC\n+\nII\n";
    for a in 0..=text.len() {
        for b in a..=text.len() {
            let mut s = Splitter::new(false, QualityLines::Skip);
            let mut got = Vec::new();
            let mut err = None;
            for part in [&text[..a], &text[a..b], &text[b..]] {
                match s.split(BatchBacking::BorrowedCopy(part.to_vec())) {
                    Ok(Some(batch)) => got.extend(fields(&batch)),
                    Ok(None) => {},
                    Err(e) => {
                        err = Some(e);
                        break;
                    },
                }
            }
            let err = match err {
                Some(e) => e,
                None => s.finish().expect_err("the short quality is an error"),
            };
            assert!(got.is_empty(), "split at {a} and {b}: {got:?}");
            let pe = ParseError::from_io_error(&err).expect("ParseError payload");
            assert_eq!(pe.record(), Some(1), "split at {a} and {b}: {pe}");
        }
    }
}
