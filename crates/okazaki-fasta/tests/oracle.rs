//! FASTA reader and writer checked against the generated records and hand-built text.

use std::io::{Cursor, Write};

use flate2::write::GzEncoder;
use okazaki_bgzf::{CompressionLevel, Writer as BgzfWriter};
use okazaki_fasta::{Reader, Record, WriterBuilder, append_record};

/// Header and sequence of one record.
type Pair = (Vec<u8>, Vec<u8>);

/// Multi-record FASTA with varied line widths, CRLF endings, blank lines and empty sequences.
fn synthetic(seed: u64) -> (Vec<u8>, Vec<Pair>) {
    let mut x = seed | 1;
    let mut next = move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x
    };
    let mut text = Vec::new();
    let mut expected = Vec::new();
    for i in 0..300 {
        let head = if i % 3 == 0 {
            format!("seq{i} description with spaces").into_bytes()
        } else {
            format!("seq{i}").into_bytes()
        };
        let len = if i % 50 == 0 {
            0
        } else {
            (next() % 2000) as usize
        };
        let seq: Vec<u8> = (0..len)
            .map(|_| b"ACGTNacgtn"[(next() % 10) as usize])
            .collect();
        let width = [0usize, 1, 7, 60, 61, 80][(next() % 6) as usize];
        let eol: &[u8] = if i % 7 == 0 { b"\r\n" } else { b"\n" };
        text.push(b'>');
        text.extend_from_slice(&head);
        text.extend_from_slice(eol);
        if width == 0 {
            text.extend_from_slice(&seq);
            text.extend_from_slice(eol);
        } else {
            for line in seq.chunks(width) {
                text.extend_from_slice(line);
                text.extend_from_slice(eol);
            }
        }
        if i % 11 == 0 {
            text.extend_from_slice(eol);
        }
        expected.push((head, seq));
    }
    (text, expected)
}

fn read_all<R: std::io::BufRead>(mut reader: Reader<R>) -> Vec<Pair> {
    let mut out = Vec::new();
    let mut rec = Record::default();
    while reader.read_record(&mut rec).unwrap() {
        out.push((rec.head.clone(), rec.sequence.clone()));
    }
    out
}

#[test]
fn reader_matches_expected_records() {
    for seed in 1..=5u64 {
        let (text, expected) = synthetic(seed);
        let ours = read_all(Reader::new(Cursor::new(&text)));
        assert_eq!(ours, expected, "seed {seed}: records differ from the input");
        let lf: Vec<u8> = text.iter().copied().filter(|&b| b != b'\r').collect();
        assert_eq!(
            read_all(Reader::new(Cursor::new(&lf))),
            expected,
            "seed {seed}: LF-only"
        );
    }
}

#[test]
fn writer_round_trips_and_wraps_lines() {
    let (_, expected) = synthetic(9);
    for width in [None, Some(1), Some(60), Some(80)] {
        let mut w = WriterBuilder::new()
            .set_line_width(width)
            .build_from_writer(Vec::new());
        for (head, seq) in &expected {
            w.write_record(okazaki_fasta::RecordRef::new(head, seq))
                .unwrap();
        }
        let text = w.into_inner();
        assert_eq!(
            read_all(Reader::new(Cursor::new(&text))),
            expected,
            "width {width:?}"
        );
    }

    // 80-base lines; an empty sequence writes only the header line.
    let mut ours = Vec::new();
    let mut want = Vec::new();
    for (head, seq) in &expected {
        append_record(&mut ours, head, seq, Some(80));
        want.push(b'>');
        want.extend_from_slice(head);
        want.push(b'\n');
        for line in seq.chunks(80) {
            want.extend_from_slice(line);
            want.push(b'\n');
        }
    }
    assert_eq!(ours, want);
}

#[test]
fn from_path_reads_plain_bgzf_and_gzip() {
    let (text, expected) = synthetic(17);
    let dir = std::env::temp_dir().join(format!("okazaki-fasta-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let plain = dir.join("x.fa");
    std::fs::write(&plain, &text).unwrap();

    let bgzf = dir.join("x.fa.bgz");
    let mut w = BgzfWriter::with_level(
        std::fs::File::create(&bgzf).unwrap(),
        CompressionLevel::FAST,
    );
    w.write_all(&text).unwrap();
    w.finish().unwrap();

    // Two gzip members, as written by concatenating `.gz` files.
    let gzip = dir.join("x.fa.gz");
    let mut gz = Vec::new();
    let (a, b) = text.split_at(text.len() / 2);
    for part in [a, b] {
        let mut e = GzEncoder::new(Vec::new(), flate2::Compression::new(6));
        e.write_all(part).unwrap();
        gz.extend_from_slice(&e.finish().unwrap());
    }
    std::fs::write(&gzip, &gz).unwrap();

    for path in [&plain, &bgzf, &gzip] {
        assert_eq!(
            read_all(Reader::from_path(path).unwrap()),
            expected,
            "{}",
            path.display()
        );
        let iterated: Vec<_> = Reader::from_path(path)
            .unwrap()
            .records()
            .map(|r| {
                let r = r.unwrap();
                (r.head, r.sequence)
            })
            .collect();
        assert_eq!(iterated, expected);
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn record_without_header_is_rejected() {
    let mut reader = Reader::new(Cursor::new(&b"ACGT\n>r\nAC\n"[..]));
    let mut rec = Record::default();
    let err = reader.read_record(&mut rec).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
}

#[test]
fn record_ref_splits_id_and_description_and_counts_gc() {
    let rec = okazaki_fasta::RecordRef::new(b"chr1\tassembled molecule", b"ACGTgcN");
    assert_eq!(rec.id(), b"chr1");
    assert_eq!(rec.description(), Some(&b"assembled molecule"[..]));
    assert_eq!(rec.gc_count(), 4);
    assert_eq!(okazaki_fasta::RecordRef::new(b"r", b"").description(), None);
}

/// As htslib (which warns), BGZF without the end-of-file marker block is read and reported;
/// `set_require_eof_block(true)` makes it an error.
#[test]
fn bgzf_without_eof_block_is_read_and_reported() {
    let text = b">a\nACGT\n>b\nGGCC\n";
    let mut blocks = Vec::new();
    okazaki_bgzf::encode_blocks(CompressionLevel::FAST, text, &mut blocks).unwrap();
    let path =
        std::env::temp_dir().join(format!("okazaki_fasta_no_eof_{}.fa.gz", std::process::id()));
    std::fs::write(&path, &blocks).unwrap();
    let mut reader = Reader::from_path(&path).unwrap();
    let recs: Vec<Record> = reader.records().collect::<std::io::Result<_>>().unwrap();
    assert_eq!(recs.len(), 2);
    assert!(reader.eof_block_missing());
    let res: std::io::Result<Vec<Record>> = okazaki_fasta::ReaderBuilder::new()
        .set_require_eof_block(true)
        .build_from_path(&path)
        .unwrap()
        .records()
        .collect();
    assert_eq!(res.unwrap_err().kind(), std::io::ErrorKind::UnexpectedEof);

    blocks.extend_from_slice(&okazaki_bgzf::EOF_BLOCK);
    std::fs::write(&path, &blocks).unwrap();
    let mut reader = Reader::from_path(&path).unwrap();
    let recs: Vec<Record> = reader.records().collect::<std::io::Result<_>>().unwrap();
    assert_eq!(recs.len(), 2);
    assert!(!reader.eof_block_missing());
    let _ = std::fs::remove_file(&path);
}
