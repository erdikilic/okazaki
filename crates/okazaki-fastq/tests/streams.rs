//! Compressed streams (detection on non-seekable input, `ParallelReader::from_reader`), parse
//! error positions, sequential read pairs, and writer compression choices.

use std::io::{self, Read, Write};
use std::num::NonZeroUsize;
use std::path::PathBuf;
use std::sync::Mutex;

use flate2::write::GzEncoder;
use okazaki_fastq::{
    Compression, CompressionLevel, PairedReader, ParallelReader, ParseError, ParseErrorKind,
    Reader, ReaderBuilder, Record, Writer, WriterBuilder,
};

fn fastq(n: usize) -> Vec<u8> {
    let mut out = Vec::new();
    for i in 0..n {
        let len = 20 + i % 90;
        writeln!(out, "@r{i}\tRG:Z:x").unwrap();
        out.extend((0..len).map(|k| b"ACGT"[(k + i) % 4]));
        out.extend_from_slice(b"\n+\n");
        out.extend(std::iter::repeat_n(b'I', len));
        out.push(b'\n');
    }
    out
}

fn gzip(data: &[u8]) -> Vec<u8> {
    let mut e = GzEncoder::new(Vec::new(), flate2::Compression::fast());
    e.write_all(data).unwrap();
    e.finish().unwrap()
}

fn bgzf(data: &[u8]) -> Vec<u8> {
    let mut w = okazaki_bgzf::Writer::new(Vec::new());
    w.write_all(data).unwrap();
    w.finish().unwrap()
}

fn tmp(name: &str, bytes: &[u8]) -> PathBuf {
    let p = std::env::temp_dir().join(format!("okazaki_streams_{}_{name}", std::process::id()));
    std::fs::write(&p, bytes).unwrap();
    p
}

/// A non-seekable stream that hands out at most 7 bytes per read.
struct Pipe(io::Cursor<Vec<u8>>);

impl Read for Pipe {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = buf.len().min(7);
        self.0.read(&mut buf[..n])
    }
}

fn read_all(mut reader: Reader<Box<dyn Read + Send>>) -> io::Result<Vec<u8>> {
    let mut out = Vec::new();
    let mut rec = Record::default();
    while reader.read_record(&mut rec)? {
        okazaki_fastq::append_fastq_ascii(
            &mut out,
            rec.as_ref().head(),
            rec.as_ref().sequence(),
            rec.as_ref().quality_scores(),
        );
    }
    Ok(out)
}

/// A plain gzip member followed by BGZF blocks and zero padding. Input that starts with a BGZF
/// block is read as BGZF throughout, so the plain member comes first.
fn mixed_members(text: &[u8]) -> Vec<u8> {
    let half = text.len() / 2;
    let cut = half + text[half..].iter().position(|&b| b == b'@').unwrap();
    let mut data = gzip(&text[..cut]);
    data.extend_from_slice(&bgzf(&text[cut..]));
    data.extend_from_slice(&[0; 9]);
    data
}

#[test]
fn compressed_streams_are_detected_and_replayed() {
    let text = fastq(5_000);
    let mut cases = vec![
        (Compression::Plain, text.clone()),
        (Compression::Bgzf, bgzf(&text)),
        (Compression::Gzip, gzip(&text)),
        (Compression::Gzip, mixed_members(&text)),
        (Compression::Plain, Vec::new()),
    ];
    if cfg!(feature = "zstd") {
        let mut w = WriterBuilder::new()
            .set_compression(Compression::Zstd)
            .set_compression_level(CompressionLevel::FAST)
            .build_from_writer(Vec::new())
            .unwrap();
        w.write_all(&text).unwrap();
        cases.push((Compression::Zstd, w.finish().unwrap()));
    }
    for (compression, data) in cases {
        let want = if data.is_empty() {
            Vec::new()
        } else {
            text.clone()
        };
        let reader = Reader::from_compressed(Pipe(io::Cursor::new(data.clone()))).unwrap();
        assert_eq!(reader.compression(), Some(compression));
        assert!(read_all(reader).unwrap() == want, "{compression:?}");

        let threaded = ReaderBuilder::new()
            .set_worker_count(NonZeroUsize::new(2).unwrap())
            .build_from_reader(Pipe(io::Cursor::new(data.clone())))
            .unwrap();
        assert!(
            read_all(threaded).unwrap() == want,
            "{compression:?} threaded"
        );

        let parallel = ParallelReader::from_reader(Pipe(io::Cursor::new(data))).unwrap();
        assert_eq!(parallel.compression(), compression);
        let records = Mutex::new(0usize);
        parallel
            .par_for_each_batch(|batch| {
                *records.lock().unwrap() += batch.len();
                Ok(())
            })
            .unwrap();
        let expected = if want.is_empty() { 0 } else { 5_000 };
        assert_eq!(records.into_inner().unwrap(), expected, "{compression:?}");
        // A stream is read once.
        assert!(parallel.par_for_each_batch(|_| Ok(())).is_err());
    }
}

#[test]
fn reader_from_path_detects_compression() {
    let text = fastq(100);
    let path = tmp("from_path.fq.gz", &gzip(&text));
    let reader = Reader::from_path(&path).unwrap();
    assert_eq!(reader.compression(), Some(Compression::Gzip));
    assert_eq!(read_all(reader).unwrap(), text);
    assert_eq!(Reader::new(&text[..]).compression(), None);
}

fn parse_error(e: &io::Error) -> &ParseError {
    ParseError::from_io_error(e).unwrap_or_else(|| panic!("not a parse error: {e}"))
}

#[test]
fn parse_errors_carry_record_line_and_name() {
    let mut text = fastq(3_000);
    // Record 2,001 (lines 8,001 to 8,004): a quality line one byte short.
    let start = {
        let mut lines = 0;
        text.iter()
            .position(|&b| {
                lines += usize::from(b == b'\n');
                lines == 4 * 2_000 + 3
            })
            .unwrap()
            + 1
    };
    text.remove(start);
    let check = |e: &io::Error, what: &str| {
        assert_eq!(e.kind(), io::ErrorKind::InvalidData, "{what}");
        let p = parse_error(e);
        assert!(
            matches!(p.kind(), ParseErrorKind::LengthMismatch { .. }),
            "{what}: {p}"
        );
        assert_eq!(p.record(), Some(2_001), "{what}");
        assert_eq!(p.line(), Some(8_004), "{what}");
        assert_eq!(p.name(), Some(&b"r2000"[..]), "{what}");
        assert!(
            e.to_string()
                .starts_with("FASTQ record 2001 (line 8004, read r2000)"),
            "{e}"
        );
    };

    // Small buffers: the error is found many refills into the input.
    let mut reader = Reader::with_capacity(&text[..], 1);
    let mut rec = Record::default();
    let mut n = 0;
    let err = loop {
        match reader.read_record(&mut rec) {
            Ok(true) => n += 1,
            Ok(false) => panic!("no error"),
            Err(e) => break e,
        }
    };
    assert_eq!(n, 2_000);
    check(&err, "reader");
    check(&reader.read_record(&mut rec).unwrap_err(), "reader again");

    for (name, bytes) in [("err.fq", text.clone()), ("err.fq.bgz", bgzf(&text))] {
        let path = tmp(name, &bytes);
        let err = ParallelReader::from_path(&path)
            .unwrap()
            .par_for_each_batch(|_| Ok(()))
            .unwrap_err();
        check(&err, name);
    }
}

#[test]
fn parse_error_kinds_and_positions() {
    /// Input, then the kind, record, line and read name of its error.
    type Case = (
        &'static [u8],
        ParseErrorKind,
        u64,
        u64,
        Option<&'static [u8]>,
    );
    let cases: [Case; 5] = [
        (
            b"@a\nAC\n+\nII\nxb\nAC\n+\nII\n",
            ParseErrorKind::InvalidRecordStart { found: b'x' },
            2,
            5,
            None,
        ),
        (
            b"@a\nAC\n+\nII\n@b c\nAC\n-\nII\n",
            ParseErrorKind::InvalidSeparator { found: b'-' },
            2,
            7,
            Some(b"b"),
        ),
        (
            b"@a\nAC\n+\nII\n\n\n@b\nAC\n+\nII\n",
            ParseErrorKind::BlankLine,
            2,
            5,
            None,
        ),
        (
            b"@a\nAC\n+\nII\n@b\nAC\n",
            ParseErrorKind::Truncated,
            2,
            7,
            Some(b"b"),
        ),
        (b"@a\nAC\n+\nII\n@b", ParseErrorKind::Truncated, 2, 5, None),
    ];
    for (text, kind, record, line, name) in cases {
        let mut reader = Reader::new(text);
        let mut rec = Record::default();
        assert!(reader.read_record(&mut rec).unwrap());
        let err = reader.read_record(&mut rec).unwrap_err();
        assert_eq!(err.kind(), kind.io_kind());
        let p = parse_error(&err);
        assert_eq!(
            (p.kind(), p.record(), p.line(), p.name()),
            (kind, Some(record), Some(line), name),
            "{err}"
        );
    }
}

#[test]
fn pairs_are_read_in_step() {
    let (a, b) = (fastq(1_000), fastq(1_000));
    let (p1, p2) = (tmp("p_R1.fq.gz", &gzip(&a)), tmp("p_R2.fq", &b));
    let pairs: Vec<_> = PairedReader::from_paths(&p1, &p2)
        .unwrap()
        .pairs()
        .unwrap()
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(pairs.len(), 1_000);
    assert_eq!(pairs[999].0.as_ref().id(), b"r999");

    // Names differ from pair 3 on.
    let other = String::from_utf8(fastq(1_000))
        .unwrap()
        .replace("@r2\t", "@x2\t");
    let p3 = tmp("p_other.fq", other.as_bytes());
    let mut it = PairedReader::from_paths(&p1, &p3).unwrap().pairs().unwrap();
    let err = it.nth(2).unwrap().unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    assert!(err.to_string().contains("read pair 3"), "{err}");
    assert!(it.next().is_none());

    let p4 = tmp("p_short.fq", &fastq(10));
    let mut pairs = PairedReader::from_paths(&p1, &p4).unwrap().pairs().unwrap();
    let (mut r1, mut r2) = (Record::default(), Record::default());
    for _ in 0..10 {
        assert!(pairs.read_pair(&mut r1, &mut r2).unwrap());
    }
    let err = pairs.read_pair(&mut r1, &mut r2).unwrap_err();
    assert!(
        err.to_string().contains("R2 ends after 10 records"),
        "{err}"
    );
    assert!(pairs.read_pair(&mut r1, &mut r2).is_err());
}

#[test]
fn writer_compression_follows_the_extension() {
    let text = fastq(200);
    for (name, compression) in [
        ("w.fq", Compression::Plain),
        ("w.fq.gz", Compression::Gzip),
        ("w.fq.bgz", Compression::Bgzf),
    ] {
        let path =
            std::env::temp_dir().join(format!("okazaki_streams_{}_{name}", std::process::id()));
        let mut w = Writer::from_path(&path).unwrap();
        assert_eq!(w.compression(), compression);
        w.write_all(&text).unwrap();
        w.finish().unwrap();
        let reader = Reader::from_path(&path).unwrap();
        assert_eq!(reader.compression(), Some(compression), "{name}");
        assert_eq!(read_all(reader).unwrap(), text, "{name}");
    }
}

#[test]
fn pre_compressed_blocks_need_bgzf_output() {
    let text = fastq(500);
    let mut blocks = Vec::new();
    okazaki_bgzf::encode_blocks(CompressionLevel::FAST, &text, &mut blocks).unwrap();

    let mut gz = WriterBuilder::new()
        .set_compression(Compression::Gzip)
        .set_compression_level(CompressionLevel::FAST)
        .build_from_writer(Vec::new())
        .unwrap();
    let err = gz.write_bgzf_blocks(&blocks).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);

    let mut bgzf = WriterBuilder::new()
        .set_compression(Compression::Bgzf)
        .set_compression_level(CompressionLevel::FAST)
        .build_from_writer(Vec::new())
        .unwrap();
    let err = bgzf.write_bgzf_blocks(&text).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    bgzf.write_record_ascii(b"first", b"A", b"I").unwrap();
    bgzf.write_bgzf_blocks(&blocks).unwrap();
    let out = bgzf.finish().unwrap();
    let mut want = b"@first\nA\n+\nI\n".to_vec();
    want.extend_from_slice(&text);
    assert_eq!(
        read_all(Reader::from_compressed(io::Cursor::new(out)).unwrap()).unwrap(),
        want
    );

    let mut mt = WriterBuilder::new()
        .set_compression(Compression::Bgzf)
        .set_worker_count(NonZeroUsize::new(2).unwrap())
        .build_from_writer(Vec::new())
        .unwrap();
    mt.write_bgzf_blocks(&blocks).unwrap();
    let out = mt.finish().unwrap();
    assert_eq!(
        read_all(Reader::from_compressed(io::Cursor::new(out)).unwrap()).unwrap(),
        text
    );
}
