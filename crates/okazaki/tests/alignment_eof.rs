//! The alignment readers on BAM and BGZF-compressed SAM without the BGZF end-of-file marker
//! block, which samtools 1.24 reads with the warning "EOF marker is absent" and exit status 0
//! (see `okazaki-bam/tests/eof_marker.rs` for the samtools runs).
#![cfg(feature = "bam")]

use std::fs;
use std::io::{self, Write};
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};

use okazaki::alignment::{
    AlignmentFormat, AlignmentIndexedReader, AlignmentReader, AlignmentReaderBuilder,
};
use okazaki::bam::{IndexFormat, RecordBuilder, WriterBuilder};
use okazaki::bgzf::EOF_BLOCK;
use okazaki::sam::{CigarKind, CigarOp, Flags, Header};

const RECORDS: usize = 3000;

struct TempDir(PathBuf);

impl TempDir {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!(
            "okazaki-align-eof-test-{}-{name}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }

    fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn header() -> Header {
    let mut header = Header::new();
    header.add_reference("c1", 1_000_000).unwrap();
    header
}

/// Writes a coordinate-sorted BAM of several BGZF blocks with its `.bai`, and returns its bytes.
fn write_bam(path: &Path) -> Vec<u8> {
    let mut writer = WriterBuilder::new()
        .set_index_format(IndexFormat::Bai)
        .build_from_path(path)
        .unwrap();
    writer.write_header(&header()).unwrap();
    for i in 0..RECORDS {
        let record = RecordBuilder::new()
            .set_name(format!("r{i:05}"))
            .set_flags(Flags::empty())
            .set_reference_id(Some(0))
            .set_alignment_start(Some(1 + 100 * u32::try_from(i).unwrap()))
            .set_mapping_quality(Some(60))
            .set_cigar(vec![CigarOp::new(CigarKind::Match, 30)])
            .set_sequence("ACGTTGCAACGTTGCAACGTTGCAACGTTG")
            .set_quality_scores([30; 30])
            .build()
            .unwrap();
        writer.write_record(record.as_ref()).unwrap();
    }
    let (_, index) = writer.finish_with_index().unwrap();
    match index {
        okazaki::bam::Index::Bai(index) => {
            index.write_to_path(append(path, ".bai")).unwrap();
        },
        other => panic!("unexpected index {other:?}"),
    }
    fs::read(path).unwrap()
}

fn append(path: &Path, ext: &str) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(ext);
    PathBuf::from(s)
}

/// Writes `bytes` without the marker to `name`, with a copy of the index of `indexed`.
fn write_cut(tmp: &TempDir, name: &str, bytes: &[u8], indexed: &Path) -> PathBuf {
    assert!(bytes.ends_with(&EOF_BLOCK));
    let path = tmp.path(name);
    fs::write(&path, &bytes[..bytes.len() - EOF_BLOCK.len()]).unwrap();
    fs::copy(append(indexed, ".bai"), append(&path, ".bai")).unwrap();
    path
}

/// Reads every record; returns the count and the error that ended reading.
fn drain(reader: &mut AlignmentReader) -> (usize, Option<io::Error>) {
    let mut n = 0;
    for record in reader.records() {
        match record {
            Ok(_) => n += 1,
            Err(e) => return (n, Some(e)),
        }
    }
    (n, None)
}

#[test]
fn alignment_reader_reads_and_reports_a_missing_marker() {
    let tmp = TempDir::new("reader");
    let full = tmp.path("full.bam");
    let bytes = write_bam(&full);
    let cut = write_cut(&tmp, "cut.bam", &bytes, &full);

    for path in [&cut, &full] {
        let missing = path == &cut;
        let mut reader = okazaki::alignment::open(path).unwrap();
        assert_eq!(reader.format(), AlignmentFormat::Bam);
        assert!(!reader.eof_block_missing());
        let (n, err) = drain(&mut reader);
        assert_eq!((n, err.is_none()), (RECORDS, true));
        assert_eq!(reader.eof_block_missing(), missing);

        for workers in [1, 4] {
            let mut reader = AlignmentReaderBuilder::new()
                .set_worker_count(NonZeroUsize::new(workers).unwrap())
                .build_from_path(path)
                .unwrap();
            assert_eq!(drain(&mut reader).0, RECORDS);
            assert_eq!(reader.eof_block_missing(), missing);

            let mut strict = AlignmentReader::builder()
                .set_worker_count(NonZeroUsize::new(workers).unwrap())
                .set_require_eof_block(true)
                .build_from_path(path)
                .unwrap();
            let (n, err) = drain(&mut strict);
            assert_eq!(n, RECORDS);
            assert_eq!(
                err.map(|e| e.kind()),
                missing.then_some(io::ErrorKind::UnexpectedEof)
            );
        }
    }

    // An explicit format reads the stored bytes with the same rule.
    let stored = fs::read(&cut).unwrap();
    let mut reader = AlignmentReaderBuilder::new()
        .set_format(AlignmentFormat::Bam)
        .build_from_reader(io::Cursor::new(stored.clone()))
        .unwrap();
    assert_eq!(drain(&mut reader).0, RECORDS);
    assert!(reader.eof_block_missing());
    let mut strict = AlignmentReaderBuilder::new()
        .set_format(AlignmentFormat::Bam)
        .set_require_eof_block(true)
        .build_from_reader(io::Cursor::new(stored))
        .unwrap();
    assert_eq!(
        drain(&mut strict).1.unwrap().kind(),
        io::ErrorKind::UnexpectedEof
    );
}

#[test]
fn bgzf_sam_without_the_marker_is_read_and_reported() {
    let mut sam = Vec::new();
    okazaki::sam::Writer::new(&mut sam)
        .write_header(&header())
        .unwrap();
    for i in 0..RECORDS {
        writeln!(sam, "r{i}\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII").unwrap();
    }
    let mut writer = okazaki::bgzf::Writer::new(Vec::new());
    writer.write_all(&sam).unwrap();
    let mut bgzf = writer.finish().unwrap();
    bgzf.truncate(bgzf.len() - EOF_BLOCK.len());

    let mut reader =
        AlignmentReader::from_reader_auto(Box::new(io::Cursor::new(bgzf.clone()))).unwrap();
    assert_eq!(reader.format(), AlignmentFormat::Sam);
    assert_eq!(drain(&mut reader).0, RECORDS);
    assert!(reader.eof_block_missing());

    let mut strict = AlignmentReaderBuilder::new()
        .set_require_eof_block(true)
        .build_from_reader(io::Cursor::new(bgzf))
        .unwrap();
    let (n, err) = drain(&mut strict);
    assert_eq!(n, RECORDS);
    assert_eq!(err.unwrap().kind(), io::ErrorKind::UnexpectedEof);
}

#[test]
fn indexed_reader_checks_the_end_of_the_file() {
    let tmp = TempDir::new("indexed");
    let full = tmp.path("full.bam");
    let bytes = write_bam(&full);
    let cut = write_cut(&tmp, "cut.bam", &bytes, &full);

    let mut reader = AlignmentIndexedReader::from_path(&cut).unwrap();
    assert!(reader.eof_block_missing());
    assert_eq!(reader.query("c1:100001-200000").unwrap().count(), 1000);
    let reader = AlignmentIndexedReader::from_path(&full).unwrap();
    assert!(!reader.eof_block_missing());

    let err = AlignmentIndexedReader::builder()
        .set_require_eof_block(true)
        .build_from_path(&cut)
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
    let mut strict = AlignmentIndexedReader::builder()
        .set_require_eof_block(true)
        .build_from_path(&full)
        .unwrap();
    assert_eq!(strict.query("c1:100001-200000").unwrap().count(), 1000);
}

#[test]
fn queries_end_after_an_error() {
    let tmp = TempDir::new("query-error");
    let full = tmp.path("full.bam");
    let mut bytes = write_bam(&full);
    // Corrupt the CRC-32 of the second BGZF block, which holds records.
    let first_len = usize::from(u16::from_le_bytes([bytes[16], bytes[17]])) + 1;
    let second_len = usize::from(u16::from_le_bytes([
        bytes[first_len + 16],
        bytes[first_len + 17],
    ])) + 1;
    let crc = first_len + second_len - 8;
    bytes[crc] ^= 0xff;
    let bad = tmp.path("bad.bam");
    fs::write(&bad, &bytes).unwrap();
    fs::copy(append(&full, ".bai"), append(&bad, ".bai")).unwrap();

    let mut reader = AlignmentIndexedReader::from_path(&bad).unwrap();
    let mut query = reader.query("c1").unwrap();
    assert!(query.by_ref().any(|r| r.is_err()));
    assert!(query.next().is_none());
    drop(query);
    let mut query = reader.query_regions(["c1:1-1000", "c1"]).unwrap();
    assert!(query.by_ref().any(|r| r.is_err()));
    assert!(query.next().is_none());
}
