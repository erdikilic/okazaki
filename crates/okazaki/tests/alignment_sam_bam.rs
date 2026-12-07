//! `AlignmentReader` and `AlignmentWriter` tests that need only the `sam` and `bam` features, so
//! they also run with the default features.
#![cfg(all(feature = "sam", feature = "bam"))]

use std::io::{Cursor, Read, Write};
use std::path::PathBuf;

use okazaki::sam::{AuxValueBuf, CigarKind, CigarOp, Flags, Header, Record, Tag};
use okazaki::{AlignmentFormat, AlignmentReader, AlignmentWriter, bgzf};

fn sample_header() -> Header {
    Header::parse_sam_text(
        b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:64\n@SQ\tSN:chr2\tLN:64\n@RG\tID:rg1\tSM:s1\n",
    )
    .unwrap()
}

fn sample_records() -> Vec<Record> {
    let mapped = |name: &[u8], chrom: &[u8], pos: u32| Record {
        name: name.to_vec(),
        flags: Flags::empty(),
        reference_name: Some(chrom.to_vec()),
        alignment_start: Some(pos),
        mapping_quality: Some(60),
        cigar: vec![
            CigarOp::new(CigarKind::Match, 4),
            CigarOp::new(CigarKind::Deletion, 2),
            CigarOp::new(CigarKind::Match, 4),
        ],
        mate_reference_name: None,
        mate_alignment_start: None,
        template_length: 0,
        sequence: b"ACGTACGT".to_vec(),
        quality_scores: vec![30, 31, 32, 33, 34, 35, 36, 37],
        aux: vec![
            (Tag::new(b'X', b'I'), AuxValueBuf::UInt8(42)),
            (Tag::READ_GROUP, AuxValueBuf::String(b"rg1".to_vec())),
        ],
    };
    vec![
        mapped(b"read1", b"chr1", 1),
        mapped(b"read2", b"chr2", 9),
        Record {
            name: b"read3".to_vec(),
            flags: Flags::UNMAPPED,
            reference_name: None,
            alignment_start: None,
            mapping_quality: Some(0),
            cigar: Vec::new(),
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            sequence: b"GGGGTTTT".to_vec(),
            quality_scores: vec![20; 8],
            aux: Vec::new(),
        },
    ]
}

fn write_to_vec(format: AlignmentFormat) -> Vec<u8> {
    let out = SharedVec::default();
    let mut writer =
        AlignmentWriter::from_writer(Box::new(out.clone()), format, &sample_header()).unwrap();
    assert_eq!(writer.format(), format);
    for rec in &sample_records() {
        writer.write_record(rec).unwrap();
    }
    writer.finish().unwrap();
    out.take()
}

/// A `Write + Send` sink whose bytes stay readable after the writer that owns a clone is dropped.
#[derive(Clone, Default)]
struct SharedVec(std::sync::Arc<std::sync::Mutex<Vec<u8>>>);

impl SharedVec {
    fn take(&self) -> Vec<u8> {
        std::mem::take(&mut *self.0.lock().unwrap())
    }
}

impl Write for SharedVec {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.0.lock().unwrap().extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

fn bgzip(data: &[u8]) -> Vec<u8> {
    let mut writer = bgzf::Writer::new(Vec::new());
    writer.write_all(data).unwrap();
    writer.finish().unwrap()
}

/// Rewrites every BGZF block as a plain gzip member (no `BC` extra field), as `gzip` writes them.
fn bgzf_to_plain_gzip(bgzf: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    let mut pos = 0;
    while pos < bgzf.len() {
        let block = &bgzf[pos..];
        let block_size = usize::from(u16::from_le_bytes([block[16], block[17]])) + 1;
        let mut header = block[..10].to_vec();
        header[3] = 0; // clear FEXTRA
        out.extend_from_slice(&header);
        out.extend_from_slice(&block[18..block_size]);
        pos += block_size;
    }
    assert!(!bgzf::is_bgzf(&out));
    out
}

fn decompress_bgzf(data: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    bgzf::Reader::new(data).read_to_end(&mut out).unwrap();
    out
}

fn read_all(reader: &mut AlignmentReader) -> Vec<Record> {
    reader.records().collect::<Result<_, _>>().unwrap()
}

fn assert_reads_as(bytes: Vec<u8>, format: AlignmentFormat) {
    let mut reader = AlignmentReader::from_reader_auto(Box::new(Cursor::new(bytes))).unwrap();
    assert_eq!(reader.format(), format);
    assert_eq!(reader.header(), &sample_header());
    assert_eq!(read_all(&mut reader), sample_records());
}

fn tmp_path(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("okazaki-alignment-{}-{name}", std::process::id()))
}

#[test]
fn sam_bam_sam_roundtrip_through_paths() {
    let sam_path = tmp_path("in.sam");
    let bam_path = tmp_path("mid.bam");
    let out_path = tmp_path("out.sam");
    std::fs::write(&sam_path, write_to_vec(AlignmentFormat::Sam)).unwrap();

    let mut reader = AlignmentReader::from_path(&sam_path).unwrap();
    assert_eq!(reader.format(), AlignmentFormat::Sam);
    let mut writer = AlignmentWriter::from_path(&bam_path, reader.header()).unwrap();
    assert_eq!(writer.format(), AlignmentFormat::Bam);
    for rec in reader.records() {
        writer.write_record(&rec.unwrap()).unwrap();
    }
    writer.finish().unwrap();

    let mut reader = AlignmentReader::from_path(&bam_path).unwrap();
    assert_eq!(reader.format(), AlignmentFormat::Bam);
    assert_eq!(reader.header(), &sample_header());
    let mut writer = AlignmentWriter::from_path(&out_path, reader.header()).unwrap();
    let mut rec = Record::new();
    while reader.read_record(&mut rec).unwrap() {
        writer.write_record(&rec).unwrap();
    }
    writer.finish().unwrap();

    let mut reader = AlignmentReader::from_path(&out_path).unwrap();
    assert_eq!(reader.format(), AlignmentFormat::Sam);
    assert_eq!(read_all(&mut reader), sample_records());

    for p in [&sam_path, &bam_path, &out_path] {
        let _ = std::fs::remove_file(p);
    }
}

#[test]
fn explicit_formats_read_their_stored_bytes() {
    for format in [AlignmentFormat::Sam, AlignmentFormat::Bam] {
        let bytes = write_to_vec(format);
        let mut reader =
            AlignmentReader::from_reader(Box::new(Cursor::new(bytes)), format).unwrap();
        assert_eq!(reader.format(), format);
        assert_eq!(read_all(&mut reader), sample_records());
    }
}

#[test]
fn detects_sam_and_bam_streams() {
    assert_reads_as(write_to_vec(AlignmentFormat::Sam), AlignmentFormat::Sam);
    assert_reads_as(write_to_vec(AlignmentFormat::Bam), AlignmentFormat::Bam);
}

#[test]
fn bgzf_compressed_sam_reads_as_sam() {
    assert_reads_as(
        bgzip(&write_to_vec(AlignmentFormat::Sam)),
        AlignmentFormat::Sam,
    );

    let path = tmp_path("x.sam.gz");
    std::fs::write(&path, bgzip(&write_to_vec(AlignmentFormat::Sam))).unwrap();
    let mut reader = AlignmentReader::from_path(&path).unwrap();
    assert_eq!(reader.format(), AlignmentFormat::Sam);
    assert_eq!(read_all(&mut reader), sample_records());
    let _ = std::fs::remove_file(&path);
}

#[test]
fn uncompressed_bam_reads_as_bam() {
    let raw = decompress_bgzf(&write_to_vec(AlignmentFormat::Bam));
    assert!(raw.starts_with(b"BAM\x01"));
    assert_reads_as(raw, AlignmentFormat::Bam);
}

#[cfg(any(feature = "gz", feature = "parallel-gz"))]
#[test]
fn gzip_compressed_sam_and_bam_are_detected_after_decompression() {
    let sam_gz = bgzf_to_plain_gzip(&bgzip(&write_to_vec(AlignmentFormat::Sam)));
    assert_reads_as(sam_gz, AlignmentFormat::Sam);
    let bam_gz = bgzf_to_plain_gzip(&write_to_vec(AlignmentFormat::Bam));
    assert_reads_as(bam_gz, AlignmentFormat::Bam);
}

#[cfg(not(feature = "cram"))]
#[test]
fn cram_needs_the_cram_feature() {
    let err = AlignmentReader::from_reader_auto(Box::new(Cursor::new(b"CRAM\x03\x00".to_vec())))
        .unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::Unsupported);
    let err = AlignmentWriter::from_writer(
        Box::new(Vec::new()),
        AlignmentFormat::Cram,
        &sample_header(),
    )
    .unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::Unsupported);
}

#[test]
fn from_magic_recognises_uncompressed_bam() {
    assert_eq!(
        AlignmentFormat::from_magic(b"BAM\x01"),
        Some(AlignmentFormat::Bam)
    );
    assert_eq!(AlignmentFormat::from_magic(b"@HD\tVN"), None);
}

#[cfg(not(any(feature = "gz", feature = "parallel-gz")))]
#[test]
fn gzip_that_is_not_bgzf_needs_the_gz_feature() {
    let sam_gz = bgzf_to_plain_gzip(&bgzip(&write_to_vec(AlignmentFormat::Sam)));
    let err = AlignmentReader::from_reader_auto(Box::new(Cursor::new(sam_gz))).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::Unsupported);
}
