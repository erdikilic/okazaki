//! Integration tests for format-agnostic `AlignmentReader` and `AlignmentWriter`.
#![cfg(all(feature = "sam", feature = "bam", feature = "cram"))]

use std::io::Cursor;

use okazaki::cram::MemoryReference;
use okazaki::sam::{AuxValueBuf, CigarKind, CigarOp, Flags, Header, Record, Tag};
use okazaki::{AlignmentFormat, AlignmentReader, AlignmentWriter};

fn sample_header() -> Header {
    let mut header = Header::parse_sam_text(
        b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:64\n@SQ\tSN:chr2\tLN:64\n@RG\tID:rg1\tSM:sample1\n",
    )
    .unwrap();
    header
        .push_program(b"okazaki", Some(b"okazaki"), None, None)
        .unwrap();
    header
}

fn sample_reference() -> MemoryReference {
    let mut mem = MemoryReference::new();
    mem.insert(
        "chr1",
        b"ACGTACGTAAACCCGGGTTTACGTACGTACGTACGTAAACCCGGGTTTACGTACGTACGTACGT".to_vec(),
    );
    mem.insert(
        "chr2",
        b"TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG".to_vec(),
    );
    mem
}

fn sample_records() -> Vec<Record> {
    vec![
        Record {
            name: b"read1".to_vec(),
            flags: Flags::empty(),
            reference_name: Some(b"chr1".to_vec()),
            alignment_start: Some(1),
            mapping_quality: Some(60),
            cigar: vec![CigarOp::new(CigarKind::Match, 8)],
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            sequence: b"ACGTACGT".to_vec(),
            quality_scores: vec![30, 31, 32, 33, 34, 35, 36, 37],
            aux: vec![
                (Tag::new(b'X', b'I'), AuxValueBuf::UInt8(42)),
                (Tag::READ_GROUP, AuxValueBuf::String(b"rg1".to_vec())),
            ],
        },
        Record {
            name: b"read2".to_vec(),
            flags: Flags::REVERSE_COMPLEMENTED,
            reference_name: Some(b"chr1".to_vec()),
            alignment_start: Some(9),
            mapping_quality: Some(45),
            cigar: vec![
                CigarOp::new(CigarKind::Match, 4),
                CigarOp::new(CigarKind::Deletion, 2),
                CigarOp::new(CigarKind::Match, 4),
            ],
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            sequence: b"AAACCGGG".to_vec(),
            quality_scores: vec![35; 8],
            aux: vec![(Tag::new(b'X', b'S'), AuxValueBuf::String(b"hello".to_vec()))],
        },
        Record {
            name: b"read3".to_vec(),
            flags: Flags::empty(),
            reference_name: Some(b"chr2".to_vec()),
            alignment_start: Some(5),
            mapping_quality: Some(50),
            cigar: vec![CigarOp::new(CigarKind::Match, 8)],
            mate_reference_name: None,
            mate_alignment_start: None,
            template_length: 0,
            sequence: b"CCCCAAAA".to_vec(),
            quality_scores: vec![40; 8],
            aux: Vec::new(),
        },
        Record {
            name: b"read4".to_vec(),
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

#[test]
fn sam_bam_cram_sam_roundtrip_is_lossless() {
    let dir = std::env::temp_dir();
    let pid = std::process::id();
    let sam_path = dir.join(format!("okazaki-align-{pid}.sam"));
    let bam_path = dir.join(format!("okazaki-align-{pid}.bam"));
    let cram_path = dir.join(format!("okazaki-align-{pid}.cram"));
    let sam_out_path = dir.join(format!("okazaki-align-{pid}-out.sam"));

    let header = sample_header();
    let original = sample_records();

    // 1. Write SAM
    let mut writer = AlignmentWriter::from_path(&sam_path, &header).unwrap();
    assert_eq!(writer.format(), AlignmentFormat::Sam);
    for rec in &original {
        writer.write_record(rec).unwrap();
    }
    writer.finish().unwrap();

    // 2. Read SAM -> write BAM
    let mut reader = AlignmentReader::from_path(&sam_path).unwrap();
    assert_eq!(reader.format(), AlignmentFormat::Sam);
    assert_eq!(reader.header(), &header);
    let mut bam_writer = AlignmentWriter::from_path(&bam_path, reader.header()).unwrap();
    assert_eq!(bam_writer.format(), AlignmentFormat::Bam);
    let mut rec = Record::new();
    while reader.read_record(&mut rec).unwrap() {
        bam_writer.write_record(&rec).unwrap();
    }
    bam_writer.finish().unwrap();

    // 3. Read BAM -> write CRAM (reference-free for exact lossless tag equality)
    let mut reader = AlignmentReader::from_path(&bam_path).unwrap();
    assert_eq!(reader.format(), AlignmentFormat::Bam);
    assert_eq!(reader.header(), &header);
    let mut cram_writer = AlignmentWriter::from_path(&cram_path, reader.header()).unwrap();
    assert_eq!(cram_writer.format(), AlignmentFormat::Cram);
    for rec in reader.records() {
        cram_writer.write_record(&rec.unwrap()).unwrap();
    }
    cram_writer.finish().unwrap();

    // 4. Read CRAM -> write SAM
    let mut reader = AlignmentReader::from_path(&cram_path).unwrap();
    assert_eq!(reader.format(), AlignmentFormat::Cram);
    assert_eq!(reader.header(), &header);
    let mut sam_writer = AlignmentWriter::from_path(&sam_out_path, reader.header()).unwrap();
    for rec in reader.records() {
        sam_writer.write_record(&rec.unwrap()).unwrap();
    }
    sam_writer.finish().unwrap();

    // 5. Read final SAM and verify record-for-record equality
    let mut reader = AlignmentReader::from_path(&sam_out_path).unwrap();
    assert_eq!(reader.format(), AlignmentFormat::Sam);
    let final_records: Vec<Record> = reader.records().collect::<Result<_, _>>().unwrap();
    assert_eq!(final_records, original);

    for p in [&sam_path, &bam_path, &cram_path, &sam_out_path] {
        let _ = std::fs::remove_file(p);
    }
}

#[test]
fn magic_byte_detection_works_with_arbitrary_extensions_and_streams() {
    let dir = std::env::temp_dir();
    let pid = std::process::id();
    let header = sample_header();
    let records = sample_records();

    for (tag, fmt) in [
        ("sam", AlignmentFormat::Sam),
        ("bam", AlignmentFormat::Bam),
        ("cram", AlignmentFormat::Cram),
    ] {
        let dat_path = dir.join(format!("okazaki-magic-{pid}-{tag}.dat"));
        let mut writer = AlignmentWriter::from_path_with_format(&dat_path, fmt, &header).unwrap();
        for rec in &records {
            writer.write_record(rec).unwrap();
        }
        writer.finish().unwrap();

        // Detect from `.dat` path via magic bytes.
        let mut reader = AlignmentReader::from_path(&dat_path).unwrap();
        assert_eq!(reader.format(), fmt, "path detection for {tag}");
        let got: Vec<Record> = reader.records().collect::<Result<_, _>>().unwrap();
        assert_eq!(got, records);

        // Detect from generic Read stream via `from_reader_auto`.
        let bytes = std::fs::read(&dat_path).unwrap();
        let mut stream_reader =
            AlignmentReader::from_reader_auto(Box::new(Cursor::new(bytes))).unwrap();
        assert_eq!(stream_reader.format(), fmt, "stream detection for {tag}");
        let got_stream: Vec<Record> = stream_reader.records().collect::<Result<_, _>>().unwrap();
        assert_eq!(got_stream, records);

        let _ = std::fs::remove_file(&dat_path);
    }
}

#[test]
fn reference_based_cram_roundtrip_via_alignment_io() {
    let dir = std::env::temp_dir();
    let pid = std::process::id();
    let cram_path = dir.join(format!("okazaki-ref-{pid}.cram"));

    let header = sample_header();
    let records = sample_records();

    let mut writer =
        AlignmentWriter::from_path_with_reference(&cram_path, &header, sample_reference()).unwrap();
    assert_eq!(writer.format(), AlignmentFormat::Cram);
    for rec in &records {
        writer.write_record(rec).unwrap();
    }
    writer.finish().unwrap();

    let mut reader =
        AlignmentReader::from_path_with_reference(&cram_path, sample_reference()).unwrap();
    assert_eq!(reader.format(), AlignmentFormat::Cram);
    let decoded: Vec<Record> = reader.records().collect::<Result<_, _>>().unwrap();
    assert_eq!(decoded.len(), records.len());
    for (orig, got) in records.iter().zip(&decoded) {
        assert_eq!(got.name, orig.name);
        assert_eq!(got.flags, orig.flags);
        assert_eq!(got.reference_name, orig.reference_name);
        assert_eq!(got.alignment_start, orig.alignment_start);
        assert_eq!(got.cigar, orig.cigar);
        assert_eq!(got.sequence, orig.sequence);
        assert_eq!(got.quality_scores, orig.quality_scores);
    }
    // Mapped read reconstructed against reference gains MD and NM tags.
    assert!(decoded[0].aux_get(Tag::new(b'M', b'D')).is_some());
    assert!(decoded[0].aux_get(Tag::EDIT_DISTANCE).is_some());

    let _ = std::fs::remove_file(&cram_path);
}
