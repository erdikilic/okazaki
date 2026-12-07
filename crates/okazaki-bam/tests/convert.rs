//! BAM <-> SAM record conversion, `RecordBuilder::from_record`, builder aux edits, and per-base
//! sequence access.

mod common;

use std::io::{self, Cursor};

use common::{header, records};
use okazaki_bam::{Reader, Record, RecordBuilder, Writer};
use okazaki_sam::{self as sam, AuxValueBuf, FormatSam, Header, Tag};

#[test]
fn bam_sam_bam_round_trip_is_byte_identical() {
    let header = header();
    let mut sam_record = sam::Record::new();
    for record in records() {
        let r = record.as_ref();
        r.to_sam_record_into(&header, &mut sam_record).unwrap();
        assert!(sam_record.aux_get(Tag::CIGAR_OVERFLOW).is_none());
        let back = RecordBuilder::from_sam_record(&sam_record, &header)
            .unwrap()
            .build()
            .unwrap();
        assert_eq!(back, record, "{:?}", r.name());

        let unchanged = RecordBuilder::from_record(r).unwrap().build().unwrap();
        assert_eq!(unchanged, record, "{:?}", r.name());
    }
}

#[test]
fn sam_text_round_trip_is_byte_identical() {
    let header = header();
    let records = records();
    let mut writer = sam::Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    for record in &records {
        writer.write_alignment_record(&header, record).unwrap();
    }
    let text = writer.into_inner().unwrap();

    let mut reader = sam::Reader::new(Cursor::new(text));
    let read_header = reader.read_header().unwrap();
    assert_eq!(read_header, header);
    let mut sam_record = sam::Record::new();
    for record in &records {
        assert!(reader.read_record(&mut sam_record).unwrap());
        let back = RecordBuilder::from_sam_record(&sam_record, &read_header)
            .unwrap()
            .build()
            .unwrap();
        assert_eq!(&back, record);
    }
    assert!(!reader.read_record(&mut sam_record).unwrap());
}

#[test]
fn direct_sam_formatting_matches_the_converted_record() {
    let header = header();
    for record in records() {
        let mut direct = Vec::new();
        record.format_sam_into(&header, &mut direct).unwrap();
        let mut via_record = Vec::new();
        record
            .as_ref()
            .to_sam_record(&header)
            .unwrap()
            .format_into(&mut via_record);
        assert_eq!(
            String::from_utf8_lossy(&direct),
            String::from_utf8_lossy(&via_record)
        );
    }
    let mut line = Vec::new();
    records()[1].format_sam_into(&header, &mut line).unwrap();
    assert_eq!(
        line,
        b"other-mate\t17\tchr2\t10\t255\t4=\tchr1\t5\t-17\tACGT\t*\n"
    );
}

#[test]
fn conversion_rejects_unknown_references_and_repeated_tags() {
    let mut small = Header::new();
    small.add_reference("chr1", 1_000_000).unwrap();
    let other_ref = &records()[1];
    let err = other_ref.as_ref().to_sam_record(&small).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    let err = other_ref
        .format_sam_into(&small, &mut Vec::new())
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);

    let repeated = RecordBuilder::new()
        .push_aux(Tag::new(b'X', b'X'), AuxValueBuf::UInt8(1))
        .push_aux(Tag::new(b'X', b'X'), AuxValueBuf::UInt8(2))
        .build()
        .unwrap();
    let err = repeated.as_ref().to_sam_record(&small).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);

    let mut sam_record = sam::Record::new();
    sam_record.reference_name = Some(b"chrX".to_vec());
    let err = RecordBuilder::from_sam_record(&sam_record, &small).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
}

#[test]
fn sequence_access_and_alignment_end() {
    let records = records();
    let r = records[0].as_ref();
    let bases: Vec<u8> = r.sequence_iter().collect();
    assert_eq!(bases, b"ACGTNACGTRY");
    assert_eq!(r.sequence_iter().len(), 11);
    assert_eq!(r.sequence_base(0), Some(b'A'));
    assert_eq!(r.sequence_base(10), Some(b'Y'));
    assert_eq!(r.sequence_base(11), None);
    // 5M 3D 3M from 1,001: 11 reference bases, ending at 1,011.
    assert_eq!(r.alignment_end().unwrap(), Some(1_011));
    assert_eq!(records[2].as_ref().alignment_end().unwrap(), None);
    assert_eq!(records[3].as_ref().alignment_end().unwrap(), None);
    // 35,000 M and 35,000 D from the `CG` field.
    assert_eq!(records[4].as_ref().alignment_end().unwrap(), Some(70_000));
}

#[test]
fn builder_set_and_remove_aux() {
    let a = Tag::new(b'A', b'A');
    let b = Tag::new(b'B', b'B');
    let record = RecordBuilder::new()
        .push_aux(a, AuxValueBuf::UInt8(1))
        .push_aux(b, AuxValueBuf::UInt8(2))
        .set_aux(a, AuxValueBuf::UInt8(3))
        .set_aux(Tag::new(b'C', b'C'), AuxValueBuf::UInt8(4))
        .remove_aux(b)
        .build()
        .unwrap();
    let fields: Vec<(Tag, Option<i64>)> = record
        .as_ref()
        .aux_iter()
        .map(|f| {
            let f = f.unwrap();
            (f.tag, f.value.as_int())
        })
        .collect();
    assert_eq!(fields, [(a, Some(3)), (Tag::new(b'C', b'C'), Some(4))]);
}

/// A BAM file whose header text has no `@SQ` lines gets them from the binary reference
/// dictionary, so SAM output and re-encoded BAM files name the references.
#[test]
fn header_text_without_sq_lines_gains_them() {
    let text = b"@HD\tVN:1.6\n@CO\tno sq\n";
    let mut bam = b"BAM\x01".to_vec();
    bam.extend((text.len() as u32).to_le_bytes());
    bam.extend(text);
    bam.extend(1u32.to_le_bytes());
    bam.extend(5u32.to_le_bytes());
    bam.extend(b"chr1\0");
    bam.extend(1_000u32.to_le_bytes());

    let mut reader = Reader::from_decompressed(Cursor::new(bam));
    let header = reader.read_header().unwrap();
    assert_eq!(
        header.to_sam_text(),
        b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@CO\tno sq\n"
    );
    assert_eq!(header.reference_id(b"chr1"), Some(0));

    let mut writer = Writer::from_uncompressed(Vec::new());
    writer.write_header(&header).unwrap();
    let mut reader = Reader::from_decompressed(Cursor::new(writer.into_inner()));
    assert_eq!(reader.read_header().unwrap(), header);
}

/// Every record of a real BAM file (`OKAZAKI_TEST_BAM`) converts to SAM and back to the same
/// bytes, and formats to SAM text as its SAM record does.
#[test]
fn real_bam_converts_to_sam_and_back() {
    let Some(path) = std::env::var_os("OKAZAKI_TEST_BAM") else {
        return;
    };
    let mut reader = Reader::from_path(path).unwrap();
    let header = reader.read_header().unwrap();
    let mut record = Record::default();
    let mut sam_record = sam::Record::new();
    let (mut direct, mut via) = (Vec::new(), Vec::new());
    let mut n = 0u64;
    while reader.read_record(&mut record).unwrap() {
        let r = record.as_ref();
        r.to_sam_record_into(&header, &mut sam_record).unwrap();
        let back = RecordBuilder::from_sam_record(&sam_record, &header)
            .unwrap()
            .build()
            .unwrap();
        assert_eq!(back, record, "record {n}: {:?}", r.name());
        direct.clear();
        via.clear();
        r.format_sam_into(&header, &mut direct).unwrap();
        sam_record.format_into(&mut via);
        assert_eq!(direct, via, "record {n}");
        n += 1;
    }
    assert!(n > 0);
}
