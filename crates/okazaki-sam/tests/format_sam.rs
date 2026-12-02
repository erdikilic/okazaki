//! Writing records through the `FormatSam` trait.

use okazaki_sam::{FormatSam, Header, Record, Writer};

#[test]
fn writer_writes_format_sam_records() {
    let mut header = Header::new();
    header.add_reference("chr1", 100).unwrap();
    let mut record = Record::new();
    record.name = b"r".to_vec();
    record.reference_name = Some(b"chr1".to_vec());
    record.alignment_start = Some(5);

    let mut expected = Vec::new();
    record.format_sam_into(&header, &mut expected).unwrap();
    let mut writer = Writer::new(Vec::new());
    writer.write_alignment_record(&header, &record).unwrap();
    writer.write_record(&record).unwrap();
    assert_eq!(writer.into_inner(), [expected.clone(), expected].concat());
}
