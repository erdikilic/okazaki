//! `ReaderBuilder` settings: read name prefixes from paths and set prefixes.

use okazaki_cram::{Reader, ReaderBuilder, Record, WriterBuilder};
use okazaki_sam::{Flags, Header};

#[test]
fn generated_read_names_use_the_file_name_or_the_set_prefix() {
    let name = format!("okazaki-cram-test-{}-names.cram", std::process::id());
    let path = std::env::temp_dir().join(&name);
    let mut writer = WriterBuilder::new()
        .set_preserve_read_names(false)
        .build_from_path(&path)
        .unwrap();
    writer.write_header(&Header::new()).unwrap();
    writer
        .write_record(&Record {
            name: b"r1".to_vec(),
            flags: Flags::UNMAPPED,
            sequence: b"ACGT".to_vec(),
            ..Record::default()
        })
        .unwrap();
    writer.finish().unwrap();

    let first_name = |mut reader: Reader<_>| {
        reader.read_header().unwrap();
        let mut record = Record::default();
        assert!(reader.read_record(&mut record).unwrap());
        record.name
    };
    assert_eq!(
        first_name(Reader::from_path(&path).unwrap()),
        format!("{name}:1").into_bytes()
    );
    let reader = ReaderBuilder::new()
        .set_name_prefix("sample")
        .build_from_path(&path)
        .unwrap();
    assert_eq!(first_name(reader), b"sample:1");
    assert_eq!(
        first_name(
            ReaderBuilder::new()
                .build_from_reader(std::io::BufReader::new(std::fs::File::open(&path).unwrap()))
        ),
        b"cram:1"
    );
    std::fs::remove_file(&path).unwrap();
}

#[test]
fn reader_header_is_populated_after_read_header() {
    let mut header = Header::new();
    header.add_reference("chr1", 1000).unwrap();
    let mut writer = okazaki_cram::Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    let cram = writer.finish().unwrap();

    let mut reader = Reader::new(cram.as_slice());
    assert!(reader.header().is_none());
    let parsed = reader.read_header().unwrap();
    assert_eq!(reader.header(), Some(&parsed));
    assert_eq!(reader.header().unwrap().references().len(), 1);
}
