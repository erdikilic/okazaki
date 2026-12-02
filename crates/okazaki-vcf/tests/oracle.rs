//! VCF reading and writing of the test fixture, plain and compressed.

mod common;

use std::io::{Cursor, Write};

use common::*;
use okazaki_vcf::{Reader, Record, Writer};

#[test]
fn fixture_header_and_records_are_read() {
    let (header, records) = okazaki_records(FIXTURE);
    assert_eq!(header.samples(), ["NA00001", "NA00002", "NA00003"]);
    assert_eq!(header.filters().len(), 2);
    assert_eq!(header.contigs()[0].length, Some(62_435_964));
    let lines: Vec<&[u8]> = FIXTURE.split(|&b| b == b'\n').collect();
    let count = |prefix: &[u8]| lines.iter().filter(|l| l.starts_with(prefix)).count();
    assert_eq!(header.infos().len(), count(b"##INFO="));
    assert_eq!(header.formats().len(), count(b"##FORMAT="));
    let data_lines = lines
        .iter()
        .filter(|l| !l.is_empty() && !l.starts_with(b"#"))
        .count();
    assert_eq!(records.len(), data_lines);
}

#[test]
fn writer_round_trips_the_fixture() {
    let (header, records) = okazaki_records(FIXTURE);
    let mut writer = Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    for record in &records {
        writer.write_record(record).unwrap();
    }
    assert_eq!(writer.into_inner(), FIXTURE);
}

#[test]
fn reads_bgzf_and_gzip_vcf() {
    let dir = TempDir::new("compressed");
    let mut bgzf = okazaki_bgzf::Writer::new(Vec::new());
    bgzf.write_all(FIXTURE).unwrap();
    let bgzf = bgzf.finish().unwrap();
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    gz.write_all(FIXTURE).unwrap();
    let gz = gz.finish().unwrap();

    let expected = okazaki_records(FIXTURE);
    for (name, data) in [("a.vcf", FIXTURE), ("a.vcf.gz", &bgzf), ("b.vcf.gz", &gz)] {
        let path = dir.path(name);
        std::fs::write(&path, data).unwrap();
        let mut reader = Reader::from_path(&path).unwrap();
        let header = reader.read_header().unwrap();
        assert_eq!(header, expected.0);
        let mut record = Record::default();
        let mut records = Vec::new();
        while reader.read_record(&mut record).unwrap() {
            records.push(record.clone());
        }
        assert_eq!(records, expected.1, "{name}");
    }

    let mut reader = Reader::new(okazaki_bgzf::Reader::new(Cursor::new(bgzf)));
    assert_eq!(reader.read_header().unwrap(), expected.0);
}
