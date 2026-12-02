//! Parses arbitrary bytes as FASTA and as a `.fai` index, and fetches regions through an index
//! built from the input.
#![no_main]

use std::io::Cursor;

use libfuzzer_sys::fuzz_target;
use okazaki_fasta::{IndexedReader, Reader, Record, Region, Writer, fai};

fuzz_target!(|data: &[u8]| {
    let mut reader = Reader::new(Cursor::new(data));
    let mut writer = Writer::new(Vec::new());
    let mut record = Record::default();
    while let Ok(true) = reader.read_record(&mut record) {
        let rec = record.as_ref();
        let _ = (rec.id(), rec.description(), rec.gc_count());
        let _ = writer.write_record(rec);
    }

    if let Ok(index) = fai::Index::read(Cursor::new(data)) {
        let mut out = Vec::new();
        let _ = index.write(&mut out);
        if let Some(first) = index.records().first() {
            let text = String::from_utf8_lossy(&first.name);
            let _ = Region::parse_with(&text, |n| index.get(n.as_bytes()).is_some());
        }
    }

    if let Ok(index) = fai::Index::build(Cursor::new(data)) {
        let names: Vec<Vec<u8>> = index.records().iter().map(|r| r.name.clone()).collect();
        let mut indexed = IndexedReader::new(Cursor::new(data), index);
        let mut bases = Vec::new();
        for (i, name) in names.iter().enumerate() {
            let _ = indexed.fetch_into(name, i as u64, i as u64 * 7 + 3, &mut bases);
            if let Ok(name) = std::str::from_utf8(name)
                && let Ok(region) = Region::new(name, i as u64 + 1..=i as u64 * 7 + 3)
            {
                let _ = indexed.query(&region);
            }
        }
    }
});
