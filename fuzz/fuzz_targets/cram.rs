//! Decodes arbitrary bytes as CRAM and, when decoding succeeds, passes the records through the
//! CRAM writer (versions 3.0 and 3.1) and the reader twice in succession. The second and third
//! decodings must agree: records that have been through the writer once come back unchanged
//! from another write and decode.
#![no_main]

use libfuzzer_sys::fuzz_target;
use okazaki_cram::{Reader, Record, Version, WriterBuilder};
use okazaki_sam::Header;

fn decode(data: &[u8]) -> Option<(Header, Vec<Record>)> {
    let mut reader = Reader::new(data);
    let header = reader.read_header().ok()?;
    let records = reader.records().collect::<std::io::Result<Vec<_>>>().ok()?;
    Some((header, records))
}

fn encode(header: &Header, records: &[Record], version: Version) -> Option<Vec<u8>> {
    let mut writer = WriterBuilder::default()
        .set_version(version)
        .set_records_per_slice(7)
        .set_slices_per_container(2)
        .build_from_writer(Vec::new())
        .ok()?;
    writer.write_header(header).ok()?;
    for r in records {
        writer.write_record(r).ok()?;
    }
    writer.finish().ok()
}

fuzz_target!(|data: &[u8]| {
    let Some((header, records)) = decode(data) else {
        return;
    };
    for version in [Version::V3_0, Version::V3_1] {
        // Records that the writer rejects, such as references outside the header, are not checked.
        let Some(first) = encode(&header, &records, version) else {
            continue;
        };
        let (_, decoded) = decode(&first).expect("a written file decodes");
        assert_eq!(decoded.len(), records.len());
        let second = encode(&header, &decoded, version).expect("decoded records are written");
        let (_, again) = decode(&second).expect("a written file decodes");
        assert_eq!(again, decoded);
    }
});
