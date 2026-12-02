//! Parses arbitrary bytes as VCF text and as uncompressed BCF, reads every field of the decoded
//! records, and checks that the VCF records the BCF writer accepts decode again.
#![no_main]

use libfuzzer_sys::fuzz_target;
use okazaki_vcf::{Genotype, Header, Reader, Record, RecordBuilder, Writer, bcf};

fn exercise(header: &Header, record: &Record) {
    let _ = (
        record.chromosome(),
        record.position(),
        record.quality_score(),
    );
    let _ = (
        record.ids().count(),
        record.reference_bases(),
        record.alternate_bases().count(),
    );
    let _ = record.filters().map(Iterator::count);
    for (key, _) in record.info().iter() {
        let _ = record.info_value(header, key);
    }
    let keys: Vec<&str> = record.format().collect();
    for sample in record.samples().iter() {
        for key in &keys {
            let _ = sample.value(header, key);
        }
        if let Ok(Some(genotype)) = sample.genotype() {
            // Writing a parsed genotype and parsing it again gives the same genotype.
            assert_eq!(Genotype::parse(&genotype.to_string()).unwrap(), genotype);
        }
    }
    let _ = Record::parse(record.as_str());
    if let Ok(builder) = RecordBuilder::from_record(record) {
        let _ = builder.build();
    }
}

fuzz_target!(|data: &[u8]| {
    if let Ok(header) = Header::parse(data) {
        let _ = Header::parse(header.to_text().as_bytes());
    }

    let mut reader = Reader::new(data);
    if let Ok(header) = reader.read_header() {
        let mut writer = Writer::new(Vec::new());
        let _ = writer.write_header(&header);
        let mut bcf_writer = bcf::Writer::from_uncompressed(Vec::new());
        let bcf_header = bcf_writer.write_header(&header).is_ok();
        let mut encoded = 0;
        let mut record = Record::default();
        while let Ok(true) = reader.read_record(&mut record) {
            exercise(&header, &record);
            let _ = writer.write_record(&record);
            if bcf_header && bcf_writer.write_record(&record).is_ok() {
                encoded += 1;
            }
        }
        if bcf_header && Header::parse(header.to_text().as_bytes()).is_ok() {
            // Every record that the BCF writer accepts decodes again.
            let bcf = bcf_writer.into_inner();
            let mut reader = bcf::Reader::from_decompressed(bcf.as_slice());
            let header = reader
                .read_header()
                .expect("BCF header written by bcf::Writer");
            for _ in 0..encoded {
                assert!(
                    reader
                        .read_record(&mut record)
                        .expect("BCF record written by bcf::Writer")
                );
                exercise(&header, &record);
            }
            assert!(!reader.read_record(&mut record).unwrap());
        }
    }

    let mut reader = bcf::Reader::from_decompressed(data);
    if let Ok(header) = reader.read_header() {
        let mut record = Record::default();
        while let Ok(true) = reader.read_record(&mut record) {
            exercise(&header, &record);
        }
    }
});
