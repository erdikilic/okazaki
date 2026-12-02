//! Typed genotypes, `RecordBuilder::from_record`, and header edits.

use std::io;

use okazaki_vcf::{Genotype, Header, Phasing, Reader, Record, RecordBuilder, Value, Writer};

const SAMPLE_VCF: &str = include_str!("data/sample.vcf");

fn read_sample() -> (Header, Vec<Record>) {
    let mut reader = Reader::new(SAMPLE_VCF.as_bytes());
    let header = reader.read_header().unwrap();
    let records = reader.records().collect::<io::Result<Vec<_>>>().unwrap();
    (header, records)
}

#[test]
fn sample_genotypes() {
    let (_, records) = read_sample();
    let gt = |r: usize, s: usize| records[r].samples().get(s).unwrap().genotype().unwrap();

    let g = gt(0, 1).unwrap();
    assert_eq!(g.ploidy(), 2);
    assert!(g.is_phased());
    assert_eq!(
        g.alleles().iter().map(|a| a.index).collect::<Vec<_>>(),
        [Some(1), Some(0)]
    );
    let g = gt(0, 2).unwrap();
    assert!(!g.is_phased());
    assert_eq!(g.alleles()[0].phasing, Phasing::Unphased);

    // A missing diploid call, a missing haploid call, and haploid calls.
    let g = gt(4, 2).unwrap();
    assert_eq!(
        g.alleles().iter().map(|a| a.index).collect::<Vec<_>>(),
        [None, None]
    );
    assert_eq!(gt(5, 1).unwrap().alleles()[0].index, None);
    assert_eq!(gt(6, 0).unwrap().to_string(), "0");
    assert_eq!(gt(7, 1).unwrap().to_string(), "./1");

    // Records without GT in FORMAT, and samples that omit it.
    let no_gt = Record::parse("1\t5\t.\tA\tC\t.\t.\t.\tDP\t7").unwrap();
    assert_eq!(no_gt.samples().get(0).unwrap().genotype().unwrap(), None);
    let bad = Record::parse("1\t5\t.\tA\tC\t.\t.\t.\tGT\t0/x").unwrap();
    let err = bad.samples().get(0).unwrap().genotype().unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);

    let g: Genotype = "0|1".parse().unwrap();
    assert_eq!(g, Genotype::parse("0|1").unwrap());
}

#[test]
fn from_record_builds_the_same_line() {
    let (_, records) = read_sample();
    for record in &records {
        let built = RecordBuilder::from_record(record).unwrap().build().unwrap();
        assert_eq!(built.as_str(), record.as_str());
    }
    // Canonical POS and QUAL.
    let record = Record::parse("1\t0100\t.\tA\tC\t29.50\t.\t.").unwrap();
    let built = RecordBuilder::from_record(&record)
        .unwrap()
        .build()
        .unwrap();
    assert_eq!(built.as_str(), "1\t100\t.\tA\tC\t29.5\t.\t.");

    let record = Record::parse("1\tx\t.\tA\tC\t.\t.\t.").unwrap();
    let err = RecordBuilder::from_record(&record).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
}

#[test]
fn builder_info_edits() {
    let (_, records) = read_sample();
    let built = RecordBuilder::from_record(&records[0])
        .unwrap()
        .set_info("DP", Some(Value::Integer(99)))
        .set_info("XX", Some(Value::Flag))
        .remove_info("DB")
        .build()
        .unwrap();
    assert_eq!(built.info().as_str(), "NS=3;DP=99;AF=0.5;H2;XX");
}

#[test]
fn header_edits_and_sample_subsets() {
    let (mut header, records) = read_sample();
    let removed = header.remove_info("DB").unwrap();
    assert_eq!(removed.id, "DB");
    assert!(header.remove_info("DB").is_none());
    assert!(header.info("DB").is_none());
    assert!(header.remove_format("HQ").is_some());
    assert!(header.format("HQ").is_none());
    let text = header.to_text();
    assert!(!text.contains("ID=DB,"));
    assert!(!text.contains("ID=HQ,"));

    let indices = header.subset_samples(&["NA00003", "NA00001"]).unwrap();
    assert_eq!(indices, [2, 0]);
    assert_eq!(header.samples(), ["NA00003", "NA00001"]);
    for names in [&["NA00009"][..], &["NA00001", "NA00001"]] {
        let mut h = header.clone();
        let err = h.subset_samples(names).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
        assert_eq!(h, header);
    }

    let mut writer = Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    let subset = RecordBuilder::from_record(&records[0])
        .unwrap()
        .select_samples(&indices)
        .unwrap()
        .build()
        .unwrap();
    writer.write_record(&subset).unwrap();
    let out = String::from_utf8(writer.into_inner()).unwrap();
    assert!(
        out.ends_with("\tGT:GQ:DP:HQ\t1/1:43:5:.,.\t0|0:48:1:51,51\n"),
        "{out}"
    );

    let err = RecordBuilder::from_record(&records[0])
        .unwrap()
        .select_samples(&[3])
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
}
