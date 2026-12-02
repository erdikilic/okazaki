//! BCF writer round trips: VCF records written as BCF are decoded by this crate and compared
//! with the VCF records.

mod common;

use std::io::{self, Read};

use common::*;
use okazaki_vcf::{Header, Record, bcf};

/// Writes `records` as BCF with this crate, BGZF-compressed or not.
fn okazaki_bcf(header: &Header, records: &[Record], compressed: bool) -> Vec<u8> {
    if compressed {
        let mut writer = bcf::Writer::new(Vec::new());
        writer.write_header(header).unwrap();
        for record in records {
            writer.write_record(record).unwrap();
        }
        writer.finish().unwrap()
    } else {
        let mut writer = bcf::Writer::from_uncompressed(Vec::new());
        writer.write_header(header).unwrap();
        for record in records {
            writer.write_record(record).unwrap();
        }
        writer.into_inner()
    }
}

/// Checks that VCF text survives a round trip through BCF written by this crate, compressed and
/// uncompressed, with the header unchanged and one decoded record per input record. Returns the
/// decoded records.
fn check_round_trip(vcf: &[u8]) -> Vec<Record> {
    let (header, records) = okazaki_records(vcf);
    let ours = okazaki_bcf(&header, &records, true);

    let (bcf_header, decoded) = bcf_records(&ours);
    assert_eq!(bcf_header, header);
    assert_eq!(decoded.len(), records.len());
    for (record, original) in decoded.iter().zip(&records) {
        assert_eq!(record.chromosome(), original.chromosome());
        assert_eq!(record.position().ok(), original.position().ok());
    }

    let plain = okazaki_bcf(&header, &records, false);
    let mut decompressed = Vec::new();
    okazaki_bgzf::Reader::new(ours.as_slice())
        .read_to_end(&mut decompressed)
        .unwrap();
    assert_eq!(plain, decompressed);
    let mut reader = bcf::Reader::from_decompressed(plain.as_slice());
    reader.read_header().unwrap();
    let mut record = Record::default();
    for expected in &decoded {
        assert!(reader.read_record(&mut record).unwrap());
        assert_eq!(&record, expected);
    }
    assert!(!reader.read_record(&mut record).unwrap());
    decoded
}

#[test]
fn fixture_round_trips_through_bcf() {
    check_round_trip(FIXTURE);
}

#[test]
fn generated_records_round_trip_through_bcf() {
    for seed in 1..=4 {
        let vcf = generated_vcf(seed, 600);
        let decoded = check_round_trip(&vcf);
        let (_, records) = okazaki_records(&vcf);
        assert_eq!(decoded, records, "seed {seed}");
    }
}

#[test]
fn round_trips_wide_vectors_and_unusual_genotypes() {
    let mut vcf = String::from(
        "##fileformat=VCFv4.4
##contig=<ID=c0,IDX=3>
##INFO=<ID=XS,Number=.,Type=Integer,Description=\"x\">
##INFO=<ID=XF,Number=.,Type=Float,Description=\"x\">
##INFO=<ID=XC,Number=.,Type=Character,Description=\"x\">
##INFO=<ID=MI,Number=1,Type=Integer,Description=\"x\">
##FILTER=<ID=lowq,Description=\"x\",IDX=40000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"x\">
##FORMAT=<ID=XI,Number=.,Type=Integer,Description=\"x\">
##FORMAT=<ID=XT,Number=1,Type=String,Description=\"x\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc
",
    );
    let xs: Vec<String> = (0..40).map(|i| (i * 997 - 20_000).to_string()).collect();
    let long = "x".repeat(300);
    vcf.push_str(&format!(
        "c0\t1\t.\tA\t.\t.\tlowq\tXS={};XF=.,1.5,-Inf,Inf;XC=a,b,.;MI=.\tGT:XI:XT\t\
         0/1|2:-2147483640,.:{long}\t.:.\t1\n",
        xs.join(",")
    ));
    vcf.push_str("c0\t2\tr1;r2\tAC\tA,<DEL>\t0\t.\t.\tGT\t60/61\t|0/1\t.\n");
    vcf.push_str("c0\t0\t.\t.\t.\t.\tPASS\t.\tGT:XT\t.\t1\t0/0\n");
    let decoded = check_round_trip(vcf.as_bytes());
    // Omitted trailing fields are stored as missing values, and the leading phase of `|0/1` is
    // stored but not printed by the decoder.
    let (_, records) = okazaki_records(vcf.as_bytes());
    assert_eq!(
        decoded[0].as_str(),
        records[0].as_str().replace("\t.:.\t1", "\t.:.:.\t1:.:.")
    );
    assert_eq!(
        decoded[1].as_str().replace("\t0/1\t", "\t|0/1\t"),
        records[1].as_str()
    );
    assert_eq!(
        decoded[2].as_str(),
        "c0\t0\t.\t.\t.\t.\tPASS\t.\tGT:XT\t.:.\t1:.\t0/0:."
    );
}

#[test]
fn rejects_records_the_header_cannot_encode() {
    let header = Header::parse(
        b"##fileformat=VCFv4.3\n\
          ##contig=<ID=c0>\n\
          ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"x\">\n\
          ##INFO=<ID=FL,Number=0,Type=Flag,Description=\"x\">\n\
          ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"x\">\n\
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n",
    )
    .unwrap();
    let record = |line: &str| Record::parse(line).unwrap();

    let mut writer = bcf::Writer::from_uncompressed(Vec::new());
    let err = writer
        .write_record(&record("c0\t1\t.\tA\t.\t.\t.\t."))
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    writer.write_header(&header).unwrap();
    let header_len = writer.get_ref().len();

    for (line, kind) in [
        ("c9\t1\t.\tA\t.\t.\t.\t.", io::ErrorKind::InvalidInput),
        ("c0\t1\t.\tA\t.\t.\tq10\t.", io::ErrorKind::InvalidInput),
        ("c0\t1\t.\tA\t.\t.\tDP\t.", io::ErrorKind::InvalidInput),
        ("c0\t1\t.\tA\t.\t.\t.\tXX=1", io::ErrorKind::InvalidInput),
        ("c0\t1\t.\tA\t.\t.\t.\tFL=1", io::ErrorKind::InvalidData),
        ("c0\t1\t.\tA\t.\t.\t.\tDP", io::ErrorKind::InvalidData),
        ("c0\t1\t.\tA\t.\t.\t.\tDP=x", io::ErrorKind::InvalidData),
        (
            "c0\t1\t.\tA\t.\t.\t.\tDP=-2147483641",
            io::ErrorKind::InvalidData,
        ),
        (
            "c0\t1\t.\tA\t.\t.\t.\t.\tGT\t0/x",
            io::ErrorKind::InvalidData,
        ),
        (
            "c0\t1\t.\tA\t.\t.\t.\t.\tGT\t0\t1",
            io::ErrorKind::InvalidInput,
        ),
        (
            "c0\t1\t.\tA\t.\t.\t.\t.\tAD\t1",
            io::ErrorKind::InvalidInput,
        ),
        (
            "c0\t3000000000\t.\tA\t.\t.\t.\t.",
            io::ErrorKind::InvalidData,
        ),
        ("c0\t1\t.\tA\t.\tq\t.\t.", io::ErrorKind::InvalidData),
    ] {
        let err = writer.write_record(&record(line)).unwrap_err();
        assert_eq!(err.kind(), kind, "{line}");
        assert_eq!(writer.get_ref().len(), header_len, "{line}");
    }
    writer
        .write_record(&record("c0\t1\t.\tA\t.\t.\t.\tDP=3;FL\tGT\t0"))
        .unwrap();
}
