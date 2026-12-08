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
    // Omitted trailing fields are stored as missing values; leading `|` on `|0/1` round-trips.
    let (_, records) = okazaki_records(vcf.as_bytes());
    assert_eq!(
        decoded[0].as_str(),
        records[0].as_str().replace("\t.:.\t1", "\t.:.:.\t1:.:.")
    );
    assert_eq!(decoded[1].as_str(), records[1].as_str());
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
    // A key without a value is stored with no values, as htslib stores it.
    writer
        .write_record(&record("c0\t1\t.\tA\t.\t.\t.\tDP;FL\tGT\t0"))
        .unwrap();
}

#[test]
fn genotype_phasing_and_vcf_4_4_round_trip_through_bcf() {
    let vcf = concat!(
        "##fileformat=VCFv4.4\n",
        "##contig=<ID=c0>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\ts4\n",
        "c0\t10\t.\tA\tC\t.\tPASS\t.\tGT\t0|1\t.|.\t0\t|0/1\n",
        "c0\t11\t.\tA\tC\t.\tPASS\t.\tGT\t/0|1\t|.\t/0\t0|1/1\n",
    );
    let decoded = check_round_trip(vcf.as_bytes());
    let (_, records) = okazaki_records(vcf.as_bytes());
    assert_eq!(decoded, records);

    // Leading '+' on genotype allele is rejected.
    let (header, _) = okazaki_records(vcf.as_bytes());
    let mut writer = bcf::Writer::from_uncompressed(Vec::new());
    writer.write_header(&header).unwrap();
    let bad = Record::parse("c0\t10\t.\tA\tC\t.\tPASS\t.\tGT\t+0/1\t0/1\t0/1\t0/1").unwrap();
    assert_eq!(
        writer.write_record(&bad).unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );
}

#[test]
fn bcf_position_and_rlen_boundary_handling() {
    let header = Header::parse(
        b"##fileformat=VCFv4.3\n\
          ##contig=<ID=c0>\n\
          ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    )
    .unwrap();
    let rec_zero = Record::parse("c0\t0\t.\tN\t<DEL>\t.\t.\tEND=10").unwrap();
    let rec_max = Record::parse("c0\t2147483648\t.\tA\tC\t.\t.\t.").unwrap();
    let mut writer = bcf::Writer::from_uncompressed(Vec::new());
    writer.write_header(&header).unwrap();
    writer.write_record(&rec_zero).unwrap();
    writer.write_record(&rec_max).unwrap();
    let raw = writer.into_inner();

    let mut reader = bcf::Reader::from_decompressed(raw.as_slice());
    reader.read_header().unwrap();
    let got: Vec<Record> = reader.records().collect::<io::Result<_>>().unwrap();
    assert_eq!(got, [rec_zero, rec_max]);

    // POS = 2^31 + 1 and overflowing INFO/END are rejected without panicking.
    let mut writer = bcf::Writer::from_uncompressed(Vec::new());
    writer.write_header(&header).unwrap();
    for line in [
        "c0\t2147483649\t.\tA\tC\t.\t.\t.",
        "c0\t0\t.\tN\t<DEL>\t.\t.\tEND=18446744073709551615",
        "c0\t1\t.\tA\t<DEL>\t.\t.\tEND=18446744073709551615",
    ] {
        let rec = Record::parse(line).unwrap();
        assert_eq!(
            writer.write_record(&rec).unwrap_err().kind(),
            io::ErrorKind::InvalidData,
            "{line}"
        );
    }
}

#[test]
fn bcf_writer_validates_sample_count_with_missing_format_or_zero_samples() {
    let header_with_sample = Header::parse(
        b"##fileformat=VCFv4.3\n\
          ##contig=<ID=c0>\n\
          ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n",
    )
    .unwrap();
    let mut writer = bcf::Writer::from_uncompressed(Vec::new());
    writer.write_header(&header_with_sample).unwrap();

    // Sites-only record (n_fmt == 0 && samples.is_empty()) is allowed.
    writer
        .write_record(&Record::parse("c0\t1\t.\tA\tC\t.\t.\t.").unwrap())
        .unwrap();
    // FORMAT = `.` with matching sample count is allowed.
    writer
        .write_record(&Record::parse("c0\t2\t.\tA\tC\t.\t.\t.\t.\t.").unwrap())
        .unwrap();
    // FORMAT = `.` with mismatched sample count is rejected.
    let bad = Record::parse("c0\t3\t.\tA\tC\t.\t.\t.\t.\t.\t.").unwrap();
    assert_eq!(
        writer.write_record(&bad).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );

    // Header with 0 samples rejects records with FORMAT keys or extra sample columns.
    let header_no_samples = Header::parse(
        b"##fileformat=VCFv4.3\n\
          ##contig=<ID=c0>\n\
          ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    )
    .unwrap();
    let mut writer = bcf::Writer::from_uncompressed(Vec::new());
    writer.write_header(&header_no_samples).unwrap();
    for line in [
        "c0\t1\t.\tA\tC\t.\t.\t.\tGT",
        "c0\t1\t.\tA\tC\t.\t.\t.\tGT\t0/1",
        "c0\t1\t.\tA\tC\t.\t.\t.\t.\t.",
    ] {
        let rec = Record::parse(line).unwrap();
        assert_eq!(
            writer.write_record(&rec).unwrap_err().kind(),
            io::ErrorKind::InvalidInput,
            "{line}"
        );
    }
}

/// Header and flag handling compared with bcftools 1.24.
#[test]
fn header_and_flag_handling_match_htslib() {
    // The first of duplicate definitions wins; a FORMAT flag is accepted in the header.
    let header = Header::parse(
        b"##fileformat=VCFv4.2\n\
          ##contig=<ID=1>\n\
          ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"first\">\n\
          ##INFO=<ID=DP,Number=1,Type=String,Description=\"second\">\n\
          ##INFO=<ID=DB,Number=0,Type=Flag,Description=\"d\">\n\
          ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
          ##FORMAT=<ID=FL,Number=0,Type=Flag,Description=\"f\">\n\
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
    )
    .unwrap();
    assert_eq!(header.info("DP").unwrap().description, "first");
    assert_eq!(
        header
            .records()
            .iter()
            .filter(|r| r.key() == "INFO" && r.id() == Some("DP"))
            .count(),
        1
    );

    // A value given to a flag survives BCF as in htslib; POS=0 with END=10 stores rlen 11.
    let records = [
        Record::parse("1\t1\t.\tA\tC\t.\t.\tDB=1\tGT\t0/1").unwrap(),
        Record::parse("1\t2\t.\tA\tC\t.\t.\tDB\tGT\t0/1").unwrap(),
    ];
    let mut writer = bcf::Writer::from_uncompressed(Vec::new());
    writer.write_header(&header).unwrap();
    for r in &records {
        writer.write_record(r).unwrap();
    }
    let raw = writer.into_inner();
    let mut reader = bcf::Reader::from_decompressed(raw.as_slice());
    reader.read_header().unwrap();
    let got: Vec<Record> = reader.records().collect::<io::Result<_>>().unwrap();
    assert_eq!(got, records);

    // A FORMAT flag used in a record cannot be stored, as in htslib.
    let mut writer = bcf::Writer::from_uncompressed(Vec::new());
    writer.write_header(&header).unwrap();
    let flagged = Record::parse("1\t1\t.\tA\tC\t.\t.\t.\tGT:FL\t0/1:1").unwrap();
    assert_eq!(
        writer.write_record(&flagged).unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );

    let header = Header::parse(
        b"##fileformat=VCFv4.3\n\
          ##contig=<ID=c0>\n\
          ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    )
    .unwrap();
    let mut writer = bcf::Writer::from_uncompressed(Vec::new());
    writer.write_header(&header).unwrap();
    writer
        .write_record(&Record::parse("c0\t0\t.\tN\t<DEL>\t.\t.\tEND=10").unwrap())
        .unwrap();
    let raw = writer.into_inner();
    let header_len = u32::from_le_bytes(raw[5..9].try_into().unwrap()) as usize;
    let rec = &raw[9 + header_len..];
    // l_shared, l_indiv, CHROM, POS, then rlen.
    assert_eq!(i32::from_le_bytes(rec[16..20].try_into().unwrap()), 11);
}

/// INFO keys written without a value and empty FORMAT strings, read and written as bcftools 1.24
/// handles them. `data/empty_values.bcf` is `bcftools view -Ob` of `VCF`.
#[test]
fn info_keys_without_values_and_empty_strings_match_bcftools() {
    const VCF: &str = concat!(
        "##fileformat=VCFv4.3\n",
        "##contig=<ID=chr1,length=1000>\n",
        "##INFO=<ID=S,Number=1,Type=String,Description=\"x\">\n",
        "##INFO=<ID=N,Number=1,Type=Integer,Description=\"x\">\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"x\">\n",
        "##FORMAT=<ID=FS,Number=1,Type=String,Description=\"x\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n",
        "chr1\t10\t.\tA\tG\t.\t.\tS;N\tGT:FS\t0/1:\t./.:ab\n",
        "chr1\t11\t.\tA\tG\t.\t.\tS=\tGT\t0/1\t1/1\n",
    );
    // `bcftools view -H empty_values.bcf`.
    let expected = [
        "chr1\t10\t.\tA\tG\t.\t.\tS;N\tGT:FS\t0/1:\t./.:ab",
        "chr1\t11\t.\tA\tG\t.\t.\tS\tGT\t0/1\t1/1",
    ];
    let lines = |records: Vec<Record>| -> Vec<String> {
        records.iter().map(|r| r.as_str().to_owned()).collect()
    };
    let (_, theirs) = bcf_records(include_bytes!("data/empty_values.bcf"));
    assert_eq!(lines(theirs), expected);

    let (header, records) = okazaki_records(VCF.as_bytes());
    let mut writer = bcf::Writer::from_uncompressed(Vec::new());
    writer.write_header(&header).unwrap();
    for record in &records {
        writer.write_record(record).unwrap();
    }
    let raw = writer.into_inner();
    // The INFO keys are stored with no values: `11 01 00 11 02 00`, as bcftools stores them.
    assert!(
        raw.windows(6)
            .any(|w| w == [0x11, 0x01, 0x00, 0x11, 0x02, 0x00])
    );
    let mut reader = bcf::Reader::from_decompressed(raw.as_slice());
    reader.read_header().unwrap();
    let ours: Vec<Record> = reader.records().collect::<io::Result<_>>().unwrap();
    assert_eq!(lines(ours), expected);
}

#[test]
fn indexed_bcf_writer_rejects_out_of_range_chrom() {
    let header = Header::parse(
        b"##fileformat=VCFv4.3\n\
          ##contig=<ID=chr1,length=1000>\n\
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    )
    .unwrap();
    let mut plain = bcf::Writer::from_uncompressed(Vec::new());
    plain.write_header(&header).unwrap();
    plain
        .write_record(&Record::parse("chr1\t10\t.\tA\tC\t.\t.\t.").unwrap())
        .unwrap();
    let raw = plain.into_inner();
    let mut reader = bcf::Reader::from_decompressed(raw.as_slice());
    reader.read_header().unwrap();
    let rec = reader.read_record_ref().unwrap().unwrap();
    let base_shared = rec.shared_bytes().to_vec();
    let base_indiv = rec.indiv_bytes().to_vec();

    for bad_chrom in [-1i32, 1i32] {
        let mut shared = base_shared.clone();
        shared[0..4].copy_from_slice(&bad_chrom.to_le_bytes());
        let bad_ref = bcf::RecordRef::parse(&shared, &base_indiv).unwrap();
        let mut writer = bcf::WriterBuilder::new()
            .set_index(true)
            .build_from_writer(Vec::new())
            .unwrap();
        writer.write_header(&header).unwrap();
        let err = writer.write_record_ref(&bad_ref).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData, "chrom={bad_chrom}");
    }
}
