//! Binary BCF record editing compared with bcftools 1.24 and htslib.
//!
//! `data/cohort.view-s.vcf` and `data/cohort.view-I-s.vcf` are the output of
//! `bcftools view --no-version [-I] -s s3,s1,s8 data/cohort.vcf`, and
//! `data/polyploid.view-s.vcf` of `bcftools view --no-version -s s2,s1 data/polyploid.vcf`.

mod common;

use std::io;

use common::okazaki_records;
use okazaki_vcf::{Header, Record, Region, bcf};

const COHORT_BCF: &[u8] = include_bytes!("data/cohort.bcf");
const VIEW_S: &[u8] = include_bytes!("data/cohort.view-s.vcf");
const VIEW_I_S: &[u8] = include_bytes!("data/cohort.view-I-s.vcf");
const POLYPLOID: &[u8] = include_bytes!("data/polyploid.vcf");
const POLYPLOID_VIEW_S: &[u8] = include_bytes!("data/polyploid.view-s.vcf");

fn first_record_bytes() -> (Header, Vec<u8>, Vec<u8>) {
    let mut reader = bcf::Reader::new(COHORT_BCF);
    let header = reader.read_header().unwrap();
    let rec = reader.read_record_ref().unwrap().unwrap();
    (
        header,
        rec.shared_bytes().to_vec(),
        rec.indiv_bytes().to_vec(),
    )
}

/// Applies `edit` to every record of `bcf` and returns the edited file, written under `header`.
fn edit_all(
    bcf_data: &[u8],
    header: &Header,
    edit: impl Fn(bcf::RecordEditor<'_>) -> bcf::RecordEditor<'_>,
) -> Vec<u8> {
    let dicts = bcf::BcfDicts::new(header).unwrap();
    let mut reader = bcf::Reader::new(bcf_data);
    reader.read_header().unwrap();
    let mut writer = bcf::Writer::new(Vec::new());
    writer.write_header(header).unwrap();
    while let Some(rec) = reader.read_record_ref().unwrap() {
        let edited = edit(bcf::RecordEditor::new(rec, &dicts)).build().unwrap();
        writer.write_owned(&edited).unwrap();
    }
    writer.finish().unwrap()
}

fn to_bcf(vcf: &[u8]) -> Vec<u8> {
    let (header, records) = okazaki_records(vcf);
    let mut writer = bcf::Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    for record in &records {
        writer.write_record(record).unwrap();
    }
    writer.finish().unwrap()
}

fn decoded_lines(bcf_data: &[u8]) -> (Header, Vec<String>) {
    let (header, records) = common::bcf_records(bcf_data);
    (header, records.iter().map(ToString::to_string).collect())
}

fn expected_lines(vcf: &[u8]) -> (Header, Vec<String>) {
    let (header, records) = okazaki_records(vcf);
    (header, records.iter().map(ToString::to_string).collect())
}

#[test]
fn write_raw_record_checks_samples_against_the_header() {
    let (header, shared, indiv) = first_record_bytes();
    let dicts = bcf::BcfDicts::new(&header).unwrap();
    let rec = bcf::RecordRef::parse(&shared, &indiv).unwrap();
    let subset = bcf::RecordEditor::new(rec, &dicts)
        .subset_samples(&[2, 0])
        .build()
        .unwrap();
    let mut writer = bcf::Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    let err = writer
        .write_raw_record(subset.shared(), subset.indiv())
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    // Malformed site data is rejected too.
    let err = writer.write_raw_record(&shared[..30], &indiv).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    // The full record is accepted.
    writer.write_raw_record(&shared, &indiv).unwrap();
    assert_eq!(
        writer.write_owned(&subset).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
}

#[test]
fn subset_matches_bcftools_view_with_and_without_ac_an_update() {
    let mut reader = bcf::Reader::new(COHORT_BCF);
    let mut header = reader.read_header().unwrap();
    let samples = header.subset_samples(&["s3", "s1", "s8"]).unwrap();

    let updated = edit_all(COHORT_BCF, &header, |e| {
        e.subset_samples(&samples).set_update_ac_an(true)
    });
    let (out_header, lines) = decoded_lines(&updated);
    let (view_header, view_lines) = expected_lines(VIEW_S);
    assert_eq!(out_header.samples(), view_header.samples());
    assert_eq!(lines, view_lines);

    let kept = edit_all(COHORT_BCF, &header, |e| e.subset_samples(&samples));
    assert_eq!(decoded_lines(&kept).1, expected_lines(VIEW_I_S).1);
}

#[test]
fn ac_an_update_counts_allele_copies_of_polyploid_genotypes() {
    let data = to_bcf(POLYPLOID);
    let mut header = bcf::Reader::new(data.as_slice()).read_header().unwrap();
    let samples = header.subset_samples(&["s2", "s1"]).unwrap();
    let updated = edit_all(&data, &header, |e| {
        e.subset_samples(&samples).set_update_ac_an(true)
    });
    assert_eq!(
        decoded_lines(&updated).1,
        expected_lines(POLYPLOID_VIEW_S).1
    );
}

#[test]
fn ac_an_update_needs_the_header_definitions() {
    let mut header = Header::parse(
        b"##fileformat=VCFv4.3\n##contig=<ID=chr1>\n\
          ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n",
    )
    .unwrap();
    let mut writer = bcf::Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    writer
        .write_record(&Record::parse("chr1\t5\t.\tA\tG\t.\t.\t.\tGT\t0/1\t1/1").unwrap())
        .unwrap();
    let data = writer.finish().unwrap();

    let dicts = bcf::BcfDicts::new(&header).unwrap();
    let mut reader = bcf::Reader::new(data.as_slice());
    reader.read_header().unwrap();
    let rec = reader.read_record_ref().unwrap().unwrap();
    let err = bcf::RecordEditor::new(rec, &dicts)
        .set_update_ac_an(true)
        .build()
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);

    header.add_ac_an_definitions().unwrap();
    assert_eq!(
        header.to_text().lines().rev().nth(1),
        Some(
            "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">"
        )
    );
    let updated = edit_all(&data, &header, |e| e.set_update_ac_an(true));
    assert_eq!(
        decoded_lines(&updated).1,
        ["chr1\t5\t.\tA\tG\t.\t.\tAC=3;AN=4\tGT\t0/1\t1/1"]
    );
}

#[test]
fn end_edits_recompute_rlen_as_htslib() {
    // bcftools annotate -c INFO/END=5000 on chr1:100 gives rlen 4901 (bcftools query %END
    // prints 5000), and removing END=310 from chr1:300 gives rlen 1 (%END 300).
    let (header, _) = okazaki_records(include_bytes!("data/cohort.vcf"));
    let edited = edit_all(COHORT_BCF, &header, |e| match e.clone().build().unwrap() {
        r if r.record_ref().unwrap().pos_1based() == 100 => e.set_info_ints("END", [Some(5000)]),
        r if r.record_ref().unwrap().pos_1based() == 300 => e.remove_info("END"),
        _ => e,
    });
    let mut reader = bcf::Reader::new(edited.as_slice());
    reader.read_header().unwrap();
    let mut rlens = Vec::new();
    while let Some(rec) = reader.read_record_ref().unwrap() {
        rlens.push((rec.pos_1based(), rec.rlen()));
    }
    assert_eq!(rlens[0], (100, 4901));
    assert_eq!(rlens[2], (300, 1));

    // Indexed while written, the edited record is found by a query of its new extent.
    let dicts = bcf::BcfDicts::new(&header).unwrap();
    let mut reader = bcf::Reader::new(COHORT_BCF);
    reader.read_header().unwrap();
    let mut writer = bcf::WriterBuilder::new()
        .set_index(true)
        .build_from_writer(Vec::new())
        .unwrap();
    writer.write_header(&header).unwrap();
    while let Some(rec) = reader.read_record_ref().unwrap() {
        let mut e = bcf::RecordEditor::new(rec, &dicts);
        if rec.pos_1based() == 100 {
            e = e.set_info_ints("END", [Some(5000)]);
        }
        writer.write_owned(&e.build().unwrap()).unwrap();
    }
    let (data, index) = writer.finish_with_index().unwrap();
    let mut indexed = bcf::IndexedReader::new(io::Cursor::new(data), index).unwrap();
    indexed.read_header().unwrap();
    let region: Region = "chr1:4000-4000".parse().unwrap();
    let hits: Vec<Record> = indexed
        .query(&region)
        .unwrap()
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(hits.len(), 1);
    assert_eq!(hits[0].position().unwrap(), 100);
}

#[test]
fn edits_are_checked_against_the_header() {
    let (header, shared, indiv) = first_record_bytes();
    let dicts = bcf::BcfDicts::new(&header).unwrap();
    let rec = bcf::RecordRef::parse(&shared, &indiv).unwrap();
    let dp = dicts.string_id("DP").unwrap();
    let fails: Vec<bcf::RecordEditor<'_>> = vec![
        bcf::RecordEditor::new(rec, &dicts).add_filter("NoSuchFilter"),
        bcf::RecordEditor::new(rec, &dicts).set_filters(&["PASS", "DP"]),
        bcf::RecordEditor::new(rec, &dicts).add_filter_id(dp),
        bcf::RecordEditor::new(rec, &dicts).set_info_floats("DP", [Some(1.5)]),
        bcf::RecordEditor::new(rec, &dicts).set_info_ints("SOMATIC", [Some(1)]),
        bcf::RecordEditor::new(rec, &dicts).set_info_flag("NOPE"),
        bcf::RecordEditor::new(rec, &dicts).set_info_str("GT", "x"),
        bcf::RecordEditor::new(rec, &dicts).set_info_ints("DP", [Some(i32::MIN)]),
        bcf::RecordEditor::new(rec, &dicts).set_info_ints("DP", [Some(i32::MIN + 1)]),
        bcf::RecordEditor::new(rec, &dicts).set_info_ints_by_id(dp, [Some(i32::MIN + 7)]),
        bcf::RecordEditor::new(rec, &dicts).subset_samples(&[8]),
    ];
    for (i, editor) in fails.into_iter().enumerate() {
        assert_eq!(
            editor.build().unwrap_err().kind(),
            io::ErrorKind::InvalidInput,
            "{i}"
        );
    }
    let ok = bcf::RecordEditor::new(rec, &dicts)
        .set_info_ints("DP", [Some(i32::MIN + 8)])
        .build()
        .unwrap();
    let value = ok.record_ref().unwrap().info_raw(dp).unwrap().as_i32();
    assert_eq!(value, Some(i32::MIN + 8));
}

#[test]
fn add_filter_follows_htslib() {
    let (header, shared, indiv) = first_record_bytes();
    let dicts = bcf::BcfDicts::new(&header).unwrap();
    let rec = bcf::RecordRef::parse(&shared, &indiv).unwrap();
    let low = dicts.string_id("LowQual").unwrap();
    let filters = |e: bcf::RecordEditor<'_>| -> Vec<i32> {
        e.build()
            .unwrap()
            .record_ref()
            .unwrap()
            .filter_ids()
            .collect()
    };
    // The record is PASS: another filter replaces it, PASS again replaces every filter.
    assert_eq!(filters(bcf::RecordEditor::new(rec, &dicts)), [0]);
    let e = bcf::RecordEditor::new(rec, &dicts).add_filter("LowQual");
    assert_eq!(filters(e.clone()), [low]);
    assert_eq!(filters(e.clone().add_filter("LowQual")), [low]);
    assert_eq!(filters(e.add_filter("PASS")), [0]);
    assert_eq!(
        filters(bcf::RecordEditor::new(rec, &dicts).set_filters::<&str>(&[])),
        Vec::<i32>::new()
    );
}

#[test]
fn editor_validates_info_strings_and_recomputes_gvcf_rlen_on_subset() {
    let vcf = concat!(
        "##fileformat=VCFv4.3\n",
        "##contig=<ID=chr1,length=10000>\n",
        "##ALT=<ID=NON_REF,Description=\"Non-ref\">\n",
        "##INFO=<ID=NOTE,Number=1,Type=String,Description=\"Note\">\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
        "##FORMAT=<ID=LEN,Number=1,Type=Integer,Description=\"Block length\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n",
        "chr1\t100\t.\tA\t<NON_REF>\t.\tPASS\t.\tGT:LEN\t0/0:100\t0/0:5\n",
    );
    let mut reader = okazaki_vcf::Reader::new(io::Cursor::new(vcf));
    let header = reader.read_header().unwrap();
    let mut rec = Record::default();
    assert!(reader.read_record(&mut rec).unwrap());

    let mut writer = bcf::Writer::from_uncompressed(Vec::new());
    writer.write_header(&header).unwrap();
    writer.write_record(&rec).unwrap();
    let raw = writer.into_inner();

    let mut bcf_reader = bcf::Reader::from_decompressed(raw.as_slice());
    let bcf_header = bcf_reader.read_header().unwrap();
    let dicts = bcf::BcfDicts::new(&bcf_header).unwrap();
    let rec_ref = bcf_reader.read_record_ref().unwrap().unwrap();
    assert_eq!(rec_ref.rlen(), 100);

    for bad in [&b"a\tb"[..], b"a\nb", b"a\rb", b"a\0b", b"\xff"] {
        let err = bcf::RecordEditor::new(rec_ref, &dicts)
            .set_info_str("NOTE", bad)
            .build()
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "{bad:?}");
    }

    let subset_s2 = bcf::RecordEditor::new(rec_ref, &dicts)
        .subset_samples(&[1])
        .build()
        .unwrap();
    assert_eq!(subset_s2.record_ref().unwrap().rlen(), 5);

    let subset_none = bcf::RecordEditor::new(rec_ref, &dicts)
        .subset_samples(&[])
        .build()
        .unwrap();
    assert_eq!(subset_none.record_ref().unwrap().rlen(), 1);
}
