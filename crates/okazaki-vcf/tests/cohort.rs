//! Cohort statistics compared with bcftools 1.24.
//!
//! `data/cohort.fill-tags.vcf` and `data/polyploid.fill-tags.vcf` are the output of
//! `bcftools +fill-tags --no-version <in> -- -t AN,AC,AF,MAF,HWE,ExcHet,NS,F_MISSING,AC_Het,
//! AC_Hom,AC_Hemi` on `data/cohort.vcf` and `data/polyploid.vcf` (without `HWE` and `ExcHet` for
//! the polyploid file, where bcftools stops with an error), and `data/cohort.bcf` is
//! `bcftools view -Ob data/cohort.vcf`.

mod common;

use std::io;

use common::okazaki_records;
use okazaki_vcf::{AlleleCounts, Header, Record, bcf};

const COHORT: &[u8] = include_bytes!("data/cohort.vcf");
const COHORT_BCF: &[u8] = include_bytes!("data/cohort.bcf");
const COHORT_TAGS: &[u8] = include_bytes!("data/cohort.fill-tags.vcf");
const POLYPLOID: &[u8] = include_bytes!("data/polyploid.vcf");
const POLYPLOID_TAGS: &[u8] = include_bytes!("data/polyploid.fill-tags.vcf");

/// Returns the values of INFO `key` of `record`: `None` if absent, `.` as `None` elements.
fn info_values(record: &Record, key: &str) -> Option<Vec<Option<f64>>> {
    let text = record.info().get(key)??;
    Some(
        text.split(',')
            .map(|v| (v != ".").then(|| v.parse().unwrap()))
            .collect(),
    )
}

fn assert_close(ours: &[Option<f64>], theirs: &[Option<f64>], what: &str) {
    assert_eq!(ours.len(), theirs.len(), "{what}: {ours:?} vs {theirs:?}");
    for (a, b) in ours.iter().zip(theirs) {
        match (a, b) {
            (Some(a), Some(b)) => assert!(
                (a - b).abs() <= 1e-5 * b.abs().max(1e-300),
                "{what}: {ours:?} vs {theirs:?}"
            ),
            (None, None) => {},
            _ => panic!("{what}: {ours:?} vs {theirs:?}"),
        }
    }
}

fn ints(values: Vec<u64>) -> Vec<Option<f64>> {
    values.into_iter().map(|v| Some(v as f64)).collect()
}

/// Compares `counts` with the tags bcftools wrote on `expected`. Records without `GT` get no
/// tags from bcftools.
fn assert_matches_fill_tags(counts: &AlleleCounts, expected: &Record, with_hwe: bool) {
    let pos = expected.position().unwrap();
    let Some(an) = info_values(expected, "AN") else {
        assert!(info_values(expected, "NS").is_none(), "{pos}");
        return;
    };
    let what = |tag: &str| format!("{tag} at {pos}");
    assert_close(&ints(vec![counts.an()]), &an, &what("AN"));
    assert_close(
        &ints(vec![counts.ns()]),
        &info_values(expected, "NS").unwrap(),
        &what("NS"),
    );
    assert_close(
        &[Some(counts.missing_rate())],
        &info_values(expected, "F_MISSING").unwrap(),
        &what("F_MISSING"),
    );
    let n_alt = counts.n_allele() - 1;
    if n_alt == 0 {
        for tag in ["AC", "AF", "MAF", "HWE", "ExcHet", "AC_Het"] {
            assert!(info_values(expected, tag).is_none(), "{}", what(tag));
        }
        assert_eq!(counts.maf(), None);
        return;
    }
    let af: Vec<Option<f64>> = (0..n_alt).map(|i| counts.af(i)).collect();
    assert_close(
        &ints(counts.ac()),
        &info_values(expected, "AC").unwrap(),
        &what("AC"),
    );
    assert_close(&af, &info_values(expected, "AF").unwrap(), &what("AF"));
    assert_close(
        &[counts.maf()],
        &info_values(expected, "MAF").unwrap(),
        &what("MAF"),
    );
    for (tag, ours) in [
        ("AC_Het", counts.ac_het()),
        ("AC_Hom", counts.ac_hom()),
        ("AC_Hemi", counts.ac_hemi()),
    ] {
        assert_close(
            &ints(ours),
            &info_values(expected, tag).unwrap(),
            &what(tag),
        );
    }
    if with_hwe {
        assert_close(
            &counts.hwe(),
            &info_values(expected, "HWE").unwrap(),
            &what("HWE"),
        );
        assert_close(
            &counts.exc_het(),
            &info_values(expected, "ExcHet").unwrap(),
            &what("ExcHet"),
        );
    }
}

#[test]
fn vcf_counts_match_bcftools_fill_tags() {
    for (input, tags, with_hwe) in [
        (COHORT, COHORT_TAGS, true),
        (POLYPLOID, POLYPLOID_TAGS, false),
    ] {
        let (_, records) = okazaki_records(input);
        let (_, expected) = okazaki_records(tags);
        assert_eq!(records.len(), expected.len());
        for (record, expected) in records.iter().zip(&expected) {
            let counts = record.allele_counts().unwrap();
            assert_matches_fill_tags(&counts, expected, with_hwe);
            assert_eq!(record.maf().unwrap(), counts.maf());
            if counts.an() > 0 || record.format().any(|k| k == "GT") {
                assert_eq!(record.missing_rate().unwrap(), counts.missing_rate());
            }
        }
    }
}

#[test]
fn bcf_counts_match_bcftools_fill_tags() {
    let (_, expected) = okazaki_records(COHORT_TAGS);
    let mut reader = bcf::Reader::new(COHORT_BCF);
    let dicts = bcf::BcfDicts::new(&reader.read_header().unwrap()).unwrap();
    let mut n = 0;
    while let Some(rec) = reader.read_record_ref().unwrap() {
        let counts = rec.allele_counts(&dicts).unwrap();
        assert_matches_fill_tags(&counts, &expected[n], true);
        assert_eq!(rec.maf(&dicts).unwrap(), counts.maf());
        n += 1;
    }
    assert_eq!(n, expected.len());
}

#[test]
fn polyploid_hwe_is_none_where_bcftools_stops() {
    let record = Record::parse("chr1\t1\t.\tA\tG,T\t.\t.\t.\tGT\t0/1/2\t0/0").unwrap();
    let counts = record.allele_counts().unwrap();
    assert_eq!(counts.hwe(), [None, None]);
    assert_eq!(counts.exc_het(), [None, None]);
}

#[test]
fn allele_index_beyond_alleles_is_rejected() {
    for gt in ["0/99999999999", "0/18446744073709551615", "0/2"] {
        let line = format!("chr1\t1\t.\tA\tG\t.\t.\t.\tGT\t{gt}");
        let err = Record::parse(&line).unwrap().allele_counts().unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{gt}");
        // F_MISSING reads the same allele counts, as the BCF form does.
        let err = Record::parse(&line).unwrap().missing_rate().unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{gt}");
    }
}

#[test]
fn af_of_an_allele_beyond_the_record_is_none() {
    let counts = Record::parse("chr1\t1\t.\tA\tG\t.\t.\t.\tGT\t0/1")
        .unwrap()
        .allele_counts()
        .unwrap();
    assert_eq!(counts.af(0), Some(0.5));
    assert_eq!(counts.af(1), None);
    assert_eq!(counts.af(usize::MAX), None);
}

#[test]
fn bcf_allele_index_beyond_alleles_is_rejected() {
    let header = Header::parse(
        b"##fileformat=VCFv4.3\n##contig=<ID=chr1>\n\
          ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n",
    )
    .unwrap();
    let mut writer = bcf::Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    writer
        .write_record(&Record::parse("chr1\t1\t.\tA\tG\t.\t.\t.\tGT\t0/1000000").unwrap())
        .unwrap();
    let data = writer.finish().unwrap();
    let mut reader = bcf::Reader::new(data.as_slice());
    let dicts = bcf::BcfDicts::new(&reader.read_header().unwrap()).unwrap();
    let rec = reader.read_record_ref().unwrap().unwrap();
    let err = rec.allele_counts(&dicts).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    let err = rec.missing_rate(&dicts).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
}

#[test]
fn bcf_non_integer_gt_is_an_error() {
    let header = Header::parse(
        b"##fileformat=VCFv4.3\n##contig=<ID=chr1>\n\
          ##FORMAT=<ID=GQ,Number=1,Type=Float,Description=\"Not a genotype\">\n\
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n",
    )
    .unwrap();
    let mut writer = bcf::Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    writer
        .write_record(&Record::parse("chr1\t1\t.\tA\tG\t.\t.\t.\tGQ\t0.5\t1.5").unwrap())
        .unwrap();
    let data = writer.finish().unwrap();
    let mut reader = bcf::Reader::new(data.as_slice());
    let dicts = bcf::BcfDicts::new(&reader.read_header().unwrap()).unwrap();
    let rec = reader.read_record_ref().unwrap().unwrap();
    // A float vector read as GT.
    let id = dicts.string_id("GQ").unwrap();
    assert_eq!(
        rec.gt_types_by_id(id).unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );
    assert_eq!(
        rec.allele_counts_by_id(id).unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );
    // No GT at all: every sample is missing.
    let counts = rec.allele_counts(&dicts).unwrap();
    assert_eq!((counts.total_samples(), counts.missing_samples()), (2, 2));
}

#[test]
fn vcf_and_bcf_genotypes_agree_on_class_and_missingness() {
    use okazaki_vcf::{Genotype, GenotypeClass};

    let gts = [
        "0/0", "0/1", "1/2", "1/1", "2|2", "0", "1", ".", "./.", "0/.", "./1", ".|.", "0/0/1",
        "1/1/1", "0/./.",
    ];
    let mut line = String::from("chr1\t1\t.\tA\tG,T\t.\t.\t.\tGT");
    let mut header = String::from(
        "##fileformat=VCFv4.3\n##contig=<ID=chr1>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for (i, gt) in gts.iter().enumerate() {
        line.push('\t');
        line.push_str(gt);
        header.push_str(&format!("\ts{i}"));
    }
    header.push('\n');
    let header = Header::parse(header.as_bytes()).unwrap();
    let mut writer = bcf::Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    writer.write_record(&Record::parse(&line).unwrap()).unwrap();
    let data = writer.finish().unwrap();
    let mut reader = bcf::Reader::new(data.as_slice());
    let dicts = bcf::BcfDicts::new(&reader.read_header().unwrap()).unwrap();
    let rec = reader.read_record_ref().unwrap().unwrap();
    let field = rec.format_raw(dicts.string_id("GT").unwrap()).unwrap();
    for (i, gt) in gts.iter().enumerate() {
        let text = Genotype::parse(gt).unwrap();
        let binary = field.genotype(i).unwrap();
        assert_eq!(text.classify(), binary.classify(), "{gt}");
        assert_eq!(text.is_any_missing(), binary.is_any_missing(), "{gt}");
        assert_eq!(text.is_all_missing(), binary.is_all_missing(), "{gt}");
        assert_eq!(
            text.is_any_missing(),
            text.classify() == GenotypeClass::Missing,
            "{gt}"
        );
    }
    assert!(Genotype::parse("0/.").unwrap().is_any_missing());
    assert!(!Genotype::parse("0/.").unwrap().is_all_missing());
}
