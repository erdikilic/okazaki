//! The `vcf::open` front door, sample selection and indexed queries, compared with bcftools
//! 1.24.
//!
//! `data/cohort.view-s.vcf` and `data/cohort.view-I-s.vcf` are the output of
//! `bcftools view --no-version [-I] -s s3,s1,s8 data/cohort.vcf`. Region query results are
//! those of `bcftools view -H -r <region>` on the BGZF-compressed and BCF copies of
//! `data/cohort.vcf`.

mod common;

use std::io::{self, Cursor, Write};
use std::num::NonZeroUsize;

use common::{TempDir, okazaki_records};
use okazaki_vcf::tabix::{self, Config};
use okazaki_vcf::{
    Record, Region, VariantFormat, VariantIndexedReader, VariantReader, VariantReaderBuilder, bcf,
    open,
};

const COHORT: &[u8] = include_bytes!("data/cohort.vcf");
const COHORT_BCF: &[u8] = include_bytes!("data/cohort.bcf");
const VIEW_S: &[u8] = include_bytes!("data/cohort.view-s.vcf");
const VIEW_I_S: &[u8] = include_bytes!("data/cohort.view-I-s.vcf");

fn lines(reader: VariantReader) -> Vec<String> {
    reader
        .map(|r| r.map(|r| r.to_string()))
        .collect::<io::Result<_>>()
        .unwrap()
}

fn expected(vcf: &[u8]) -> Vec<String> {
    okazaki_records(vcf)
        .1
        .iter()
        .map(ToString::to_string)
        .collect()
}

fn bgzf(data: &[u8]) -> Vec<u8> {
    let mut w = okazaki_bgzf::Writer::new(Vec::new());
    w.write_all(data).unwrap();
    w.finish().unwrap()
}

fn gzip(data: &[u8]) -> Vec<u8> {
    let mut w = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    w.write_all(data).unwrap();
    w.finish().unwrap()
}

/// The cohort as plain VCF, BGZF VCF, gzip VCF, htslib BCF and uncompressed BCF.
fn inputs() -> Vec<(&'static str, Vec<u8>, VariantFormat)> {
    let ubcf = okazaki_bgzf::Reader::new(COHORT_BCF);
    let ubcf = io::Read::bytes(ubcf)
        .collect::<io::Result<Vec<u8>>>()
        .unwrap();
    vec![
        ("vcf", COHORT.to_vec(), VariantFormat::Vcf),
        ("vcf.bgz", bgzf(COHORT), VariantFormat::Vcf),
        ("vcf.gz", gzip(COHORT), VariantFormat::Vcf),
        ("bcf", COHORT_BCF.to_vec(), VariantFormat::Bcf),
        ("ubcf", ubcf, VariantFormat::Bcf),
    ]
}

#[test]
fn every_input_reads_the_same_records() {
    let dir = TempDir::new("front-door");
    let all = expected(COHORT);
    for (name, data, format) in inputs() {
        let path = dir.path(&format!("cohort.{name}"));
        std::fs::write(&path, &data).unwrap();
        let reader = open(&path).unwrap();
        assert_eq!(reader.format(), format, "{name}");
        assert_eq!(reader.header().samples().len(), 8, "{name}");
        assert_eq!(lines(reader), all, "{name}");

        let reader = VariantReaderBuilder::new()
            .set_worker_count(NonZeroUsize::new(2).unwrap())
            .build_from_reader(Cursor::new(data))
            .unwrap();
        assert_eq!(lines(reader), all, "{name} with threads");
    }
}

#[test]
fn sample_selection_matches_bcftools_view() {
    for (name, data, _) in inputs() {
        let reader = VariantReaderBuilder::new()
            .set_samples(&["s3", "s1", "s8"])
            .set_update_ac_an(true)
            .build_from_reader(Cursor::new(data.clone()))
            .unwrap();
        assert_eq!(reader.header().samples(), ["s3", "s1", "s8"]);
        assert_eq!(lines(reader), expected(VIEW_S), "{name} -s");

        let reader = VariantReaderBuilder::new()
            .set_samples(&["s3", "s1", "s8"])
            .build_from_reader(Cursor::new(data.clone()))
            .unwrap();
        assert_eq!(lines(reader), expected(VIEW_I_S), "{name} -I -s");

        let reader = VariantReader::from_reader(Cursor::new(data.clone()))
            .unwrap()
            .with_samples(&["s3", "s1", "s8"])
            .unwrap();
        assert_eq!(lines(reader), expected(VIEW_I_S), "{name} with_samples");

        // `with_samples` keeps the builder's AC/AN setting.
        let reader = VariantReaderBuilder::new()
            .set_update_ac_an(true)
            .build_from_reader(Cursor::new(data))
            .unwrap()
            .with_samples(&["s3", "s1", "s8"])
            .unwrap();
        assert_eq!(
            lines(reader),
            expected(VIEW_S),
            "{name} builder with_samples"
        );
    }
}

#[test]
fn ac_an_definitions_are_added_as_bcftools_does() {
    let text = std::str::from_utf8(COHORT)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with("##INFO=<ID=AC,") && !l.starts_with("##INFO=<ID=AN,"))
        .map(|l| format!("{l}\n"))
        .collect::<String>();
    let reader = VariantReaderBuilder::new()
        .set_samples(&["s3", "s1"])
        .set_update_ac_an(true)
        .build_from_reader(Cursor::new(text.into_bytes()))
        .unwrap();
    let header = reader.header().to_text();
    assert!(header.contains(
        "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes\">\n\
         ##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">\n#CHROM"
    ));
    // bcftools view -s s3,s1 on the file without AC/AN definitions.
    assert_eq!(
        lines(reader)[..3],
        [
            "chr1\t100\trs1\tA\tG\t50\tPASS\tDP=60;AC=2;AN=4;SOMATIC\tGT:AD:DP\t1/1:0,20:20\t0/0:20,0:20",
            "chr1\t200\trs2\tC\tT,G\t15\t.\tDP=40;AC=1,1;AN=3\tGT:AD:DP\t1/2:1,8,9:18\t0/.:20,0,0:20",
            "chr1\t300\t.\tG\tA\t.\tLowQual\tEND=310;AC=0;AN=1\tGT:DP\t.:.\t0:5",
        ]
    );
}

#[test]
fn duplicate_and_unknown_samples_are_rejected() {
    for names in [&["s1", "s1"][..], &["s1", "nobody"][..]] {
        let err = VariantReaderBuilder::new()
            .set_samples(names)
            .build_from_reader(Cursor::new(COHORT))
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "{names:?}");
        let err = VariantReader::from_reader(Cursor::new(COHORT))
            .unwrap()
            .with_samples(names)
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "{names:?}");
    }
}

#[test]
fn indexed_queries_are_lazy_iterators_matching_bcftools() {
    let dir = TempDir::new("front-door-indexed");
    let vcf = dir.path("cohort.vcf.gz");
    std::fs::write(&vcf, bgzf(COHORT)).unwrap();
    tabix::Index::build_from_path(&vcf, &Config::VCF)
        .unwrap()
        .write_to_path(dir.path("cohort.vcf.gz.tbi"))
        .unwrap();

    let (header, records) = okazaki_records(COHORT);
    let bcf_path = dir.path("cohort.bcf");
    let mut writer = bcf::WriterBuilder::new()
        .set_index(true)
        .build_from_path(&bcf_path)
        .unwrap();
    writer.write_header(&header).unwrap();
    for record in &records {
        writer.write_record(record).unwrap();
    }
    let (_, index) = writer.finish_with_index().unwrap();
    index.write_to_path(dir.path("cohort.bcf.csi")).unwrap();

    let region = |r: &str| -> Region { r.parse().unwrap() };
    let positions = |q: okazaki_vcf::VariantQuery<'_>| -> Vec<u64> {
        q.map(|r| r.unwrap().position().unwrap()).collect()
    };
    for path in [&vcf, &bcf_path] {
        let mut reader = VariantIndexedReader::open(path).unwrap();
        for (r, want) in [
            ("chr1:305-305", &[300][..]),
            ("chr1:150-450", &[200, 300, 400]),
            ("chr1:4000-4000", &[]),
            ("chr1:1001-1099", &[]),
        ] {
            assert_eq!(positions(reader.query(region(r)).unwrap()), want, "{r}");
        }
        let multi = [
            region("chr1:150-250"),
            region("chr1:200-310"),
            region("chr1:900-900"),
        ];
        assert_eq!(
            positions(reader.query_regions(&multi).unwrap()),
            [200, 300, 900]
        );

        assert_eq!(
            positions(reader.query("chr1:150-450").unwrap()),
            [200, 300, 400]
        );
        assert_eq!(
            positions(reader.query(String::from("chr1:305-305")).unwrap()),
            [300]
        );
        assert_eq!(
            positions(
                reader
                    .query_regions(["chr1:150-250", "chr1:200-310", "chr1:900-900"])
                    .unwrap()
            ),
            [200, 300, 900]
        );
        let err = reader.query("chr1:450-150").map(|_| ()).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);

        let mut reader = VariantReaderBuilder::new()
            .set_samples(&["s3", "s1", "s8"])
            .set_update_ac_an(true)
            .build_indexed_from_path(path)
            .unwrap();
        assert_eq!(reader.header().samples(), ["s3", "s1", "s8"]);
        let got: Vec<Record> = reader
            .query(region("chr1:150-450"))
            .unwrap()
            .collect::<io::Result<_>>()
            .unwrap();
        let view = expected(VIEW_S);
        let got: Vec<String> = got.iter().map(ToString::to_string).collect();
        assert_eq!(got, view[1..4]);

        let mut reader = VariantReaderBuilder::new()
            .set_update_ac_an(true)
            .build_indexed_from_path(path)
            .unwrap()
            .with_samples(&["s3", "s1", "s8"])
            .unwrap();
        let got: Vec<String> = reader
            .query("chr1:150-450")
            .unwrap()
            .map(|r| r.unwrap().to_string())
            .collect();
        assert_eq!(got, view[1..4]);
    }

    // The format-specific indexed readers take region strings too.
    let vcf_positions = |q: &mut dyn Iterator<Item = io::Result<Record>>| -> Vec<u64> {
        q.map(|r| r.unwrap().position().unwrap()).collect()
    };
    let mut reader = okazaki_vcf::IndexedReader::from_path(&vcf).unwrap();
    assert_eq!(
        vcf_positions(&mut reader.query("chr1:150-450").unwrap()),
        [200, 300, 400]
    );
    let mut reader = tabix::IndexedReader::from_path(&vcf).unwrap();
    assert_eq!(
        vcf_positions(&mut reader.query("chr1:150-450").unwrap()),
        [200, 300, 400]
    );
    let mut reader = tabix::GenericIndexedReader::from_path(&vcf).unwrap();
    assert_eq!(reader.query("chr1:150-450").unwrap().count(), 3);
    let mut reader = bcf::IndexedReader::from_path(&bcf_path).unwrap();
    reader.read_header().unwrap();
    let n = reader.query("chr1:150-450").unwrap().count();
    assert_eq!(n, 3);
    let err = reader.query("chr1:450-150").map(|_| ()).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
}
