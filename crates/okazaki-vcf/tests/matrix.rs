//! `GenotypeMatrix` built from VCF and BCF files and records, and typed field access.

mod common;

use std::io;
use std::num::NonZeroUsize;

use common::{TempDir, okazaki_records};
use okazaki_vcf::{GenotypeClass, GenotypeMatrix, MatrixField, Record, Region, bcf};

const COHORT: &[u8] = include_bytes!("data/cohort.vcf");
const COHORT_BCF: &[u8] = include_bytes!("data/cohort.bcf");

const H: u8 = 0;
const T: u8 = 1;
const A: u8 = 2;
const M: u8 = 3;

/// Classes of s3, s1, s8 in every record of `data/cohort.vcf`.
const GT_S3_S1_S8: [[u8; 3]; 11] = [
    [A, H, A],
    [T, M, M],
    [M, H, H],
    [A, A, T],
    [M, H, M],
    [M, M, M],
    [M, M, M],
    [T, A, M],
    [H, H, A],
    [T, T, T],
    [T, T, A],
];

fn check(matrix: &GenotypeMatrix, rows: &[[u8; 3]]) {
    assert_eq!(matrix.sample_names(), ["s3", "s1", "s8"]);
    assert_eq!(matrix.n_variants(), rows.len());
    assert_eq!(matrix.gt_types().unwrap(), rows.concat());
    // AD and DP of the first record: s3 0,20 DP 20; s1 20,0 DP 20; s8 0,9 DP 9.
    assert_eq!(matrix.ref_depths().unwrap()[..3], [0, 20, 0]);
    assert_eq!(matrix.alt_depths().unwrap()[..3], [20, 0, 9]);
    assert_eq!(matrix.depths().unwrap()[..3], [20, 20, 9]);
    // Record 200: s8 has AD and DP `.`.
    assert_eq!(matrix.ref_depths().unwrap()[3..6], [1, 20, -1]);
    assert_eq!(matrix.depths().unwrap()[3..6], [18, 20, -1]);
}

#[test]
fn matrix_from_vcf_bcf_and_records_agree() {
    let dir = TempDir::new("matrix");
    let vcf = dir.path("cohort.vcf");
    let bcf_path = dir.path("cohort.bcf");
    std::fs::write(&vcf, COHORT).unwrap();
    std::fs::write(&bcf_path, COHORT_BCF).unwrap();
    let builder = GenotypeMatrix::builder()
        .set_samples(&["s3", "s1", "s8"])
        .set_fields(&[MatrixField::Gt, MatrixField::Ad, MatrixField::Dp])
        .set_worker_count(NonZeroUsize::new(2).unwrap());
    check(
        &builder.clone().build_from_path(&vcf).unwrap(),
        &GT_S3_S1_S8,
    );
    check(
        &builder.clone().build_from_path(&bcf_path).unwrap(),
        &GT_S3_S1_S8,
    );
    check(
        &builder.clone().build_from_reader(COHORT_BCF).unwrap(),
        &GT_S3_S1_S8,
    );
    let (header, records) = okazaki_records(COHORT);
    check(
        &builder.build_from_records(&records, &header).unwrap(),
        &GT_S3_S1_S8,
    );

    let only_gt = GenotypeMatrix::from_path(&bcf_path).unwrap();
    assert_eq!(only_gt.n_samples(), 8);
    assert_eq!(only_gt.depths(), None);
    assert_eq!(only_gt.gt_type(1, 0), Some(GenotypeClass::Missing));
    assert_eq!(only_gt.gt_type(99, 0), None);

    let err = GenotypeMatrix::builder()
        .set_samples(&["s1", "s1"])
        .build_from_path(&vcf)
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
}

#[test]
fn matrix_of_a_region() {
    let dir = TempDir::new("matrix-region");
    let (header, records) = okazaki_records(COHORT);
    let path = dir.path("cohort.bcf");
    let mut writer = bcf::WriterBuilder::new()
        .set_index(true)
        .build_from_path(&path)
        .unwrap();
    writer.write_header(&header).unwrap();
    for record in &records {
        writer.write_record(record).unwrap();
    }
    let (_, index) = writer.finish_with_index().unwrap();
    index.write_to_path(dir.path("cohort.bcf.csi")).unwrap();

    let region: Region = "chr1:150-450".parse().unwrap();
    let matrix = GenotypeMatrix::builder()
        .set_samples(&["s3", "s1", "s8"])
        .set_fields(&[MatrixField::Gt, MatrixField::Ad, MatrixField::Dp])
        .set_region(region)
        .build_from_path(&path)
        .unwrap();
    assert_eq!(matrix.n_variants(), 3);
    assert_eq!(matrix.gt_types().unwrap(), GT_S3_S1_S8[1..4].concat());
}

#[test]
fn typed_info_and_format() {
    let (_, records) = okazaki_records(COHORT);
    let r: &Record = &records[1];
    assert_eq!(r.info_as::<i32>("DP").unwrap(), Some(40));
    assert_eq!(records[0].info_as::<bool>("SOMATIC").unwrap(), Some(true));
    assert_eq!(r.info_as::<bool>("SOMATIC").unwrap(), None);
    assert!(records[0].has_info("SOMATIC") && !r.has_info("SOMATIC"));
    assert_eq!(
        records[0].info_as::<Vec<Option<i32>>>("AC").unwrap(),
        Some(vec![Some(7)])
    );
    assert_eq!(
        records[0].info_as::<i32>("SOMATIC").unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );
    let ad = r.format_as::<i32>("AD").unwrap();
    assert_eq!((ad.n_samples(), ad.values_per_sample()), (8, 3));
    assert_eq!(ad.sample(2), Some(&[Some(1), Some(8), Some(9)][..]));
    assert_eq!(ad.sample(3), Some(&[None, None, None][..]));
    let gt = r.format_as::<String>("GT").unwrap();
    assert_eq!(gt.get(0, 0).map(String::as_str), Some("0/."));
    assert_eq!(
        Record::parse("chr1\t1\t.\tA\tC\t.\t.\t.\tDP\tx")
            .unwrap()
            .format_as::<i32>("DP")
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidData
    );
}

#[cfg(feature = "ndarray")]
#[test]
fn ndarray_views() {
    use okazaki_vcf::ndarray::ArrayView2;

    let (header, records) = okazaki_records(COHORT);
    let matrix = GenotypeMatrix::builder()
        .set_samples(&["s3", "s1", "s8"])
        .build_from_records(&records, &header)
        .unwrap();
    let view: ArrayView2<'_, u8> = matrix.gt_types_ndarray().unwrap();
    assert_eq!(view.dim(), (11, 3));
    assert_eq!(view[[1, 0]], GenotypeClass::Het.as_u8());
    assert!(matrix.depths_ndarray().is_none());
}

#[cfg(feature = "serde")]
#[test]
fn matrix_deserialize_validates_shape() {
    let (header, records) = okazaki_records(COHORT);
    let matrix = GenotypeMatrix::builder()
        .set_samples(&["s3", "s1"])
        .set_fields(&[MatrixField::Gt, MatrixField::Ad])
        .build_from_records(&records[..1], &header)
        .unwrap();
    let json = serde_json::to_string(&matrix).unwrap();
    assert_eq!(
        serde_json::from_str::<GenotypeMatrix>(&json).unwrap(),
        matrix
    );
    let good = r#"{"n_variants":1,"n_samples":2,"sample_names":["a","b"],"gt_types":[0,1],"ref_depths":null,"alt_depths":null,"depths":null}"#;
    assert!(serde_json::from_str::<GenotypeMatrix>(good).is_ok());
    for bad in [
        r#"{"n_variants":2,"n_samples":2,"sample_names":["a","b"],"gt_types":[0,1],"ref_depths":null,"alt_depths":null,"depths":null}"#,
        r#"{"n_variants":1,"n_samples":2,"sample_names":["a"],"gt_types":[0,1],"ref_depths":null,"alt_depths":null,"depths":null}"#,
        r#"{"n_variants":1,"n_samples":2,"sample_names":["a","b"],"gt_types":[0,9],"ref_depths":null,"alt_depths":null,"depths":null}"#,
        r#"{"n_variants":1,"n_samples":2,"sample_names":["a","b"],"gt_types":null,"ref_depths":[1,2],"alt_depths":null,"depths":null}"#,
        r#"{"n_variants":1,"n_samples":2,"sample_names":["a","b"],"gt_types":null,"ref_depths":null,"alt_depths":null,"depths":[1]}"#,
        r#"{"n_variants":18446744073709551615,"n_samples":2,"sample_names":["a","b"],"gt_types":null,"ref_depths":null,"alt_depths":null,"depths":null}"#,
    ] {
        assert!(
            serde_json::from_str::<GenotypeMatrix>(bad).is_err(),
            "{bad}"
        );
    }
}

#[test]
fn format_padding_is_bounded_by_the_record_size() {
    // One sample with a million values and 100 000 samples with `.`: 10^11 padded cells from a
    // record of about 2.2 MB.
    let mut line = String::from("chr1\t1\t.\tA\tC\t.\t.\t.\tAD\t");
    line.push_str(&"1,".repeat(999_999));
    line.push('1');
    let one_sample = line.clone();
    line.push_str(&"\t.".repeat(100_000));
    let record = Record::parse(&line).unwrap();
    let start = std::time::Instant::now();
    let err = record.format_as::<i32>("AD").unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    assert!(start.elapsed() < std::time::Duration::from_secs(5));
    // The same field in one sample is read.
    let one = Record::parse(&one_sample).unwrap();
    assert_eq!(
        one.format_as::<i32>("AD").unwrap().values_per_sample(),
        1_000_000
    );
}

#[test]
fn format_padding_bound_counts_bytes_of_the_value_type() {
    // 20 000 samples with `.` and one with 10 values: 200 010 cells from a record of about
    // 40 kB. As `Option<i32>` (8 bytes) that is 1.6 MB, within 64 bytes per byte of the record;
    // as `Option<String>` (24 bytes) it is 4.8 MB, beyond it.
    let mut line = String::from("chr1\t1\t.\tA\tC\t.\t.\t.\tAD\t");
    line.push_str(&"1,".repeat(9));
    line.push('1');
    line.push_str(&"\t.".repeat(20_000));
    let record = Record::parse(&line).unwrap();
    let ad = record.format_as::<i32>("AD").unwrap();
    assert_eq!((ad.n_samples(), ad.values_per_sample()), (20_001, 10));
    let err = record.format_as::<String>("AD").unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
}

/// Set in the child process of `matrix_from_standard_input` to the VCF path read on its stdin.
const STDIN_CHILD: &str = "OKAZAKI_VCF_MATRIX_STDIN_CHILD";

#[test]
fn matrix_from_standard_input() {
    if std::env::var_os(STDIN_CHILD).is_some() {
        let matrix = GenotypeMatrix::from_path("-").unwrap();
        println!("matrix {} x {}", matrix.n_variants(), matrix.n_samples());
        return;
    }
    let dir = TempDir::new("matrix-stdin");
    let vcf = dir.path("cohort.vcf");
    std::fs::write(&vcf, COHORT).unwrap();
    let out = std::process::Command::new(std::env::current_exe().unwrap())
        .args(["--exact", "matrix_from_standard_input", "--nocapture"])
        .args(["--test-threads", "1"])
        .env(STDIN_CHILD, "1")
        .stdin(std::fs::File::open(&vcf).unwrap())
        .output()
        .unwrap();
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "{stdout}");
    assert!(stdout.contains("matrix 11 x 8"), "{stdout}");

    let err = GenotypeMatrix::builder()
        .set_region("chr1:1-100".parse().unwrap())
        .build_from_path("-")
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
}
