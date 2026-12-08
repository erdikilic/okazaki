//! VCF and BCF files without the BGZF end-of-file marker block: read and reported by default,
//! as htslib reads them, and rejected with `set_require_eof_block(true)`.
//!
//! `tests/data/no_eof_marker.vcf.gz` (bgzip 1.24, 5 blocks) and `no_eof_marker.bcf`
//! (`bcftools view -Ob`, 5 blocks) are htslib files with the last 28 bytes, the marker, cut off;
//! their `.tbi` and `.csi` indexes were built before the cut. `bcftools view` 1.24 prints all
//! 3000 records of either file with the warning "No BGZF EOF marker; file may be truncated".

mod common;

use std::io::{self, Cursor, Read};
use std::num::NonZeroUsize;
use std::path::PathBuf;

use common::TempDir;
use okazaki_vcf::{
    GenotypeMatrix, IndexedReader, Reader, ReaderBuilder, Record, Region, VariantIndexedReader,
    VariantReader, VariantReaderBuilder, bcf, tabix,
};

const VCF_GZ: &[u8] = include_bytes!("data/no_eof_marker.vcf.gz");
const TBI: &[u8] = include_bytes!("data/no_eof_marker.vcf.gz.tbi");
const BCF: &[u8] = include_bytes!("data/no_eof_marker.bcf");
const CSI: &[u8] = include_bytes!("data/no_eof_marker.bcf.csi");

/// `bcftools view -H -r chr2:149900-150000` on either file.
const REGION_LINES: [&str; 2] = [
    "chr2\t149900\trschr2_1499\tA\tC\t59\tPASS\tDP=1499\tGT\t0/0\t1|1",
    "chr2\t150000\trschr2_1500\tA\tC\t0\tPASS\tDP=1500\tGT\t0/0\t0|1",
];

/// The data lines of the fixtures, as generated.
fn expected_lines() -> Vec<String> {
    let mut lines = Vec::new();
    for c in ["chr1", "chr2"] {
        for i in 1..=1500u32 {
            let g = i % 3;
            lines.push(format!(
                "{c}\t{}\trs{c}_{i}\tA\tC\t{}\tPASS\tDP={i}\tGT\t0/{}\t{}|1",
                i * 100,
                i % 60,
                g % 2,
                g / 2
            ));
        }
    }
    lines
}

fn region() -> Region {
    "chr2:149900-150000".parse().unwrap()
}

fn four() -> NonZeroUsize {
    NonZeroUsize::new(4).unwrap()
}

fn with_marker(data: &[u8]) -> Vec<u8> {
    let mut v = data.to_vec();
    v.extend_from_slice(&okazaki_bgzf::EOF_BLOCK);
    v
}

/// `data` cut 100 bytes before its end, inside its last block.
fn cut_inside_block(data: &[u8]) -> Vec<u8> {
    data[..data.len() - 100].to_vec()
}

fn assert_missing_marker_error<T: std::fmt::Debug>(res: io::Result<T>) {
    let err = res.expect_err("a file without the end-of-file marker block must fail");
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof, "{err}");
}

/// The files of one test: each fixture, with and without the marker, with its index.
struct Files {
    _dir: TempDir,
    vcf: PathBuf,
    vcf_full: PathBuf,
    vcf_cut: PathBuf,
    bcf: PathBuf,
    bcf_full: PathBuf,
    bcf_cut: PathBuf,
}

impl Files {
    fn new(tag: &str) -> Self {
        let dir = TempDir::new(&format!("eof-{tag}"));
        let write = |name: &str, data: &[u8]| {
            let path = dir.path(name);
            std::fs::write(&path, data).unwrap();
            path
        };
        write("missing.vcf.gz.tbi", TBI);
        write("full.vcf.gz.tbi", TBI);
        write("missing.bcf.csi", CSI);
        write("full.bcf.csi", CSI);
        let vcf = write("missing.vcf.gz", VCF_GZ);
        let vcf_full = write("full.vcf.gz", &with_marker(VCF_GZ));
        let vcf_cut = write("cut.vcf.gz", &cut_inside_block(VCF_GZ));
        let bcf = write("missing.bcf", BCF);
        let bcf_full = write("full.bcf", &with_marker(BCF));
        let bcf_cut = write("cut.bcf", &cut_inside_block(BCF));
        Self {
            _dir: dir,
            vcf,
            vcf_full,
            vcf_cut,
            bcf,
            bcf_full,
            bcf_cut,
        }
    }
}

fn lines(records: impl IntoIterator<Item = io::Result<Record>>) -> io::Result<Vec<String>> {
    records.into_iter().map(|r| Ok(r?.to_string())).collect()
}

fn read_vcf(mut reader: Reader<Box<dyn io::BufRead + Send>>) -> (io::Result<Vec<String>>, bool) {
    let res = reader.read_header().and_then(|_| lines(reader.records()));
    (res, reader.eof_block_missing())
}

fn read_bcf(
    mut reader: bcf::Reader<Box<dyn io::BufRead + Send>>,
) -> (io::Result<Vec<String>>, bool) {
    let res = reader.read_header().and_then(|_| lines(reader.records()));
    (res, reader.eof_block_missing())
}

#[test]
fn vcf_reader_reads_and_reports_a_missing_marker() {
    let files = Files::new("vcf");
    let expected = expected_lines();

    let (res, missing) = read_vcf(Reader::from_path(&files.vcf).unwrap());
    assert_eq!(res.unwrap(), expected);
    assert!(missing);
    let (res, missing) = read_vcf(Reader::from_path(&files.vcf_full).unwrap());
    assert_eq!(res.unwrap(), expected);
    assert!(!missing);

    for builder in [
        ReaderBuilder::new(),
        ReaderBuilder::new().set_worker_count(four()),
    ] {
        let reader = builder.clone().build_from_path(&files.vcf).unwrap();
        let status = reader.eof_block_status();
        assert!(!status.eof_block_missing());
        let (res, missing) = read_vcf(reader);
        assert_eq!(res.unwrap(), expected);
        assert!(missing && status.eof_block_missing());
        // A stream that is not a file.
        let reader = builder
            .clone()
            .build_from_reader(Cursor::new(VCF_GZ))
            .unwrap();
        let (res, missing) = read_vcf(reader);
        assert_eq!(res.unwrap(), expected);
        assert!(missing);

        let strict = builder.clone().set_require_eof_block(true);
        let mut reader = strict.clone().build_from_path(&files.vcf).unwrap();
        reader.read_header().unwrap();
        let mut record = Record::default();
        for line in &expected {
            assert!(reader.read_record(&mut record).unwrap());
            assert_eq!(&record.to_string(), line);
        }
        assert_missing_marker_error(reader.read_record(&mut record));
        reader.read_record(&mut record).unwrap_err();
        let (res, missing) = read_vcf(strict.build_from_path(&files.vcf_full).unwrap());
        assert_eq!(res.unwrap(), expected);
        assert!(!missing);

        // Input cut inside a block is an error in both modes.
        for b in [builder.clone(), builder.set_require_eof_block(true)] {
            let (res, _) = read_vcf(b.build_from_path(&files.vcf_cut).unwrap());
            res.unwrap_err();
        }
    }

    // A reader over a BGZF reader of one's own is asked through that reader.
    let mut reader = Reader::new(okazaki_bgzf::Reader::new(VCF_GZ));
    reader.read_header().unwrap();
    assert_eq!(reader.records().count(), expected.len());
    assert!(!reader.eof_block_missing());
    assert!(reader.get_ref().eof_block_missing());
}

#[test]
fn bcf_reader_reads_and_reports_a_missing_marker() {
    let files = Files::new("bcf");
    let expected = expected_lines();

    let (res, missing) = read_bcf(bcf::Reader::from_path(&files.bcf).unwrap());
    assert_eq!(res.unwrap(), expected);
    assert!(missing);
    let (res, missing) = read_bcf(bcf::Reader::from_path(&files.bcf_full).unwrap());
    assert_eq!(res.unwrap(), expected);
    assert!(!missing);

    let mut reader = bcf::Reader::new(BCF);
    reader.read_header().unwrap();
    let mut n = 0;
    while reader.read_record_ref().unwrap().is_some() {
        n += 1;
    }
    assert_eq!(n, expected.len());
    assert!(reader.eof_block_missing());
    let mut reader = bcf::Reader::new(BCF);
    reader.get_mut().set_require_eof_block(true);
    reader.read_header().unwrap();
    assert_missing_marker_error(lines(reader.records()));

    for builder in [
        bcf::ReaderBuilder::new(),
        bcf::ReaderBuilder::new().set_worker_count(four()),
    ] {
        let (res, missing) = read_bcf(builder.clone().build_from_path(&files.bcf).unwrap());
        assert_eq!(res.unwrap(), expected);
        assert!(missing);
        let reader = builder.clone().build_from_reader(Cursor::new(BCF)).unwrap();
        let (res, missing) = read_bcf(reader);
        assert_eq!(res.unwrap(), expected);
        assert!(missing);

        let strict = builder.clone().set_require_eof_block(true);
        let mut reader = strict.clone().build_from_path(&files.bcf).unwrap();
        reader.read_header().unwrap();
        let mut record = Record::default();
        for _ in 0..expected.len() {
            assert!(reader.read_record(&mut record).unwrap());
        }
        assert_missing_marker_error(reader.read_record(&mut record));
        let (res, missing) = read_bcf(strict.build_from_path(&files.bcf_full).unwrap());
        assert_eq!(res.unwrap().len(), expected.len());
        assert!(!missing);

        for b in [builder.clone(), builder.set_require_eof_block(true)] {
            let (res, _) = read_bcf(b.build_from_path(&files.bcf_cut).unwrap());
            res.unwrap_err();
        }
    }
}

#[cfg(feature = "rayon")]
mod parallel {
    use std::sync::Mutex;

    use okazaki_vcf::ParallelReader;

    use super::*;

    fn pool() -> rayon::ThreadPool {
        rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap()
    }

    /// Runs a VCF pass and returns the sorted record lines, or the error.
    fn vcf_pass(reader: ParallelReader, pool: &rayon::ThreadPool) -> io::Result<Vec<String>> {
        let out = Mutex::new(Vec::new());
        reader.par_for_each_batch_on_pool(pool, |batch| {
            let mut out = out.lock().unwrap();
            out.extend(batch.iter().map(ToString::to_string));
            Ok(())
        })?;
        let mut out = out.into_inner().unwrap();
        out.sort_unstable();
        Ok(out)
    }

    fn bcf_pass(reader: bcf::ParallelReader, pool: &rayon::ThreadPool) -> io::Result<usize> {
        let n = Mutex::new(0);
        reader.par_for_each_batch_on_pool(pool, |batch| {
            *n.lock().unwrap() += batch.len();
            Ok(())
        })?;
        Ok(n.into_inner().unwrap())
    }

    #[test]
    fn parallel_readers_report_a_missing_marker_through_their_status() {
        let files = Files::new("parallel");
        let pool = pool();
        let mut expected = expected_lines();
        expected.sort_unstable();

        // From a path (positioned reads of the file) and from a stream.
        for (from_path, path, missing) in [
            (true, &files.vcf, true),
            (true, &files.vcf_full, false),
            (false, &files.vcf, true),
        ] {
            let open = || {
                if from_path {
                    ParallelReader::from_path(path).unwrap()
                } else {
                    ParallelReader::from_reader(std::fs::File::open(path).unwrap()).unwrap()
                }
            };
            let reader = open();
            let status = reader.eof_block_status();
            assert!(!status.eof_block_missing());
            assert_eq!(vcf_pass(reader, &pool).unwrap(), expected);
            assert_eq!(status.eof_block_missing(), missing);

            let mut strict = open();
            strict.set_require_eof_block(true);
            let status = strict.eof_block_status();
            if missing {
                assert_missing_marker_error(vcf_pass(strict, &pool));
            } else {
                assert_eq!(vcf_pass(strict, &pool).unwrap(), expected);
            }
            assert!(!status.eof_block_missing());
        }
        for strict in [false, true] {
            let mut reader = ParallelReader::from_path(&files.vcf_cut).unwrap();
            reader.set_require_eof_block(strict);
            vcf_pass(reader, &pool).unwrap_err();
        }

        for (from_path, path, missing) in [
            (true, &files.bcf, true),
            (true, &files.bcf_full, false),
            (false, &files.bcf, true),
        ] {
            let open = || {
                if from_path {
                    bcf::ParallelReader::from_path(path).unwrap()
                } else {
                    bcf::ParallelReader::from_reader(std::fs::File::open(path).unwrap()).unwrap()
                }
            };
            let reader = open();
            let status = reader.eof_block_status();
            assert_eq!(bcf_pass(reader, &pool).unwrap(), expected.len());
            assert_eq!(status.eof_block_missing(), missing);

            let mut strict = open();
            strict.set_require_eof_block(true);
            if missing {
                assert_missing_marker_error(bcf_pass(strict, &pool));
            } else {
                assert_eq!(bcf_pass(strict, &pool).unwrap(), expected.len());
            }
        }
        for strict in [false, true] {
            let mut reader = bcf::ParallelReader::from_path(&files.bcf_cut).unwrap();
            reader.set_require_eof_block(strict);
            bcf_pass(reader, &pool).unwrap_err();
        }
    }
}

#[test]
fn indexed_readers_check_the_end_of_the_file() {
    let files = Files::new("indexed");
    let region = region();
    let regions = [region.clone()];

    let mut reader = IndexedReader::from_path(&files.vcf).unwrap();
    assert!(reader.eof_block_missing());
    assert_eq!(lines(reader.query(&region).unwrap()).unwrap(), REGION_LINES);
    assert_eq!(
        lines(reader.query_regions(&regions).unwrap()).unwrap(),
        REGION_LINES
    );
    reader.read_header().unwrap();
    reader.set_require_eof_block(true);
    assert_missing_marker_error(reader.read_header());
    assert_missing_marker_error(reader.query(&region).map(|_| ()));
    assert_missing_marker_error(reader.query_regions(&regions).map(|_| ()));
    let mut reader = IndexedReader::from_path(&files.vcf_full).unwrap();
    reader.set_require_eof_block(true);
    assert!(!reader.eof_block_missing());
    assert_eq!(lines(reader.query(&region).unwrap()).unwrap(), REGION_LINES);

    // Over a reader of one's own, the first read checks.
    let index = tabix::Index::read(TBI).unwrap();
    let mut reader = IndexedReader::with_tabix(Cursor::new(VCF_GZ), index.clone()).unwrap();
    assert!(!reader.eof_block_missing());
    assert_eq!(lines(reader.query(&region).unwrap()).unwrap(), REGION_LINES);
    assert!(reader.eof_block_missing());
    let mut reader = IndexedReader::with_tabix(Cursor::new(VCF_GZ), index.clone()).unwrap();
    reader.set_require_eof_block(true);
    assert_missing_marker_error(reader.query(&region).map(|_| ()));

    let mut reader = tabix::IndexedReader::from_path(&files.vcf).unwrap();
    assert!(reader.eof_block_missing());
    assert_eq!(reader.read_header().unwrap().samples(), ["s1", "s2"]);
    assert_eq!(lines(reader.query(&region).unwrap()).unwrap(), REGION_LINES);
    reader.set_require_eof_block(true);
    assert_missing_marker_error(reader.read_header());
    assert_missing_marker_error(reader.query_regions(&regions).map(|_| ()));
    let mut reader = tabix::IndexedReader::new(Cursor::new(VCF_GZ), index.clone()).unwrap();
    reader.set_require_eof_block(true);
    assert_missing_marker_error(reader.read_header());
    assert!(reader.eof_block_missing());
    let mut reader = tabix::IndexedReader::from_path(&files.vcf_full).unwrap();
    reader.set_require_eof_block(true);
    assert!(!reader.eof_block_missing());
    reader.read_header().unwrap();

    let mut reader = tabix::GenericIndexedReader::from_path(&files.vcf).unwrap();
    assert!(reader.eof_block_missing());
    let hits = reader
        .query(&region)
        .unwrap()
        .collect::<io::Result<Vec<_>>>()
        .unwrap();
    assert_eq!(hits, REGION_LINES);
    reader.set_require_eof_block(true);
    assert_missing_marker_error(reader.header_lines());
    let mut reader = tabix::GenericIndexedReader::new(Cursor::new(VCF_GZ), index).unwrap();
    reader.set_require_eof_block(true);
    assert_missing_marker_error(reader.query(&region).map(|_| ()));

    let mut reader = bcf::IndexedReader::from_path(&files.bcf).unwrap();
    assert!(reader.eof_block_missing());
    reader.read_header().unwrap();
    assert_eq!(lines(reader.query(&region).unwrap()).unwrap(), REGION_LINES);
    reader.set_require_eof_block(true);
    assert_missing_marker_error(reader.query(&region).map(|_| ()));
    let csi = okazaki_vcf::csi::Index::read(CSI).unwrap();
    let mut reader = bcf::IndexedReader::new(Cursor::new(BCF), csi).unwrap();
    assert!(!reader.eof_block_missing());
    reader.set_require_eof_block(true);
    assert_missing_marker_error(reader.read_header());
    assert!(reader.eof_block_missing());
    let mut reader = bcf::IndexedReader::from_path(&files.bcf_full).unwrap();
    reader.set_require_eof_block(true);
    reader.read_header().unwrap();
    assert!(!reader.eof_block_missing());
}

#[test]
fn front_door_reads_and_reports_a_missing_marker() {
    let files = Files::new("front");
    let expected = expected_lines();
    let region = region();

    for (path, missing) in [
        (&files.vcf, true),
        (&files.vcf_full, false),
        (&files.bcf, true),
        (&files.bcf_full, false),
    ] {
        let reader = okazaki_vcf::open(path).unwrap();
        let status = reader.eof_block_status();
        assert_eq!(lines(reader).unwrap(), expected);
        assert_eq!(status.eof_block_missing(), missing);

        let mut reader = VariantReaderBuilder::new()
            .set_worker_count(four())
            .build_from_path(path)
            .unwrap();
        assert_eq!(lines(reader.by_ref()).unwrap(), expected);
        assert_eq!(reader.eof_block_missing(), missing);

        let strict = VariantReaderBuilder::new()
            .set_require_eof_block(true)
            .build_from_path(path)
            .unwrap();
        let res = lines(strict);
        if missing {
            assert_missing_marker_error(res);
        } else {
            assert_eq!(res.unwrap(), expected);
        }

        let mut reader = VariantIndexedReader::open(path).unwrap();
        assert_eq!(reader.eof_block_missing(), missing);
        assert_eq!(lines(reader.query(&region).unwrap()).unwrap(), REGION_LINES);
        let strict = VariantReaderBuilder::new()
            .set_require_eof_block(true)
            .build_indexed_from_path(path);
        if missing {
            assert_missing_marker_error(strict);
        } else {
            assert!(!strict.unwrap().eof_block_missing());
        }

        let matrix = GenotypeMatrix::builder().build_from_path(path).unwrap();
        assert_eq!(matrix.n_variants(), expected.len());
        let strict = GenotypeMatrix::builder()
            .set_require_eof_block(true)
            .build_from_path(path);
        let strict_region = GenotypeMatrix::builder()
            .set_require_eof_block(true)
            .set_region(region.clone())
            .build_from_path(path);
        if missing {
            assert_missing_marker_error(strict);
            assert_missing_marker_error(strict_region);
        } else {
            assert_eq!(strict.unwrap().n_variants(), expected.len());
            assert_eq!(strict_region.unwrap().n_variants(), 2);
        }
    }

    let mut reader = VariantReader::from_reader(Cursor::new(VCF_GZ)).unwrap();
    assert_eq!(reader.by_ref().count(), expected.len());
    assert!(reader.eof_block_missing());
    for path in [&files.vcf_cut, &files.bcf_cut] {
        for strict in [false, true] {
            let reader = VariantReaderBuilder::new()
                .set_require_eof_block(strict)
                .build_from_path(path)
                .unwrap();
            lines(reader).unwrap_err();
        }
    }
}

#[test]
fn plain_and_gzip_input_never_report_a_missing_marker() {
    let mut plain = Vec::new();
    okazaki_bgzf::Reader::new(VCF_GZ)
        .read_to_end(&mut plain)
        .unwrap();
    let mut gzip = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    io::Write::write_all(&mut gzip, &plain).unwrap();
    let gzip = gzip.finish().unwrap();
    for data in [plain, gzip] {
        let reader = ReaderBuilder::new()
            .set_require_eof_block(true)
            .build_from_reader(Cursor::new(data.clone()))
            .unwrap();
        let (res, missing) = read_vcf(reader);
        assert_eq!(res.unwrap().len(), 3000);
        assert!(!missing);
        let mut reader = VariantReaderBuilder::new()
            .set_require_eof_block(true)
            .build_from_reader(Cursor::new(data))
            .unwrap();
        assert_eq!(reader.by_ref().count(), 3000);
        assert!(!reader.eof_block_missing());
    }
}

#[cfg(feature = "async")]
mod r#async {
    use okazaki_vcf::r#async::{BcfReader, Reader, TabixIndexedReader};

    use super::*;

    async fn read_vcf(
        reader: &mut Reader<okazaki_vcf::r#async::Decompressed>,
    ) -> io::Result<usize> {
        reader.read_header().await?;
        let mut record = Record::default();
        let mut n = 0;
        while reader.read_record(&mut record).await? {
            n += 1;
        }
        Ok(n)
    }

    async fn read_bcf<R: tokio::io::AsyncRead + Unpin>(
        reader: &mut BcfReader<R>,
    ) -> io::Result<usize> {
        reader.read_header().await?;
        let mut record = Record::default();
        let mut n = 0;
        while reader.read_record(&mut record).await? {
            n += 1;
        }
        Ok(n)
    }

    #[tokio::test(flavor = "current_thread")]
    async fn async_readers_read_and_report_a_missing_marker() {
        let files = Files::new("async");
        for (path, missing) in [(&files.vcf, true), (&files.vcf_full, false)] {
            let mut reader = Reader::from_path(path).await.unwrap();
            assert_eq!(read_vcf(&mut reader).await.unwrap(), 3000);
            assert_eq!(reader.eof_block_missing(), missing);
            let mut strict = Reader::from_path(path).await.unwrap();
            strict.set_require_eof_block(true);
            let res = read_vcf(&mut strict).await;
            if missing {
                assert_missing_marker_error(res);
            } else {
                assert_eq!(res.unwrap(), 3000);
            }
        }
        for (path, missing) in [(&files.bcf, true), (&files.bcf_full, false)] {
            let mut reader = BcfReader::from_path(path).await.unwrap();
            assert_eq!(read_bcf(&mut reader).await.unwrap(), 3000);
            assert_eq!(reader.eof_block_missing(), missing);
            let mut strict = BcfReader::from_path(path).await.unwrap();
            strict.set_require_eof_block(true);
            let res = read_bcf(&mut strict).await;
            if missing {
                assert_missing_marker_error(res);
            } else {
                assert_eq!(res.unwrap(), 3000);
            }
        }
        let mut reader = BcfReader::new(BCF);
        assert_eq!(read_bcf(&mut reader).await.unwrap(), 3000);
        assert!(reader.eof_block_missing());
        for strict in [false, true] {
            let mut reader = Reader::from_path(&files.vcf_cut).await.unwrap();
            reader.set_require_eof_block(strict);
            read_vcf(&mut reader).await.unwrap_err();
        }

        let region = region();
        let mut reader = TabixIndexedReader::from_path(&files.vcf).await.unwrap();
        assert!(reader.eof_block_missing());
        let mut query = reader.query(&region).unwrap();
        let mut hits = Vec::new();
        while let Some(record) = query.next().await {
            hits.push(record.unwrap().to_string());
        }
        assert_eq!(hits, REGION_LINES);
        reader.set_require_eof_block(true);
        assert_missing_marker_error(reader.read_header().await);
        let mut query = reader.query(&region).unwrap();
        assert_missing_marker_error(query.next().await.unwrap());
        let mut query = reader.query_regions(std::slice::from_ref(&region)).unwrap();
        assert_missing_marker_error(query.next().await.unwrap());
        let mut empty_query = reader.query_regions(&[] as &[Region]).unwrap();
        assert_missing_marker_error(empty_query.next().await.unwrap());

        let index = tabix::Index::read(TBI).unwrap();
        let mut reader = TabixIndexedReader::new(Cursor::new(VCF_GZ.to_vec()), index).unwrap();
        assert!(!reader.eof_block_missing());
        let mut query = reader.query(&region).unwrap();
        assert!(query.next().await.unwrap().is_ok());
        drop(query);
        assert!(reader.eof_block_missing());

        let mut reader = TabixIndexedReader::from_path(&files.vcf_full)
            .await
            .unwrap();
        reader.set_require_eof_block(true);
        assert!(!reader.eof_block_missing());
        reader.read_header().await.unwrap();
    }
}
