//! BAM input without the BGZF end-of-file marker block.
//!
//! `tests/data/no_eof_marker.bam` holds 2,700 records (1,300 on each of `chr1` and `chr2`, then
//! 100 unplaced unmapped records, read groups `grpA` and `grpB`) written by `samtools view -b`,
//! with its last 28 bytes (the marker) cut off; its `.bai` was built by `samtools index` before
//! the cut. samtools 1.24 reads it with the warning "EOF marker is absent" and exit status 0.
//! The expected values below are samtools output on that file:
//! - `samtools view -c`: 2700;
//! - `samtools view chr2:50000-60000`: the 123 records `r01972` to `r02094`;
//! - `samtools view -c ... '*'`: 100;
//! - `samtools view -c ... chr1:1-1000 chr2:99000-100000`: 24;
//! - `samtools split`: 1,800 records for `grpA` and 900 for `grpB`.

use std::fs;
use std::io::{self, Cursor};
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};

use okazaki_bam::ubam::{BamToFastq, CopyTags, SplitBy};
use okazaki_bam::{AnyReader, IndexedReader, Reader, ReaderBuilder, Record, Region, bai};
use okazaki_bgzf::EOF_BLOCK;

const RECORDS: u64 = 2700;

fn fixture() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/no_eof_marker.bam")
}

fn cut() -> Vec<u8> {
    fs::read(fixture()).unwrap()
}

/// The fixture with the marker appended again.
fn full() -> Vec<u8> {
    let mut bytes = cut();
    bytes.extend_from_slice(&EOF_BLOCK);
    bytes
}

/// The fixture cut inside its last block.
fn cut_inside_block() -> Vec<u8> {
    let mut bytes = cut();
    bytes.truncate(bytes.len() - 10);
    bytes
}

struct TempDir(PathBuf);

impl TempDir {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!(
            "okazaki-bam-eof-test-{}-{name}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }

    fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }

    /// Writes `bytes` to `name` and the fixture's index next to it.
    fn bam(&self, name: &str, bytes: &[u8]) -> PathBuf {
        let path = self.path(name);
        fs::write(&path, bytes).unwrap();
        let bai = fs::read(fixture().with_extension("bam.bai")).unwrap();
        fs::write(self.path(&format!("{name}.bai")), bai).unwrap();
        path
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// Reads every record after the header; returns the count and the error that ended reading.
fn drain<R: io::BufRead>(reader: &mut Reader<R>) -> (u64, Option<io::Error>) {
    let mut record = Record::default();
    let mut n = 0;
    loop {
        match reader.read_record(&mut record) {
            Ok(true) => n += 1,
            Ok(false) => return (n, None),
            Err(e) => return (n, Some(e)),
        }
    }
}

fn kind<T>(r: io::Result<T>) -> io::ErrorKind {
    r.map(|_| ()).unwrap_err().kind()
}

fn workers(n: usize) -> NonZeroUsize {
    NonZeroUsize::new(n).unwrap()
}

#[test]
fn sequential_readers_read_and_report_a_missing_marker() {
    let tmp = TempDir::new("seq");
    let cut_path = tmp.bam("cut.bam", &cut());
    let full_path = tmp.bam("full.bam", &full());

    // Single-threaded reader.
    let mut reader = Reader::from_path(&cut_path).unwrap();
    reader.read_header().unwrap();
    assert!(!reader.eof_block_missing());
    let (n, err) = drain(&mut reader);
    assert_eq!((n, err.map(|e| e.kind())), (RECORDS, None));
    assert!(reader.eof_block_missing());

    let mut strict = Reader::new(Cursor::new(cut()));
    strict.get_mut().set_require_eof_block(true);
    strict.read_header().unwrap();
    let (n, err) = drain(&mut strict);
    assert_eq!(n, RECORDS);
    assert_eq!(err.unwrap().kind(), io::ErrorKind::UnexpectedEof);

    let mut reader = Reader::from_path(&full_path).unwrap();
    reader.read_header().unwrap();
    assert_eq!(drain(&mut reader).0, RECORDS);
    assert!(!reader.eof_block_missing());

    // Multithreaded reader, from a path and from a stream.
    for w in [1, 4] {
        let mut reader = ReaderBuilder::new()
            .set_worker_count(workers(w))
            .build_from_path(&cut_path)
            .unwrap();
        reader.read_header().unwrap();
        let status = reader.eof_block_status();
        let (n, err) = drain(&mut reader);
        assert_eq!((n, err.is_none()), (RECORDS, true));
        assert!(reader.eof_block_missing());
        drop(reader);
        assert!(status.eof_block_missing());

        let mut strict = ReaderBuilder::new()
            .set_worker_count(workers(w))
            .set_require_eof_block(true)
            .build_from_reader(Cursor::new(cut()))
            .unwrap();
        strict.read_header().unwrap();
        let (n, err) = drain(&mut strict);
        assert_eq!(n, RECORDS);
        assert_eq!(err.unwrap().kind(), io::ErrorKind::UnexpectedEof);

        let mut reader = ReaderBuilder::new()
            .set_worker_count(workers(w))
            .build_from_reader(Cursor::new(full()))
            .unwrap();
        reader.read_header().unwrap();
        assert_eq!(drain(&mut reader).0, RECORDS);
        assert!(!reader.eof_block_missing());
    }

    // Input cut inside a block is an error in both modes.
    for require in [false, true] {
        let mut reader = ReaderBuilder::new()
            .set_require_eof_block(require)
            .build_from_reader(Cursor::new(cut_inside_block()))
            .unwrap();
        assert!(fails(&mut reader));
        let mut reader = Reader::new(Cursor::new(cut_inside_block()));
        reader.get_mut().set_require_eof_block(require);
        assert!(fails(&mut reader));
    }
}

/// Whether reading the header and every record fails.
fn fails<R: io::BufRead>(reader: &mut Reader<R>) -> bool {
    reader.read_header().is_err() || drain(reader).1.is_some()
}

#[test]
fn open_reads_and_reports_a_missing_marker() {
    let tmp = TempDir::new("open");
    let cut_path = tmp.bam("cut.bam", &cut());
    let full_path = tmp.bam("full.bam", &full());

    let (mut reader, header): (AnyReader, _) = okazaki_bam::open(&cut_path).unwrap();
    assert_eq!(header.references().len(), 2);
    let (n, err) = drain(&mut reader);
    assert_eq!((n, err.is_none()), (RECORDS, true));
    assert!(reader.eof_block_missing());

    let (mut reader, _) = okazaki_bam::open(&full_path).unwrap();
    assert_eq!(drain(&mut reader).0, RECORDS);
    assert!(!reader.eof_block_missing());

    let (mut strict, _) = ReaderBuilder::new()
        .set_require_eof_block(true)
        .open(&cut_path)
        .unwrap();
    let (n, err) = drain(&mut strict);
    assert_eq!(n, RECORDS);
    assert_eq!(err.unwrap().kind(), io::ErrorKind::UnexpectedEof);

    let (mut reader, _) = ReaderBuilder::new()
        .set_worker_count(workers(2))
        .open_reader(Cursor::new(cut()))
        .unwrap();
    assert_eq!(drain(&mut reader).0, RECORDS);
    assert!(reader.eof_block_missing());

    match okazaki_bam::open(tmp.bam("inside.bam", &cut_inside_block())) {
        Ok((mut reader, _)) => assert!(drain(&mut reader).1.is_some()),
        Err(e) => assert_eq!(e.kind(), io::ErrorKind::UnexpectedEof),
    }
}

/// Names of the records of `query`.
fn names(query: okazaki_bam::Query<'_, impl io::Read + io::Seek>) -> Vec<Vec<u8>> {
    query
        .map(|r| r.unwrap().as_ref().raw_name().to_vec())
        .collect()
}

#[test]
fn indexed_reader_checks_the_end_of_the_file() {
    let tmp = TempDir::new("indexed");
    let cut_path = tmp.bam("cut.bam", &cut());
    let full_path = tmp.bam("full.bam", &full());
    let region: Region = "chr2:50000-60000".parse().unwrap();
    let regions: Vec<Region> = ["chr1:1-1000", "chr2:99000-100000"]
        .iter()
        .map(|r| r.parse().unwrap())
        .collect();

    // A path constructor checks when it opens the file.
    let mut reader = IndexedReader::from_path(&cut_path).unwrap();
    assert!(reader.eof_block_missing());
    reader.read_header().unwrap();
    let got = names(reader.query(&region).unwrap());
    assert_eq!(got.len(), 123);
    assert_eq!(got.first().unwrap(), b"r01972");
    assert_eq!(got.last().unwrap(), b"r02094");
    assert_eq!(reader.query_unmapped().unwrap().count(), 100);
    assert_eq!(reader.query_regions(&regions).unwrap().count(), 24);

    let mut reader = IndexedReader::from_path(&full_path).unwrap();
    assert!(!reader.eof_block_missing());
    reader.read_header().unwrap();
    assert_eq!(reader.query(&region).unwrap().count(), 123);

    // `new` checks before the first header read; the position is kept.
    let index = bai::Index::read_from_path(cut_path.with_extension("bam.bai")).unwrap();
    let mut reader = IndexedReader::new(Cursor::new(cut()), index.clone());
    assert!(!reader.eof_block_missing());
    reader.read_header().unwrap();
    assert!(reader.eof_block_missing());
    let mut record = Record::default();
    assert!(reader.read_record(&mut record).unwrap());
    assert_eq!(record.as_ref().raw_name(), b"r00001");
    assert_eq!(reader.query(&region).unwrap().count(), 123);

    // Strict mode: the header read and the queries fail.
    let mut strict = IndexedReader::from_path(&cut_path).unwrap();
    strict.set_require_eof_block(true);
    assert_eq!(kind(strict.read_header()), io::ErrorKind::UnexpectedEof);
    assert_eq!(kind(strict.query_unmapped()), io::ErrorKind::UnexpectedEof);

    let mut strict = IndexedReader::new(Cursor::new(cut()), index);
    strict.read_header().unwrap();
    strict.set_require_eof_block(true);
    assert_eq!(kind(strict.query(&region)), io::ErrorKind::UnexpectedEof);
    assert_eq!(
        kind(strict.query_regions(&regions)),
        io::ErrorKind::UnexpectedEof
    );

    let mut strict = IndexedReader::from_path(&full_path).unwrap();
    strict.set_require_eof_block(true);
    strict.read_header().unwrap();
    assert_eq!(strict.query(&region).unwrap().count(), 123);
}

#[test]
fn ubam_tools_read_and_report_a_missing_marker() {
    let tmp = TempDir::new("ubam");
    let cut_path = tmp.bam("cut.bam", &cut());
    let full_path = tmp.bam("full.bam", &full());

    // BamToFastq: the same FASTQ as from the complete file.
    let counts = BamToFastq::new()
        .run(&cut_path, tmp.path("cut.fq"))
        .unwrap();
    assert_eq!(counts.written, RECORDS);
    assert!(counts.eof_block_missing);
    let full_counts = BamToFastq::new()
        .run(&full_path, tmp.path("full.fq"))
        .unwrap();
    assert!(!full_counts.eof_block_missing);
    assert_eq!(
        fs::read(tmp.path("cut.fq")).unwrap(),
        fs::read(tmp.path("full.fq")).unwrap()
    );
    let mut out = Vec::new();
    let counts = BamToFastq::new()
        .write(Cursor::new(cut()), &mut out)
        .unwrap();
    assert!(counts.eof_block_missing);
    let err = BamToFastq::new()
        .set_require_eof_block(true)
        .run(&cut_path, tmp.path("strict.fq"))
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);

    // SplitBy.
    let summary = SplitBy::read_group()
        .run(&cut_path, tmp.path("split"))
        .unwrap();
    assert!(summary.eof_block_missing);
    let counts: Vec<u64> = summary.outputs.values().map(|o| o.records).collect();
    assert_eq!(counts, [1800, 900]);
    assert!(
        !SplitBy::read_group()
            .run(&full_path, tmp.path("split-full"))
            .unwrap()
            .eof_block_missing
    );
    let err = SplitBy::read_group()
        .set_require_eof_block(true)
        .run(&cut_path, tmp.path("split-strict"))
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);

    // CopyTags: either input may lack the marker.
    for (ubam, aligned, missing) in [
        (&cut_path, &full_path, true),
        (&full_path, &cut_path, true),
        (&full_path, &full_path, false),
    ] {
        let counts = CopyTags::new()
            .run(ubam, aligned, tmp.path("copied.bam"))
            .unwrap();
        assert_eq!(counts.records, RECORDS);
        assert_eq!(counts.eof_block_missing, missing);
    }
    let (counts, _) = CopyTags::new()
        .write(Cursor::new(cut()), Cursor::new(full()), Vec::new())
        .unwrap();
    assert!(counts.eof_block_missing);
    let err = CopyTags::new()
        .set_require_eof_block(true)
        .run(&full_path, &cut_path, tmp.path("strict.bam"))
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
}

#[cfg(feature = "fastq")]
#[test]
fn fastq_to_ubam_reports_bgzf_fastq_without_the_marker() {
    use std::io::Write;

    use okazaki_bam::ubam::FastqToUbam;

    let tmp = TempDir::new("import");
    let mut writer = okazaki_bgzf::Writer::new(Vec::new());
    for i in 0..3000 {
        writeln!(writer, "@r{i}\nACGTACGTAC\n+\nIIIIIIIIII").unwrap();
    }
    let mut fastq = writer.finish().unwrap();
    let full_path = tmp.path("full.fq.gz");
    fs::write(&full_path, &fastq).unwrap();
    fastq.truncate(fastq.len() - EOF_BLOCK.len());
    let cut_path = tmp.path("cut.fq.gz");
    fs::write(&cut_path, &fastq).unwrap();

    let counts = FastqToUbam::new()
        .run(&cut_path, tmp.path("cut.bam"))
        .unwrap();
    assert_eq!(counts.records, 3000);
    assert!(counts.eof_block_missing);
    let counts = FastqToUbam::new()
        .run(&full_path, tmp.path("full.bam"))
        .unwrap();
    assert!(!counts.eof_block_missing);
    let counts = FastqToUbam::new()
        .run_paired(&full_path, &cut_path, tmp.path("paired.bam"))
        .unwrap();
    assert_eq!(counts.records, 6000);
    assert!(counts.eof_block_missing);
    let (counts, _) = FastqToUbam::new()
        .write(Cursor::new(fastq), Vec::new())
        .unwrap();
    assert!(counts.eof_block_missing);
    let err = FastqToUbam::new()
        .set_require_eof_block(true)
        .run(&cut_path, tmp.path("strict.bam"))
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
}

#[cfg(feature = "async")]
#[tokio::test]
async fn async_indexed_reader_checks_the_end_of_the_file() {
    use okazaki_bam::r#async::IndexedReader as AsyncIndexedReader;

    let tmp = TempDir::new("async");
    let cut_path = tmp.bam("cut.bam", &cut());
    let full_path = tmp.bam("full.bam", &full());
    let region: Region = "chr2:50000-60000".parse().unwrap();

    let mut reader = AsyncIndexedReader::from_path(&cut_path).await.unwrap();
    assert!(reader.eof_block_missing());
    reader.read_header().await.unwrap();
    let mut query = reader.query(&region).unwrap();
    let mut n = 0;
    while let Some(rec) = query.next().await {
        rec.unwrap();
        n += 1;
    }
    assert_eq!(n, 123);

    let reader = AsyncIndexedReader::from_path(&full_path).await.unwrap();
    assert!(!reader.eof_block_missing());

    let mut strict = AsyncIndexedReader::from_path(&cut_path).await.unwrap();
    strict.set_require_eof_block(true);
    let err = strict.read_header().await.unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
    assert_eq!(
        strict.query(&region).map(|_| ()).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
    let err = strict.query_unmapped().await.map(|_| ()).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);

    let index_bytes = fs::read(cut_path.with_extension("bam.bai")).unwrap();
    let index = bai::Index::read(index_bytes.as_slice()).unwrap();
    let file = tokio::fs::File::open(&cut_path).await.unwrap();
    let mut reader = AsyncIndexedReader::new(file, index);
    assert!(!reader.eof_block_missing());
    reader.read_header().await.unwrap();
    assert!(reader.eof_block_missing());
}
