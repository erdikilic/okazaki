//! VCF and BCF `ReaderBuilder` and `WriterBuilder`: compression, threads and paths.

use std::io::{self, Read, Write};
use std::num::NonZeroUsize;

use okazaki_vcf::{Compression, Header, ReaderBuilder, Record, WriterBuilder, bcf};

const HEADER: &[u8] = b"##fileformat=VCFv4.3\n##contig=<ID=chr1>\n\
    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

fn two() -> NonZeroUsize {
    NonZeroUsize::new(2).unwrap()
}

fn records(n: u64) -> Vec<Record> {
    (1..=n)
        .map(|pos| Record::parse(&format!("chr1\t{pos}\t.\tA\tC\t.\tPASS\t.")).unwrap())
        .collect()
}

fn write_vcf(builder: WriterBuilder, n: u64) -> Vec<u8> {
    let mut writer = builder.build_from_writer(Vec::new()).unwrap();
    writer
        .write_header(&Header::parse(HEADER).unwrap())
        .unwrap();
    for record in records(n) {
        writer.write_record(&record).unwrap();
    }
    writer.finish().unwrap()
}

fn read_vcf(builder: ReaderBuilder, data: impl Read + Send + 'static) -> io::Result<Vec<Record>> {
    let mut reader = builder.build_from_reader(data)?;
    reader.read_header()?;
    reader.records().collect()
}

/// A reader returning at most one byte per call, like a slow pipe.
struct Trickle(io::Cursor<Vec<u8>>);

impl Read for Trickle {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = buf.len().min(1);
        self.0.read(&mut buf[..n])
    }
}

#[test]
fn vcf_writers_and_readers_agree_on_every_compression() {
    let plain = write_vcf(WriterBuilder::new(), 5_000);
    assert!(plain.starts_with(b"##fileformat"));
    let single = write_vcf(
        WriterBuilder::new().set_compression(Compression::Bgzf),
        5_000,
    );
    let multi = write_vcf(
        WriterBuilder::new()
            .set_compression(Compression::Bgzf)
            .set_worker_count(two()),
        5_000,
    );
    assert_eq!(single, multi);
    assert!(okazaki_bgzf::is_bgzf(&single));

    let mut gzip = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    gzip.write_all(&plain).unwrap();
    let gzip = gzip.finish().unwrap();

    let expected = records(5_000);
    for data in [plain.clone(), single.clone(), gzip] {
        for builder in [
            ReaderBuilder::new(),
            ReaderBuilder::new().set_worker_count(two()),
        ] {
            assert_eq!(
                read_vcf(builder, io::Cursor::new(data.clone())).unwrap(),
                expected
            );
        }
        let trickle = Trickle(io::Cursor::new(data));
        assert_eq!(read_vcf(ReaderBuilder::new(), trickle).unwrap(), expected);
    }

    // A set compression skips detection.
    let forced = ReaderBuilder::new().set_compression(Compression::Plain);
    assert_eq!(
        read_vcf(forced, io::Cursor::new(single.clone()))
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidData
    );
    let forced = ReaderBuilder::new().set_compression(Compression::Bgzf);
    assert!(read_vcf(forced, io::Cursor::new(plain)).is_err());

    // BGZF without the end-of-file marker block: read by default, an error in strict mode.
    let cut = single[..single.len() - okazaki_bgzf::EOF_BLOCK.len()].to_vec();
    for builder in [
        ReaderBuilder::new(),
        ReaderBuilder::new().set_worker_count(two()),
    ] {
        assert_eq!(
            read_vcf(builder.clone(), io::Cursor::new(cut.clone())).unwrap(),
            expected
        );
        let strict = builder.set_require_eof_block(true);
        assert_eq!(
            read_vcf(strict, io::Cursor::new(cut.clone()))
                .unwrap_err()
                .kind(),
            io::ErrorKind::UnexpectedEof
        );
    }
}

#[test]
fn vcf_writer_builder_follows_the_file_extension() {
    let dir = std::env::temp_dir();
    let id = std::process::id();
    for (name, bgzf) in [("a.vcf", false), ("a.vcf.gz", true), ("a.vcf.bgz", true)] {
        let path = dir.join(format!("okazaki-vcf-test-{id}-{name}"));
        let mut writer = WriterBuilder::new().build_from_path(&path).unwrap();
        writer
            .write_header(&Header::parse(HEADER).unwrap())
            .unwrap();
        writer.write_record(&records(1)[0]).unwrap();
        writer.finish().unwrap();
        let data = std::fs::read(&path).unwrap();
        assert_eq!(okazaki_bgzf::is_bgzf(&data), bgzf, "{name}");
        let mut reader = okazaki_vcf::Reader::from_path(&path).unwrap();
        reader.read_header().unwrap();
        assert_eq!(reader.records().count(), 1, "{name}");
        std::fs::remove_file(&path).unwrap();
    }
}

#[test]
fn bcf_writers_and_readers_agree_on_every_compression() {
    let header = Header::parse(HEADER).unwrap();
    let write = |builder: bcf::WriterBuilder| {
        let mut writer = builder.build_from_writer(Vec::new()).unwrap();
        writer.write_header(&header).unwrap();
        for record in records(3_000) {
            writer.write_record(&record).unwrap();
        }
        writer.finish().unwrap()
    };
    let single = write(bcf::WriterBuilder::new());
    let multi = write(bcf::WriterBuilder::new().set_worker_count(two()));
    let plain = write(bcf::WriterBuilder::new().set_compression(Compression::Plain));
    assert_eq!(single, multi);
    assert!(okazaki_bgzf::is_bgzf(&single));
    assert!(plain.starts_with(b"BCF\x02\x02"));

    let expected = records(3_000);
    for data in [single, plain] {
        for builder in [
            bcf::ReaderBuilder::new(),
            bcf::ReaderBuilder::new().set_worker_count(two()),
        ] {
            let mut reader = builder
                .build_from_reader(io::Cursor::new(data.clone()))
                .unwrap();
            reader.read_header().unwrap();
            let mut record = Record::default();
            let mut got = Vec::new();
            while reader.read_record(&mut record).unwrap() {
                got.push(record.clone());
            }
            assert_eq!(got, expected);
        }
    }
}

#[test]
fn bcf_builders_write_and_read_paths() {
    let path = std::env::temp_dir().join(format!(
        "okazaki-vcf-test-{}-builders.bcf",
        std::process::id()
    ));
    let mut writer = bcf::WriterBuilder::new()
        .set_index(true)
        .build_from_path(&path)
        .unwrap();
    writer
        .write_header(&Header::parse(HEADER).unwrap())
        .unwrap();
    for record in records(10) {
        writer.write_record(&record).unwrap();
    }
    let (_, index) = writer.finish_with_index().unwrap();
    assert_eq!(index, okazaki_vcf::csi::build_from_path(&path).unwrap());

    let mut reader = bcf::Reader::from_path(&path).unwrap();
    reader.read_header().unwrap();
    let mut record = Record::default();
    let mut n = 0;
    while reader.read_record(&mut record).unwrap() {
        n += 1;
    }
    assert_eq!(n, 10);
    std::fs::remove_file(&path).unwrap();

    let rejected = bcf::WriterBuilder::new()
        .set_index(true)
        .set_worker_count(two())
        .build_from_path(&path);
    assert_eq!(rejected.unwrap_err().kind(), io::ErrorKind::InvalidInput);
    assert!(!path.exists());
}
