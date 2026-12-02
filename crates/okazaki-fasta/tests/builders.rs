//! `ReaderBuilder` input detection and `WriterBuilder` line widths.

use std::io::{self, Read, Write};

use okazaki_fasta::{Reader, ReaderBuilder, RecordRef, Writer, WriterBuilder};

/// A reader returning at most one byte per call, like a slow pipe.
struct Trickle(io::Cursor<Vec<u8>>);

impl Read for Trickle {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = buf.len().min(1);
        self.0.read(&mut buf[..n])
    }
}

fn sequences(reader: Reader<Box<dyn io::BufRead + Send>>) -> Vec<Vec<u8>> {
    let mut reader = reader;
    reader.records().map(|r| r.unwrap().sequence).collect()
}

#[test]
fn reader_builder_detects_compression_of_streams() {
    let text = b">a\nACGT\nAC\n>b\nGG\n".to_vec();
    let mut bgzf = okazaki_bgzf::Writer::new(Vec::new());
    bgzf.write_all(&text).unwrap();
    let bgzf = bgzf.finish().unwrap();
    let mut gzip = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    gzip.write_all(&text).unwrap();
    let gzip = gzip.finish().unwrap();

    for data in [text, bgzf, gzip] {
        let reader = ReaderBuilder::new()
            .build_from_reader(Trickle(io::Cursor::new(data)))
            .unwrap();
        assert_eq!(sequences(reader), [b"ACGTAC".to_vec(), b"GG".to_vec()]);
    }
}

#[test]
fn writer_builder_sets_the_line_width_of_paths() {
    let path = std::env::temp_dir().join(format!(
        "okazaki-fasta-test-{}-builders.fa",
        std::process::id()
    ));
    let record = RecordRef::new(b"chr1", b"ACGTACGTAC");
    let mut writer = WriterBuilder::new()
        .set_line_width(Some(4))
        .build_from_path(&path)
        .unwrap();
    writer.write_record(record).unwrap();
    writer.finish().unwrap();
    assert_eq!(std::fs::read(&path).unwrap(), b">chr1\nACGT\nACGT\nAC\n");

    let mut writer = Writer::from_path(&path).unwrap();
    writer.write_record(record).unwrap();
    writer.finish().unwrap();
    assert_eq!(std::fs::read(&path).unwrap(), b">chr1\nACGTACGTAC\n");
    std::fs::remove_file(&path).unwrap();
}
