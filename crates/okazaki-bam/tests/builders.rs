//! `ReaderBuilder` and `WriterBuilder`: thread settings, paths and end-of-file marker handling.

use std::io::{self, Cursor, Read};
use std::num::NonZeroUsize;
use std::sync::Arc;

use okazaki_bam::{Reader, ReaderBuilder, Record, RecordBuilder, WriterBuilder};
use okazaki_bgzf::{CompressionLevel, EOF_BLOCK};
use okazaki_sam::{Flags, Header};

fn write(builder: WriterBuilder, n: usize) -> Vec<u8> {
    let mut writer = builder.build_from_writer(Vec::new()).unwrap();
    writer.write_header(&Header::new()).unwrap();
    for i in 0..n {
        let record = RecordBuilder::new()
            .set_name(format!("read{i}"))
            .set_flags(Flags::UNMAPPED)
            .set_sequence("ACGTACGTAC")
            .build()
            .unwrap();
        writer.write_record(record.as_ref()).unwrap();
    }
    writer.finish().unwrap()
}

fn count<R: io::BufRead>(mut reader: Reader<R>) -> io::Result<usize> {
    reader.read_header()?;
    let mut record = Record::default();
    let mut n = 0;
    while reader.read_record(&mut record)? {
        n += 1;
    }
    Ok(n)
}

#[test]
fn single_and_multithreaded_writers_write_the_same_bytes() {
    let level = CompressionLevel::FAST;
    let single = write(WriterBuilder::new().set_compression_level(level), 20_000);
    let multi = write(
        WriterBuilder::new()
            .set_compression_level(level)
            .set_worker_count(NonZeroUsize::new(3).unwrap()),
        20_000,
    );
    assert_eq!(single, multi);
    assert!(single.ends_with(&EOF_BLOCK));
    assert_eq!(count(Reader::new(single.as_slice())).unwrap(), 20_000);
}

#[test]
fn builders_write_and_read_paths() {
    let path = std::env::temp_dir().join(format!(
        "okazaki-bam-test-{}-builders.bam",
        std::process::id()
    ));
    let mut writer = WriterBuilder::new()
        .set_worker_count(NonZeroUsize::new(2).unwrap())
        .build_from_path(&path)
        .unwrap();
    writer.write_header(&Header::new()).unwrap();
    let record = RecordBuilder::new()
        .set_name("r1")
        .set_flags(Flags::UNMAPPED)
        .set_sequence("ACGT")
        .build()
        .unwrap();
    writer.write_record(record.as_ref()).unwrap();
    writer.finish().unwrap();

    let reader = ReaderBuilder::new()
        .set_worker_count(NonZeroUsize::new(2).unwrap())
        .build_from_path(&path)
        .unwrap();
    assert_eq!(count(reader).unwrap(), 1);
    std::fs::remove_file(&path).unwrap();
}

/// As htslib (which warns), a BAM file without the BGZF end-of-file marker block is read by
/// default and the BGZF reader reports it; `set_require_eof_block(true)` makes it an error.
#[test]
fn reader_builder_reads_and_reports_a_missing_eof_block() {
    let bam = write(WriterBuilder::new(), 100);
    let cut = bam[..bam.len() - EOF_BLOCK.len()].to_vec();

    let strict = ReaderBuilder::new()
        .set_require_eof_block(true)
        .build_from_reader(Cursor::new(cut.clone()))
        .unwrap();
    assert_eq!(
        count(strict).unwrap_err().kind(),
        io::ErrorKind::UnexpectedEof
    );
    for (input, missing) in [(cut, true), (bam, false)] {
        let reader = ReaderBuilder::new()
            .build_from_reader(Cursor::new(input))
            .unwrap();
        let status = reader.get_ref().eof_block_status();
        assert_eq!(count(reader).unwrap(), 100);
        assert_eq!(status.eof_block_missing(), missing);
    }
}

#[test]
fn reader_builder_runs_on_the_given_pool() {
    let bam = write(WriterBuilder::new(), 1_000);
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap(),
    );
    let reader = ReaderBuilder::new()
        .set_rayon_pool(Arc::clone(&pool))
        .build_from_reader(Cursor::new(bam))
        .unwrap();
    assert!(
        reader
            .get_ref()
            .rayon_pool()
            .is_some_and(|p| Arc::ptr_eq(p, &pool))
    );
    let mut bytes = Vec::new();
    reader.into_inner().read_to_end(&mut bytes).unwrap();
    assert!(!bytes.is_empty());
}
