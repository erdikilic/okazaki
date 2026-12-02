//! Parses arbitrary bytes as FASTQ, record by record and in batches, and as possibly compressed
//! FASTQ with compression detection.
#![no_main]

use std::io::Cursor;

use libfuzzer_sys::fuzz_target;
use okazaki_fastq::{ParseError, Reader, Record, RecordBatch, RecordRef, Writer};

fn exercise(rec: RecordRef<'_>, writer: &mut Writer<Vec<u8>>, phred: &mut Vec<u8>) {
    let _ = (
        rec.id(),
        rec.description(),
        rec.has_sam_tags(),
        rec.raw_sam_tags(),
        rec.gc_count(),
    );
    let _ = rec.parse_sam_tags();
    let _ = rec.validate_quality_scores();
    if rec.decode_quality_scores_into(phred).is_ok() {
        let _ = writer.write_record_phred(rec.id(), rec.sequence(), phred);
    }
}

fuzz_target!(|data: &[u8]| {
    let mut writer = Writer::new(Vec::new());
    let mut phred = Vec::new();

    let mut reader = Reader::with_capacity(Cursor::new(data), 0);
    let mut record = Record::default();
    while let Ok(true) = reader.read_record(&mut record) {
        exercise(record.as_ref(), &mut writer, &mut phred);
    }

    let mut reader = Reader::with_capacity(Cursor::new(data), 0);
    let mut batch = RecordBatch::default();
    while let Ok(n) = reader.read_batch(&mut batch) {
        if n == 0 {
            break;
        }
        for rec in batch.iter() {
            exercise(rec, &mut writer, &mut phred);
        }
    }

    // Detection, then plain, BGZF, gzip or Zstandard decoding; errors name their position.
    if let Ok(mut reader) = Reader::from_compressed(Cursor::new(data.to_vec())) {
        loop {
            match reader.read_record(&mut record) {
                Ok(true) => exercise(record.as_ref(), &mut writer, &mut phred),
                Ok(false) => break,
                Err(e) => {
                    let _ = (e.to_string(), ParseError::from_io_error(&e));
                    break;
                },
            }
        }
    }
});
