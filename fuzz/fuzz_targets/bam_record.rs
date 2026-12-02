//! Decodes arbitrary bytes as a single BAM record and as an uncompressed BAM stream.
#![no_main]

use std::io::Cursor;

use libfuzzer_sys::fuzz_target;
use okazaki_bam::{Reader, Record, RecordBatch, RecordBuilder, RecordRef};
use okazaki_sam::{FormatSam, Header, format_aux_text};

fn exercise(rec: RecordRef<'_>, header: &Header) {
    let _ = (
        rec.reference_id(),
        rec.raw_alignment_start(),
        rec.alignment_start(),
        rec.mapping_quality(),
        rec.bin(),
    );
    let _ = (
        rec.flags(),
        rec.mate_reference_id(),
        rec.mate_alignment_start(),
        rec.template_length(),
    );
    let _ = (
        rec.name(),
        rec.raw_name(),
        rec.gc_count(),
        rec.quality_scores_absent(),
    );
    let _ = rec.sequence_to_vec();
    let _ = rec.quality_scores();
    if let Ok(cigar) = rec.cigar() {
        let _ = cigar.lengths();
        for op in cigar.iter() {
            let _ = op.map(|op| op.to_bam_u32());
        }
    }
    let mut text = Vec::new();
    let mut encoded = Vec::new();
    for field in rec.aux_iter() {
        let Ok(field) = field else { break };
        format_aux_text(&mut text, field.tag, field.value.clone());
        let owned = field.value.to_owned_buf();
        let _ = owned.encode_bam(field.tag, &mut encoded);
        let _ = rec.aux_get(field.tag);
    }
    let _ = format!("{rec:?}");

    let _: Vec<u8> = rec.sequence_iter().collect();
    let _ = (rec.sequence_base(0), rec.alignment_end());
    if let Ok(builder) = RecordBuilder::from_record(rec) {
        let _ = builder.build();
    }
    // Direct SAM formatting matches formatting the decoded SAM record.
    if let Ok(sam) = rec.to_sam_record(header) {
        let mut direct = Vec::new();
        rec.format_sam_into(header, &mut direct).unwrap();
        let mut via = Vec::new();
        sam.format_into(&mut via);
        assert_eq!(direct, via);
        if let Ok(builder) = RecordBuilder::from_sam_record(&sam, header) {
            let _ = builder.build();
        }
    }
}

fuzz_target!(|data: &[u8]| {
    if let Ok(rec) = RecordRef::from_bytes(data) {
        exercise(rec, &Header::new());
        let owned = rec.to_owned();
        assert_eq!(owned.as_bytes(), data);
    }

    let mut reader = Reader::from_decompressed(Cursor::new(data));
    if let Ok(header) = reader.read_header() {
        let _ = header.to_sam_text();
        let mut rec = Record::default();
        while let Ok(true) = reader.read_record(&mut rec) {
            exercise(rec.as_ref(), &header);
        }
    }

    let mut reader = Reader::from_decompressed(Cursor::new(data));
    if let Ok(header) = reader.read_header() {
        let mut batch = RecordBatch::default();
        while let Ok(n) = reader.read_batch(&mut batch, 256) {
            if n == 0 {
                break;
            }
            for rec in batch.iter() {
                exercise(rec, &header);
            }
        }
    }
});
