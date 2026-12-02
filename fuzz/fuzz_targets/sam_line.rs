//! Parses arbitrary bytes as SAM header text, a single SAM line, and a SAM stream.
#![no_main]

use std::io::Cursor;

use libfuzzer_sys::fuzz_target;
use okazaki_sam::{Header, Reader, Record, RecordRef, Writer, parse_aux_text_fields};

fn exercise(line: &RecordRef<'_>, dst: &mut Record) {
    let _ = (
        line.name(),
        line.flags(),
        line.reference_name(),
        line.alignment_start(),
    );
    let _ = (
        line.mapping_quality(),
        line.mate_reference_name(),
        line.mate_alignment_start(),
        line.template_length(),
    );
    let _ = (line.sequence(), line.quality_scores(), line.raw_aux());
    let mut cigar = Vec::new();
    let _ = line.cigar_into(&mut cigar);
    let _ = line.parse_aux();
    if line.decode_into(dst).is_ok() {
        let mut out = Vec::new();
        dst.format_into(&mut out);
    }
}

fuzz_target!(|data: &[u8]| {
    if let Ok(mut header) = Header::parse_sam_text(data) {
        let round_trips = Header::parse_sam_text(&header.to_sam_text()).is_ok();
        let _ = header.clone().push_program(b"fuzz", None, None, None);
        // Rewriting the @SQ lines in another order keeps text and dictionary in sync.
        let mut references = header.references().to_vec();
        references.reverse();
        header.set_references(references.clone()).unwrap();
        if round_trips {
            let reparsed = Header::parse_sam_text(&header.to_sam_text()).unwrap();
            assert_eq!(reparsed.references(), &references[..]);
        }
    }
    let _ = parse_aux_text_fields(data);

    let mut record = Record::new();
    for line in data.split(|&b| b == b'\n') {
        if let Ok(parsed) = RecordRef::parse_line(line) {
            exercise(&parsed, &mut record);
        }
    }

    let mut reader = Reader::new(Cursor::new(data));
    if let Ok(header) = reader.read_header() {
        let mut writer = Writer::new(Vec::new());
        let _ = writer.write_header(&header);
        while let Ok(true) = reader.read_record(&mut record) {
            let _ = writer.write_record(&record);
        }
    }
});
