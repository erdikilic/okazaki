//! Edge-case tests for header validation, reader error recovery, records, and aux fields.

use std::io::{self, BufReader};

use okazaki_sam::aux::scan_field_bounds;
use okazaki_sam::{
    AuxArrayBuf, AuxIter, AuxValueBuf, CigarKind, CigarOp, Header, HeaderRecord, Reader, Record,
    RecordRef, Tag, parse_aux_text_fields, parse_cigar_into,
};

fn decode_line(line: &str) -> io::Result<Record> {
    let rref = RecordRef::parse_line(line.as_bytes())?;
    let mut rec = Record::new();
    rref.decode_into(&mut rec)?;
    Ok(rec)
}

fn record_line(cigar: &str, seq: &str, qual: &str, aux: &str) -> String {
    format!("r\t0\tc\t1\t60\t{cigar}\t*\t0\t0\t{seq}\t{qual}{aux}")
}

fn assert_invalid_data<T: std::fmt::Debug>(res: io::Result<T>) {
    let err = res.expect_err("expected InvalidData error");
    assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{err}");
}

// ---- Header: @SQ validation keeps references() aligned with @SQ lines

#[test]
fn header_rejects_sq_without_ln() {
    let txt = "@SQ\tSN:chrA\n@SQ\tSN:chrB\tLN:10\n";
    assert_invalid_data(Header::parse_sam_text(txt.as_bytes()));
}

#[test]
fn header_rejects_sq_without_sn() {
    let txt = "@SQ\tLN:10\n";
    assert_invalid_data(Header::parse_sam_text(txt.as_bytes()));
}

#[test]
fn header_rejects_sq_ln_out_of_range() {
    for ln in ["0", "2147483648", "5000000000", "abc", "-1", ""] {
        let txt = format!("@SQ\tSN:chrA\tLN:{ln}\n@SQ\tSN:chrB\tLN:10\n");
        assert_invalid_data(Header::parse_sam_text(txt.as_bytes()));
    }
}

#[test]
fn header_accepts_sq_ln_at_i32_max() {
    let txt = "@SQ\tSN:chrA\tLN:2147483647\n@SQ\tSN:chrB\tLN:10\n";
    let h = Header::parse_sam_text(txt.as_bytes()).unwrap();
    assert_eq!(h.references().len(), 2);
    assert_eq!(h.references()[0].length, i32::MAX as u32);
    assert_eq!(h.references()[1].name, b"chrB");
}

#[test]
fn header_rejects_duplicate_sq_names() {
    let txt = "@SQ\tSN:chrA\tLN:5\n@SQ\tSN:chrA\tLN:10\n";
    assert_invalid_data(Header::parse_sam_text(txt.as_bytes()));
}

#[test]
fn header_comment_without_tab_keeps_text() {
    let h = Header::parse_sam_text(b"@COsome comment\n@CO\n").unwrap();
    assert_eq!(
        h.records(),
        &[
            HeaderRecord::Comment(b"some comment".to_vec()),
            HeaderRecord::Comment(Vec::new()),
        ]
    );
}

// ---- Reader: for_each_line_ref consumes delivered lines before returning an error

const FOUR_RECORDS: &[u8] = b"@HD\tVN:1.6\n\
r0\t4\t*\t0\t255\t*\t*\t0\t0\tA\tI\n\
r1\t4\t*\t0\t255\t*\t*\t0\t0\tA\tI\n\
r2\t4\t*\t0\t255\t*\t*\t0\t0\tA\tI\n\
r3\t4\t*\t0\t255\t*\t*\t0\t0\tA\tI\n";

#[test]
fn for_each_line_ref_callback_error_resumes_after_failing_line() {
    let mut rd = Reader::new(BufReader::new(FOUR_RECORDS));
    rd.read_header().unwrap();
    let mut seen = Vec::new();
    let res = rd.for_each_line_ref(|r| {
        seen.push(r.raw_name().to_vec());
        if r.raw_name() == b"r1" {
            return Err(io::Error::other("stop"));
        }
        Ok(())
    });
    assert!(res.is_err());
    assert_eq!(seen, [b"r0".to_vec(), b"r1".to_vec()]);
    let mut rec = Record::new();
    assert!(rd.read_record(&mut rec).unwrap());
    assert_eq!(rec.name, b"r2");
}

#[test]
fn for_each_line_ref_parse_error_resumes_after_failing_line() {
    let text = b"@HD\tVN:1.6\n\
r0\t4\t*\t0\t255\t*\t*\t0\t0\tA\tI\n\
r1\t4\t*\t0\t255\t*\t*\t0\t0\tA\tI\n\
BADLINE\n\
r3\t4\t*\t0\t255\t*\t*\t0\t0\tA\tI\n";
    let mut rd = Reader::new(BufReader::new(&text[..]));
    rd.read_header().unwrap();
    let mut n = 0;
    assert_invalid_data(rd.for_each_line_ref(|_| {
        n += 1;
        Ok(())
    }));
    assert_eq!(n, 2);
    let mut rec = Record::new();
    assert!(rd.read_record(&mut rec).unwrap());
    assert_eq!(rec.name, b"r3");
}

// ---- Record: CIGAR, SEQ/QUAL consistency

#[test]
fn cigar_accepts_zero_length_ops() {
    let mut ops = Vec::new();
    parse_cigar_into(b"0M1M", &mut ops).unwrap();
    assert_eq!(
        ops,
        [
            CigarOp::new(CigarKind::Match, 0),
            CigarOp::new(CigarKind::Match, 1)
        ]
    );
    let line = record_line("0M1M", "A", "I", "");
    assert_eq!(decode_line(&line).unwrap().cigar, ops);
}

#[test]
fn cigar_rejects_missing_length_and_empty_field() {
    let mut ops = Vec::new();
    assert_invalid_data(parse_cigar_into(b"M", &mut ops));
    assert_invalid_data(parse_cigar_into(b"1M2", &mut ops));
    assert_invalid_data(parse_cigar_into(b"", &mut ops));
    parse_cigar_into(b"*", &mut ops).unwrap();
    assert!(ops.is_empty());

    let line = record_line("", "A", "I", "");
    assert_invalid_data(decode_line(&line));
}

#[test]
fn record_rejects_seq_qual_length_mismatch() {
    let line = record_line("1M", "A", "II", "");
    assert_invalid_data(decode_line(&line));

    // QUAL `*` is not a mismatch; QUAL without SEQ is rejected (SAMv1 §1.4, field 11).
    decode_line(&record_line("1M", "A", "*", "")).unwrap();
    assert_invalid_data(decode_line(&record_line("*", "*", "II", "")));
}

// ---- Aux fields

#[test]
fn aux_rejects_duplicate_tags() {
    assert_invalid_data(parse_aux_text_fields(b"NM:i:1\tNM:i:2"));
    let line = record_line("1M", "A", "I", "\tNM:i:1\tNM:i:2");
    assert_invalid_data(decode_line(&line));
}

#[test]
fn aux_array_rejects_empty_elements() {
    for field in [&b"XB:B:c,"[..], b"XB:B:c,1,", b"XB:B:c,1,,2", b"XB:B:f,"] {
        assert_invalid_data(parse_aux_text_fields(field));
    }

    let empty = parse_aux_text_fields(b"XB:B:c").unwrap();
    assert_eq!(empty.len(), 1);
}

#[test]
fn scan_field_bounds_out_of_range_position_errors() {
    let raw = b"NMC\x01";
    assert!(scan_field_bounds(raw, raw.len()).is_err());
    assert!(scan_field_bounds(raw, raw.len() + 10).is_err());
    assert!(scan_field_bounds(raw, usize::MAX).is_err());
}

/// One field per aux type, as `(tag, value)` and the BAM bytes encoding them all.
fn every_aux_type() -> (Vec<(Tag, AuxValueBuf)>, Vec<u8>) {
    let fields = vec![
        (Tag::new(b'X', b'A'), AuxValueBuf::Character(b'q')),
        (Tag::new(b'X', b'c'), AuxValueBuf::Int8(-5)),
        (Tag::new(b'X', b'C'), AuxValueBuf::UInt8(200)),
        (Tag::new(b'X', b's'), AuxValueBuf::Int16(-300)),
        (Tag::new(b'X', b'S'), AuxValueBuf::UInt16(60_000)),
        (Tag::new(b'X', b'i'), AuxValueBuf::Int32(-70_000)),
        (Tag::new(b'X', b'I'), AuxValueBuf::UInt32(4_000_000_000)),
        (Tag::new(b'X', b'f'), AuxValueBuf::Float(1.5)),
        (Tag::new(b'X', b'Z'), AuxValueBuf::String(b"hello".to_vec())),
        (Tag::new(b'X', b'z'), AuxValueBuf::String(Vec::new())),
        (Tag::new(b'X', b'H'), AuxValueBuf::Hex(b"1AE3".to_vec())),
        (
            Tag::new(b'B', b'c'),
            AuxValueBuf::Array(AuxArrayBuf::Int8(vec![-1, 2])),
        ),
        (
            Tag::new(b'B', b'C'),
            AuxValueBuf::Array(AuxArrayBuf::UInt8(Vec::new())),
        ),
        (
            Tag::new(b'B', b's'),
            AuxValueBuf::Array(AuxArrayBuf::Int16(vec![-3])),
        ),
        (
            Tag::new(b'B', b'S'),
            AuxValueBuf::Array(AuxArrayBuf::UInt16(vec![4, 5])),
        ),
        (
            Tag::new(b'B', b'i'),
            AuxValueBuf::Array(AuxArrayBuf::Int32(vec![-6])),
        ),
        (
            Tag::new(b'B', b'I'),
            AuxValueBuf::Array(AuxArrayBuf::UInt32(vec![7, 8, 9])),
        ),
        (
            Tag::new(b'B', b'f'),
            AuxValueBuf::Array(AuxArrayBuf::Float(vec![0.25])),
        ),
    ];
    let mut raw = Vec::new();
    for (tag, value) in &fields {
        value.encode_bam(*tag, &mut raw).unwrap();
    }
    (fields, raw)
}

/// Tags, spans and the final error of `raw` as found by [`scan_field_bounds`].
fn scanned_fields(raw: &[u8]) -> (Vec<(Tag, std::ops::Range<usize>)>, Option<String>) {
    let mut fields = Vec::new();
    let mut pos = 0;
    while pos < raw.len() {
        match scan_field_bounds(raw, pos) {
            Ok((tag, end, _)) => {
                fields.push((Tag::from(tag), pos..end));
                pos = end;
            },
            Err(e) => return (fields, Some(e.to_string())),
        }
    }
    (fields, None)
}

/// Tags, spans and the final error of `raw` as yielded by [`AuxIter`].
fn iterated_fields(raw: &[u8]) -> (Vec<(Tag, std::ops::Range<usize>)>, Option<String>) {
    let mut fields = Vec::new();
    for field in AuxIter::new(raw) {
        match field {
            Ok(f) => fields.push((f.tag, f.span)),
            Err(e) => {
                assert_eq!(e.kind(), io::ErrorKind::InvalidData);
                return (fields, Some(e.to_string()));
            },
        }
    }
    (fields, None)
}

#[test]
fn aux_iter_decodes_every_type() {
    let (expected, raw) = every_aux_type();
    let decoded: Vec<_> = AuxIter::new(&raw)
        .map(|f| f.map(|f| (f.tag, f.value.to_owned_buf())))
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(decoded, expected);
}

#[test]
fn aux_iter_matches_scan_field_bounds_on_truncated_and_corrupt_data() {
    let (_, raw) = every_aux_type();
    for len in 0..=raw.len() {
        let prefix = &raw[..len];
        assert_eq!(
            iterated_fields(prefix),
            scanned_fields(prefix),
            "prefix {len}"
        );
    }
    for i in 0..raw.len() {
        for b in [
            0u8, 1, b'A', b'B', b'H', b'Z', b'c', b'f', b'i', b's', b'x', 0x7f, 0xff,
        ] {
            let mut corrupt = raw.clone();
            corrupt[i] = b;
            assert_eq!(
                iterated_fields(&corrupt),
                scanned_fields(&corrupt),
                "byte {i} set to {b:#04x}"
            );
        }
    }
}

#[test]
fn aux_hex_rejects_lowercase_digits() {
    assert!(parse_aux_text_fields(b"XH:H:1AE3").is_ok());
    assert_invalid_data(parse_aux_text_fields(b"XH:H:1ae3"));
}

#[test]
fn record_rejects_empty_or_overlong_qname() {
    let empty = "\t0\tc\t1\t60\t*\t*\t0\t0\t*\t*";
    assert_invalid_data(RecordRef::parse_line(empty.as_bytes()));

    let max = format!("{}\t0\tc\t1\t60\t*\t*\t0\t0\t*\t*", "q".repeat(254));
    assert!(decode_line(&max).is_ok());
    let long = format!("{}\t0\tc\t1\t60\t*\t*\t0\t0\t*\t*", "q".repeat(255));
    assert_invalid_data(RecordRef::parse_line(long.as_bytes()));

    assert!(decode_line("*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*").is_ok());
}

#[test]
fn record_rejects_positions_beyond_i32_max() {
    for (pos, pnext) in [
        ("2147483648", "0"),
        ("1", "2147483648"),
        ("4294967295", "1"),
    ] {
        let line = format!("r\t0\tc\t{pos}\t60\t4M\t=\t{pnext}\t0\tACGT\t*");
        assert_invalid_data(decode_line(&line));
    }
    let line = "r\t0\tc\t2147483647\t60\t*\t=\t2147483647\t0\t*\t*";
    let rec = decode_line(line).unwrap();
    assert_eq!(rec.alignment_start, Some(i32::MAX as u32));
    assert_eq!(rec.mate_alignment_start, Some(i32::MAX as u32));
}

#[test]
fn writer_rejects_reference_lengths_outside_sam_range() {
    for length in [0, 1 << 31, u32::MAX] {
        let mut header = Header::default();
        header.add_reference(b"chr1", length).unwrap();
        let mut w = okazaki_sam::Writer::new(Vec::new());
        let err = w.write_header(&header).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "{err}");
    }
    let mut header = Header::default();
    header.add_reference(b"chr1", i32::MAX as u32).unwrap();
    let mut w = okazaki_sam::Writer::new(Vec::new());
    w.write_header(&header).unwrap();
    let text = w.into_inner().unwrap();
    let parsed = Header::parse_sam_text(&text).unwrap();
    assert_eq!(parsed.references()[0].length, i32::MAX as u32);
}

#[test]
fn aux_non_finite_floats_use_htslib_spelling() {
    use okazaki_sam::{AuxArrayBuf, AuxValueBuf, Tag, format_aux_buf_text};
    let tag = Tag::new(b'X', b'F');
    let cases = [
        (f32::NAN, "nan"),
        (f32::INFINITY, "inf"),
        (f32::NEG_INFINITY, "-inf"),
        (1.5, "1.5"),
    ];
    for (x, text) in cases {
        let mut out = Vec::new();
        format_aux_buf_text(&mut out, tag, &AuxValueBuf::Float(x));
        assert_eq!(out, format!("XF:f:{text}").as_bytes());
        let (_, back) = parse_aux_text_fields(&out).unwrap().remove(0);
        let AuxValueBuf::Float(y) = back else {
            panic!("expected a float, got {back:?}")
        };
        assert!(x.to_bits() == y.to_bits() || (x.is_nan() && y.is_nan()));

        let mut out = Vec::new();
        let array = AuxValueBuf::Array(AuxArrayBuf::Float(vec![x, 2.0]));
        format_aux_buf_text(&mut out, tag, &array);
        assert_eq!(out, format!("XF:B:f,{text},2").as_bytes());
        parse_aux_text_fields(&out).unwrap();

        // The borrowed-value formatter agrees with the owned one.
        let mut bam = Vec::new();
        array.encode_bam(tag, &mut bam).unwrap();
        let field = AuxIter::new(&bam).next().unwrap().unwrap();
        let mut borrowed = Vec::new();
        okazaki_sam::format_aux_text(&mut borrowed, tag, field.value);
        assert_eq!(borrowed, out);
    }
}

#[test]
fn records_iterator_yields_owned_records_and_stops_after_an_error() {
    let sam = "@SQ\tSN:c\tLN:100\nr1\t0\tc\t1\t60\t1M\t*\t0\t0\tA\tI\n\
               r2\t0\tc\t2\t60\t1M\t*\t0\t0\tC\tI\nbad\n\
               r3\t0\tc\t3\t60\t1M\t*\t0\t0\tG\tI\n";
    let mut reader = Reader::new(BufReader::new(sam.as_bytes()));
    reader.read_header().unwrap();
    let results: Vec<io::Result<Record>> = reader.records().collect();
    assert_eq!(results.len(), 3);
    assert_eq!(results[0].as_ref().unwrap().name, b"r1");
    assert_eq!(results[1].as_ref().unwrap().name, b"r2");
    assert!(results[2].is_err());
}

#[test]
fn writer_finish_flushes_and_returns_the_inner_writer() {
    let mut header = Header::new();
    header.add_reference("c", 100).unwrap();
    let mut writer = okazaki_sam::Writer::new(io::BufWriter::new(Vec::new()));
    writer.write_header(&header).unwrap();
    assert!(writer.get_ref().unwrap().get_ref().is_empty());
    let out = writer.finish().unwrap();
    assert_eq!(out.get_ref().as_slice(), b"@SQ\tSN:c\tLN:100\n");
}

#[test]
fn record_rejects_empty_mandatory_columns_and_trailing_tab() {
    let cases = [
        // Empty RNAME (col 3)
        "r\t4\t\t0\t255\t*\t*\t0\t0\t*\t*",
        // Empty RNEXT (col 7)
        "r\t4\t*\t0\t255\t*\t\t0\t0\t*\t*",
        // Empty SEQ (col 10)
        "r\t4\t*\t0\t255\t*\t*\t0\t0\t\t*",
        // Empty QUAL (col 11), no aux
        "r\t4\t*\t0\t255\t*\t*\t0\t0\t*\t",
        // Empty QUAL (col 11), with aux
        "r\t4\t*\t0\t255\t*\t*\t0\t0\t*\t\tNM:i:0",
        // Trailing TAB after QUAL with no aux field
        "r\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\t",
        "r\t0\tc\t1\t60\t1M\t*\t0\t0\tA\tI\t",
    ];
    for line in cases {
        assert_invalid_data(RecordRef::parse_line(line.as_bytes()));
        assert_invalid_data(decode_line(line));
    }
}

#[test]
fn aux_encode_bam_rejects_embedded_nul_without_mutating_dst() {
    let tag = Tag::new(b'X', b'Z');
    for val in [
        AuxValueBuf::String(b"ab\0cd".to_vec()),
        AuxValueBuf::String(b"\0".to_vec()),
        AuxValueBuf::Hex(b"AA\0BB".to_vec()),
    ] {
        let mut dst = b"prefix".to_vec();
        let err = val.encode_bam(tag, &mut dst).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "{err}");
        assert_eq!(dst, b"prefix");
    }
}

#[test]
fn header_push_program_rejects_empty_base_id_and_preserves_non_utf8_suffix() {
    let mut header = Header::new();
    let err = header.push_program(b"", None, None, None).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "{err}");
    assert_eq!(header.programs().count(), 0);

    let raw_id: &[u8] = b"prog\xff";
    let first = header.push_program(raw_id, None, None, None).unwrap();
    assert_eq!(first.len(), 1);
    assert_eq!(first[0].id, raw_id);

    let second = header.push_program(raw_id, None, None, None).unwrap();
    assert_eq!(second.len(), 1);
    assert_eq!(second[0].id, b"prog\xff.1");
    assert_eq!(second[0].previous_id.as_deref(), Some(raw_id));

    let third = header.push_program(raw_id, None, None, None).unwrap();
    assert_eq!(third.len(), 1);
    assert_eq!(third[0].id, b"prog\xff.2");
    assert_eq!(third[0].previous_id.as_deref(), Some(&b"prog\xff.1"[..]));
}

#[test]
fn header_rejects_trailing_tab_on_structured_lines() {
    for text in [&b"@HD\t\n"[..], b"@RG\t\n", b"@PG\t\n", b"@HD\tVN:1.6\t\n"] {
        assert_invalid_data(Header::parse_sam_text(text));
    }
    let h = Header::parse_sam_text(b"@HD\n@CO\t\n").unwrap();
    assert_eq!(h.records().len(), 2);
}
