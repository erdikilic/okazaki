//! SAM formatting checked against hand-written text, and parsing round trips.

use std::io::{BufReader, Cursor};

use okazaki_sam::{
    AuxArrayBuf, AuxValueBuf, CigarKind, CigarOp, Flags, Header, Reader, Record, RecordRef, Tag,
    Writer,
};

#[test]
fn sam_write_then_read_roundtrip() {
    let mut header =
        Header::parse_sam_text(b"@HD\tVN:1.6\tSO:coordinate\n@CO\tokazaki sam test\n").unwrap();
    header.add_reference(b"chr1", 10_000_000).unwrap();
    header.add_reference(b"chr2", 5_000_000).unwrap();
    header
        .push_program(
            b"okazaki",
            Some(b"okazaki"),
            Some(b"0.1.0"),
            Some(b"okazaki sam"),
        )
        .unwrap();

    let mut r1 = Record::new();
    r1.name = b"paired_read_1".to_vec();
    r1.flags = Flags::SEGMENTED | Flags::PROPERLY_SEGMENTED;
    r1.reference_name = Some(b"chr1".to_vec());
    r1.alignment_start = Some(1001);
    r1.mapping_quality = Some(60);
    r1.cigar = vec![
        CigarOp::new(CigarKind::SoftClip, 2),
        CigarOp::new(CigarKind::Match, 8),
        CigarOp::new(CigarKind::Insertion, 1),
        CigarOp::new(CigarKind::Deletion, 2),
        CigarOp::new(CigarKind::SequenceMatch, 3),
        CigarOp::new(CigarKind::SequenceMismatch, 1),
    ];
    r1.mate_reference_name = Some(b"chr1".to_vec()); // Written as `=`, read back as `chr1`.
    r1.mate_alignment_start = Some(1250);
    r1.template_length = 300;
    r1.sequence = b"ACGTACGTNNACGTA".to_vec();
    r1.quality_scores = vec![35; r1.sequence.len()];
    r1.aux = vec![
        (Tag::READ_GROUP, AuxValueBuf::String(b"rg0".to_vec())),
        (Tag::EDIT_DISTANCE, AuxValueBuf::UInt8(3)),
        (Tag::new(b'q', b's'), AuxValueBuf::Float(24.5)),
        (Tag::new(b'X', b'A'), AuxValueBuf::Character(b'z')),
        (Tag::new(b'X', b'H'), AuxValueBuf::Hex(b"0A1B".to_vec())),
        (
            Tag::BASE_MODIFICATION_PROBABILITIES,
            AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![10, 200, 255])),
        ),
        (
            Tag::new(b'm', b'v'),
            AuxValueBuf::Array(AuxArrayBuf::Int8(vec![5, -1, 0, 1])),
        ),
    ];

    // Unmapped read with `*` fields and different RNEXT
    let mut r2 = Record::new();
    r2.name = b"unmapped_read".to_vec();
    r2.flags = Flags::UNMAPPED;
    r2.reference_name = None;
    r2.alignment_start = None;
    r2.mapping_quality = None;
    r2.mate_reference_name = Some(b"chr2".to_vec());
    r2.mate_alignment_start = Some(500);
    r2.template_length = -42;
    r2.sequence = b"GGCC".to_vec();
    r2.quality_scores = Vec::new(); // `*`

    let mut sam_bytes = Vec::new();
    {
        let mut w = Writer::new(&mut sam_bytes);
        w.write_header(&header).unwrap();
        w.write_record(&r1).unwrap();
        w.write_record(&r2).unwrap();
        w.flush().unwrap();
    }

    // 1. The record lines match the SAM text written out by hand.
    {
        let text = std::str::from_utf8(&sam_bytes).unwrap();
        let records: Vec<&str> = text.lines().filter(|l| !l.starts_with('@')).collect();
        assert_eq!(
            records,
            [
                "paired_read_1\t3\tchr1\t1001\t60\t2S8M1I2D3=1X\t=\t1250\t300\t\
                 ACGTACGTNNACGTA\tDDDDDDDDDDDDDDD\tRG:Z:rg0\tNM:i:3\tqs:f:24.5\tXA:A:z\t\
                 XH:H:0A1B\tML:B:C,10,200,255\tmv:B:c,5,-1,0,1",
                "unmapped_read\t4\t*\t0\t255\t*\tchr2\t500\t-42\tGGCC\t*",
            ]
        );
        assert!(text.contains("@SQ\tSN:chr1\tLN:10000000\n"));
        assert!(text.contains("@SQ\tSN:chr2\tLN:5000000\n"));
    }

    // 2. `Reader::read_record` reads back both records unchanged.
    {
        let mut sr = Reader::new(BufReader::new(Cursor::new(&sam_bytes)));
        assert_eq!(sr.read_header().unwrap().references().len(), 2);
        let mut got = Record::new();
        assert!(sr.read_record(&mut got).unwrap());
        assert_eq!(got, r1);
        assert!(sr.read_record(&mut got).unwrap());
        assert_eq!(got, r2);
        assert!(!sr.read_record(&mut got).unwrap());
    }

    // 3. `Reader::read_line_ref` reads a CRLF-terminated line without a header.
    {
        let crlf = b"r_crlf\t4\t*\t0\t255\t*\t*\t0\t0\tACGT\tIIII\tNM:i:0\r\n";
        let mut sr = Reader::new(BufReader::new(Cursor::new(crlf)));
        assert!(sr.read_header().unwrap().references().is_empty());
        let mut line = Vec::new();
        let rr = sr.read_line_ref(&mut line).unwrap().unwrap();
        assert_eq!(rr.name(), Some(b"r_crlf".as_slice()));
        assert_eq!(rr.flags().unwrap(), Flags::UNMAPPED);
        assert_eq!(rr.sequence(), b"ACGT");
        assert_eq!(rr.quality_scores(), b"IIII");
        assert_eq!(rr.raw_aux(), b"NM:i:0");
        assert!(sr.read_line_ref(&mut line).unwrap().is_none());
    }
}

#[test]
fn malformed_sam_lines_are_rejected() {
    assert!(RecordRef::parse_line(b"only\tthree\tcols").is_err());
    let bad_cigar = RecordRef::parse_line(b"r1\t0\tchr1\t1\t60\t10Z\t*\t0\t0\tACGT\tIIII").unwrap();
    let mut ops = Vec::new();
    assert!(bad_cigar.cigar_into(&mut ops).is_err());
}

#[test]
fn cigar_kind_from_byte_exhaustive() {
    for b in 0u8..=u8::MAX {
        let expected = match b {
            b'M' => Some(CigarKind::Match),
            b'I' => Some(CigarKind::Insertion),
            b'D' => Some(CigarKind::Deletion),
            b'N' => Some(CigarKind::Skip),
            b'S' => Some(CigarKind::SoftClip),
            b'H' => Some(CigarKind::HardClip),
            b'P' => Some(CigarKind::Pad),
            b'=' => Some(CigarKind::SequenceMatch),
            b'X' => Some(CigarKind::SequenceMismatch),
            _ => None,
        };
        assert_eq!(CigarKind::from_byte(b), expected, "byte 0x{b:02x}");
    }
}

#[test]
fn record_ref_aux_text_iter_and_get_raw() {
    let no_aux = RecordRef::parse_line(b"r0\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*").unwrap();
    assert_eq!(no_aux.aux_text_iter().count(), 0);
    assert_eq!(no_aux.aux_get_raw(Tag::EDIT_DISTANCE), None);

    let line =
        b"r1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:\tNM:i:12\tbad\tML:B:C,1,2,3\tNM:i:99";
    let rr = RecordRef::parse_line(line).unwrap();
    let fields: Vec<_> = rr.aux_text_iter().collect();
    assert_eq!(
        fields,
        [
            (Tag::READ_GROUP, b'Z', &b""[..]),
            (Tag::EDIT_DISTANCE, b'i', &b"12"[..]),
            (Tag::BASE_MODIFICATION_PROBABILITIES, b'B', &b"C,1,2,3"[..]),
            (Tag::EDIT_DISTANCE, b'i', &b"99"[..]),
        ]
    );
    assert_eq!(rr.aux_get_raw(Tag::READ_GROUP), Some((b'Z', &b""[..])));
    assert_eq!(rr.aux_get_raw(Tag::EDIT_DISTANCE), Some((b'i', &b"12"[..])));
    assert_eq!(
        rr.aux_get_raw(Tag::BASE_MODIFICATION_PROBABILITIES),
        Some((b'B', &b"C,1,2,3"[..]))
    );
    assert_eq!(rr.aux_get_raw(Tag::new(b'Z', b'Z')), None);
}

#[test]
fn decode_into_reuses_reference_buffers_and_validates_qual() {
    let mut rec = Record::new();
    let r1 = RecordRef::parse_line(
        b"r1\t0\tchr_long_name_1\t10\t60\t4M\tchr_long_name_2\t20\t100\tACGT\t!I~#",
    )
    .unwrap();
    r1.decode_into(&mut rec).unwrap();
    assert_eq!(rec.quality_scores, [0, 40, 93, 2]);
    let ref_ptr = rec.reference_name.as_ref().unwrap().as_ptr();
    let mate_ptr = rec.mate_reference_name.as_ref().unwrap().as_ptr();

    let r2 =
        RecordRef::parse_line(b"r2\t0\tchr1\t99\t60\t4M\tchr2\t1000\t-999\tTGCA\tIIII").unwrap();
    r2.decode_into(&mut rec).unwrap();
    assert_eq!(rec.reference_name.as_deref(), Some(&b"chr1"[..]));
    assert_eq!(rec.mate_reference_name.as_deref(), Some(&b"chr2"[..]));
    assert_eq!(rec.reference_name.as_ref().unwrap().as_ptr(), ref_ptr);
    assert_eq!(rec.mate_reference_name.as_ref().unwrap().as_ptr(), mate_ptr);

    let r3 = RecordRef::parse_line(b"r3\t4\t*\t0\t255\t*\t*\t0\t0\tACGT\t*").unwrap();
    r3.decode_into(&mut rec).unwrap();
    assert_eq!(rec.reference_name, None);
    assert_eq!(rec.mate_reference_name, None);
    assert!(rec.quality_scores.is_empty());

    let bad_qual = RecordRef::parse_line(b"r4\t4\t*\t0\t255\t*\t*\t0\t0\tACGT\tII\x7fI").unwrap();
    assert!(bad_qual.decode_into(&mut rec).is_err());
}

#[test]
fn format_into_boundary_integers_and_batched_writer() {
    use okazaki_sam::FormatSam;

    let mut rec = Record::new();
    rec.name = b"r".to_vec();
    rec.reference_name = Some(b"chr1".to_vec());
    rec.sequence = b"ACGT".to_vec();
    rec.quality_scores = vec![0, 40, 93, 255];

    for (pos, pnext, tlen) in [
        (Some(1), Some(9), 0),
        (Some(10), Some(99), -10),
        (Some(100), Some(999), 100),
        (Some(1000), Some(9999), -9999),
        (Some(i32::MAX as u32), Some(123_456_789), i32::MIN),
        (None, None, i32::MAX),
    ] {
        rec.alignment_start = pos;
        rec.mate_alignment_start = pnext;
        rec.template_length = tlen;
        rec.aux = vec![
            (Tag::new(b'X', b'1'), AuxValueBuf::UInt32(u32::MAX)),
            (Tag::new(b'X', b'2'), AuxValueBuf::Int32(i32::MIN)),
        ];
        let mut line = Vec::new();
        rec.format_into(&mut line);
        let parsed = RecordRef::parse_line(line.strip_suffix(b"\n").unwrap()).unwrap();
        assert_eq!(parsed.alignment_start().unwrap(), pos);
        assert_eq!(parsed.mate_alignment_start().unwrap(), pnext);
        assert_eq!(parsed.template_length().unwrap(), tlen);
        assert_eq!(parsed.quality_scores(), b"!I~~");
        assert_eq!(parsed.parse_aux().unwrap(), rec.aux);
    }

    // Write well past the 64 KiB scratch flush threshold via all write paths, plus Drop flush.
    let mut expected = Vec::new();
    rec.format_into(&mut expected);
    let rr = RecordRef::parse_line(expected.strip_suffix(b"\n").unwrap()).unwrap();
    let count = 2000usize;
    let mut out = Vec::new();
    {
        let mut w = Writer::new(&mut out);
        for i in 0..count {
            match i % 3 {
                0 => w.write_record(&rec).unwrap(),
                1 => w.write_record_ref(rr).unwrap(),
                _ => w.write_alignment_record(&Header::new(), &rec).unwrap(),
            }
        }
    }
    assert_eq!(out.len(), expected.len() * count);
    assert!(out.chunks_exact(expected.len()).all(|c| c == expected));

    // A failing `FormatSam` implementation leaves already buffered bytes intact and writes
    // nothing for the failing record.
    struct FailingRecord;
    impl FormatSam for FailingRecord {
        fn format_sam_into(&self, _header: &Header, out: &mut Vec<u8>) -> std::io::Result<()> {
            out.extend_from_slice(b"partial-garbage");
            Err(std::io::Error::new(std::io::ErrorKind::InvalidData, "bad"))
        }
    }
    let mut w = Writer::new(Vec::new());
    w.write_record(&rec).unwrap();
    assert!(
        w.write_alignment_record(&Header::new(), &FailingRecord)
            .is_err()
    );
    assert_eq!(w.finish().unwrap(), expected);
}
