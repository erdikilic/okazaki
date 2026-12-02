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
