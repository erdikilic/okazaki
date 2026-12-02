//! Records covering every BAM field encoding, shared by the conversion and editor tests.
#![allow(dead_code)]

use okazaki_bam::{Record, RecordBuilder};
use okazaki_sam::{AuxArrayBuf, AuxValueBuf, CigarKind, CigarOp, Flags, Header, Tag};

pub(crate) fn header() -> Header {
    let mut header = Header::parse_sam_text(b"@HD\tVN:1.6\tSO:unsorted\n").unwrap();
    header.add_reference("chr1", 1_000_000).unwrap();
    header.add_reference("chr2", 500_000).unwrap();
    header
}

pub(crate) fn op(kind: CigarKind, len: u32) -> CigarOp {
    CigarOp::new(kind, len)
}

/// Records covering every field encoding: all aux types, unmapped records with and without a
/// position, absent qualities, odd-length sequences, mates on the same and another reference,
/// a missing name, and a CIGAR long enough to need a `CG` field.
pub(crate) fn records() -> Vec<Record> {
    let all_aux = [
        (Tag::new(b'X', b'A'), AuxValueBuf::Character(b'z')),
        (Tag::new(b'X', b'c'), AuxValueBuf::Int8(-7)),
        (Tag::new(b'X', b'C'), AuxValueBuf::UInt8(200)),
        (Tag::new(b'X', b's'), AuxValueBuf::Int16(-300)),
        (Tag::new(b'X', b'S'), AuxValueBuf::UInt16(60_000)),
        (Tag::new(b'X', b'i'), AuxValueBuf::Int32(-70_000)),
        (Tag::new(b'X', b'I'), AuxValueBuf::UInt32(4_000_000_000)),
        (Tag::new(b'X', b'f'), AuxValueBuf::Float(0.1)),
        (
            Tag::new(b'X', b'Z'),
            AuxValueBuf::String(b"text with space".to_vec()),
        ),
        (Tag::new(b'X', b'H'), AuxValueBuf::Hex(b"1AE301".to_vec())),
        (
            Tag::new(b'M', b'L'),
            AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![0, 255, 7])),
        ),
        (
            Tag::new(b'm', b'v'),
            AuxValueBuf::Array(AuxArrayBuf::Int8(vec![5, -1, 1])),
        ),
        (
            Tag::new(b'Y', b's'),
            AuxValueBuf::Array(AuxArrayBuf::Int16(vec![-2, 3])),
        ),
        (
            Tag::new(b'Y', b'S'),
            AuxValueBuf::Array(AuxArrayBuf::UInt16(vec![65_535])),
        ),
        (
            Tag::new(b'Y', b'i'),
            AuxValueBuf::Array(AuxArrayBuf::Int32(vec![i32::MIN, 0])),
        ),
        (
            Tag::new(b'Y', b'I'),
            AuxValueBuf::Array(AuxArrayBuf::UInt32(Vec::new())),
        ),
        (
            Tag::new(b'Y', b'f'),
            AuxValueBuf::Array(AuxArrayBuf::Float(vec![1.5, -2.25])),
        ),
    ];
    let mut out = Vec::new();

    let mut b = RecordBuilder::new()
        .set_name("mapped")
        .set_flags(Flags::SEGMENTED | Flags::FIRST_SEGMENT)
        .set_reference_id(Some(0))
        .set_alignment_start(Some(1_001))
        .set_mapping_quality(Some(60))
        .set_cigar(vec![
            op(CigarKind::SoftClip, 2),
            op(CigarKind::Match, 5),
            op(CigarKind::Insertion, 1),
            op(CigarKind::Deletion, 3),
            op(CigarKind::Match, 3),
        ])
        .set_mate_reference_id(Some(0))
        .set_mate_alignment_start(Some(1_200))
        .set_template_length(250)
        .set_sequence("ACGTNACGTRY")
        .set_quality_scores([0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 93]);
    for (tag, value) in all_aux {
        b = b.push_aux(tag, value);
    }
    out.push(b.build().unwrap());

    out.push(
        RecordBuilder::new()
            .set_name("other-mate")
            .set_flags(Flags::SEGMENTED | Flags::REVERSE_COMPLEMENTED)
            .set_reference_id(Some(1))
            .set_alignment_start(Some(10))
            .set_mapping_quality(None)
            .set_cigar(vec![op(CigarKind::SequenceMatch, 4)])
            .set_mate_reference_id(Some(0))
            .set_mate_alignment_start(Some(5))
            .set_template_length(-17)
            .set_sequence("acgt")
            .build()
            .unwrap(),
    );
    // Unmapped but placed at its mate's position.
    out.push(
        RecordBuilder::new()
            .set_name("placed-unmapped")
            .set_flags(Flags::UNMAPPED | Flags::SEGMENTED)
            .set_reference_id(Some(1))
            .set_alignment_start(Some(10))
            .set_sequence("ACG")
            .set_quality_scores([1, 2, 3])
            .build()
            .unwrap(),
    );
    // Unplaced, no name, no sequence.
    out.push(RecordBuilder::new().build().unwrap());
    // A CIGAR stored in `CG`, with other aux fields around it.
    let long: Vec<CigarOp> = (0..70_000)
        .map(|i| {
            if i % 2 == 0 {
                op(CigarKind::Match, 1)
            } else {
                op(CigarKind::Deletion, 1)
            }
        })
        .collect();
    let n = long.iter().filter(|o| o.kind().consumes_query()).count();
    out.push(
        RecordBuilder::new()
            .set_name("long")
            .set_flags(Flags::empty())
            .set_reference_id(Some(0))
            .set_alignment_start(Some(1))
            .set_mapping_quality(Some(1))
            .set_cigar(long)
            .set_sequence(vec![b'A'; n])
            .push_aux(Tag::new(b'N', b'M'), AuxValueBuf::UInt8(0))
            .build()
            .unwrap(),
    );
    out
}
