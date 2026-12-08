//! Core-field setters of `RecordEditor`.

mod common;

use std::io;

use common::{op, records};
use okazaki_bam::{ClipMode, Record, RecordBuilder, RecordEditor, reg2bin};
use okazaki_sam::{AuxValueBuf, CigarKind, Tag};

#[test]
fn editor_core_setters_match_the_builder() {
    let source = records()[0].clone();
    let new_cigar = vec![op(CigarKind::Match, 4), op(CigarKind::Insertion, 2)];
    let mut dst = Vec::new();
    RecordEditor::new(source.as_ref())
        .set_name(b"edited-name".to_vec())
        .set_reference_id(Some(1))
        .set_alignment_start(Some(77))
        .set_mapping_quality(Some(3))
        .set_cigar(&new_cigar)
        .set_mate_reference_id(None)
        .set_mate_alignment_start(None)
        .set_template_length(0)
        .set_sequence_and_quality_scores(&b"TTGGCC"[..], &[9u8; 6][..])
        .encode_body_into(&mut dst)
        .unwrap();
    let edited = Record::from_bytes(dst).unwrap();

    let mut expected = RecordBuilder::from_record(source.as_ref())
        .unwrap()
        .set_name("edited-name")
        .set_reference_id(Some(1))
        .set_alignment_start(Some(77))
        .set_mapping_quality(Some(3))
        .set_cigar(new_cigar)
        .set_mate_reference_id(None)
        .set_mate_alignment_start(None)
        .set_template_length(0)
        .set_sequence("TTGGCC")
        .set_quality_scores([9; 6])
        .build()
        .unwrap();
    assert_eq!(edited, expected);
    assert_eq!(edited.as_ref().bin(), reg2bin(76, 80));

    // Only the position: `bin` follows, the CIGAR is kept.
    let mut dst = Vec::new();
    RecordEditor::new(source.as_ref())
        .set_alignment_start(Some(600_000))
        .encode_body_into(&mut dst)
        .unwrap();
    expected = RecordBuilder::from_record(source.as_ref())
        .unwrap()
        .set_alignment_start(Some(600_000))
        .build()
        .unwrap();
    assert_eq!(Record::from_bytes(dst).unwrap(), expected);

    // Absent qualities.
    let mut dst = Vec::new();
    RecordEditor::new(source.as_ref())
        .set_cigar(Vec::new())
        .set_sequence_and_quality_scores(&b"AC"[..], &[][..])
        .encode_body_into(&mut dst)
        .unwrap();
    let r = Record::from_bytes(dst).unwrap();
    assert!(r.as_ref().quality_scores_absent());
    assert_eq!(r.as_ref().n_cigar_op(), 0);
}

#[test]
fn editor_rejects_inconsistent_core_edits() {
    let records = records();
    let source = records[0].as_ref();
    let fails = |editor: RecordEditor<'_>| {
        let mut dst = vec![1, 2, 3];
        let err = editor.encode_body_into(&mut dst).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "{err}");
        assert_eq!(dst, [1, 2, 3]);
    };
    // The source CIGAR consumes 11 read bases.
    fails(RecordEditor::new(source).set_sequence_and_quality_scores(&b"ACGT"[..], &[][..]));
    fails(RecordEditor::new(source).set_cigar(vec![op(CigarKind::Match, 3)]));
    fails(
        RecordEditor::new(source)
            .set_cigar(vec![op(CigarKind::Match, 2)])
            .set_sequence_and_quality_scores(&b"AC"[..], &[1u8][..]),
    );
    fails(
        RecordEditor::new(source)
            .set_alignment_start(Some(5))
            .clip_alignment_start(1, ClipMode::Soft),
    );
    fails(
        RecordEditor::new(records[3].as_ref())
            .slice_sequence(0, 0)
            .set_sequence_and_quality_scores(&b"A"[..], &[][..]),
    );
    fails(RecordEditor::new(source).set_alignment_start(Some(u32::MAX)));
    fails(RecordEditor::new(records[4].as_ref()).set_cigar(vec![op(CigarKind::Match, 35_000)]));
    fails(RecordEditor::new(source).set_name(Vec::new()));
}

#[test]
fn editor_set_twice_appends_a_missing_tag_once() {
    let source = records()[1].clone();
    let tag = Tag::new(b'Z', b'Z');
    let mut dst = Vec::new();
    RecordEditor::new(source.as_ref())
        .set_aux(tag, AuxValueBuf::UInt8(1))
        .set_aux(tag, AuxValueBuf::UInt8(2))
        .encode_body_into(&mut dst)
        .unwrap();
    let edited = Record::from_bytes(dst).unwrap();
    let fields: Vec<_> = edited
        .as_ref()
        .aux_iter()
        .map(|f| f.unwrap().tag)
        .filter(|t| *t == tag)
        .collect();
    assert_eq!(fields.len(), 1);
    assert_eq!(
        edited.as_ref().aux_get(tag).unwrap().unwrap().as_int(),
        Some(2)
    );
}

#[test]
fn editor_small_edits_inline_and_overflow_semantics() {
    let source = records()[0].clone();
    // 1..=4 edits stay inline; >4 spills into overflow; >64 uses consumed_extra.
    let mut ed = RecordEditor::new(source.as_ref());
    let mut expected = Vec::new();
    for i in 0u8..70 {
        let tag = Tag::new(b'x', b'0' + (i % 10));
        // Overwrite tags across inline (0..4) and overflow (4..70) slots.
        let unique = Tag::new(b'a' + (i / 26), b'a' + (i % 26));
        ed = ed.set_aux(unique, AuxValueBuf::UInt8(i));
        expected.push((unique, i64::from(i)));
        if i == 1 {
            ed = ed.set_aux(tag, AuxValueBuf::UInt8(10));
        } else if i == 6 {
            ed = ed.set_aux(tag, AuxValueBuf::UInt8(99));
        } else if i == 11 {
            ed = ed.remove_aux(tag);
        }
    }
    let mut dst = Vec::new();
    ed.encode_body_into(&mut dst).unwrap();
    let edited = Record::from_bytes(dst).unwrap();
    let r = edited.as_ref();
    for (tag, val) in expected {
        assert_eq!(r.aux_get(tag).unwrap().unwrap().as_int(), Some(val));
    }
    // x1 was set at i=1 (inline), overwritten at i=6 (overflow), and removed at i=11 (overflow).
    assert_eq!(r.aux_get(Tag::new(b'x', b'1')).unwrap(), None);
}

/// Tag and value text of each auxiliary field of `rec`, in order.
fn aux_fields(rec: &Record) -> Vec<(Tag, AuxValueBuf)> {
    rec.as_ref()
        .aux_iter()
        .map(|f| {
            let f = f.unwrap();
            (f.tag, f.value.to_owned_buf())
        })
        .collect()
}

#[test]
fn repeated_tags_follow_one_rule_in_every_editing_path() {
    use okazaki_sam::AuxArrayBuf;

    let xa = Tag::new(b'X', b'A');
    let xb = Tag::new(b'X', b'B');
    let arr = |v: &[u8]| AuxValueBuf::Array(AuxArrayBuf::UInt8(v.to_vec()));
    let source = RecordBuilder::new()
        .set_name("r")
        .push_aux(xa, AuxValueBuf::Int32(1))
        .push_aux(xb, arr(&[1, 2, 3]))
        .push_aux(xa, AuxValueBuf::Int32(2))
        .push_aux(xb, arr(&[4, 5, 6]))
        .build()
        .unwrap();
    let edit = |planned: bool, f: &dyn Fn(RecordEditor<'_>) -> RecordEditor<'_>| {
        let mut editor = f(RecordEditor::new(source.as_ref()));
        if planned {
            // A rename of an absent tag makes the editor use its planned path.
            editor = editor.rename_tag("ZZ", "ZY");
        }
        editor.build().unwrap()
    };
    for planned in [false, true] {
        // Set replaces the first copy and removes the later ones.
        let set = edit(planned, &|e| e.set_tag("XA", 7));
        assert_eq!(
            aux_fields(&set),
            [
                (xa, AuxValueBuf::UInt8(7)),
                (xb, arr(&[1, 2, 3])),
                (xb, arr(&[4, 5, 6]))
            ],
            "planned: {planned}"
        );
        // Remove removes every copy.
        let removed = edit(planned, &|e| e.remove_tag("XA"));
        assert_eq!(
            aux_fields(&removed),
            [(xb, arr(&[1, 2, 3])), (xb, arr(&[4, 5, 6]))],
            "planned: {planned}"
        );
        // A slice applies to the first copy only.
        let sliced = edit(planned, &|e| e.slice_aux_array(xb, 1, 2));
        assert_eq!(
            aux_fields(&sliced),
            [
                (xa, AuxValueBuf::Int32(1)),
                (xb, arr(&[2])),
                (xa, AuxValueBuf::Int32(2)),
                (xb, arr(&[4, 5, 6]))
            ],
            "planned: {planned}"
        );
    }

    // The builder and the SAM record follow the same rule.
    let built = RecordBuilder::from_record(source.as_ref())
        .unwrap()
        .set_tag("XA", 7)
        .build()
        .unwrap();
    assert_eq!(
        aux_fields(&built),
        aux_fields(&edit(false, &|e| e.set_tag("XA", 7)))
    );
    let sam_with_copies = || {
        let mut sam = okazaki_sam::Record::new();
        sam.aux = aux_fields(&source);
        sam
    };
    let mut sam = sam_with_copies();
    assert_eq!(sam.set_tag("XA", 7).unwrap(), Some(AuxValueBuf::Int32(1)));
    assert_eq!(sam.aux, aux_fields(&set_first(&source)));
    let mut sam = sam_with_copies();
    assert_eq!(sam.remove_tag("XB").unwrap(), Some(arr(&[1, 2, 3])));
    assert!(sam.aux.iter().all(|(t, _)| *t != xb));
}

/// `rec` with its first `XA` set to 7 by the editor.
fn set_first(rec: &Record) -> Record {
    RecordEditor::new(rec.as_ref())
        .set_tag("XA", 7)
        .build()
        .unwrap()
}
