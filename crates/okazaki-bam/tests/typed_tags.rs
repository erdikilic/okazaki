//! Typed tag API of BAM records, the record builder and the record editor, checked against the
//! same calls on `okazaki_sam::Record`.

use std::io;

use okazaki_bam::{Record, RecordBuilder, RecordEditor};
use okazaki_sam::{self as sam, AuxArrayBuf, AuxValueBuf, CigarKind, CigarOp, Flags, Header, Tag};

fn base(tags: &[(&str, &str)]) -> Record {
    let mut b = RecordBuilder::new()
        .set_name("r1")
        .set_flags(Flags::UNMAPPED)
        .set_sequence("ACGT")
        .set_quality_scores([30; 4]);
    for (tag, value) in tags {
        b = b.set_tag(*tag, *value);
    }
    b.build().unwrap()
}

fn sam_record(rec: &Record) -> sam::Record {
    rec.as_ref().to_sam_record(&Header::new()).unwrap()
}

fn aux_of(rec: &Record) -> Vec<(Tag, AuxValueBuf)> {
    rec.as_ref()
        .aux_iter()
        .map(|f| f.map(|f| (f.tag, f.value.to_owned_buf())))
        .collect::<io::Result<_>>()
        .unwrap()
}

#[test]
fn rename_then_set_gives_one_field_like_sam() {
    let src = base(&[("CB", "AAA"), ("XC", "old")]);
    let edited = RecordEditor::new(src.as_ref())
        .rename_tag("CB", "XC")
        .set_tag("XC", "new")
        .build()
        .unwrap();

    let mut expected = sam_record(&src);
    assert!(expected.rename_tag("CB", "XC").unwrap());
    expected.set_tag("XC", "new").unwrap();
    assert_eq!(aux_of(&edited), expected.aux);
    assert_eq!(aux_of(&edited).len(), 1);
}

#[test]
fn set_then_rename_keeps_the_set_value() {
    for tags in [&[("CB", "AAA")][..], &[][..]] {
        let src = base(tags);
        let edited = RecordEditor::new(src.as_ref())
            .set_tag("CB", "CCC")
            .rename_tag("CB", "XC")
            .build()
            .unwrap();
        let mut expected = sam_record(&src);
        expected.set_tag("CB", "CCC").unwrap();
        assert!(expected.rename_tag("CB", "XC").unwrap());
        assert_eq!(aux_of(&edited), expected.aux, "source tags {tags:?}");
        assert_eq!(
            edited.as_ref().tag::<&str>("XC").unwrap(),
            Some("CCC"),
            "source tags {tags:?}"
        );
    }
}

#[test]
fn rename_of_an_absent_tag_keeps_the_target() {
    let src = base(&[("XC", "keep")]);
    let edited = RecordEditor::new(src.as_ref())
        .rename_tag("CB", "XC")
        .build()
        .unwrap();
    let mut expected = sam_record(&src);
    assert!(!expected.rename_tag("CB", "XC").unwrap());
    assert_eq!(aux_of(&edited), expected.aux);
    assert_eq!(edited.as_ref().tag::<&str>("XC").unwrap(), Some("keep"));
}

#[test]
fn edits_apply_in_order_like_sam() {
    let src = base(&[("AA", "1"), ("BB", "2"), ("CC", "3")]);
    let edited = RecordEditor::new(src.as_ref())
        .retain_tags(["AA", "BB"])
        .set_tag("DD", 4)
        .remove_tag("AA")
        .set_tag("AA", 5)
        .rename_tag("BB", "EE")
        .build()
        .unwrap();
    let mut expected = sam_record(&src);
    expected.retain_tags(["AA", "BB"]).unwrap();
    expected.set_tag("DD", 4).unwrap();
    expected.remove_tag("AA").unwrap();
    expected.set_tag("AA", 5).unwrap();
    expected.rename_tag("BB", "EE").unwrap();
    assert_eq!(aux_of(&edited), expected.aux);
}

#[test]
fn slice_after_set_slices_the_set_value() {
    let src = base(&[]);
    let edited = RecordEditor::new(src.as_ref())
        .set_tag("ML", vec![1u8, 2, 3, 4])
        .rename_tag("ML", "Ml")
        .slice_aux_array(Tag::new(b'M', b'l'), 1, 3)
        .build()
        .unwrap();
    assert_eq!(
        aux_of(&edited),
        [(
            Tag::new(b'M', b'l'),
            AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![2, 3]))
        )]
    );
}

#[test]
fn typed_setters_are_chainable_and_report_errors_on_build() {
    let src = base(&[]);
    let err = RecordEditor::new(src.as_ref())
        .set_tag("XX", "a\tb")
        .set_tag("YY", 1)
        .build()
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);

    let err = RecordBuilder::new()
        .set_name("r")
        .set_tag("1X", 1)
        .build()
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);

    let rec = RecordBuilder::new()
        .set_name("r")
        .set_tag("NM", 3)
        .set_tag("ML", vec![9u8, 10])
        .set_tag("rq", 0.99)
        .rename_tag("rq", "XQ")
        .build()
        .unwrap();
    let r = rec.as_ref();
    assert_eq!(r.tag_raw("NM").unwrap(), Some(sam::AuxValue::UInt8(3)));
    assert_eq!(r.tag::<Vec<u8>>("ML").unwrap(), Some(vec![9, 10]));
    assert!(r.tag::<f32>("XQ").unwrap().is_some());
    assert_eq!(
        r.tag::<i32>("ML").unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );
}

#[test]
fn pacbio_bc_reads_uint16_arrays() {
    let rec = RecordBuilder::new()
        .set_name("m/1/ccs")
        .set_tag(Tag::PB_BARCODE, vec![3u16, 3])
        .build()
        .unwrap();
    assert_eq!(rec.as_ref().pacbio_bc().unwrap(), Some(vec![3, 3]));
}

#[test]
fn display_writes_a_sam_line_with_reference_names() {
    let mut header = Header::new();
    header.add_reference("chr1", 1000).unwrap();
    let rec = RecordBuilder::new()
        .set_name("r1")
        .set_flags(Flags::empty())
        .set_reference_id(Some(0))
        .set_alignment_start(Some(10))
        .set_mapping_quality(Some(60))
        .set_cigar(vec![CigarOp::new(CigarKind::Match, 4)])
        .set_sequence("ACGT")
        .set_quality_scores([30; 4])
        .set_tag("NM", 0)
        .build()
        .unwrap();
    assert_eq!(
        rec.as_ref().display(&header).to_string(),
        "r1\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\t????\tNM:i:0"
    );
    assert!(
        rec.as_ref()
            .display(&Header::new())
            .to_string()
            .starts_with("<invalid BAM record")
    );
}

#[test]
fn record_matches_tag() {
    let rec = RecordBuilder::new()
        .set_name("r1")
        .set_sequence("ACGT")
        .set_tag("NM", 0)
        .build()
        .unwrap();
    assert!(
        rec.matches_tag(&okazaki_sam::TagPredicate::tag("NM").eq_int(0))
            .unwrap()
    );
    assert!(
        !rec.matches_tag(&okazaki_sam::TagPredicate::tag("NM").gt(0.0))
            .unwrap()
    );
}
