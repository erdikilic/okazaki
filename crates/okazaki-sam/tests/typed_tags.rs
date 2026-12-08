//! Typed tag API of the owned SAM record.

use std::io;

use okazaki_sam::{AuxArrayBuf, AuxValueBuf, Record, Tag, TagPredicate};

#[test]
fn pacbio_bc_reads_uint16_arrays() {
    let mut rec = Record::new();
    rec.aux_insert(
        Tag::PB_BARCODE,
        AuxValueBuf::Array(AuxArrayBuf::UInt16(vec![3, 3])),
    );
    assert_eq!(rec.pacbio_bc().unwrap(), Some(vec![3, 3]));
}

#[test]
fn byte_vectors_are_written_as_uint8_arrays() {
    let mut rec = Record::new();
    rec.set_tag("ML", vec![9u8, 10]).unwrap();
    assert!(matches!(
        rec.tag_raw("ML").unwrap(),
        Some(AuxValueBuf::Array(AuxArrayBuf::UInt8(_)))
    ));
    let mut line = Vec::new();
    rec.format_into(&mut line);
    assert!(line.ends_with(b"\tML:B:C,9,10\n"), "{line:?}");
    assert_eq!(rec.tag::<Vec<u8>>("ML").unwrap(), Some(vec![9, 10]));
}

#[test]
fn tag_reports_type_mismatch_and_bad_keys() {
    let mut rec = Record::new();
    rec.set_tag("XZ", "text").unwrap();
    let err = rec.tag::<i32>("XZ").unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    assert!(err.to_string().contains("XZ"), "{err}");
    assert_eq!(
        rec.tag::<Vec<u8>>("XZ").unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );
    assert_eq!(rec.tag::<i32>("NM").unwrap(), None);
    assert_eq!(
        rec.tag::<i32>("NMX").unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
    rec.set_tag("XI", 300).unwrap();
    assert_eq!(
        rec.tag::<u8>("XI").unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );
    assert_eq!(rec.tag::<u16>("XI").unwrap(), Some(300));
}

#[test]
fn set_tag_rejects_values_the_sam_reader_rejects() {
    let mut rec = Record::new();
    assert_eq!(
        rec.set_tag("XX", "a\tb").unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
    assert!(rec.set_tag("XX", "é").is_err());
    assert!(rec.set_tag("XX", f32::NAN).is_err());
    assert!(rec.set_tag("1X", 1).is_err());
    assert!(rec.aux.is_empty());
    rec.set_tag("rq", 0.99).unwrap();
    assert_eq!(rec.tag_raw("rq").unwrap(), Some(&AuxValueBuf::Float(0.99)));
}

#[test]
fn integer_tags_are_narrowed_like_the_sam_parser() {
    let mut rec = Record::new();
    rec.set_tag("NM", 3).unwrap();
    assert_eq!(rec.tag_raw("NM").unwrap(), Some(&AuxValueBuf::UInt8(3)));
    let parsed = okazaki_sam::parse_aux_text_field(b"NM:i:3").unwrap().1;
    assert_eq!(rec.tag_raw("NM").unwrap(), Some(&parsed));
}

#[test]
fn rename_and_strip_follow_the_record_order() {
    let mut rec = Record::new();
    rec.set_tag("CB", "AAA").unwrap();
    rec.set_tag("XC", "old").unwrap();
    assert!(rec.rename_tag("CB", "XC").unwrap());
    assert_eq!(rec.aux.len(), 1);
    assert_eq!(rec.tag::<&str>("XC").unwrap(), Some("AAA"));
    assert!(!rec.rename_tag("CB", "XC").unwrap());
    assert_eq!(rec.tag::<&str>("XC").unwrap(), Some("AAA"));

    for t in Tag::PB_KINETICS {
        rec.set_tag(t, vec![1u8]).unwrap();
    }
    rec.strip_tags(Tag::PB_KINETICS).unwrap();
    assert_eq!(rec.aux.len(), 1);
    rec.retain_tags(["RG"]).unwrap();
    assert!(rec.aux.is_empty());
    assert!(rec.strip_tags(["toolong"]).is_err());
}

#[test]
fn umi_accessors_use_samtags_names() {
    let mut rec = Record::new();
    rec.set_tag(Tag::UMI_BASES, "ACGT").unwrap();
    rec.set_tag(Tag::MOLECULAR_IDENTIFIER, "7").unwrap();
    rec.set_tag(Tag::CORRECTED_UMI, "ACGA").unwrap();
    assert_eq!(rec.umi_bases().unwrap(), Some("ACGT"));
    assert_eq!(rec.molecular_identifier().unwrap(), Some("7"));
    assert_eq!(rec.corrected_umi().unwrap(), Some("ACGA"));
    assert_eq!(rec.original_umi_bases().unwrap(), None);
}

#[test]
fn predicate_with_malformed_key_is_an_error() {
    let rec = Record::new();
    assert!(
        TagPredicate::tag("rqx")
            .is_absent()
            .matches_sam(&rec)
            .is_err()
    );
    assert!(
        TagPredicate::tag("rq")
            .is_absent()
            .matches_sam(&rec)
            .unwrap()
    );
}

#[cfg(feature = "serde")]
#[test]
fn tag_deserializes_from_a_string() {
    use serde::Deserialize;
    use serde::de::IntoDeserializer;
    use serde::de::value::Error;

    let tag = Tag::deserialize(IntoDeserializer::<Error>::into_deserializer("NM")).unwrap();
    assert_eq!(tag, Tag::EDIT_DISTANCE);
    for bad in ["N", "NMX", "N ", "::", "A:", "\u{e9}", ""] {
        assert!(Tag::deserialize(IntoDeserializer::<Error>::into_deserializer(bad)).is_err());
    }
}

#[cfg(feature = "serde")]
#[test]
fn tag_serde_round_trips_every_tag_it_writes() {
    // `X-` is outside the SAM rule `[A-Za-z][A-Za-z0-9]` but occurs in BAM files.
    for tag in [
        Tag::EDIT_DISTANCE,
        Tag::new(b'X', b'-'),
        Tag::new(b'1', b'!'),
    ] {
        let json = serde_json::to_string(&tag).unwrap();
        assert_eq!(serde_json::from_str::<Tag>(&json).unwrap(), tag, "{json}");
    }
    assert_eq!(
        serde_json::to_string(&Tag::new(b'X', b'-')).unwrap(),
        "\"X-\""
    );
    for tag in [
        Tag::new(b'X', b' '),
        Tag::new(b'X', b':'),
        Tag::new(b'X', 0xff),
        Tag::new(0, b'A'),
    ] {
        assert!(serde_json::to_string(&tag).is_err());
    }
}

#[test]
fn predicate_key_errors_do_not_depend_on_the_record() {
    let mut rec = Record::new();
    rec.set_tag("rq", 0.5).unwrap();
    // The first operand decides `and` and `or` for this record; the bad key still fails.
    let and = TagPredicate::tag("rq")
        .ge(0.9)
        .and(TagPredicate::tag("bad").exists());
    let or = TagPredicate::tag("rq")
        .exists()
        .or(TagPredicate::tag("bad").exists());
    for pred in [and, or.clone(), or.negate()] {
        let err = pred.matches_sam(&rec).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
        let err = pred.matches_raw_bam_aux(b"rqf\0\0\0?").unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    }
}
