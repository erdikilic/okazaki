//! Owned aux value accessors and tag editing on owned SAM records.

use okazaki_sam::{AuxArrayBuf, AuxValueBuf, Record, Tag};

const XA: Tag = Tag::new(b'X', b'A');
const XB: Tag = Tag::new(b'X', b'B');
const XC: Tag = Tag::new(b'X', b'C');

#[test]
fn aux_value_buf_accessors() {
    assert_eq!(AuxValueBuf::UInt16(7).as_int(), Some(7));
    assert_eq!(AuxValueBuf::Int8(-3).as_int(), Some(-3));
    assert_eq!(
        AuxValueBuf::UInt32(u32::MAX).as_int(),
        Some(i64::from(u32::MAX))
    );
    assert_eq!(AuxValueBuf::Float(1.5).as_int(), None);
    assert_eq!(AuxValueBuf::Float(1.5).as_f64(), Some(1.5));
    assert_eq!(AuxValueBuf::Int32(-9).as_f64(), Some(-9.0));
    assert_eq!(AuxValueBuf::Character(b'x').as_f64(), None);
    assert_eq!(
        AuxValueBuf::String(b"abc".to_vec()).as_str_bytes(),
        Some(&b"abc"[..])
    );
    assert_eq!(AuxValueBuf::Hex(b"AB".to_vec()).as_str_bytes(), None);
    let array = AuxValueBuf::Array(AuxArrayBuf::Int16(vec![1, -2]));
    assert_eq!(array.as_array(), Some(&AuxArrayBuf::Int16(vec![1, -2])));
    assert_eq!(AuxValueBuf::UInt8(1).as_array(), None);

    let mut array = array;
    if let Some(AuxArrayBuf::Int16(v)) = array.as_array_mut() {
        v.push(3);
    }
    assert_eq!(array.as_array().map(AuxArrayBuf::len), Some(3));
}

#[test]
fn aux_array_buf_slice_and_widen() {
    let a = AuxArrayBuf::UInt32(vec![1, 2, 3, 4]);
    assert_eq!(a.slice(1..3), Some(AuxArrayBuf::UInt32(vec![2, 3])));
    assert_eq!(a.slice(4..4), Some(AuxArrayBuf::UInt32(Vec::new())));
    assert_eq!(a.slice(3..5), None);
    #[allow(clippy::reversed_empty_ranges)]
    let reversed = a.slice(3..1);
    assert_eq!(reversed, None);
    assert_eq!(a.to_i64_vec(), Some(vec![1, 2, 3, 4]));
    assert_eq!(
        AuxArrayBuf::Int8(vec![-1, 5]).to_i64_vec(),
        Some(vec![-1, 5])
    );
    assert_eq!(AuxArrayBuf::Float(vec![1.0]).to_i64_vec(), None);
}

#[cfg(target_endian = "little")]
#[test]
fn aux_value_buf_as_ref_matches_bam_decoding() {
    use okazaki_sam::{ArraySubtype, AuxIter, AuxValue};

    let values = [
        AuxValueBuf::Character(b'q'),
        AuxValueBuf::Int8(-5),
        AuxValueBuf::UInt16(300),
        AuxValueBuf::Float(0.25),
        AuxValueBuf::String(b"hello".to_vec()),
        AuxValueBuf::Hex(b"1AE3".to_vec()),
        AuxValueBuf::Array(AuxArrayBuf::Int8(vec![-1, 2, -3])),
        AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![200, 1])),
        AuxValueBuf::Array(AuxArrayBuf::Int16(vec![-300, 7])),
        AuxValueBuf::Array(AuxArrayBuf::UInt16(vec![65535])),
        AuxValueBuf::Array(AuxArrayBuf::Int32(vec![-70000, 1])),
        AuxValueBuf::Array(AuxArrayBuf::UInt32(vec![u32::MAX, 0])),
        AuxValueBuf::Array(AuxArrayBuf::Float(vec![1.5, -0.0])),
        AuxValueBuf::Array(AuxArrayBuf::Float(Vec::new())),
    ];
    for value in values {
        let mut bam = Vec::new();
        value.encode_bam(XA, &mut bam).unwrap();
        let decoded = AuxIter::new(&bam).next().unwrap().unwrap();
        assert_eq!(value.as_ref(), decoded.value, "{value:?}");
        assert_eq!(value.as_ref().to_owned_buf(), value);
    }
    let array = AuxArrayBuf::Int32(vec![5, -6]);
    let view = array.as_ref();
    assert_eq!(view.subtype(), ArraySubtype::Int32);
    assert_eq!(view.get_i64(1), Some(-6));
    assert!(matches!(
        AuxValueBuf::Array(array.clone()).as_ref(),
        AuxValue::Array(a) if a.len() == 2
    ));
}

#[test]
fn record_aux_helpers_edit_in_place() {
    let mut record = Record::new();
    assert_eq!(record.aux_insert(XA, AuxValueBuf::UInt8(1)), None);
    assert_eq!(record.aux_insert(XB, AuxValueBuf::UInt8(2)), None);
    assert_eq!(record.aux_insert(XC, AuxValueBuf::UInt8(3)), None);

    // Replacing keeps the position and returns the replaced value.
    assert_eq!(
        record.aux_insert(XA, AuxValueBuf::String(b"x".to_vec())),
        Some(AuxValueBuf::UInt8(1))
    );
    assert_eq!(record.aux[0], (XA, AuxValueBuf::String(b"x".to_vec())));
    assert_eq!(record.aux.len(), 3);

    if let Some(AuxValueBuf::UInt8(n)) = record.aux_get_mut(XB) {
        *n = 20;
    }
    assert_eq!(record.aux_get(XB), Some(&AuxValueBuf::UInt8(20)));
    assert_eq!(record.aux_get(Tag::new(b'Z', b'Z')), None);

    assert_eq!(record.aux_remove(XB), Some(AuxValueBuf::UInt8(20)));
    assert_eq!(record.aux_remove(XB), None);
    let tags: Vec<Tag> = record.aux.iter().map(|(t, _)| *t).collect();
    assert_eq!(tags, [XA, XC]);
}

#[test]
fn aux_array_encode_bam_roundtrips_all_subtypes() {
    use okazaki_sam::AuxIter;

    let tag = Tag::new(b'X', b'B');
    let cases = [
        AuxArrayBuf::Int8(vec![i8::MIN, -1, 0, 1, i8::MAX]),
        AuxArrayBuf::Int8(vec![]),
        AuxArrayBuf::UInt8(vec![0, 1, 128, u8::MAX]),
        AuxArrayBuf::Int16(vec![i16::MIN, -1000, 0, 1000, i16::MAX]),
        AuxArrayBuf::UInt16(vec![0, 1, 1000, u16::MAX]),
        AuxArrayBuf::Int32(vec![i32::MIN, -100_000, 0, 100_000, i32::MAX]),
        AuxArrayBuf::UInt32(vec![0, 1, 100_000, u32::MAX]),
        AuxArrayBuf::Float(vec![-3.5, 0.0, 1.25, 1e10]),
    ];
    for arr in cases {
        let val = AuxValueBuf::Array(arr);
        let mut bam = Vec::new();
        val.encode_bam(tag, &mut bam).unwrap();
        let fields: Vec<_> = AuxIter::new(&bam).collect::<Result<_, _>>().unwrap();
        assert_eq!(fields.len(), 1);
        assert_eq!(fields[0].tag, tag);
        assert_eq!(fields[0].value.to_owned_buf(), val);
    }
}
