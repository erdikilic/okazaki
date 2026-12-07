//! BCF typed values: integer type selection, vector elements and descriptors, and parsing of VCF
//! numbers and genotypes.

use std::io;

use super::{invalid_data, invalid_input};
use crate::bcf::{
    FLOAT_END_OF_VECTOR, FLOAT_MISSING, TYPE_CHAR, TYPE_INT8, TYPE_INT16, TYPE_INT32,
};
use crate::value::parse_float;

/// Smallest value that each integer type stores; lower values are reserved for the missing and
/// end-of-vector markers.
const INT8_MIN: i32 = i8::MIN as i32 + 8;
const INT16_MIN: i32 = i16::MIN as i32 + 8;
const INT32_MIN: i32 = i32::MIN + 8;

const INT8_MISSING: u8 = 0x80;
const INT8_END_OF_VECTOR: u8 = 0x81;
const INT16_MISSING: i16 = i16::MIN;
const INT16_END_OF_VECTOR: i16 = i16::MIN + 1;
const INT32_MISSING: i32 = i32::MIN;
const INT32_END_OF_VECTOR: i32 = i32::MIN + 1;

/// Allele code of a missing genotype allele.
pub(super) const GT_MISSING: i32 = 0;

/// Returns the smallest integer type that holds every value in `min..=max`.
pub(super) fn int_type(min: i32, max: i32) -> u8 {
    if min >= INT8_MIN && max <= i32::from(i8::MAX) {
        TYPE_INT8
    } else if min >= INT16_MIN && max <= i32::from(i16::MAX) {
        TYPE_INT16
    } else {
        TYPE_INT32
    }
}

/// One element of an integer or float vector.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Element {
    Int(i32),
    Float(f32),
    Missing,
    EndOfVector,
}

/// Appends `e` as an element of numeric type `ty`. Integer elements must lie in the range of
/// `ty`.
pub(super) fn put_element(out: &mut Vec<u8>, ty: u8, e: Element) {
    match ty {
        TYPE_INT8 => out.push(match e {
            Element::Int(v) => v as i8 as u8,
            Element::Missing | Element::Float(_) => INT8_MISSING,
            Element::EndOfVector => INT8_END_OF_VECTOR,
        }),
        TYPE_INT16 => out.extend_from_slice(
            &match e {
                Element::Int(v) => v as i16,
                Element::Missing | Element::Float(_) => INT16_MISSING,
                Element::EndOfVector => INT16_END_OF_VECTOR,
            }
            .to_le_bytes(),
        ),
        TYPE_INT32 => out.extend_from_slice(
            &match e {
                Element::Int(v) => v,
                Element::Missing | Element::Float(_) => INT32_MISSING,
                Element::EndOfVector => INT32_END_OF_VECTOR,
            }
            .to_le_bytes(),
        ),
        _ => out.extend_from_slice(
            &match e {
                Element::Float(x) => x.to_bits(),
                Element::Int(_) | Element::Missing => FLOAT_MISSING,
                Element::EndOfVector => FLOAT_END_OF_VECTOR,
            }
            .to_le_bytes(),
        ),
    }
}

/// Appends a type descriptor for `count` elements of type `ty`, with an overflow count for
/// vectors of 15 or more elements.
pub(super) fn put_descriptor(out: &mut Vec<u8>, ty: u8, count: usize) -> io::Result<()> {
    if count < 15 {
        out.push((count as u8) << 4 | ty);
        return Ok(());
    }
    let count = i32::try_from(count)
        .map_err(|_| invalid_input(format!("BCF vector of {count} elements is too long")))?;
    out.push(0xf0 | ty);
    put_typed_int(out, count);
    Ok(())
}

/// Appends a single typed integer, such as a dictionary key, in the smallest type that holds it.
/// `v` must not be below the int32 range of BCF.
pub(super) fn put_typed_int(out: &mut Vec<u8>, v: i32) {
    let ty = int_type(v, v);
    out.push(1 << 4 | ty);
    put_element(out, ty, Element::Int(v));
}

/// Appends a typed character vector holding `s`.
pub(super) fn put_typed_str(out: &mut Vec<u8>, s: &[u8]) -> io::Result<()> {
    put_descriptor(out, TYPE_CHAR, s.len())?;
    out.extend_from_slice(s);
    Ok(())
}

/// Appends a typed integer vector in the smallest type that holds its present values.
pub(super) fn put_typed_ints(out: &mut Vec<u8>, values: &[Option<i32>]) -> io::Result<()> {
    let (min, max) = values
        .iter()
        .flatten()
        .fold((0, 0), |(lo, hi), &v| (lo.min(v), hi.max(v)));
    let ty = int_type(min, max);
    put_descriptor(out, ty, values.len())?;
    for v in values {
        put_element(out, ty, v.map_or(Element::Missing, Element::Int));
    }
    Ok(())
}

/// Parses a VCF Integer that BCF can store: at least `-2^31 + 8`.
pub(super) fn parse_int(s: &str) -> io::Result<i32> {
    match s.parse::<i32>() {
        Ok(v) if v >= INT32_MIN => Ok(v),
        Ok(v) => Err(invalid_data(format!(
            "VCF Integer {v} is below the BCF minimum of {INT32_MIN}"
        ))),
        Err(_) => Err(invalid_data(format!("invalid VCF Integer value: {s}"))),
    }
}

/// Parses comma-separated integers, `.` marking a missing element.
pub(super) fn parse_ints(text: &str, out: &mut Vec<Option<i32>>) -> io::Result<()> {
    for part in text.split(',') {
        out.push(if part == "." {
            None
        } else {
            Some(parse_int(part)?)
        });
    }
    Ok(())
}

/// Parses comma-separated floats, `.` marking a missing element.
pub(super) fn parse_floats(text: &str, out: &mut Vec<Option<f32>>) -> io::Result<()> {
    for part in text.split(',') {
        out.push(if part == "." {
            None
        } else {
            Some(parse_float(part)?)
        });
    }
    Ok(())
}

/// Encodes a VCF genotype as BCF allele codes, `(allele + 1) << 1 | phased`, with code 0 for a
/// missing allele.
///
/// The first allele's phasing bit follows htslib: an explicit VCF 4.4 leading `|` or `/` sets or
/// clears it; otherwise it is set for a haploid call with a non-missing allele and for a call
/// whose separators are all `|`. So `0|1` encodes as `03 05` and `0` as `03`. The value `.` alone
/// is a single missing allele.
pub(super) fn parse_genotype(text: &str, out: &mut Vec<i32>) -> io::Result<()> {
    let bad = || invalid_data(format!("invalid VCF genotype: {text}"));
    if text == "." {
        out.push(GT_MISSING);
        return Ok(());
    }
    let (explicit, body) = match text.as_bytes().first() {
        Some(b'|') => (Some(true), &text[1..]),
        Some(b'/') => (Some(false), &text[1..]),
        _ => (None, text),
    };
    let start = out.len();
    // Phase of the separator before the current allele.
    let mut sep_phased = false;
    let mut all_phased = true;
    let mut rest = body;
    loop {
        let (allele, next) = match rest.find(['/', '|']) {
            Some(i) => (
                &rest[..i],
                Some((rest.as_bytes()[i] == b'|', &rest[i + 1..])),
            ),
            None => (rest, None),
        };
        let code = if allele == "." {
            GT_MISSING
        } else {
            if allele.is_empty() || !allele.bytes().all(|b| b.is_ascii_digit()) {
                return Err(bad());
            }
            let a: i32 = allele.parse().map_err(|_| bad())?;
            if !(0..i32::MAX >> 1).contains(&a) {
                return Err(bad());
            }
            (a + 1) << 1
        };
        out.push(code | i32::from(sep_phased));
        match next {
            Some((phased, tail)) => {
                sep_phased = phased;
                all_phased &= phased;
                rest = tail;
            },
            None => break,
        }
    }
    let haploid = out.len() - start == 1;
    let implied = if haploid {
        out[start] != GT_MISSING
    } else {
        all_phased
    };
    if explicit.unwrap_or(implied) {
        out[start] |= 1;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gt(text: &str) -> Vec<i32> {
        let mut out = Vec::new();
        parse_genotype(text, &mut out).unwrap();
        out
    }

    #[test]
    fn genotype_codes_match_the_bcf_specification() {
        // Bytes written by bcftools 1.24 for the same text.
        assert_eq!(gt("0/1"), [0x02, 0x04]);
        assert_eq!(gt("0|1"), [0x03, 0x05]);
        assert_eq!(gt("./."), [0x00, 0x00]);
        assert_eq!(gt(".|."), [0x01, 0x01]);
        assert_eq!(gt("0|."), [0x03, 0x01]);
        assert_eq!(gt("0"), [0x03]);
        assert_eq!(gt("1"), [0x05]);
        assert_eq!(gt("."), [0x00]);
        assert_eq!(gt("0/1|2"), [0x02, 0x04, 0x07]);
        assert_eq!(gt("0|1/1"), [0x02, 0x05, 0x04]);
        assert_eq!(gt("1|0|1"), [0x05, 0x03, 0x05]);
        assert_eq!(gt("|0/1"), [0x03, 0x04]);
        assert_eq!(gt("/0|1"), [0x02, 0x05]);
        assert_eq!(gt("|."), [0x01]);
        assert_eq!(gt("/0"), [0x02]);
        assert_eq!(gt("|./."), [0x01, 0x00]);
        assert_eq!(gt("/.|."), [0x00, 0x01]);
        for bad in ["", "a", "0/", "-1", "+0/1", "0/+1", "0//1", "|"] {
            assert!(parse_genotype(bad, &mut Vec::new()).is_err(), "{bad}");
        }
    }

    #[test]
    fn integer_types_exclude_reserved_values() {
        assert_eq!(int_type(-120, 127), TYPE_INT8);
        assert_eq!(int_type(-121, 0), TYPE_INT16);
        assert_eq!(int_type(0, 128), TYPE_INT16);
        assert_eq!(int_type(-32_760, 32_767), TYPE_INT16);
        assert_eq!(int_type(-32_761, 0), TYPE_INT32);
        assert!(parse_int("-2147483640").is_ok());
        assert!(parse_int("-2147483641").is_err());
    }

    #[test]
    fn long_vectors_carry_an_overflow_count() {
        let mut out = Vec::new();
        put_typed_str(&mut out, &[b'a'; 300]).unwrap();
        assert_eq!(&out[..4], [0xf7, 0x12, 0x2c, 0x01]);
        assert_eq!(out.len(), 4 + 300);
    }
}
