//! SAM text parsing of aux fields (`TAG:TYPE:VALUE`).

use std::io;

use super::{ArraySubtype, AuxArrayBuf, AuxValueBuf, Tag};

fn parse_int<T: TryFrom<i64>>(raw: &[u8], signed: bool) -> Option<T> {
    let (neg, digits) = match raw {
        [b'+', rest @ ..] => (false, rest),
        [b'-', rest @ ..] if signed => (true, rest),
        _ => (false, raw),
    };
    if digits.is_empty() {
        return None;
    }
    let mut mag = 0u64;
    for &b in digits {
        let d = b.wrapping_sub(b'0');
        if d > 9 {
            return None;
        }
        mag = mag.checked_mul(10)?.checked_add(u64::from(d))?;
    }
    let val = if neg {
        0i64.checked_sub_unsigned(mag)?
    } else {
        i64::try_from(mag).ok()?
    };
    T::try_from(val).ok()
}

/// Parses one SAM text aux field (`TAG:TYPE:VALUE`).
///
/// Type `i` values are stored in the narrowest fitting integer type (see
/// [`AuxValueBuf::from_narrow_int`]); `B` array elements keep the declared subtype.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] if the field does not match `TAG:TYPE:VALUE`, the tag
/// is not `[A-Za-z][A-Za-z0-9]`, the type is unknown, or the value is invalid for its type
/// (including integers outside the 32-bit range, non-printable `Z` strings, and `H` strings that
/// are not an even number of uppercase hex digits).
pub fn parse_aux_text_field(field: &[u8]) -> io::Result<(Tag, AuxValueBuf)> {
    if field.len() < 5 || field[2] != b':' || field[4] != b':' {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "expected TAG:TYPE:VALUE",
        ));
    }
    let tag = Tag::new(field[0], field[1]);
    if !tag.is_valid() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid SAM aux tag name",
        ));
    }
    let raw = &field[5..];
    let val = match field[3] {
        b'A' => match raw {
            [c] if (b'!'..=b'~').contains(c) => AuxValueBuf::Character(*c),
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid SAM type A value",
                ));
            },
        },
        b'i' => {
            let n: i64 = parse_int(raw, true).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "invalid SAM type i integer")
            })?;
            AuxValueBuf::from_narrow_int(n).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "SAM integer exceeds 32 bits")
            })?
        },
        b'f' => {
            let x: f32 = std::str::from_utf8(raw)
                .ok()
                .and_then(|s| s.parse().ok())
                .ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "invalid SAM type f float")
                })?;
            AuxValueBuf::Float(x)
        },
        b'Z' => {
            if !raw.iter().all(|b| (b' '..=b'~').contains(b)) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid SAM type Z string",
                ));
            }
            AuxValueBuf::String(raw.to_vec())
        },
        b'H' => {
            // SAMv1: `([0-9A-F][0-9A-F])*`; lowercase digits are not permitted.
            if !raw.len().is_multiple_of(2)
                || !raw.iter().all(|b| matches!(b, b'0'..=b'9' | b'A'..=b'F'))
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid SAM type H hex value",
                ));
            }
            AuxValueBuf::Hex(raw.to_vec())
        },
        b'B' => {
            let (&sub, rest) = raw.split_first().ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "missing SAM type B subtype")
            })?;
            let subtype = ArraySubtype::from_byte(sub).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "invalid SAM type B subtype")
            })?;
            // An empty array is written as the bare subtype (`B:c`); a separator must be
            // followed by at least one element.
            let items = match rest {
                [] => &[][..],
                [b','] => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "empty element in SAM B array",
                    ));
                },
                [b',', tail @ ..] => tail,
                _ => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "expected comma after SAM B subtype",
                    ));
                },
            };
            fn parse_ints<T: TryFrom<i64>>(items: &[u8], signed: bool) -> io::Result<Vec<T>> {
                if items.is_empty() {
                    return Ok(Vec::new());
                }
                let count = memchr::memchr_iter(b',', items).count() + 1;
                let mut out = Vec::with_capacity(count);
                let mut start = 0usize;
                for end in memchr::memchr_iter(b',', items).chain(std::iter::once(items.len())) {
                    let v = parse_int(&items[start..end], signed).ok_or_else(|| {
                        io::Error::new(io::ErrorKind::InvalidData, "invalid SAM B array integer")
                    })?;
                    out.push(v);
                    start = end + 1;
                }
                Ok(out)
            }
            let arr = match subtype {
                ArraySubtype::Int8 => AuxArrayBuf::Int8(parse_ints(items, true)?),
                ArraySubtype::UInt8 => AuxArrayBuf::UInt8(parse_ints(items, false)?),
                ArraySubtype::Int16 => AuxArrayBuf::Int16(parse_ints(items, true)?),
                ArraySubtype::UInt16 => AuxArrayBuf::UInt16(parse_ints(items, false)?),
                ArraySubtype::Int32 => AuxArrayBuf::Int32(parse_ints(items, true)?),
                ArraySubtype::UInt32 => AuxArrayBuf::UInt32(parse_ints(items, false)?),
                ArraySubtype::Float => {
                    if items.is_empty() {
                        AuxArrayBuf::Float(Vec::new())
                    } else {
                        let count = memchr::memchr_iter(b',', items).count() + 1;
                        let mut v = Vec::with_capacity(count);
                        let mut start = 0usize;
                        for end in
                            memchr::memchr_iter(b',', items).chain(std::iter::once(items.len()))
                        {
                            let tok = &items[start..end];
                            let x: f32 = std::str::from_utf8(tok)
                                .ok()
                                .and_then(|s| s.parse().ok())
                                .ok_or_else(|| {
                                    io::Error::new(
                                        io::ErrorKind::InvalidData,
                                        "invalid SAM B:f float",
                                    )
                                })?;
                            v.push(x);
                            start = end + 1;
                        }
                        AuxArrayBuf::Float(v)
                    }
                },
            };
            AuxValueBuf::Array(arr)
        },
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "unknown SAM aux type",
            ));
        },
    };
    Ok((tag, val))
}

/// Parses tab-delimited SAM text auxiliary fields (`TAG:TYPE:VALUE\t...`) into `out`,
/// clearing `out` first while reusing its capacity.
///
/// Each tag may appear at most once per record. An empty input yields no fields.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] if any field fails [`parse_aux_text_field`] or a tag
/// is repeated. `out` holds the fields parsed before the error.
pub fn parse_aux_text_fields_into(
    fields: &[u8],
    out: &mut Vec<(Tag, AuxValueBuf)>,
) -> io::Result<()> {
    out.clear();
    if fields.is_empty() {
        return Ok(());
    }
    let count = memchr::memchr_iter(b'\t', fields).count() + 1;
    out.reserve(count);
    let mut start = 0usize;
    for end in memchr::memchr_iter(b'\t', fields).chain(std::iter::once(fields.len())) {
        let field = &fields[start..end];
        let (tag, value) = parse_aux_text_field(field)?;
        if out.iter().any(|(t, _)| *t == tag) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("duplicate SAM aux tag {tag}"),
            ));
        }
        out.push((tag, value));
        start = end + 1;
    }
    Ok(())
}

/// Parses tab-delimited SAM text auxiliary fields (`TAG:TYPE:VALUE\t...`) into a vector.
///
/// # Errors
///
/// Same conditions as [`parse_aux_text_fields_into`].
pub fn parse_aux_text_fields(fields: &[u8]) -> io::Result<Vec<(Tag, AuxValueBuf)>> {
    let mut out = Vec::new();
    parse_aux_text_fields_into(fields, &mut out)?;
    Ok(out)
}
