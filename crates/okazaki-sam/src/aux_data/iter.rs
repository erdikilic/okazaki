//! Iteration over the fields of a BAM binary aux block: [`AuxIter`], [`AuxField`], and
//! [`scan_field_bounds`].

use std::io;
use std::ops::Range;

use super::{ArraySubtype, AuxArray, AuxValue, Tag};

/// One decoded auxiliary field from a BAM binary aux block, including its raw byte span.
#[derive(Debug, Clone, PartialEq)]
pub struct AuxField<'a> {
    /// Field tag.
    pub tag: Tag,
    /// Decoded value, borrowing the aux block.
    pub value: AuxValue<'a>,
    /// Byte span of the entire field (`tag + type + payload`) inside the record's aux block.
    pub span: Range<usize>,
}

/// Iterator over the fields of a BAM binary aux block, decoding each value in place.
///
/// Yields `Err` once for a malformed field and then stops.
#[derive(Debug, Clone)]
pub struct AuxIter<'a> {
    raw: &'a [u8],
    pos: usize,
}

impl<'a> AuxIter<'a> {
    /// Creates an iterator over `raw`, the aux block of a BAM record (the bytes after the quality
    /// scores).
    #[inline]
    pub const fn new(raw: &'a [u8]) -> Self {
        Self { raw, pos: 0 }
    }

    /// Returns the first field in `raw` with tag `target`, or `None` if absent.
    ///
    /// Fields before the match are skipped by length without decoding their values.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if a field up to and including the match is
    /// truncated or has an unknown type byte.
    #[inline]
    pub fn find_tag(raw: &'a [u8], target: Tag) -> io::Result<Option<AuxField<'a>>> {
        let mut pos = 0;
        let target_bytes = *target.as_bytes();
        while pos < raw.len() {
            let (tag, end, ty) = scan_field_bounds(raw, pos)?;
            if tag == target_bytes {
                let value = decode_value_unchecked(ty, &raw[pos + 3..end])?;
                return Ok(Some(AuxField {
                    tag: Tag::from(tag),
                    value,
                    span: pos..end,
                }));
            }
            pos = end;
        }
        Ok(None)
    }
}

/// Payload size in bytes of each fixed-size aux type (`AcCsSiIf`), indexed by type byte; `0`
/// for `Z`, `H`, `B` and unknown type bytes.
const FIXED_PAYLOAD_SIZE: [u8; 256] = {
    let mut t = [0u8; 256];
    t[b'A' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'C' as usize] = 1;
    t[b's' as usize] = 2;
    t[b'S' as usize] = 2;
    t[b'i' as usize] = 4;
    t[b'I' as usize] = 4;
    t[b'f' as usize] = 4;
    t
};

/// Locates the end offset of the BAM aux field starting at byte offset `pos` of `raw`.
///
/// Returns the tag, the exclusive end offset, and the type byte.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] if the field is truncated, a `Z`/`H` string has no NUL
/// terminator, the type or array subtype byte is unknown, or the array length overflows.
#[inline]
pub fn scan_field_bounds(raw: &[u8], pos: usize) -> io::Result<([u8; 2], usize, u8)> {
    let rem = raw.get(pos..).unwrap_or_default();
    if rem.len() < 3 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "truncated BAM aux field header",
        ));
    }
    let tag = [rem[0], rem[1]];
    let ty = rem[2];
    let fixed = usize::from(FIXED_PAYLOAD_SIZE[usize::from(ty)]);
    let end = if fixed != 0 {
        pos + 3 + fixed
    } else {
        variable_field_end(raw, pos + 3, ty)?
    };
    if end > raw.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "truncated BAM aux field payload",
        ));
    }
    Ok((tag, end, ty))
}

/// Returns the end offset of a `Z`, `H` or `B` field whose payload starts at `val_start`, or
/// an error for any other type byte. The end may exceed `raw.len()` for a truncated array.
fn variable_field_end(raw: &[u8], val_start: usize, ty: u8) -> io::Result<usize> {
    match ty {
        b'Z' | b'H' => {
            let nul = memchr::memchr(0, &raw[val_start..]).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "unterminated BAM aux Z/H string",
                )
            })?;
            Ok(val_start + nul + 1)
        },
        b'B' => {
            if raw.len() < val_start + 5 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "truncated BAM aux array header",
                ));
            }
            let subtype = ArraySubtype::from_byte(raw[val_start]).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "invalid BAM aux array subtype")
            })?;
            let count = u32::from_le_bytes([
                raw[val_start + 1],
                raw[val_start + 2],
                raw[val_start + 3],
                raw[val_start + 4],
            ]) as usize;
            count
                .checked_mul(subtype.elem_size())
                .and_then(|n| n.checked_add(val_start + 5))
                .ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "BAM aux array length overflow")
                })
        },
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("unknown BAM aux type byte 0x{ty:02x}"),
        )),
    }
}

/// Decodes the payload of a field whose bounds, type and array subtype [`scan_field_bounds`]
/// has already validated; panics on a payload it has not.
#[inline]
fn decode_value_unchecked<'a>(ty: u8, payload: &'a [u8]) -> io::Result<AuxValue<'a>> {
    Ok(match ty {
        b'A' => AuxValue::Character(payload[0]),
        b'c' => AuxValue::Int8(payload[0] as i8),
        b'C' => AuxValue::UInt8(payload[0]),
        b's' => AuxValue::Int16(i16::from_le_bytes([payload[0], payload[1]])),
        b'S' => AuxValue::UInt16(u16::from_le_bytes([payload[0], payload[1]])),
        b'i' => AuxValue::Int32(i32::from_le_bytes([
            payload[0], payload[1], payload[2], payload[3],
        ])),
        b'I' => AuxValue::UInt32(u32::from_le_bytes([
            payload[0], payload[1], payload[2], payload[3],
        ])),
        b'f' => AuxValue::Float(f32::from_le_bytes([
            payload[0], payload[1], payload[2], payload[3],
        ])),
        b'Z' => AuxValue::String(&payload[..payload.len() - 1]),
        b'H' => AuxValue::Hex(&payload[..payload.len() - 1]),
        b'B' => {
            let subtype = ArraySubtype::from_byte(payload[0]).unwrap();
            let count =
                u32::from_le_bytes([payload[1], payload[2], payload[3], payload[4]]) as usize;
            AuxValue::Array(AuxArray::new(subtype, count, &payload[5..]))
        },
        _ => unreachable!(),
    })
}

/// Decodes the well-formed field starting at `pos` in one pass, returning the field and its end
/// offset.
///
/// Returns `None` for a field that is truncated or has an unknown type or array subtype byte;
/// [`scan_field_bounds`] then reports the error.
#[inline]
fn decode_field_fast(raw: &[u8], pos: usize) -> Option<(AuxField<'_>, usize)> {
    let rem = raw.get(pos..)?;
    let (&[t0, t1, ty], p) = rem.split_first_chunk::<3>()?;
    // Branching on the payload size first keeps the common fixed-size types on a short,
    // predictable path.
    let fixed = usize::from(FIXED_PAYLOAD_SIZE[usize::from(ty)]);
    let (value, len) = if fixed == 4 {
        let x = *p.first_chunk::<4>()?;
        let value = if ty == b'i' {
            AuxValue::Int32(i32::from_le_bytes(x))
        } else if ty == b'I' {
            AuxValue::UInt32(u32::from_le_bytes(x))
        } else {
            AuxValue::Float(f32::from_le_bytes(x))
        };
        (value, 4)
    } else if fixed == 2 {
        let x = *p.first_chunk::<2>()?;
        let value = if ty == b's' {
            AuxValue::Int16(i16::from_le_bytes(x))
        } else {
            AuxValue::UInt16(u16::from_le_bytes(x))
        };
        (value, 2)
    } else if fixed == 1 {
        let x = *p.first()?;
        let value = if ty == b'C' {
            AuxValue::UInt8(x)
        } else if ty == b'c' {
            AuxValue::Int8(x as i8)
        } else {
            AuxValue::Character(x)
        };
        (value, 1)
    } else if ty == b'B' {
        let (&[sub, c0, c1, c2, c3], elems) = p.split_first_chunk::<5>()?;
        let subtype = ArraySubtype::from_byte(sub)?;
        let count = u32::from_le_bytes([c0, c1, c2, c3]) as usize;
        let bytes = count.checked_mul(subtype.elem_size())?;
        let data = elems.get(..bytes)?;
        (
            AuxValue::Array(AuxArray::new(subtype, count, data)),
            5 + bytes,
        )
    } else if ty == b'Z' || ty == b'H' {
        let nul = memchr::memchr(0, p)?;
        let s = &p[..nul];
        let value = if ty == b'Z' {
            AuxValue::String(s)
        } else {
            AuxValue::Hex(s)
        };
        (value, nul + 1)
    } else {
        return None;
    };
    let end = pos + 3 + len;
    Some((
        AuxField {
            tag: Tag::from([t0, t1]),
            value,
            span: pos..end,
        },
        end,
    ))
}

impl<'a> Iterator for AuxIter<'a> {
    type Item = io::Result<AuxField<'a>>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if self.pos >= self.raw.len() {
            return None;
        }
        let start = self.pos;
        if let Some((field, end)) = decode_field_fast(self.raw, start) {
            self.pos = end;
            return Some(Ok(field));
        }
        self.next_checked(start)
    }
}

impl<'a> AuxIter<'a> {
    /// Decodes the field at `start` with [`scan_field_bounds`] after [`decode_field_fast`]
    /// rejected it. On error, returns the error and ends the iteration.
    #[cold]
    #[inline(never)]
    fn next_checked(&mut self, start: usize) -> Option<io::Result<AuxField<'a>>> {
        match scan_field_bounds(self.raw, start) {
            Ok((tag, end, ty)) => {
                self.pos = end;
                Some(
                    decode_value_unchecked(ty, &self.raw[start + 3..end]).map(|value| AuxField {
                        tag: Tag::from(tag),
                        value,
                        span: start..end,
                    }),
                )
            },
            Err(e) => {
                self.pos = self.raw.len();
                Some(Err(e))
            },
        }
    }
}
