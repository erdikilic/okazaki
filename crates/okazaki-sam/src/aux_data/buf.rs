//! Owned aux values ([`AuxValueBuf`], [`AuxArrayBuf`]) and their BAM binary encoding.

use std::io;
use std::ops::Range;

use super::{ArraySubtype, Tag};
#[cfg(target_endian = "little")]
use super::{AuxArray, AuxValue};

/// Element types of `B` arrays: primitive integers and floats, which have no padding bytes.
#[cfg(target_endian = "little")]
trait ArrayElement: Copy {}

#[cfg(target_endian = "little")]
impl ArrayElement for i8 {}
#[cfg(target_endian = "little")]
impl ArrayElement for u8 {}
#[cfg(target_endian = "little")]
impl ArrayElement for i16 {}
#[cfg(target_endian = "little")]
impl ArrayElement for u16 {}
#[cfg(target_endian = "little")]
impl ArrayElement for i32 {}
#[cfg(target_endian = "little")]
impl ArrayElement for u32 {}
#[cfg(target_endian = "little")]
impl ArrayElement for f32 {}

/// Views `values` as their in-memory bytes, which on a little-endian target are the
/// little-endian encoding that [`AuxArray`] expects.
#[cfg(target_endian = "little")]
fn le_bytes<T: ArrayElement>(values: &[T]) -> &[u8] {
    // SAFETY: `T` is a primitive integer or float type (`ArrayElement` is private and only
    // implemented for those), so every byte of `values` is initialized and there is no padding.
    // `u8` has alignment 1, and the length is the size of `values` in bytes, so the new slice
    // covers exactly the same memory for the same lifetime.
    unsafe { std::slice::from_raw_parts(values.as_ptr().cast::<u8>(), size_of_val(values)) }
}

/// Owned auxiliary array value for constructing or editing records.
#[derive(Debug, Clone, PartialEq)]
pub enum AuxArrayBuf {
    /// `B:c` array.
    Int8(Vec<i8>),
    /// `B:C` array.
    UInt8(Vec<u8>),
    /// `B:s` array.
    Int16(Vec<i16>),
    /// `B:S` array.
    UInt16(Vec<u16>),
    /// `B:i` array.
    Int32(Vec<i32>),
    /// `B:I` array.
    UInt32(Vec<u32>),
    /// `B:f` array.
    Float(Vec<f32>),
}

impl AuxArrayBuf {
    /// Returns the number of elements.
    #[inline]
    pub fn len(&self) -> usize {
        match self {
            Self::Int8(v) => v.len(),
            Self::UInt8(v) => v.len(),
            Self::Int16(v) => v.len(),
            Self::UInt16(v) => v.len(),
            Self::Int32(v) => v.len(),
            Self::UInt32(v) => v.len(),
            Self::Float(v) => v.len(),
        }
    }

    /// Returns `true` if the array has no elements.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Returns the element subtype corresponding to the variant.
    #[inline]
    pub const fn subtype(&self) -> ArraySubtype {
        match self {
            Self::Int8(_) => ArraySubtype::Int8,
            Self::UInt8(_) => ArraySubtype::UInt8,
            Self::Int16(_) => ArraySubtype::Int16,
            Self::UInt16(_) => ArraySubtype::UInt16,
            Self::Int32(_) => ArraySubtype::Int32,
            Self::UInt32(_) => ArraySubtype::UInt32,
            Self::Float(_) => ArraySubtype::Float,
        }
    }

    /// Returns a copy of elements `range` (0-based, end exclusive) with the same subtype, or
    /// `None` if the range is reversed or extends past the end of the array.
    pub fn slice(&self, range: Range<usize>) -> Option<Self> {
        fn part<T: Clone>(v: &[T], range: Range<usize>) -> Option<Vec<T>> {
            v.get(range).map(<[T]>::to_vec)
        }
        Some(match self {
            Self::Int8(v) => Self::Int8(part(v, range)?),
            Self::UInt8(v) => Self::UInt8(part(v, range)?),
            Self::Int16(v) => Self::Int16(part(v, range)?),
            Self::UInt16(v) => Self::UInt16(part(v, range)?),
            Self::Int32(v) => Self::Int32(part(v, range)?),
            Self::UInt32(v) => Self::UInt32(part(v, range)?),
            Self::Float(v) => Self::Float(part(v, range)?),
        })
    }

    /// Returns the elements widened to `i64` for any integer subtype, or `None` for a `B:f`
    /// array.
    pub fn to_i64_vec(&self) -> Option<Vec<i64>> {
        fn widen<T: Copy + Into<i64>>(v: &[T]) -> Vec<i64> {
            v.iter().map(|&x| x.into()).collect()
        }
        Some(match self {
            Self::Int8(v) => widen(v),
            Self::UInt8(v) => widen(v),
            Self::Int16(v) => widen(v),
            Self::UInt16(v) => widen(v),
            Self::Int32(v) => widen(v),
            Self::UInt32(v) => widen(v),
            Self::Float(_) => return None,
        })
    }

    /// Returns the array elements as little-endian bytes without copying.
    #[cfg(target_endian = "little")]
    #[inline]
    fn as_le_bytes(&self) -> &[u8] {
        match self {
            Self::Int8(v) => le_bytes(v),
            Self::UInt8(v) => le_bytes(v),
            Self::Int16(v) => le_bytes(v),
            Self::UInt16(v) => le_bytes(v),
            Self::Int32(v) => le_bytes(v),
            Self::UInt32(v) => le_bytes(v),
            Self::Float(v) => le_bytes(v),
        }
    }

    /// Returns a borrowed [`AuxArray`] view of the elements, without copying them.
    ///
    /// Available on little-endian targets, where the elements are already stored in the
    /// little-endian layout of a BAM `B` array.
    #[cfg(target_endian = "little")]
    #[cfg_attr(docsrs, doc(cfg(target_endian = "little")))]
    pub fn as_ref(&self) -> AuxArray<'_> {
        AuxArray::new(self.subtype(), self.len(), self.as_le_bytes())
    }
}

/// Owned auxiliary value for constructing or editing BAM/SAM records.
#[derive(Debug, Clone, PartialEq)]
pub enum AuxValueBuf {
    /// Printable character (`A`).
    Character(u8),
    /// Signed 8-bit integer (`c`).
    Int8(i8),
    /// Unsigned 8-bit integer (`C`).
    UInt8(u8),
    /// Signed 16-bit integer (`s`).
    Int16(i16),
    /// Unsigned 16-bit integer (`S`).
    UInt16(u16),
    /// Signed 32-bit integer (`i`).
    Int32(i32),
    /// Unsigned 32-bit integer (`I`).
    UInt32(u32),
    /// 32-bit float (`f`).
    Float(f32),
    /// String (`Z`), without a NUL terminator.
    String(Vec<u8>),
    /// Hex byte string (`H`), without a NUL terminator.
    Hex(Vec<u8>),
    /// Typed numeric array (`B`).
    Array(AuxArrayBuf),
}

impl AuxValueBuf {
    /// Returns the integer value as `i64` regardless of the stored integer width, or `None` for
    /// non-integer values.
    pub fn as_int(&self) -> Option<i64> {
        match *self {
            Self::Int8(n) => Some(i64::from(n)),
            Self::UInt8(n) => Some(i64::from(n)),
            Self::Int16(n) => Some(i64::from(n)),
            Self::UInt16(n) => Some(i64::from(n)),
            Self::Int32(n) => Some(i64::from(n)),
            Self::UInt32(n) => Some(i64::from(n)),
            _ => None,
        }
    }

    /// Returns the numeric value as `f64` for any integer or float value, or `None` otherwise.
    pub fn as_f64(&self) -> Option<f64> {
        match *self {
            Self::Float(x) => Some(f64::from(x)),
            // Every integer type stored here fits in `i64` and converts to `f64` exactly.
            _ => self.as_int().map(|n| n as f64),
        }
    }

    /// Returns the string bytes if this is a `Z` string.
    pub fn as_str_bytes(&self) -> Option<&[u8]> {
        match self {
            Self::String(s) => Some(s),
            _ => None,
        }
    }

    /// Returns the array if this is a `B` array.
    pub fn as_array(&self) -> Option<&AuxArrayBuf> {
        match self {
            Self::Array(a) => Some(a),
            _ => None,
        }
    }

    /// Returns the array mutably if this is a `B` array.
    pub fn as_array_mut(&mut self) -> Option<&mut AuxArrayBuf> {
        match self {
            Self::Array(a) => Some(a),
            _ => None,
        }
    }

    /// Returns a borrowed [`AuxValue`] view of this value, without copying strings or arrays,
    /// so code written for the fields of BAM records also accepts owned values.
    ///
    /// Available on little-endian targets; see [`AuxArrayBuf::as_ref`].
    #[cfg(target_endian = "little")]
    #[cfg_attr(docsrs, doc(cfg(target_endian = "little")))]
    pub fn as_ref(&self) -> AuxValue<'_> {
        match self {
            Self::Character(c) => AuxValue::Character(*c),
            Self::Int8(n) => AuxValue::Int8(*n),
            Self::UInt8(n) => AuxValue::UInt8(*n),
            Self::Int16(n) => AuxValue::Int16(*n),
            Self::UInt16(n) => AuxValue::UInt16(*n),
            Self::Int32(n) => AuxValue::Int32(*n),
            Self::UInt32(n) => AuxValue::UInt32(*n),
            Self::Float(x) => AuxValue::Float(*x),
            Self::String(s) => AuxValue::String(s),
            Self::Hex(h) => AuxValue::Hex(h),
            Self::Array(a) => AuxValue::Array(a.as_ref()),
        }
    }

    /// Returns the SAM type character of this value: `A`, `c`, `C`, `s`, `S`, `i`, `I`, `f`, `Z`,
    /// `H` or `B`.
    pub const fn type_code(&self) -> u8 {
        match self {
            Self::Character(_) => b'A',
            Self::Int8(_) => b'c',
            Self::UInt8(_) => b'C',
            Self::Int16(_) => b's',
            Self::UInt16(_) => b'S',
            Self::Int32(_) => b'i',
            Self::UInt32(_) => b'I',
            Self::Float(_) => b'f',
            Self::String(_) => b'Z',
            Self::Hex(_) => b'H',
            Self::Array(_) => b'B',
        }
    }

    /// Checks that the value can be written as SAMv1 text and read back: an `A` character is
    /// printable (`[!-~]`), a `Z` string matches `[ !-~]*`, an `H` string is an even number of
    /// uppercase hex digits, and floats (`f` and `B:f` elements) are finite.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] naming the first rule the value breaks.
    pub fn validate(&self) -> io::Result<()> {
        let invalid = |msg: &str| Err(io::Error::new(io::ErrorKind::InvalidInput, msg.to_owned()));
        match self {
            Self::Character(c) if !(b'!'..=b'~').contains(c) => {
                invalid("SAM `A` value must be a printable ASCII character")
            },
            Self::String(s) if !s.iter().all(|b| (b' '..=b'~').contains(b)) => {
                invalid("SAM `Z` value must be printable ASCII (space to `~`)")
            },
            Self::Hex(h)
                if !h.len().is_multiple_of(2)
                    || !h.iter().all(|b| matches!(b, b'0'..=b'9' | b'A'..=b'F')) =>
            {
                invalid("SAM `H` value must be an even number of uppercase hex digits")
            },
            Self::Float(x) if !x.is_finite() => invalid("SAM `f` value must be finite"),
            Self::Array(AuxArrayBuf::Float(v)) if !v.iter().all(|x| x.is_finite()) => {
                invalid("SAM `B:f` elements must be finite")
            },
            _ => Ok(()),
        }
    }

    /// Stores `n` in the narrowest BAM integer type that holds it, preferring unsigned types in the
    /// order `C`, `c`, `S`, `s`, `I`, `i` (the choice made by htslib and noodles).
    ///
    /// Returns `None` if `n` is outside `i32::MIN..=u32::MAX`.
    pub fn from_narrow_int(n: i64) -> Option<Self> {
        if let Ok(v) = u8::try_from(n) {
            Some(Self::UInt8(v))
        } else if let Ok(v) = i8::try_from(n) {
            Some(Self::Int8(v))
        } else if let Ok(v) = u16::try_from(n) {
            Some(Self::UInt16(v))
        } else if let Ok(v) = i16::try_from(n) {
            Some(Self::Int16(v))
        } else if let Ok(v) = u32::try_from(n) {
            Some(Self::UInt32(v))
        } else if let Ok(v) = i32::try_from(n) {
            Some(Self::Int32(v))
        } else {
            None
        }
    }

    /// Appends `(tag, self)` to `dst` in BAM binary format: tag, type byte, and little-endian
    /// payload. `Z` and `H` values receive a NUL terminator.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if a `Z` or `H` value contains an embedded NUL byte
    /// or an array has more than `u32::MAX` elements. On error `dst` is unchanged.
    pub fn encode_bam(&self, tag: Tag, dst: &mut Vec<u8>) -> io::Result<()> {
        match self {
            Self::String(s) if memchr::memchr(0, s).is_some() => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "BAM Z aux string contains an embedded NUL byte",
                ));
            },
            Self::Hex(h) if memchr::memchr(0, h).is_some() => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "BAM H aux hex string contains an embedded NUL byte",
                ));
            },
            Self::Array(arr) if u32::try_from(arr.len()).is_err() => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "BAM B aux array length exceeds u32::MAX",
                ));
            },
            _ => {},
        }
        dst.extend_from_slice(tag.as_bytes());
        match self {
            Self::Character(c) => {
                dst.push(b'A');
                dst.push(*c);
            },
            Self::Int8(n) => {
                dst.push(b'c');
                dst.push(*n as u8);
            },
            Self::UInt8(n) => {
                dst.push(b'C');
                dst.push(*n);
            },
            Self::Int16(n) => {
                dst.push(b's');
                dst.extend_from_slice(&n.to_le_bytes());
            },
            Self::UInt16(n) => {
                dst.push(b'S');
                dst.extend_from_slice(&n.to_le_bytes());
            },
            Self::Int32(n) => {
                dst.push(b'i');
                dst.extend_from_slice(&n.to_le_bytes());
            },
            Self::UInt32(n) => {
                dst.push(b'I');
                dst.extend_from_slice(&n.to_le_bytes());
            },
            Self::Float(x) => {
                dst.push(b'f');
                dst.extend_from_slice(&x.to_le_bytes());
            },
            Self::String(s) => {
                dst.push(b'Z');
                dst.extend_from_slice(s);
                dst.push(0);
            },
            Self::Hex(h) => {
                dst.push(b'H');
                dst.extend_from_slice(h);
                dst.push(0);
            },
            Self::Array(arr) => {
                let count = arr.len() as u32;
                dst.push(b'B');
                dst.push(arr.subtype().as_byte());
                dst.extend_from_slice(&count.to_le_bytes());
                #[cfg(target_endian = "little")]
                dst.extend_from_slice(arr.as_le_bytes());
                #[cfg(not(target_endian = "little"))]
                match arr {
                    AuxArrayBuf::Int8(v) => dst.extend(v.iter().map(|&x| x as u8)),
                    AuxArrayBuf::UInt8(v) => dst.extend_from_slice(v),
                    AuxArrayBuf::Int16(v) => {
                        dst.reserve(v.len() * 2);
                        for &x in v {
                            dst.extend_from_slice(&x.to_le_bytes());
                        }
                    },
                    AuxArrayBuf::UInt16(v) => {
                        dst.reserve(v.len() * 2);
                        for &x in v {
                            dst.extend_from_slice(&x.to_le_bytes());
                        }
                    },
                    AuxArrayBuf::Int32(v) => {
                        dst.reserve(v.len() * 4);
                        for &x in v {
                            dst.extend_from_slice(&x.to_le_bytes());
                        }
                    },
                    AuxArrayBuf::UInt32(v) => {
                        dst.reserve(v.len() * 4);
                        for &x in v {
                            dst.extend_from_slice(&x.to_le_bytes());
                        }
                    },
                    AuxArrayBuf::Float(v) => {
                        dst.reserve(v.len() * 4);
                        for &x in v {
                            dst.extend_from_slice(&x.to_le_bytes());
                        }
                    },
                }
            },
        }
        Ok(())
    }
}
