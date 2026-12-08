//! Borrowed aux values that decode BAM binary data in place: [`AuxValue`] and [`AuxArray`].

use super::{ArraySubtype, AuxArrayBuf, AuxValueBuf};

/// Borrowed view of a BAM `B` auxiliary array over the raw record bytes.
///
/// Multi-byte elements (`s`, `S`, `i`, `I`, `f`) are decoded from little-endian bytes on access;
/// the payload does not need to be aligned and no allocation takes place.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AuxArray<'a> {
    subtype: ArraySubtype,
    len: usize,
    raw: &'a [u8],
}

impl<'a> AuxArray<'a> {
    /// Creates an array view from its subtype, element count, and raw little-endian payload bytes.
    ///
    /// `raw.len()` must equal `len * subtype.elem_size()`; this is checked only in debug builds.
    #[inline]
    pub fn new(subtype: ArraySubtype, len: usize, raw: &'a [u8]) -> Self {
        debug_assert_eq!(raw.len(), len * subtype.elem_size());
        Self { subtype, len, raw }
    }

    /// Returns the element subtype.
    #[inline]
    pub const fn subtype(&self) -> ArraySubtype {
        self.subtype
    }

    /// Returns the number of elements.
    #[inline]
    pub const fn len(&self) -> usize {
        self.len
    }

    /// Returns `true` if the array has no elements.
    #[inline]
    pub const fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Raw little-endian payload bytes of all elements.
    #[inline]
    pub const fn raw_bytes(&self) -> &'a [u8] {
        self.raw
    }

    /// Returns the elements as a borrowed slice if the array is `B:C` (`UInt8`), such as `ML`;
    /// otherwise `None`.
    #[inline]
    pub fn as_u8(&self) -> Option<&'a [u8]> {
        (self.subtype == ArraySubtype::UInt8).then_some(self.raw)
    }

    /// Iterates the elements if the array is `B:c` (`Int8`), such as dorado's `mv` move table;
    /// otherwise `None`.
    #[inline]
    pub fn iter_i8(&self) -> Option<impl ExactSizeIterator<Item = i8> + 'a> {
        (self.subtype == ArraySubtype::Int8).then(|| self.raw.iter().map(|&b| b as i8))
    }

    /// Iterates the elements if the array is `B:s` (`Int16`); otherwise `None`.
    #[inline]
    pub fn iter_i16(&self) -> Option<impl ExactSizeIterator<Item = i16> + 'a> {
        (self.subtype == ArraySubtype::Int16).then(|| {
            self.raw
                .as_chunks::<2>()
                .0
                .iter()
                .map(|&c| i16::from_le_bytes(c))
        })
    }

    /// Iterates the elements if the array is `B:S` (`UInt16`); otherwise `None`.
    #[inline]
    pub fn iter_u16(&self) -> Option<impl ExactSizeIterator<Item = u16> + 'a> {
        (self.subtype == ArraySubtype::UInt16).then(|| {
            self.raw
                .as_chunks::<2>()
                .0
                .iter()
                .map(|&c| u16::from_le_bytes(c))
        })
    }

    /// Iterates the elements if the array is `B:i` (`Int32`); otherwise `None`.
    #[inline]
    pub fn iter_i32(&self) -> Option<impl ExactSizeIterator<Item = i32> + 'a> {
        (self.subtype == ArraySubtype::Int32).then(|| {
            self.raw
                .as_chunks::<4>()
                .0
                .iter()
                .map(|&c| i32::from_le_bytes(c))
        })
    }

    /// Iterates the elements if the array is `B:I` (`UInt32`), such as the `CG` long CIGAR;
    /// otherwise `None`.
    #[inline]
    pub fn iter_u32(&self) -> Option<impl ExactSizeIterator<Item = u32> + 'a> {
        (self.subtype == ArraySubtype::UInt32).then(|| {
            self.raw
                .as_chunks::<4>()
                .0
                .iter()
                .map(|&c| u32::from_le_bytes(c))
        })
    }

    /// Iterates the elements if the array is `B:f` (`Float`), such as dorado's `bi` barcode info;
    /// otherwise `None`.
    #[inline]
    pub fn iter_f32(&self) -> Option<impl ExactSizeIterator<Item = f32> + 'a> {
        (self.subtype == ArraySubtype::Float).then(|| {
            self.raw
                .as_chunks::<4>()
                .0
                .iter()
                .map(|&c| f32::from_le_bytes(c))
        })
    }

    /// Reads element `index` (0-based) as `i64` for any integer subtype.
    ///
    /// Returns `None` if `index` is out of bounds or the subtype is [`ArraySubtype::Float`].
    #[inline]
    pub fn get_i64(&self, index: usize) -> Option<i64> {
        if index >= self.len {
            return None;
        }
        Some(match self.subtype {
            ArraySubtype::Int8 => i64::from(self.raw[index] as i8),
            ArraySubtype::UInt8 => i64::from(self.raw[index]),
            ArraySubtype::Int16 => {
                let o = index * 2;
                i64::from(i16::from_le_bytes([self.raw[o], self.raw[o + 1]]))
            },
            ArraySubtype::UInt16 => {
                let o = index * 2;
                i64::from(u16::from_le_bytes([self.raw[o], self.raw[o + 1]]))
            },
            ArraySubtype::Int32 => {
                let o = index * 4;
                i64::from(i32::from_le_bytes([
                    self.raw[o],
                    self.raw[o + 1],
                    self.raw[o + 2],
                    self.raw[o + 3],
                ]))
            },
            ArraySubtype::UInt32 => {
                let o = index * 4;
                i64::from(u32::from_le_bytes([
                    self.raw[o],
                    self.raw[o + 1],
                    self.raw[o + 2],
                    self.raw[o + 3],
                ]))
            },
            ArraySubtype::Float => return None,
        })
    }

    /// Copies the elements into an owned [`AuxArrayBuf`] of the same subtype.
    pub fn to_owned_buf(&self) -> AuxArrayBuf {
        match self.subtype {
            ArraySubtype::Int8 => AuxArrayBuf::Int8(self.raw.iter().map(|&b| b as i8).collect()),
            ArraySubtype::UInt8 => AuxArrayBuf::UInt8(self.raw.to_vec()),
            ArraySubtype::Int16 => AuxArrayBuf::Int16(self.iter_i16().unwrap().collect()),
            ArraySubtype::UInt16 => AuxArrayBuf::UInt16(self.iter_u16().unwrap().collect()),
            ArraySubtype::Int32 => AuxArrayBuf::Int32(self.iter_i32().unwrap().collect()),
            ArraySubtype::UInt32 => AuxArrayBuf::UInt32(self.iter_u32().unwrap().collect()),
            ArraySubtype::Float => AuxArrayBuf::Float(self.iter_f32().unwrap().collect()),
        }
    }
}

/// Borrowed BAM auxiliary value; string, hex, and array variants borrow the record bytes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum AuxValue<'a> {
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
    /// Printable string (`Z`), excluding its trailing NUL byte.
    String(&'a [u8]),
    /// Hex byte string (`H`), excluding its trailing NUL byte.
    Hex(&'a [u8]),
    /// Typed numeric array (`B`).
    Array(AuxArray<'a>),
}

impl<'a> AuxValue<'a> {
    /// Returns the SAM type character of this value: `A`, `c`, `C`, `s`, `S`, `i`, `I`, `f`, `Z`,
    /// `H` or `B`.
    #[inline]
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

    /// Returns the integer value as `i64` regardless of the stored BAM integer width, or `None`
    /// for non-integer values.
    #[inline]
    pub const fn as_int(&self) -> Option<i64> {
        match *self {
            Self::Int8(n) => Some(n as i64),
            Self::UInt8(n) => Some(n as i64),
            Self::Int16(n) => Some(n as i64),
            Self::UInt16(n) => Some(n as i64),
            Self::Int32(n) => Some(n as i64),
            Self::UInt32(n) => Some(n as i64),
            _ => None,
        }
    }

    /// Returns the numeric value as `f64` for any integer or float value, or `None` otherwise.
    #[inline]
    pub const fn as_f64(&self) -> Option<f64> {
        match *self {
            Self::Int8(n) => Some(n as f64),
            Self::UInt8(n) => Some(n as f64),
            Self::Int16(n) => Some(n as f64),
            Self::UInt16(n) => Some(n as f64),
            Self::Int32(n) => Some(n as f64),
            Self::UInt32(n) => Some(n as f64),
            Self::Float(x) => Some(x as f64),
            _ => None,
        }
    }

    /// Returns the string bytes (without the NUL terminator) if this is a `Z` string.
    #[inline]
    pub const fn as_str_bytes(&self) -> Option<&'a [u8]> {
        match *self {
            Self::String(s) => Some(s),
            _ => None,
        }
    }

    /// Returns the [`AuxArray`] if this is a `B` array.
    #[inline]
    pub const fn as_array(&self) -> Option<AuxArray<'a>> {
        match *self {
            Self::Array(a) => Some(a),
            _ => None,
        }
    }

    /// Copies this borrowed value into an owned [`AuxValueBuf`] with the same type.
    pub fn to_owned_buf(&self) -> AuxValueBuf {
        match *self {
            Self::Character(c) => AuxValueBuf::Character(c),
            Self::Int8(n) => AuxValueBuf::Int8(n),
            Self::UInt8(n) => AuxValueBuf::UInt8(n),
            Self::Int16(n) => AuxValueBuf::Int16(n),
            Self::UInt16(n) => AuxValueBuf::UInt16(n),
            Self::Int32(n) => AuxValueBuf::Int32(n),
            Self::UInt32(n) => AuxValueBuf::UInt32(n),
            Self::Float(x) => AuxValueBuf::Float(x),
            Self::String(s) => AuxValueBuf::String(s.to_vec()),
            Self::Hex(h) => AuxValueBuf::Hex(h.to_vec()),
            Self::Array(a) => AuxValueBuf::Array(a.to_owned_buf()),
        }
    }
}
