//! Typed auxiliary tag extraction ([`FromAuxValue`]), conversion ([`IntoAuxValue`]), tag key
//! conversion ([`AsTag`]), and the [`ZString`] and [`HexBytes`] wrappers that select the `Z` and
//! `H` types for byte values.

use std::io;

use super::{AuxArray, AuxArrayBuf, AuxValue, AuxValueBuf, Tag};

/// Types accepted as auxiliary tag keys by the typed lookup and mutation methods: [`Tag`],
/// `[u8; 2]`, `&[u8; 2]`, `&str` and `&[u8]`.
pub trait AsTag {
    /// Converts `self` into a 2-byte [`Tag`], returning `None` if a byte slice or string is not
    /// exactly 2 bytes long.
    fn to_tag(self) -> Option<Tag>;
}

impl AsTag for Tag {
    #[inline]
    fn to_tag(self) -> Option<Tag> {
        Some(self)
    }
}

impl AsTag for &Tag {
    #[inline]
    fn to_tag(self) -> Option<Tag> {
        Some(*self)
    }
}

impl AsTag for [u8; 2] {
    #[inline]
    fn to_tag(self) -> Option<Tag> {
        Some(Tag::from(self))
    }
}

impl AsTag for &[u8; 2] {
    #[inline]
    fn to_tag(self) -> Option<Tag> {
        Some(Tag::from(*self))
    }
}

impl AsTag for &[u8] {
    #[inline]
    fn to_tag(self) -> Option<Tag> {
        (self.len() == 2).then(|| Tag::new(self[0], self[1]))
    }
}

impl AsTag for &str {
    #[inline]
    fn to_tag(self) -> Option<Tag> {
        self.as_bytes().to_tag()
    }
}

impl AsTag for &String {
    #[inline]
    fn to_tag(self) -> Option<Tag> {
        self.as_bytes().to_tag()
    }
}

/// Converts a lookup key into a [`Tag`]: any 2-byte key is accepted, so tags written by tools that
/// do not follow the SAMv1 naming rule can still be looked up.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidInput`] if the key is not 2 bytes long.
pub(crate) fn lookup_tag(key: impl AsTag) -> io::Result<Tag> {
    key.to_tag().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "aux tag key must be exactly 2 bytes",
        )
    })
}

/// Converts a key for a tag to be written into a [`Tag`] that matches SAMv1
/// `[A-Za-z][A-Za-z0-9]`.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidInput`] if the key is not 2 bytes long or does not match
/// `[A-Za-z][A-Za-z0-9]`.
pub(crate) fn write_tag(key: impl AsTag) -> io::Result<Tag> {
    let tag = lookup_tag(key)?;
    if tag.is_valid() {
        Ok(tag)
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("aux tag {tag:?} does not match [A-Za-z][A-Za-z0-9]"),
        ))
    }
}

/// Converts a list of keys into tags; see [`lookup_tag`].
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidInput`] if a key is not 2 bytes long.
pub(crate) fn lookup_tags<K: AsTag>(keys: impl IntoIterator<Item = K>) -> io::Result<Vec<Tag>> {
    keys.into_iter().map(lookup_tag).collect()
}

/// Returns the error for a present value of auxiliary `tag` that does not convert to `T`.
pub(crate) fn type_mismatch<T>(tag: Tag, type_code: u8) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "aux tag {tag} has type {}, which does not convert to {}",
            char::from(type_code),
            std::any::type_name::<T>()
        ),
    )
}

/// A `Z` (printable string) value given as bytes, for reading and writing string tags whose
/// bytes need not be UTF-8.
///
/// `&str` and `String` are also written as `Z`. Plain byte containers (`&[u8]`, `Vec<u8>`) are
/// written as `B:C` arrays, so this wrapper selects the `Z` type for bytes.
///
/// ```
/// use okazaki_sam::aux::ZString;
/// use okazaki_sam::{AuxValueBuf, Record};
///
/// let mut rec = Record::new();
/// rec.set_tag("XS", ZString(b"ACGT"))?;
/// assert_eq!(
///     rec.tag_raw("XS")?,
///     Some(&AuxValueBuf::String(b"ACGT".to_vec()))
/// );
/// assert_eq!(
///     rec.tag::<ZString<&[u8]>>("XS")?,
///     Some(ZString(&b"ACGT"[..]))
/// );
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct ZString<B>(pub B);

/// A byte array stored as an `H` (hex string) value: each byte is written as two uppercase hex
/// digits and read back as a byte.
///
/// ```
/// use okazaki_sam::aux::HexBytes;
/// use okazaki_sam::{AuxValueBuf, Record};
///
/// let mut rec = Record::new();
/// rec.set_tag("XH", HexBytes([0x1a, 0xe3]))?;
/// assert_eq!(
///     rec.tag_raw("XH")?,
///     Some(&AuxValueBuf::Hex(b"1AE3".to_vec()))
/// );
/// assert_eq!(
///     rec.tag::<HexBytes<Vec<u8>>>("XH")?,
///     Some(HexBytes(vec![0x1a, 0xe3]))
/// );
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct HexBytes<B>(pub B);

/// Types that can be extracted from a borrowed BAM [`AuxValue`] or owned SAM [`AuxValueBuf`] via
/// `record.tag::<T>(key)`.
///
/// | Rust type | Accepted aux types |
/// |---|---|
/// | `i8` ... `u64`, `isize`, `usize` | any integer type (`c`, `C`, `s`, `S`, `i`, `I`) whose value fits |
/// | `f32`, `f64` | `f` and any integer type |
/// | `char` | `A` |
/// | `&str`, `String` | `Z` holding UTF-8 |
/// | [`ZString<&[u8]>`](ZString), `ZString<Vec<u8>>` | `Z` |
/// | [`HexBytes<Vec<u8>>`](HexBytes) | `H`, decoded to bytes |
/// | `&[u8]`, `Vec<u8>` | `B:C` |
/// | `Vec<i8>`, `Vec<i16>`, `Vec<u16>`, `Vec<i32>`, `Vec<u32>`, `Vec<f32>` | `B:c`, `B:s`, `B:S`, `B:i`, `B:I`, `B:f` |
/// | [`AuxArray`] | any `B` array |
pub trait FromAuxValue<'a>: Sized {
    /// Converts a borrowed [`AuxValue`], returning `None` if the value's type does not match or
    /// is out of range for `Self`.
    fn from_aux_value(value: AuxValue<'a>) -> Option<Self>;

    /// Converts a borrowed reference to an owned [`AuxValueBuf`], returning `None` if the value's
    /// type does not match or is out of range for `Self`.
    fn from_aux_value_buf(value: &'a AuxValueBuf) -> Option<Self>;
}

macro_rules! impl_from_aux_int {
    ($($ty:ty),+ $(,)?) => {
        $(
            impl<'a> FromAuxValue<'a> for $ty {
                #[inline]
                fn from_aux_value(value: AuxValue<'a>) -> Option<Self> {
                    Self::try_from(value.as_int()?).ok()
                }

                #[inline]
                fn from_aux_value_buf(value: &'a AuxValueBuf) -> Option<Self> {
                    Self::try_from(value.as_int()?).ok()
                }
            }
        )+
    };
}

impl_from_aux_int!(i8, u8, i16, u16, i32, u32, i64, u64, isize, usize);

impl<'a> FromAuxValue<'a> for f32 {
    #[inline]
    fn from_aux_value(value: AuxValue<'a>) -> Option<Self> {
        match value {
            AuxValue::Float(x) => Some(x),
            _ => value.as_int().map(|n| n as f32),
        }
    }

    #[inline]
    fn from_aux_value_buf(value: &'a AuxValueBuf) -> Option<Self> {
        match *value {
            AuxValueBuf::Float(x) => Some(x),
            _ => value.as_int().map(|n| n as f32),
        }
    }
}

impl<'a> FromAuxValue<'a> for f64 {
    #[inline]
    fn from_aux_value(value: AuxValue<'a>) -> Option<Self> {
        value.as_f64()
    }

    #[inline]
    fn from_aux_value_buf(value: &'a AuxValueBuf) -> Option<Self> {
        value.as_f64()
    }
}

impl<'a> FromAuxValue<'a> for char {
    #[inline]
    fn from_aux_value(value: AuxValue<'a>) -> Option<Self> {
        match value {
            AuxValue::Character(b) => Some(char::from(b)),
            _ => None,
        }
    }

    #[inline]
    fn from_aux_value_buf(value: &'a AuxValueBuf) -> Option<Self> {
        match *value {
            AuxValueBuf::Character(b) => Some(char::from(b)),
            _ => None,
        }
    }
}

impl<'a> FromAuxValue<'a> for &'a str {
    #[inline]
    fn from_aux_value(value: AuxValue<'a>) -> Option<Self> {
        std::str::from_utf8(value.as_str_bytes()?).ok()
    }

    #[inline]
    fn from_aux_value_buf(value: &'a AuxValueBuf) -> Option<Self> {
        std::str::from_utf8(value.as_str_bytes()?).ok()
    }
}

impl<'a> FromAuxValue<'a> for String {
    #[inline]
    fn from_aux_value(value: AuxValue<'a>) -> Option<Self> {
        <&str>::from_aux_value(value).map(str::to_owned)
    }

    #[inline]
    fn from_aux_value_buf(value: &'a AuxValueBuf) -> Option<Self> {
        <&str>::from_aux_value_buf(value).map(str::to_owned)
    }
}

impl<'a> FromAuxValue<'a> for ZString<&'a [u8]> {
    #[inline]
    fn from_aux_value(value: AuxValue<'a>) -> Option<Self> {
        value.as_str_bytes().map(ZString)
    }

    #[inline]
    fn from_aux_value_buf(value: &'a AuxValueBuf) -> Option<Self> {
        value.as_str_bytes().map(ZString)
    }
}

impl<'a> FromAuxValue<'a> for ZString<Vec<u8>> {
    #[inline]
    fn from_aux_value(value: AuxValue<'a>) -> Option<Self> {
        value.as_str_bytes().map(|s| ZString(s.to_vec()))
    }

    #[inline]
    fn from_aux_value_buf(value: &'a AuxValueBuf) -> Option<Self> {
        value.as_str_bytes().map(|s| ZString(s.to_vec()))
    }
}

/// Decodes `H` hex digits (either case) into bytes, or `None` for an odd length or a non-hex
/// digit.
fn decode_hex(digits: &[u8]) -> Option<Vec<u8>> {
    fn nibble(d: u8) -> Option<u8> {
        match d {
            b'0'..=b'9' => Some(d - b'0'),
            b'A'..=b'F' => Some(d - b'A' + 10),
            b'a'..=b'f' => Some(d - b'a' + 10),
            _ => None,
        }
    }
    let (pairs, rest) = digits.as_chunks::<2>();
    if !rest.is_empty() {
        return None;
    }
    pairs
        .iter()
        .map(|&[hi, lo]| Some((nibble(hi)? << 4) | nibble(lo)?))
        .collect()
}

impl<'a> FromAuxValue<'a> for HexBytes<Vec<u8>> {
    #[inline]
    fn from_aux_value(value: AuxValue<'a>) -> Option<Self> {
        match value {
            AuxValue::Hex(h) => decode_hex(h).map(HexBytes),
            _ => None,
        }
    }

    #[inline]
    fn from_aux_value_buf(value: &'a AuxValueBuf) -> Option<Self> {
        match value {
            AuxValueBuf::Hex(h) => decode_hex(h).map(HexBytes),
            _ => None,
        }
    }
}

impl<'a> FromAuxValue<'a> for AuxArray<'a> {
    #[inline]
    fn from_aux_value(value: AuxValue<'a>) -> Option<Self> {
        value.as_array()
    }

    #[inline]
    fn from_aux_value_buf(value: &'a AuxValueBuf) -> Option<Self> {
        #[cfg(target_endian = "little")]
        {
            value.as_array().map(AuxArrayBuf::as_ref)
        }
        #[cfg(not(target_endian = "little"))]
        {
            let _ = value;
            None
        }
    }
}

impl<'a> FromAuxValue<'a> for &'a [u8] {
    #[inline]
    fn from_aux_value(value: AuxValue<'a>) -> Option<Self> {
        value.as_array()?.as_u8()
    }

    #[inline]
    fn from_aux_value_buf(value: &'a AuxValueBuf) -> Option<Self> {
        match value {
            AuxValueBuf::Array(AuxArrayBuf::UInt8(v)) => Some(v.as_slice()),
            _ => None,
        }
    }
}

impl<'a> FromAuxValue<'a> for Vec<u8> {
    #[inline]
    fn from_aux_value(value: AuxValue<'a>) -> Option<Self> {
        value.as_array()?.as_u8().map(<[u8]>::to_vec)
    }

    #[inline]
    fn from_aux_value_buf(value: &'a AuxValueBuf) -> Option<Self> {
        match value {
            AuxValueBuf::Array(AuxArrayBuf::UInt8(v)) => Some(v.clone()),
            _ => None,
        }
    }
}

macro_rules! impl_from_aux_vec {
    ($($ty:ty => $variant:ident, $iter:ident;)+) => {
        $(
            impl<'a> FromAuxValue<'a> for Vec<$ty> {
                #[inline]
                fn from_aux_value(value: AuxValue<'a>) -> Option<Self> {
                    value.as_array()?.$iter().map(Iterator::collect)
                }

                #[inline]
                fn from_aux_value_buf(value: &'a AuxValueBuf) -> Option<Self> {
                    match value {
                        AuxValueBuf::Array(AuxArrayBuf::$variant(v)) => Some(v.clone()),
                        _ => None,
                    }
                }
            }
        )+
    };
}

impl_from_aux_vec! {
    i8 => Int8, iter_i8;
    i16 => Int16, iter_i16;
    u16 => UInt16, iter_u16;
    i32 => Int32, iter_i32;
    u32 => UInt32, iter_u32;
    f32 => Float, iter_f32;
}

/// Types that can be converted into an owned [`AuxValueBuf`] for `set_tag`.
///
/// | Rust type | Written as |
/// |---|---|
/// | `i8` ... `u64`, `isize`, `usize` | the narrowest integer type that holds the value (see [`AuxValueBuf::from_narrow_int`]) |
/// | `f32`, `f64` | `f` |
/// | `char` | `A` |
/// | `&str`, `String`, [`ZString`] | `Z` |
/// | [`HexBytes`] | `H` |
/// | `&[u8]`, `Vec<u8>`, `[u8; N]` | `B:C` |
/// | `Vec<i8>`, `&[i8]`, ... `Vec<f32>`, `&[f32]` | `B:c`, `B:s`, `B:S`, `B:i`, `B:I`, `B:f` |
/// | [`AuxValueBuf`], [`AuxArrayBuf`] | the given type, checked with [`AuxValueBuf::validate`] |
///
/// Integers are narrowed whatever their Rust type, as htslib's `bam_aux_update_int` and the SAM
/// text parser do, so `set_tag("NM", 3)` and `set_tag("NM", 3_u32)` write the same bytes (`NM:C`).
/// Pass an [`AuxValueBuf`] such as `AuxValueBuf::Int32(3)` to choose the width.
pub trait IntoAuxValue {
    /// Converts `self` into an [`AuxValueBuf`].
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the value cannot be stored as a SAM/BAM
    /// auxiliary value: an integer outside `i32::MIN..=u32::MAX`, a NaN, infinite or (for `f64`)
    /// out-of-range float, a `char` or `Z` string that is not printable ASCII, or a value that
    /// fails [`AuxValueBuf::validate`].
    fn into_aux_value(self) -> io::Result<AuxValueBuf>;
}

impl IntoAuxValue for AuxValueBuf {
    #[inline]
    fn into_aux_value(self) -> io::Result<AuxValueBuf> {
        self.validate()?;
        Ok(self)
    }
}

impl IntoAuxValue for AuxArrayBuf {
    #[inline]
    fn into_aux_value(self) -> io::Result<AuxValueBuf> {
        AuxValueBuf::Array(self).into_aux_value()
    }
}

macro_rules! impl_into_aux_int {
    ($($ty:ty),+ $(,)?) => {
        $(
            impl IntoAuxValue for $ty {
                #[inline]
                fn into_aux_value(self) -> io::Result<AuxValueBuf> {
                    i64::try_from(self)
                        .ok()
                        .and_then(AuxValueBuf::from_narrow_int)
                        .ok_or_else(|| {
                            io::Error::new(
                                io::ErrorKind::InvalidInput,
                                format!("integer {self} is outside the BAM aux range i32::MIN..=u32::MAX"),
                            )
                        })
                }
            }
        )+
    };
}

impl_into_aux_int!(i8, u8, i16, u16, i32, u32, i64, u64, isize, usize);

fn non_finite(x: impl std::fmt::Display) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidInput,
        format!("aux float {x} is not a finite 32-bit value"),
    )
}

impl IntoAuxValue for f32 {
    #[inline]
    fn into_aux_value(self) -> io::Result<AuxValueBuf> {
        if self.is_finite() {
            Ok(AuxValueBuf::Float(self))
        } else {
            Err(non_finite(self))
        }
    }
}

impl IntoAuxValue for f64 {
    /// Rounds to the nearest `f32`, as BAM stores 32-bit floats.
    #[inline]
    fn into_aux_value(self) -> io::Result<AuxValueBuf> {
        let x = self as f32;
        if self.is_finite() && x.is_finite() {
            Ok(AuxValueBuf::Float(x))
        } else {
            Err(non_finite(self))
        }
    }
}

impl IntoAuxValue for char {
    #[inline]
    fn into_aux_value(self) -> io::Result<AuxValueBuf> {
        if self.is_ascii() && (self as u8) >= 0x21 && (self as u8) <= 0x7e {
            Ok(AuxValueBuf::Character(self as u8))
        } else {
            Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("SAM `A` character tag must be printable ASCII, got {self:?}"),
            ))
        }
    }
}

/// Builds a `Z` value after checking SAMv1 `[ !-~]*`.
fn z_string(bytes: Vec<u8>) -> io::Result<AuxValueBuf> {
    let value = AuxValueBuf::String(bytes);
    value.validate()?;
    Ok(value)
}

impl IntoAuxValue for &str {
    #[inline]
    fn into_aux_value(self) -> io::Result<AuxValueBuf> {
        z_string(self.as_bytes().to_vec())
    }
}

impl IntoAuxValue for String {
    #[inline]
    fn into_aux_value(self) -> io::Result<AuxValueBuf> {
        z_string(self.into_bytes())
    }
}

impl IntoAuxValue for &String {
    #[inline]
    fn into_aux_value(self) -> io::Result<AuxValueBuf> {
        z_string(self.as_bytes().to_vec())
    }
}

impl<B: AsRef<[u8]>> IntoAuxValue for ZString<B> {
    #[inline]
    fn into_aux_value(self) -> io::Result<AuxValueBuf> {
        z_string(self.0.as_ref().to_vec())
    }
}

impl<B: AsRef<[u8]>> IntoAuxValue for HexBytes<B> {
    fn into_aux_value(self) -> io::Result<AuxValueBuf> {
        const DIGITS: &[u8; 16] = b"0123456789ABCDEF";
        let bytes = self.0.as_ref();
        let mut hex = Vec::with_capacity(bytes.len() * 2);
        for &b in bytes {
            hex.push(DIGITS[usize::from(b >> 4)]);
            hex.push(DIGITS[usize::from(b & 0x0f)]);
        }
        Ok(AuxValueBuf::Hex(hex))
    }
}

impl IntoAuxValue for &[u8] {
    #[inline]
    fn into_aux_value(self) -> io::Result<AuxValueBuf> {
        Ok(AuxValueBuf::Array(AuxArrayBuf::UInt8(self.to_vec())))
    }
}

impl IntoAuxValue for Vec<u8> {
    #[inline]
    fn into_aux_value(self) -> io::Result<AuxValueBuf> {
        Ok(AuxValueBuf::Array(AuxArrayBuf::UInt8(self)))
    }
}

impl<const N: usize> IntoAuxValue for [u8; N] {
    #[inline]
    fn into_aux_value(self) -> io::Result<AuxValueBuf> {
        Ok(AuxValueBuf::Array(AuxArrayBuf::UInt8(self.to_vec())))
    }
}

impl<const N: usize> IntoAuxValue for &[u8; N] {
    #[inline]
    fn into_aux_value(self) -> io::Result<AuxValueBuf> {
        Ok(AuxValueBuf::Array(AuxArrayBuf::UInt8(self.to_vec())))
    }
}

macro_rules! impl_into_aux_vec {
    ($($ty:ty => $variant:ident;)+) => {
        $(
            impl IntoAuxValue for Vec<$ty> {
                #[inline]
                fn into_aux_value(self) -> io::Result<AuxValueBuf> {
                    AuxArrayBuf::$variant(self).into_aux_value()
                }
            }

            impl IntoAuxValue for &[$ty] {
                #[inline]
                fn into_aux_value(self) -> io::Result<AuxValueBuf> {
                    AuxArrayBuf::$variant(self.to_vec()).into_aux_value()
                }
            }
        )+
    };
}

impl_into_aux_vec! {
    i8 => Int8;
    i16 => Int16;
    u16 => UInt16;
    i32 => Int32;
    u32 => UInt32;
    f32 => Float;
}

#[cfg(test)]
mod tests {
    use super::*;

    fn into(v: impl IntoAuxValue) -> io::Result<AuxValueBuf> {
        v.into_aux_value()
    }

    #[test]
    fn bytes_are_written_as_uint8_arrays() {
        assert_eq!(
            into(vec![9u8, 10]).unwrap(),
            AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![9, 10]))
        );
        assert_eq!(
            into(&[1u8, 2][..]).unwrap(),
            AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![1, 2]))
        );
        assert_eq!(
            into(ZString(b"AC")).unwrap(),
            AuxValueBuf::String(b"AC".to_vec())
        );
    }

    #[test]
    fn strings_must_be_printable_ascii() {
        for bad in ["a\tb", "a\nb", "é", "\u{7f}"] {
            let err = into(bad).unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "{bad:?}");
        }
        assert!(into(ZString(&b"\x00"[..])).is_err());
        assert_eq!(into("a b~").unwrap(), AuxValueBuf::String(b"a b~".to_vec()));
        assert_eq!(into("").unwrap(), AuxValueBuf::String(Vec::new()));
    }

    #[test]
    fn integers_are_narrowed_whatever_their_rust_type() {
        assert_eq!(into(3_i32).unwrap(), AuxValueBuf::UInt8(3));
        assert_eq!(into(3_u32).unwrap(), AuxValueBuf::UInt8(3));
        assert_eq!(into(3_i64).unwrap(), AuxValueBuf::UInt8(3));
        assert_eq!(into(3_usize).unwrap(), AuxValueBuf::UInt8(3));
        assert_eq!(into(-1_i32).unwrap(), AuxValueBuf::Int8(-1));
        assert_eq!(into(300_u16).unwrap(), AuxValueBuf::UInt16(300));
        assert_eq!(into(-300_i16).unwrap(), AuxValueBuf::Int16(-300));
        assert_eq!(into(70_000_u64).unwrap(), AuxValueBuf::UInt32(70_000));
        assert_eq!(into(-70_000_i64).unwrap(), AuxValueBuf::Int32(-70_000));
        assert_eq!(
            into(u64::from(u32::MAX)).unwrap(),
            AuxValueBuf::UInt32(u32::MAX)
        );
        assert!(into(u64::from(u32::MAX) + 1).is_err());
        assert!(into(i64::from(i32::MIN) - 1).is_err());
        assert!(into(usize::MAX).is_err());
        assert_eq!(into(AuxValueBuf::Int32(3)).unwrap(), AuxValueBuf::Int32(3));
    }

    #[test]
    fn floats_must_be_finite() {
        assert_eq!(into(0.5_f64).unwrap(), AuxValueBuf::Float(0.5));
        assert_eq!(into(0.25_f32).unwrap(), AuxValueBuf::Float(0.25));
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 1e300] {
            assert!(into(bad).is_err(), "{bad}");
        }
        assert!(into(f32::NAN).is_err());
        assert!(into(vec![1.0_f32, f32::INFINITY]).is_err());
        assert!(into(AuxValueBuf::Float(f32::NAN)).is_err());
    }

    #[test]
    fn hex_bytes_round_trip() {
        let v = into(HexBytes([0x00, 0xff, 0x1a])).unwrap();
        assert_eq!(v, AuxValueBuf::Hex(b"00FF1A".to_vec()));
        assert_eq!(
            HexBytes::<Vec<u8>>::from_aux_value_buf(&v),
            Some(HexBytes(vec![0x00, 0xff, 0x1a]))
        );
        assert_eq!(
            HexBytes::<Vec<u8>>::from_aux_value_buf(&AuxValueBuf::Hex(b"1".to_vec())),
            None
        );
        assert_eq!(<&str>::from_aux_value_buf(&v), None);
    }

    #[test]
    fn byte_readers_accept_only_uint8_arrays() {
        let z = AuxValueBuf::String(b"AC".to_vec());
        let h = AuxValueBuf::Hex(b"AC".to_vec());
        let bc = AuxValueBuf::Array(AuxArrayBuf::UInt8(vec![1, 2]));
        assert_eq!(Vec::<u8>::from_aux_value_buf(&z), None);
        assert_eq!(Vec::<u8>::from_aux_value_buf(&h), None);
        assert_eq!(Vec::<u8>::from_aux_value_buf(&bc), Some(vec![1, 2]));
        assert_eq!(<&[u8]>::from_aux_value_buf(&z), None);
        assert_eq!(<&[u8]>::from_aux_value_buf(&bc), Some(&[1u8, 2][..]));
        assert_eq!(<&str>::from_aux_value_buf(&z), Some("AC"));
        assert_eq!(<&str>::from_aux_value_buf(&h), None);
        assert_eq!(
            ZString::<&[u8]>::from_aux_value_buf(&z),
            Some(ZString(&b"AC"[..]))
        );
    }
}
