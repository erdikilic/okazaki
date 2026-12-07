//! SAM text formatting of aux fields (`TAG:TYPE:VALUE`).

use std::io::Write;

use super::{ArraySubtype, AuxArrayBuf, AuxValue, AuxValueBuf, Tag};

pub(crate) const DIGIT_PAIRS: [[u8; 2]; 100] = {
    let mut t = [[0u8; 2]; 100];
    let mut i = 0;
    while i < 100 {
        t[i] = [b'0' + (i / 10) as u8, b'0' + (i % 10) as u8];
        i += 1;
    }
    t
};

const COMMA_U8: [([u8; 4], usize); 256] = {
    let mut t = [([0u8; 4], 0usize); 256];
    let mut i = 0;
    while i < 256 {
        let n = i as u8;
        let mut b = [b',', 0, 0, 0];
        let len = if n >= 100 {
            b[1] = b'0' + n / 100;
            b[2] = b'0' + (n / 10) % 10;
            b[3] = b'0' + n % 10;
            4
        } else if n >= 10 {
            b[1] = b'0' + n / 10;
            b[2] = b'0' + n % 10;
            3
        } else {
            b[1] = b'0' + n;
            2
        };
        t[i] = (b, len);
        i += 1;
    }
    t
};

const COMMA_I8: [([u8; 5], usize); 256] = {
    let mut t = [([0u8; 5], 0usize); 256];
    let mut i = 0;
    while i < 256 {
        let x = i as u8 as i8;
        let m = x.unsigned_abs();
        let mut b = [b',', 0, 0, 0, 0];
        let mut len = 1;
        if x < 0 {
            b[len] = b'-';
            len += 1;
        }
        if m >= 100 {
            b[len] = b'0' + m / 100;
            b[len + 1] = b'0' + (m / 10) % 10;
            b[len + 2] = b'0' + m % 10;
            len += 3;
        } else if m >= 10 {
            b[len] = b'0' + m / 10;
            b[len + 1] = b'0' + m % 10;
            len += 2;
        } else {
            b[len] = b'0' + m;
            len += 1;
        }
        t[i] = (b, len);
        i += 1;
    }
    t
};

#[inline]
fn push_u64(out: &mut Vec<u8>, mut n: u64) {
    if n < 10 {
        out.push(b'0' + n as u8);
        return;
    }
    if n < 100 {
        out.extend_from_slice(&DIGIT_PAIRS[n as usize]);
        return;
    }
    let mut buf = [0u8; 20];
    let mut i = buf.len();
    while n >= 100 {
        let rem = (n % 100) as usize;
        n /= 100;
        i -= 2;
        let pair = DIGIT_PAIRS[rem];
        buf[i] = pair[0];
        buf[i + 1] = pair[1];
    }
    if n >= 10 {
        let pair = DIGIT_PAIRS[n as usize];
        i -= 2;
        buf[i] = pair[0];
        buf[i + 1] = pair[1];
    } else {
        i -= 1;
        buf[i] = b'0' + n as u8;
    }
    out.extend_from_slice(&buf[i..]);
}

#[inline]
fn push_i64(out: &mut Vec<u8>, n: i64) {
    if n < 0 {
        out.push(b'-');
    }
    push_u64(out, n.unsigned_abs());
}

/// Appends a float in Rust's shortest round-trip form, or `nan`, `inf` or `-inf`.
fn push_f32(out: &mut Vec<u8>, x: f32) {
    if x.is_nan() {
        out.extend_from_slice(b"nan");
    } else {
        // `Display` writes infinities as `inf` and `-inf`.
        let _ = write!(out, "{x}");
    }
}

/// Appends one [`AuxValue`] as SAM text `TAG:TYPE:VALUE` to `out`, without a leading TAB.
///
/// All integer widths are written with type `i`; floats use Rust's shortest round-trip
/// formatting, except that NaN and infinities are written as `nan`, `inf` and `-inf`, as
/// htslib writes them. The SAMv1 grammar has no spelling for non-finite values.
pub fn format_aux_text(out: &mut Vec<u8>, tag: Tag, value: AuxValue<'_>) {
    out.extend_from_slice(tag.as_bytes());
    out.push(b':');
    match value {
        AuxValue::Character(c) => {
            out.extend_from_slice(b"A:");
            out.push(c);
        },
        AuxValue::Int8(n) => {
            out.extend_from_slice(b"i:");
            push_i64(out, i64::from(n));
        },
        AuxValue::UInt8(n) => {
            out.extend_from_slice(b"i:");
            push_u64(out, u64::from(n));
        },
        AuxValue::Int16(n) => {
            out.extend_from_slice(b"i:");
            push_i64(out, i64::from(n));
        },
        AuxValue::UInt16(n) => {
            out.extend_from_slice(b"i:");
            push_u64(out, u64::from(n));
        },
        AuxValue::Int32(n) => {
            out.extend_from_slice(b"i:");
            push_i64(out, i64::from(n));
        },
        AuxValue::UInt32(n) => {
            out.extend_from_slice(b"i:");
            push_u64(out, u64::from(n));
        },
        AuxValue::Float(x) => {
            out.extend_from_slice(b"f:");
            push_f32(out, x);
        },
        AuxValue::String(s) => {
            out.extend_from_slice(b"Z:");
            out.extend_from_slice(s);
        },
        AuxValue::Hex(h) => {
            out.extend_from_slice(b"H:");
            out.extend_from_slice(h);
        },
        AuxValue::Array(arr) => {
            out.extend_from_slice(b"B:");
            out.push(arr.subtype().as_byte());
            match arr.subtype() {
                ArraySubtype::UInt8 => {
                    let s = arr.raw_bytes();
                    out.reserve(s.len() * 4);
                    for &x in s {
                        let (bytes, len) = COMMA_U8[usize::from(x)];
                        out.extend_from_slice(&bytes[..len]);
                    }
                },
                ArraySubtype::Int8 => {
                    let s = arr.raw_bytes();
                    out.reserve(s.len() * 5);
                    for &x in s {
                        let (bytes, len) = COMMA_I8[usize::from(x)];
                        out.extend_from_slice(&bytes[..len]);
                    }
                },
                ArraySubtype::Int16 => {
                    out.reserve(arr.len() * 3);
                    for x in arr.iter_i16().unwrap() {
                        out.push(b',');
                        push_i64(out, i64::from(x));
                    }
                },
                ArraySubtype::UInt16 => {
                    out.reserve(arr.len() * 3);
                    for x in arr.iter_u16().unwrap() {
                        out.push(b',');
                        push_u64(out, u64::from(x));
                    }
                },
                ArraySubtype::Int32 => {
                    out.reserve(arr.len() * 3);
                    for x in arr.iter_i32().unwrap() {
                        out.push(b',');
                        push_i64(out, i64::from(x));
                    }
                },
                ArraySubtype::UInt32 => {
                    out.reserve(arr.len() * 3);
                    for x in arr.iter_u32().unwrap() {
                        out.push(b',');
                        push_u64(out, u64::from(x));
                    }
                },
                ArraySubtype::Float => {
                    out.reserve(arr.len() * 4);
                    for x in arr.iter_f32().unwrap() {
                        out.push(b',');
                        push_f32(out, x);
                    }
                },
            }
        },
    }
}

/// Appends an owned [`AuxValueBuf`] as SAM text `TAG:TYPE:VALUE` to `out`, without a leading
/// TAB.
///
/// Uses the same formatting as [`format_aux_text`].
pub fn format_aux_buf_text(out: &mut Vec<u8>, tag: Tag, value: &AuxValueBuf) {
    out.extend_from_slice(tag.as_bytes());
    out.push(b':');
    match value {
        AuxValueBuf::Character(c) => {
            out.extend_from_slice(b"A:");
            out.push(*c);
        },
        AuxValueBuf::Int8(n) => {
            out.extend_from_slice(b"i:");
            push_i64(out, i64::from(*n));
        },
        AuxValueBuf::UInt8(n) => {
            out.extend_from_slice(b"i:");
            push_u64(out, u64::from(*n));
        },
        AuxValueBuf::Int16(n) => {
            out.extend_from_slice(b"i:");
            push_i64(out, i64::from(*n));
        },
        AuxValueBuf::UInt16(n) => {
            out.extend_from_slice(b"i:");
            push_u64(out, u64::from(*n));
        },
        AuxValueBuf::Int32(n) => {
            out.extend_from_slice(b"i:");
            push_i64(out, i64::from(*n));
        },
        AuxValueBuf::UInt32(n) => {
            out.extend_from_slice(b"i:");
            push_u64(out, u64::from(*n));
        },
        AuxValueBuf::Float(x) => {
            out.extend_from_slice(b"f:");
            push_f32(out, *x);
        },
        AuxValueBuf::String(s) => {
            out.extend_from_slice(b"Z:");
            out.extend_from_slice(s);
        },
        AuxValueBuf::Hex(s) => {
            out.extend_from_slice(b"H:");
            out.extend_from_slice(s);
        },
        AuxValueBuf::Array(arr) => {
            out.extend_from_slice(b"B:");
            match arr {
                AuxArrayBuf::Int8(v) => {
                    out.push(b'c');
                    out.reserve(v.len() * 5);
                    for &x in v {
                        let (bytes, len) = COMMA_I8[usize::from(x as u8)];
                        out.extend_from_slice(&bytes[..len]);
                    }
                },
                AuxArrayBuf::UInt8(v) => {
                    out.push(b'C');
                    out.reserve(v.len() * 4);
                    for &x in v {
                        let (bytes, len) = COMMA_U8[usize::from(x)];
                        out.extend_from_slice(&bytes[..len]);
                    }
                },
                AuxArrayBuf::Int16(v) => {
                    out.push(b's');
                    out.reserve(v.len() * 3);
                    for &x in v {
                        out.push(b',');
                        push_i64(out, i64::from(x));
                    }
                },
                AuxArrayBuf::UInt16(v) => {
                    out.push(b'S');
                    out.reserve(v.len() * 3);
                    for &x in v {
                        out.push(b',');
                        push_u64(out, u64::from(x));
                    }
                },
                AuxArrayBuf::Int32(v) => {
                    out.push(b'i');
                    out.reserve(v.len() * 3);
                    for &x in v {
                        out.push(b',');
                        push_i64(out, i64::from(x));
                    }
                },
                AuxArrayBuf::UInt32(v) => {
                    out.push(b'I');
                    out.reserve(v.len() * 3);
                    for &x in v {
                        out.push(b',');
                        push_u64(out, u64::from(x));
                    }
                },
                AuxArrayBuf::Float(v) => {
                    out.push(b'f');
                    for &x in v {
                        out.push(b',');
                        push_f32(out, x);
                    }
                },
            }
        },
    }
}
