//! Typed INFO and FORMAT values.
//!
//! [`Value::parse`] converts the text of one INFO value or one sample field into a [`Value`]
//! using the `Number` and `Type` of its header definition. A `Type=Flag` definition, or one with
//! `Number=1`, yields a scalar; any other `Number` yields an [`Array`]. A missing value (`.`) is
//! `None`, both for a whole field and for single array elements.

use std::{fmt, io};

use crate::header::{Number, Type};

/// A typed INFO or FORMAT value.
#[derive(Debug, Clone, PartialEq)]
pub enum Value {
    /// A 32-bit integer.
    Integer(i32),
    /// A 32-bit float.
    Float(f32),
    /// A present INFO flag.
    Flag,
    /// A single character.
    Character(char),
    /// A string.
    String(String),
    /// A list of values.
    Array(Array),
}

/// A list of typed values; `None` elements are missing (`.`).
#[derive(Debug, Clone, PartialEq)]
pub enum Array {
    /// Integers.
    Integer(Vec<Option<i32>>),
    /// Floats.
    Float(Vec<Option<f32>>),
    /// Characters.
    Character(Vec<Option<char>>),
    /// Strings.
    String(Vec<Option<String>>),
}

fn invalid(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

fn parse_int(s: &str) -> io::Result<i32> {
    s.parse()
        .map_err(|_| invalid(format!("invalid VCF Integer value: {s}")))
}

/// Parses a VCF Float; `NaN`, `Inf` and `Infinity` are accepted in any letter case.
pub(crate) fn parse_float(s: &str) -> io::Result<f32> {
    s.parse()
        .map_err(|_| invalid(format!("invalid VCF Float value: {s}")))
}

fn parse_char(s: &str) -> io::Result<char> {
    let mut chars = s.chars();
    match (chars.next(), chars.next()) {
        (Some(c), None) => Ok(c),
        _ => Err(invalid(format!("invalid VCF Character value: {s}"))),
    }
}

fn opt<T>(s: &str, f: impl Fn(&str) -> io::Result<T>) -> io::Result<Option<T>> {
    if s == "." { Ok(None) } else { f(s).map(Some) }
}

impl Value {
    /// Parses the text of one INFO value or sample field.
    ///
    /// `text` is `None` for a key without `=` (an INFO flag). Returns `Ok(None)` for a missing
    /// value (`.`), and `Value::Flag` for a flag.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if a number does not parse, a Character value has
    /// more than one character, or a non-flag field has no value. A value given to a flag (as
    /// in `DB=1`) is ignored, as htslib accepts it.
    pub fn parse(text: Option<&str>, number: Number, ty: Type) -> io::Result<Option<Self>> {
        if ty == Type::Flag {
            return Ok(Some(Self::Flag));
        }
        let Some(text) = text else {
            return Err(invalid(format!("VCF {ty} field without a value")));
        };
        if text == "." {
            return Ok(None);
        }
        if number == Number::Count(1) {
            return Ok(Some(match ty {
                Type::Integer => Self::Integer(parse_int(text)?),
                Type::Float => Self::Float(parse_float(text)?),
                Type::Character => Self::Character(parse_char(text)?),
                Type::String | Type::Flag => Self::String(text.to_owned()),
            }));
        }
        let parts = text.split(',');
        let array = match ty {
            Type::Integer => Array::Integer(
                parts
                    .map(|p| opt(p, parse_int))
                    .collect::<io::Result<_>>()?,
            ),
            Type::Float => Array::Float(
                parts
                    .map(|p| opt(p, parse_float))
                    .collect::<io::Result<_>>()?,
            ),
            Type::Character => Array::Character(
                parts
                    .map(|p| opt(p, parse_char))
                    .collect::<io::Result<_>>()?,
            ),
            Type::String | Type::Flag => {
                Array::String(parts.map(|p| (p != ".").then(|| p.to_owned())).collect())
            },
        };
        Ok(Some(Self::Array(array)))
    }
}

/// Formats a float as VCF text: the shortest decimal that reads back as the same `f32`, with
/// `NaN`, `Inf` and `-Inf` for non-finite values.
pub(crate) fn write_float(out: &mut String, x: f32) {
    use fmt::Write as _;
    if x.is_nan() {
        out.push_str("NaN");
    } else if x.is_infinite() {
        out.push_str(if x > 0.0 { "Inf" } else { "-Inf" });
    } else {
        let _ = write!(out, "{x}");
    }
}

fn fmt_float(f: &mut fmt::Formatter<'_>, x: f32) -> fmt::Result {
    if x.is_nan() {
        f.write_str("NaN")
    } else if x.is_infinite() {
        f.write_str(if x > 0.0 { "Inf" } else { "-Inf" })
    } else {
        write!(f, "{x}")
    }
}

fn write_list<T>(
    f: &mut fmt::Formatter<'_>,
    items: &[Option<T>],
    w: impl Fn(&mut fmt::Formatter<'_>, &T) -> fmt::Result,
) -> fmt::Result {
    if items.is_empty() {
        return f.write_str(".");
    }
    for (i, item) in items.iter().enumerate() {
        if i > 0 {
            f.write_str(",")?;
        }
        match item {
            Some(v) => w(f, v)?,
            None => f.write_str(".")?,
        }
    }
    Ok(())
}

/// Writes the value as VCF text. A flag writes nothing (the key alone marks it).
impl fmt::Display for Value {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Integer(n) => write!(f, "{n}"),
            Self::Float(x) => fmt_float(f, *x),
            Self::Flag => Ok(()),
            Self::Character(c) => write!(f, "{c}"),
            Self::String(s) => f.write_str(s),
            Self::Array(Array::Integer(v)) => write_list(f, v, |f, n| write!(f, "{n}")),
            Self::Array(Array::Float(v)) => write_list(f, v, |f, x| fmt_float(f, *x)),
            Self::Array(Array::Character(v)) => write_list(f, v, |f, c| write!(f, "{c}")),
            Self::Array(Array::String(v)) => write_list(f, v, |f, s| f.write_str(s)),
        }
    }
}
