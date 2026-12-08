//! Typed access to INFO and FORMAT values of a [`Record`]: [`Record::info_as`] and
//! [`Record::format_as`], with the [`FormatMatrix`] of a FORMAT field across samples.

use std::io;

use crate::record::{Record, Sample};
use crate::value::parse_float;

/// Largest size in bytes of the [`FormatMatrix`] cells, padding included, per byte of the record
/// line: 8 `Option<i32>` or `Option<f32>` values, or 2 `Option<String>` values (plus the string
/// data, which is bounded by the line). With at least two bytes per sample, a field padded beyond
/// this comes from a crafted record.
const MAX_CELL_BYTES_PER_BYTE: usize = 64;

/// Size in bytes of the [`FormatMatrix`] cells always allowed, whatever the record length.
const MIN_CELL_BYTES_LIMIT: usize = 1 << 20;

fn invalid(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

mod sealed {
    pub trait Sealed {}
    impl Sealed for i32 {}
    impl Sealed for f32 {}
    impl Sealed for String {}
    impl Sealed for bool {}
    impl<T: Sealed> Sealed for Vec<Option<T>> {}
}

/// A scalar type a VCF INFO or FORMAT value can be read as: [`i32`], [`f32`] or [`String`].
pub trait FieldValue: sealed::Sealed + Sized {
    /// Parses one value; `.` is missing and gives `Ok(None)`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if `text` is not a value of this type.
    fn parse_value(text: &str) -> io::Result<Option<Self>>;
}

impl FieldValue for i32 {
    fn parse_value(text: &str) -> io::Result<Option<Self>> {
        if text == "." {
            return Ok(None);
        }
        text.parse()
            .map(Some)
            .map_err(|_| invalid(format!("invalid VCF integer: {text}")))
    }
}

impl FieldValue for f32 {
    fn parse_value(text: &str) -> io::Result<Option<Self>> {
        if text == "." {
            return Ok(None);
        }
        parse_float(text).map(Some)
    }
}

impl FieldValue for String {
    fn parse_value(text: &str) -> io::Result<Option<Self>> {
        Ok((text != ".").then(|| text.to_owned()))
    }
}

/// A type an INFO value can be read as with [`Record::info_as`]:
///
/// - [`i32`], [`f32`], [`String`]: a single value (`.` is `None`); a list is an error, except that
///   a [`String`] is the whole text;
/// - `Vec<Option<T>>` of those: every comma-separated value, `.` elements as `None`;
/// - [`bool`]: the presence of the key: `Some(true)` when it is present, as a flag or with a value,
///   and `None` (never `Some(false)`) when it is absent; [`Record::has_info`] returns the plain
///   `bool`.
pub trait InfoType: sealed::Sealed + Sized {
    /// Converts the INFO text of a key that is present: `None` for a flag (no `=`).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the text is not a value of this type.
    fn from_info(key: &str, text: Option<&str>) -> io::Result<Option<Self>>;
}

fn scalar_info<T: FieldValue>(key: &str, text: Option<&str>) -> io::Result<Option<T>> {
    let text = text.ok_or_else(|| invalid(format!("INFO {key} is a flag without a value")))?;
    if text.contains(',') {
        return Err(invalid(format!(
            "INFO {key} holds several values; read it as a Vec"
        )));
    }
    T::parse_value(text)
}

impl InfoType for i32 {
    fn from_info(key: &str, text: Option<&str>) -> io::Result<Option<Self>> {
        scalar_info(key, text)
    }
}

impl InfoType for f32 {
    fn from_info(key: &str, text: Option<&str>) -> io::Result<Option<Self>> {
        scalar_info(key, text)
    }
}

impl InfoType for String {
    fn from_info(key: &str, text: Option<&str>) -> io::Result<Option<Self>> {
        let text = text.ok_or_else(|| invalid(format!("INFO {key} is a flag without a value")))?;
        Self::parse_value(text)
    }
}

impl InfoType for bool {
    fn from_info(_key: &str, _text: Option<&str>) -> io::Result<Option<Self>> {
        Ok(Some(true))
    }
}

impl<T: FieldValue> InfoType for Vec<Option<T>> {
    fn from_info(key: &str, text: Option<&str>) -> io::Result<Option<Self>> {
        let text = text.ok_or_else(|| invalid(format!("INFO {key} is a flag without a value")))?;
        if text == "." {
            return Ok(None);
        }
        text.split(',')
            .map(T::parse_value)
            .collect::<io::Result<_>>()
            .map(Some)
    }
}

/// The values of one FORMAT field across the samples of a record: a row-major
/// `(n_samples, values_per_sample)` array, each row padded with `None` to the largest number of
/// values of a sample. A sample without the field, or with `.`, has a row of `None`.
///
/// Since padding can make the array much larger than the record, [`Record::format_as`] refuses
/// an array whose cells (`Option<T>`, padding included) take more than 64 bytes per byte of the
/// record line and more than 1 MiB.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
pub struct FormatMatrix<T> {
    n_samples: usize,
    values_per_sample: usize,
    values: Vec<Option<T>>,
}

impl<T> FormatMatrix<T> {
    /// Number of samples (rows).
    #[inline]
    #[must_use]
    pub const fn n_samples(&self) -> usize {
        self.n_samples
    }

    /// Number of values per sample (columns).
    #[inline]
    #[must_use]
    pub const fn values_per_sample(&self) -> usize {
        self.values_per_sample
    }

    /// Value `index` of sample `sample`, or `None` if it is missing or out of range.
    #[must_use]
    pub fn get(&self, sample: usize, index: usize) -> Option<&T> {
        if sample >= self.n_samples || index >= self.values_per_sample {
            return None;
        }
        self.values[sample * self.values_per_sample + index].as_ref()
    }

    /// The values of sample `sample`, or `None` if out of range.
    #[must_use]
    pub fn sample(&self, sample: usize) -> Option<&[Option<T>]> {
        if sample >= self.n_samples {
            return None;
        }
        let start = sample * self.values_per_sample;
        Some(&self.values[start..start + self.values_per_sample])
    }

    /// The row-major values.
    #[inline]
    #[must_use]
    pub fn as_slice(&self) -> &[Option<T>] {
        &self.values
    }

    /// Returns the row-major values.
    #[inline]
    #[must_use]
    pub fn into_vec(self) -> Vec<Option<T>> {
        self.values
    }
}

/// The text of the FORMAT field at `index` of `sample`, unless absent or `.`.
fn present_field(sample: Sample<'_>, index: Option<usize>) -> Option<&str> {
    index
        .and_then(|i| sample.get_at(i))
        .filter(|&text| text != ".")
}

impl Record {
    /// Reads INFO `key` as `T` (see [`InfoType`]): `Ok(None)` if the key is absent or its
    /// value is missing (`.`).
    ///
    /// ```
    /// use okazaki_vcf::Record;
    ///
    /// let record = Record::parse("chr1\t5\t.\tA\tC,G\t.\t.\tDP=14;AF=0.25,.;DB\tGT\t0/1")?;
    /// assert_eq!(record.info_as::<i32>("DP")?, Some(14));
    /// assert_eq!(
    ///     record.info_as::<Vec<Option<f32>>>("AF")?,
    ///     Some(vec![Some(0.25), None])
    /// );
    /// assert_eq!(record.info_as::<bool>("DB")?, Some(true));
    /// assert_eq!(record.info_as::<bool>("H2")?, None);
    /// assert_eq!(record.info_as::<i32>("MQ")?, None);
    /// assert!(record.info_as::<i32>("AF").is_err());
    /// # Ok::<(), std::io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the value is not of type `T`.
    pub fn info_as<T: InfoType>(&self, key: &str) -> io::Result<Option<T>> {
        match self.info().get(key) {
            Some(text) => T::from_info(key, text),
            None => Ok(None),
        }
    }

    /// Returns `true` if INFO has `key`, as a flag or with a value; the test of an INFO flag.
    ///
    /// ```
    /// use okazaki_vcf::Record;
    ///
    /// let record = Record::parse("chr1\t5\t.\tA\tC\t.\t.\tDP=14;DB")?;
    /// assert!(record.has_info("DB") && record.has_info("DP"));
    /// assert!(!record.has_info("H2"));
    /// # Ok::<(), std::io::Error>(())
    /// ```
    #[must_use]
    pub fn has_info(&self, key: &str) -> bool {
        self.info().get(key).is_some()
    }

    /// Reads FORMAT `key` of every sample as `T` into a [`FormatMatrix`].
    ///
    /// ```
    /// use okazaki_vcf::Record;
    ///
    /// let record = Record::parse("chr1\t5\t.\tA\tC\t.\t.\t.\tGT:AD\t0/1:3,4\t1/1:0\t./.")?;
    /// let ad = record.format_as::<i32>("AD")?;
    /// assert_eq!((ad.n_samples(), ad.values_per_sample()), (3, 2));
    /// assert_eq!(ad.sample(0), Some(&[Some(3), Some(4)][..]));
    /// assert_eq!(ad.sample(1), Some(&[Some(0), None][..]));
    /// assert_eq!(ad.get(2, 0), None);
    /// # Ok::<(), std::io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if a value is not of type `T`, or if the cells of
    /// the padded array (`Option<T>`) would take more than 64 bytes per byte of the record line
    /// and more than 1 MiB.
    pub fn format_as<T: FieldValue + Clone>(&self, key: &str) -> io::Result<FormatMatrix<T>> {
        let samples = self.samples();
        let index = samples.field_index(key);
        let field = |sample| present_field(sample, index);
        let n_samples = samples.len();
        let width = samples
            .iter()
            .filter_map(field)
            .map(|text| memchr::memchr_iter(b',', text.as_bytes()).count() + 1)
            .max()
            .unwrap_or(0);
        let limit = self
            .as_str()
            .len()
            .saturating_mul(MAX_CELL_BYTES_PER_BYTE)
            .max(MIN_CELL_BYTES_LIMIT);
        let cells = n_samples
            .checked_mul(width)
            .filter(|&cells| {
                cells
                    .checked_mul(size_of::<Option<T>>())
                    .is_some_and(|bytes| bytes <= limit)
            })
            .ok_or_else(|| {
                invalid(format!(
                    "FORMAT {key} would pad to {n_samples} samples x {width} values, more than \
                     {MAX_CELL_BYTES_PER_BYTE} bytes per byte of the record"
                ))
            })?;
        let mut values = Vec::with_capacity(cells);
        for sample in samples.iter() {
            let start = values.len();
            if let Some(text) = field(sample) {
                for part in text.split(',') {
                    values.push(T::parse_value(part)?);
                }
            }
            values.resize(start + width, None);
        }
        Ok(FormatMatrix {
            n_samples,
            values_per_sample: width,
            values,
        })
    }
}
