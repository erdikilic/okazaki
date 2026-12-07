//! VCF data lines with lazy field access, and a builder for new records.
//!
//! A [`Record`] owns one data line and the offsets of its first nine tab separators. Field
//! accessors return slices of the line; numbers and typed INFO/FORMAT values are parsed only
//! when requested.

use std::{fmt, io};

use memchr::memchr_iter;

use crate::genotype::Genotype;
use crate::header::{Header, Number, Type};
use crate::value::{Value, parse_float, write_float};

fn invalid(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

/// Columns before the sample columns: CHROM through FORMAT.
const MAX_FIXED: usize = 9;

/// A VCF data line, stored as text; columns are located when the line is read and parsed
/// when accessed.
#[derive(Clone, Default, PartialEq, Eq)]
pub struct Record {
    line: String,
    /// End offsets of the first up to nine columns (CHROM .. FORMAT).
    ends: Vec<usize>,
}

impl fmt::Debug for Record {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_tuple("Record").field(&self.line).finish()
    }
}

impl Record {
    /// Parses one data line (without its line terminator).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the line has fewer than eight tab-separated
    /// columns.
    pub fn parse(line: &str) -> io::Result<Self> {
        let mut record = Self::default();
        record.line.push_str(line);
        record.index()?;
        Ok(record)
    }

    /// Clears the record and returns its line buffer, for readers that fill it in place.
    /// [`Self::index`] must be called afterwards; until then the record has no columns.
    pub(crate) fn buf_mut(&mut self) -> &mut String {
        self.ends.clear();
        self.line.clear();
        &mut self.line
    }

    /// Locates the column boundaries of the current line.
    pub(crate) fn index(&mut self) -> io::Result<()> {
        self.ends.clear();
        for tab in memchr_iter(b'\t', self.line.as_bytes()).take(MAX_FIXED) {
            self.ends.push(tab);
        }
        if self.ends.len() < MAX_FIXED {
            self.ends.push(self.line.len());
        }
        if self.ends.len() < 8 {
            let line = std::mem::take(&mut self.line);
            self.ends.clear();
            return Err(invalid(format!(
                "VCF record has fewer than 8 columns: {line}"
            )));
        }
        Ok(())
    }

    /// The whole line, without a line terminator.
    pub fn as_str(&self) -> &str {
        &self.line
    }

    /// Returns column `i`, or `""` when the record has no such column, as for a default record
    /// or after a failed read.
    fn column(&self, i: usize) -> &str {
        let Some(&end) = self.ends.get(i) else {
            return "";
        };
        let start = if i == 0 { 0 } else { self.ends[i - 1] + 1 };
        &self.line[start..end]
    }

    /// Chromosome (CHROM).
    pub fn chromosome(&self) -> &str {
        self.column(0)
    }

    /// 1-based position (POS); `0` denotes a telomere.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if POS is not a non-negative integer.
    pub fn position(&self) -> io::Result<u64> {
        let pos = self.column(1);
        pos.parse()
            .map_err(|_| invalid(format!("invalid VCF POS: {pos}")))
    }

    /// Identifiers (ID), empty for `.`.
    pub fn ids(&self) -> impl Iterator<Item = &str> {
        list(self.column(2), ';')
    }

    /// Reference bases (REF).
    pub fn reference_bases(&self) -> &str {
        self.column(3)
    }

    /// Alternate alleles (ALT), empty for `.`.
    pub fn alternate_bases(&self) -> impl Iterator<Item = &str> {
        list(self.column(4), ',')
    }

    /// Quality score (QUAL), `None` for `.`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if QUAL is not a number.
    pub fn quality_score(&self) -> io::Result<Option<f32>> {
        match self.column(5) {
            "." => Ok(None),
            q => parse_float(q).map(Some),
        }
    }

    /// Filters (FILTER): `None` for `.` (filters not applied), otherwise the filter names,
    /// `["PASS"]` for a passing record.
    pub fn filters(&self) -> Option<impl Iterator<Item = &str>> {
        match self.column(6) {
            "." => None,
            f => Some(f.split(';')),
        }
    }

    /// INFO column.
    pub fn info(&self) -> Info<'_> {
        Info(self.column(7))
    }

    /// Parses the INFO field `key` using its header definition.
    ///
    /// Returns `Ok(None)` if the key is absent or its value is missing (`.`). A key without a
    /// header definition is read as a flag when it has no value and as a string otherwise.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`Value::parse`].
    pub fn info_value(&self, header: &Header, key: &str) -> io::Result<Option<Value>> {
        let Some(text) = self.info().get(key) else {
            return Ok(None);
        };
        let (number, ty) = match header.info(key) {
            Some(def) => (def.number, def.ty),
            None if text.is_none() => (Number::Count(0), Type::Flag),
            None => (Number::Count(1), Type::String),
        };
        Value::parse(text, number, ty)
    }

    /// FORMAT keys, empty when the line has no FORMAT column.
    pub fn format(&self) -> impl Iterator<Item = &str> {
        self.format_str().into_iter().flat_map(|f| list(f, ':'))
    }

    fn format_str(&self) -> Option<&str> {
        (self.ends.len() == MAX_FIXED).then(|| self.column(8))
    }

    /// Sample columns.
    pub fn samples(&self) -> Samples<'_> {
        let has_samples = self.ends.len() == MAX_FIXED && self.ends[8] < self.line.len();
        let rest = if has_samples {
            &self.line[self.ends[8] + 1..]
        } else {
            ""
        };
        Samples {
            format: self.format_str().unwrap_or_default(),
            rest,
            has_samples,
        }
    }
}

impl fmt::Display for Record {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.line)
    }
}

/// Splits `s` at `sep`, yielding nothing for the missing value `.`.
fn list(s: &str, sep: char) -> impl Iterator<Item = &str> {
    (s != ".").then(|| s.split(sep)).into_iter().flatten()
}

/// The INFO column of a [`Record`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Info<'a>(&'a str);

impl<'a> Info<'a> {
    /// The raw INFO text.
    pub fn as_str(&self) -> &'a str {
        self.0
    }

    /// Fields as `(key, value)`, the value `None` for a flag (a key without `=`).
    pub fn iter(&self) -> impl Iterator<Item = (&'a str, Option<&'a str>)> + 'a {
        list(self.0, ';').map(|field| match field.split_once('=') {
            Some((k, v)) => (k, Some(v)),
            None => (field, None),
        })
    }

    /// Returns the value text of `key`: `None` if the key is absent, `Some(None)` for a flag.
    pub fn get(&self, key: &str) -> Option<Option<&'a str>> {
        self.iter().find(|(k, _)| *k == key).map(|(_, v)| v)
    }
}

/// The sample columns of a [`Record`].
#[derive(Debug, Clone, Copy)]
pub struct Samples<'a> {
    format: &'a str,
    rest: &'a str,
    has_samples: bool,
}

impl<'a> Samples<'a> {
    /// Number of sample columns.
    pub fn len(&self) -> usize {
        if !self.has_samples {
            0
        } else {
            memchr_iter(b'\t', self.rest.as_bytes()).count() + 1
        }
    }

    /// Returns `true` if the record has no sample columns.
    pub fn is_empty(&self) -> bool {
        !self.has_samples
    }

    /// Iterates over the samples in column order.
    pub fn iter(&self) -> impl Iterator<Item = Sample<'a>> + 'a {
        let format = self.format;
        self.has_samples
            .then(|| self.rest.split('\t'))
            .into_iter()
            .flatten()
            .map(move |raw| Sample { format, raw })
    }

    /// Returns the sample at 0-based column index `i`.
    pub fn get(&self, i: usize) -> Option<Sample<'a>> {
        self.iter().nth(i)
    }
}

/// One sample column of a [`Record`].
#[derive(Debug, Clone, Copy)]
pub struct Sample<'a> {
    format: &'a str,
    raw: &'a str,
}

impl<'a> Sample<'a> {
    /// The raw sample text.
    pub fn as_str(&self) -> &'a str {
        self.raw
    }

    /// Field texts in FORMAT order; trailing fields may be omitted.
    pub fn values(&self) -> impl Iterator<Item = &'a str> + 'a {
        self.raw.split(':')
    }

    /// Returns the text of field `key`, or `None` if FORMAT lacks the key or the sample omits
    /// the trailing field.
    pub fn get(&self, key: &str) -> Option<&'a str> {
        let i = self.format.split(':').position(|k| k == key)?;
        self.raw.split(':').nth(i)
    }

    /// Parses the genotype field (`GT`).
    ///
    /// Returns `Ok(None)` if FORMAT lacks `GT` or the sample omits it. A missing call is a
    /// genotype of missing alleles, such as `./.`.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`Genotype::parse`].
    pub fn genotype(&self) -> io::Result<Option<Genotype>> {
        self.get("GT").map(Genotype::parse).transpose()
    }

    /// Parses field `key` using its header definition.
    ///
    /// Returns `Ok(None)` if the field is absent, omitted or missing (`.`). A key without a
    /// header definition is read as a string.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`Value::parse`].
    pub fn value(&self, header: &Header, key: &str) -> io::Result<Option<Value>> {
        let Some(text) = self.get(key) else {
            return Ok(None);
        };
        let (number, ty) = header
            .format(key)
            .map_or((Number::Count(1), Type::String), |d| (d.number, d.ty));
        Value::parse(Some(text), number, ty)
    }
}

/// Builds a [`Record`] from field values.
///
/// Unset fields are written as missing (`.`); CHROM defaults to `.` and POS to `0`.
///
/// ```
/// use okazaki_vcf::{RecordBuilder, Value};
///
/// let record = RecordBuilder::new()
///     .set_chromosome("chr1")
///     .set_position(100)
///     .set_reference_bases("A")
///     .set_alternate_bases(["G"])
///     .set_quality_score(Some(30.5))
///     .set_filters(["PASS"])
///     .push_info("DP", Some(Value::Integer(14)))
///     .push_info("DB", Some(Value::Flag))
///     .set_format(["GT", "GQ"])
///     .push_sample([Some(Value::String("0|1".into())), Some(Value::Integer(48))])
///     .build()?;
/// assert_eq!(
///     record.as_str(),
///     "chr1\t100\t.\tA\tG\t30.5\tPASS\tDP=14;DB\tGT:GQ\t0|1:48"
/// );
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug, Clone, Default)]
pub struct RecordBuilder {
    chromosome: String,
    position: u64,
    ids: Vec<String>,
    reference_bases: String,
    alternate_bases: Vec<String>,
    quality_score: Option<f32>,
    filters: Option<Vec<String>>,
    info: Vec<(String, Option<Value>)>,
    format: Vec<String>,
    samples: Vec<Vec<Option<Value>>>,
}

impl RecordBuilder {
    /// Creates a builder with every field unset.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Creates a builder holding the fields of `record`, to build a modified copy.
    ///
    /// INFO and sample values are kept as their text ([`Value::String`], or [`Value::Flag`]
    /// for a flag; a missing value `.` is `None`), so building writes them unchanged. POS and
    /// QUAL are written in canonical form, so `0100` becomes `100` and `29.50` becomes `29.5`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if POS is not a non-negative integer or QUAL is
    /// not a number.
    pub fn from_record(record: &Record) -> io::Result<Self> {
        let value = |text: &str| (text != ".").then(|| Value::String(text.to_owned()));
        Ok(Self {
            chromosome: record.chromosome().to_owned(),
            position: record.position()?,
            ids: record.ids().map(str::to_owned).collect(),
            reference_bases: record.reference_bases().to_owned(),
            alternate_bases: record.alternate_bases().map(str::to_owned).collect(),
            quality_score: record.quality_score()?,
            filters: record
                .filters()
                .map(|filters| filters.map(str::to_owned).collect()),
            info: record
                .info()
                .iter()
                .map(|(key, text)| {
                    let v = match text {
                        None => Some(Value::Flag),
                        Some(text) => value(text),
                    };
                    (key.to_owned(), v)
                })
                .collect(),
            format: record.format().map(str::to_owned).collect(),
            samples: record
                .samples()
                .iter()
                .map(|sample| sample.values().map(value).collect())
                .collect(),
        })
    }

    /// Sets CHROM.
    #[must_use]
    pub fn set_chromosome(mut self, name: impl Into<String>) -> Self {
        self.chromosome = name.into();
        self
    }

    /// Sets the 1-based POS.
    #[must_use]
    pub fn set_position(mut self, pos: u64) -> Self {
        self.position = pos;
        self
    }

    /// Sets the identifiers (ID).
    #[must_use]
    pub fn set_ids<S: Into<String>>(mut self, ids: impl IntoIterator<Item = S>) -> Self {
        self.ids = ids.into_iter().map(Into::into).collect();
        self
    }

    /// Sets REF.
    #[must_use]
    pub fn set_reference_bases(mut self, bases: impl Into<String>) -> Self {
        self.reference_bases = bases.into();
        self
    }

    /// Sets the alternate alleles (ALT).
    #[must_use]
    pub fn set_alternate_bases<S: Into<String>>(
        mut self,
        alts: impl IntoIterator<Item = S>,
    ) -> Self {
        self.alternate_bases = alts.into_iter().map(Into::into).collect();
        self
    }

    /// Sets QUAL.
    #[must_use]
    pub fn set_quality_score(mut self, qual: Option<f32>) -> Self {
        self.quality_score = qual;
        self
    }

    /// Sets the applied filters (FILTER); `["PASS"]` for a passing record.
    #[must_use]
    pub fn set_filters<S: Into<String>>(mut self, filters: impl IntoIterator<Item = S>) -> Self {
        self.filters = Some(filters.into_iter().map(Into::into).collect());
        self
    }

    /// Appends an INFO field; `Some(Value::Flag)` writes the key alone, `None` writes `key=.`.
    #[must_use]
    pub fn push_info(mut self, key: impl Into<String>, value: Option<Value>) -> Self {
        self.info.push((key.into(), value));
        self
    }

    /// Sets INFO field `key`: the first field with `key` is replaced in place, or the field is
    /// appended if absent. Values are written as for [`push_info`](Self::push_info).
    #[must_use]
    pub fn set_info(mut self, key: impl Into<String>, value: Option<Value>) -> Self {
        let key = key.into();
        match self.info.iter_mut().find(|(k, _)| *k == key) {
            Some((_, slot)) => *slot = value,
            None => self.info.push((key, value)),
        }
        self
    }

    /// Removes every INFO field with `key`.
    #[must_use]
    pub fn remove_info(mut self, key: &str) -> Self {
        self.info.retain(|(k, _)| k != key);
        self
    }

    /// Sets the FORMAT keys.
    #[must_use]
    pub fn set_format<S: Into<String>>(mut self, keys: impl IntoIterator<Item = S>) -> Self {
        self.format = keys.into_iter().map(Into::into).collect();
        self
    }

    /// Appends a sample column with values in FORMAT order; `None` is written as `.`.
    #[must_use]
    pub fn push_sample(mut self, values: impl IntoIterator<Item = Option<Value>>) -> Self {
        self.samples.push(values.into_iter().collect());
        self
    }

    /// Keeps the sample columns at the 0-based `indices`, in that order, such as the indices
    /// returned by [`Header::subset_samples`].
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if an index is not a sample column of the
    /// builder.
    pub fn select_samples(mut self, indices: &[usize]) -> io::Result<Self> {
        let samples = std::mem::take(&mut self.samples);
        let mut out = Vec::with_capacity(indices.len());
        for &i in indices {
            let sample = samples.get(i).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("sample index {i} is out of range"),
                )
            })?;
            out.push(sample.clone());
        }
        self.samples = out;
        if self.samples.is_empty() {
            self.format.clear();
        }
        Ok(self)
    }

    /// Formats the record.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if a text field contains a tab or line break, a
    /// sample has more values than FORMAT has keys, or samples are given without FORMAT keys.
    pub fn build(&self) -> io::Result<Record> {
        use fmt::Write as _;
        let bad = |what: &str| io::Error::new(io::ErrorKind::InvalidInput, what.to_owned());
        let mut line = String::new();
        let push_list = |line: &mut String, items: &[String], sep: char| {
            if items.is_empty() {
                line.push('.');
            }
            for (i, item) in items.iter().enumerate() {
                if i > 0 {
                    line.push(sep);
                }
                line.push_str(item);
            }
        };
        line.push_str(if self.chromosome.is_empty() {
            "."
        } else {
            &self.chromosome
        });
        let _ = write!(line, "\t{}\t", self.position);
        push_list(&mut line, &self.ids, ';');
        line.push('\t');
        line.push_str(if self.reference_bases.is_empty() {
            "."
        } else {
            &self.reference_bases
        });
        line.push('\t');
        push_list(&mut line, &self.alternate_bases, ',');
        line.push('\t');
        match self.quality_score {
            Some(q) => write_float(&mut line, q),
            None => line.push('.'),
        }
        line.push('\t');
        match &self.filters {
            Some(f) => push_list(&mut line, f, ';'),
            None => line.push('.'),
        }
        line.push('\t');
        if self.info.is_empty() {
            line.push('.');
        }
        for (i, (key, value)) in self.info.iter().enumerate() {
            if i > 0 {
                line.push(';');
            }
            line.push_str(key);
            match value {
                Some(Value::Flag) => {},
                Some(v) => {
                    let _ = write!(line, "={v}");
                },
                None => line.push_str("=."),
            }
        }
        if !self.format.is_empty() || !self.samples.is_empty() {
            if self.format.is_empty() {
                return Err(bad("VCF samples without FORMAT keys"));
            }
            if self.samples.is_empty() {
                return Err(bad("VCF FORMAT keys without samples"));
            }
            line.push('\t');
            push_list(&mut line, &self.format, ':');
            for sample in &self.samples {
                if sample.len() > self.format.len() {
                    return Err(bad("VCF sample has more values than FORMAT keys"));
                }
                line.push('\t');
                if sample.is_empty() {
                    line.push('.');
                }
                for (i, value) in sample.iter().enumerate() {
                    if i > 0 {
                        line.push(':');
                    }
                    match value {
                        Some(v) => {
                            let _ = write!(line, "{v}");
                        },
                        None => line.push('.'),
                    }
                }
            }
        }
        if line.contains(['\n', '\r', '\0'])
            || line.matches('\t').count()
                != 7 + usize::from(!self.format.is_empty()) + self.samples.len()
        {
            return Err(bad("VCF field contains a tab, line break or NUL byte"));
        }
        Record::parse(&line)
    }
}
