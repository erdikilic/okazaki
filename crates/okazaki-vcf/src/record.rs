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
#[derive(Clone, Default, Eq)]
pub struct Record {
    line: String,
    /// End offsets of the first up to nine columns (CHROM .. FORMAT).
    ends: [usize; MAX_FIXED],
    /// Number of populated entries in `ends` (0, 8, or 9).
    col_count: u8,
}

impl PartialEq for Record {
    fn eq(&self, other: &Self) -> bool {
        self.line == other.line
    }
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

    /// Constructs a record from a pre-indexed line and fixed column end offsets.
    pub(crate) fn from_parts(line: String, ends: [usize; MAX_FIXED], col_count: u8) -> Self {
        Self {
            line,
            ends,
            col_count,
        }
    }

    /// Clears the record and returns its line buffer, for readers that fill it in place.
    /// [`Self::index`] must be called afterwards; until then the record has no columns.
    pub(crate) fn buf_mut(&mut self) -> &mut String {
        self.col_count = 0;
        self.line.clear();
        &mut self.line
    }

    /// Clears the record and returns mutable references to its line buffer and column index so
    /// decoders can populate column boundaries directly while formatting.
    pub(crate) fn parts_mut(&mut self) -> (&mut String, &mut [usize; MAX_FIXED], &mut u8) {
        self.col_count = 0;
        self.line.clear();
        (&mut self.line, &mut self.ends, &mut self.col_count)
    }

    /// Locates the column boundaries of the current line.
    pub(crate) fn index(&mut self) -> io::Result<()> {
        let mut count = 0usize;
        for tab in memchr_iter(b'\t', self.line.as_bytes()).take(MAX_FIXED) {
            self.ends[count] = tab;
            count += 1;
        }
        if count < MAX_FIXED {
            self.ends[count] = self.line.len();
            count += 1;
        }
        if count < 8 {
            let line = std::mem::take(&mut self.line);
            self.col_count = 0;
            return Err(invalid(format!(
                "VCF record has fewer than 8 columns: {line}"
            )));
        }
        self.col_count = count as u8;
        Ok(())
    }

    /// Keeps the sample columns at the 0-based `indices`, in that order, writing `.` for an
    /// index beyond the record's sample columns; with no index, FORMAT is dropped too. The
    /// fixed columns are copied as they are, so the record is not parsed again. `scratch` and
    /// `spans` are reused buffers.
    pub(crate) fn select_samples(
        &mut self,
        indices: &[usize],
        scratch: &mut String,
        spans: &mut Vec<(usize, usize)>,
    ) -> io::Result<()> {
        if usize::from(self.col_count) < MAX_FIXED {
            return Ok(());
        }
        spans.clear();
        if self.ends[8] < self.line.len() {
            let base = self.ends[8] + 1;
            let mut start = base;
            for tab in memchr_iter(b'\t', &self.line.as_bytes()[base..]) {
                spans.push((start, base + tab));
                start = base + tab + 1;
            }
            spans.push((start, self.line.len()));
        }
        scratch.clear();
        if indices.is_empty() {
            scratch.push_str(&self.line[..self.ends[7]]);
        } else {
            scratch.push_str(&self.line[..self.ends[8]]);
            for &i in indices {
                scratch.push('\t');
                match spans.get(i) {
                    Some(&(start, end)) => scratch.push_str(&self.line[start..end]),
                    None => scratch.push('.'),
                }
            }
        }
        std::mem::swap(&mut self.line, scratch);
        self.index()
    }

    /// Replaces the INFO column with `info`, copying the other columns as they are. `scratch`
    /// is a reused buffer.
    pub(crate) fn replace_info(&mut self, info: &str, scratch: &mut String) -> io::Result<()> {
        if self.col_count < 8 {
            return Ok(());
        }
        scratch.clear();
        scratch.push_str(&self.line[..=self.ends[6]]);
        scratch.push_str(info);
        scratch.push_str(&self.line[self.ends[7]..]);
        std::mem::swap(&mut self.line, scratch);
        self.index()
    }

    /// The whole line, without a line terminator.
    pub fn as_str(&self) -> &str {
        &self.line
    }

    /// Returns column `i`, or `""` when the record has no such column, as for a default record
    /// or after a failed read.
    #[inline]
    fn column(&self, i: usize) -> &str {
        if i >= usize::from(self.col_count) {
            return "";
        }
        let end = self.ends[i];
        let start = if i == 0 { 0 } else { self.ends[i - 1] + 1 };
        &self.line[start..end]
    }

    /// Raw ID column text (`"."` when missing).
    #[inline]
    pub(crate) fn id_str(&self) -> &str {
        self.column(2)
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
        (usize::from(self.col_count) == MAX_FIXED).then(|| self.column(8))
    }

    /// Sample columns.
    pub fn samples(&self) -> Samples<'_> {
        let has_samples =
            usize::from(self.col_count) == MAX_FIXED && self.ends[8] < self.line.len();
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

/// Splits an ASCII-delimited string using `memchr`.
struct ByteSplit<'a> {
    rest: Option<&'a str>,
    delim: u8,
}

impl<'a> ByteSplit<'a> {
    #[inline]
    fn new(s: &'a str, delim: u8) -> Self {
        Self {
            rest: Some(s),
            delim,
        }
    }

    #[inline]
    fn empty(delim: u8) -> Self {
        Self { rest: None, delim }
    }
}

impl<'a> Iterator for ByteSplit<'a> {
    type Item = &'a str;

    #[inline]
    fn next(&mut self) -> Option<&'a str> {
        let s = self.rest?;
        match memchr::memchr(self.delim, s.as_bytes()) {
            Some(i) => {
                self.rest = Some(&s[i + 1..]);
                Some(&s[..i])
            },
            None => {
                self.rest = None;
                Some(s)
            },
        }
    }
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
        let fields = if self.0 == "." {
            ByteSplit::empty(b';')
        } else {
            ByteSplit::new(self.0, b';')
        };
        fields.map(|field| match memchr::memchr(b'=', field.as_bytes()) {
            Some(i) => (&field[..i], Some(&field[i + 1..])),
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
    /// Raw tab-separated sample columns text, empty when the record has no samples.
    #[inline]
    pub(crate) fn rest(&self) -> &'a str {
        self.rest
    }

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

    /// Returns the 0-based index of `key` in FORMAT, or `None` if FORMAT lacks it.
    pub fn field_index(&self, key: &str) -> Option<usize> {
        if self.format.is_empty() || self.format == "." {
            return None;
        }
        ByteSplit::new(self.format, b':').position(|k| k == key)
    }

    /// Iterates over the samples in column order.
    pub fn iter(&self) -> impl Iterator<Item = Sample<'a>> + 'a {
        let format = self.format;
        let parts = if self.has_samples {
            ByteSplit::new(self.rest, b'\t')
        } else {
            ByteSplit::empty(b'\t')
        };
        parts.map(move |raw| Sample { format, raw })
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
        ByteSplit::new(self.raw, b':')
    }

    /// Returns the text of the field at 0-based FORMAT index `index`, or `None` if the sample
    /// omits the trailing field.
    #[inline]
    pub fn get_at(&self, index: usize) -> Option<&'a str> {
        if index == 0 {
            let end = memchr::memchr(b':', self.raw.as_bytes()).unwrap_or(self.raw.len());
            return Some(&self.raw[..end]);
        }
        ByteSplit::new(self.raw, b':').nth(index)
    }

    /// Returns the text of field `key`, or `None` if FORMAT lacks the key or the sample omits
    /// the trailing field.
    pub fn get(&self, key: &str) -> Option<&'a str> {
        let i = ByteSplit::new(self.format, b':').position(|k| k == key)?;
        self.get_at(i)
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
        let text = if self.format == "GT" || self.format.starts_with("GT:") {
            self.get_at(0)
        } else {
            self.get("GT")
        };
        text.map(Genotype::parse).transpose()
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
        let mut ends = [0usize; MAX_FIXED];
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
        ends[0] = line.len();
        line.push('\t');
        let _ = write!(line, "{}", self.position);
        ends[1] = line.len();
        line.push('\t');
        push_list(&mut line, &self.ids, ';');
        ends[2] = line.len();
        line.push('\t');
        line.push_str(if self.reference_bases.is_empty() {
            "."
        } else {
            &self.reference_bases
        });
        ends[3] = line.len();
        line.push('\t');
        push_list(&mut line, &self.alternate_bases, ',');
        ends[4] = line.len();
        line.push('\t');
        match self.quality_score {
            Some(q) => write_float(&mut line, q),
            None => line.push('.'),
        }
        ends[5] = line.len();
        line.push('\t');
        match &self.filters {
            Some(f) => push_list(&mut line, f, ';'),
            None => line.push('.'),
        }
        ends[6] = line.len();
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
        ends[7] = line.len();
        let col_count = if !self.format.is_empty() || !self.samples.is_empty() {
            if self.format.is_empty() {
                return Err(bad("VCF samples without FORMAT keys"));
            }
            if self.samples.is_empty() {
                return Err(bad("VCF FORMAT keys without samples"));
            }
            line.push('\t');
            push_list(&mut line, &self.format, ':');
            ends[8] = line.len();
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
            9
        } else {
            8
        };
        let bytes = line.as_bytes();
        if memchr::memchr3(b'\n', b'\r', 0, bytes).is_some()
            || memchr_iter(b'\t', bytes).count()
                != 7 + usize::from(!self.format.is_empty()) + self.samples.len()
        {
            return Err(bad("VCF field contains a tab, line break or NUL byte"));
        }
        Ok(Record::from_parts(line, ends, col_count))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn samples_field_index_and_get_at() {
        let rec =
            Record::parse("chr1\t10\t.\tA\tG\t.\tPASS\tDP=5\tGT:GQ:DP\t0/1:99:12\t1|1:42").unwrap();
        let samples = rec.samples();
        assert_eq!(samples.field_index("GT"), Some(0));
        assert_eq!(samples.field_index("GQ"), Some(1));
        assert_eq!(samples.field_index("DP"), Some(2));
        assert_eq!(samples.field_index("AD"), None);

        let s0 = samples.get(0).unwrap();
        assert_eq!(s0.get_at(0), Some("0/1"));
        assert_eq!(s0.get_at(1), Some("99"));
        assert_eq!(s0.get_at(2), Some("12"));
        assert_eq!(s0.get_at(3), None);
        assert_eq!(s0.genotype().unwrap().unwrap().to_string(), "0/1");

        let s1 = samples.get(1).unwrap();
        assert_eq!(s1.get_at(0), Some("1|1"));
        assert_eq!(s1.get_at(1), Some("42"));
        assert_eq!(s1.get_at(2), None);
        assert_eq!(s1.genotype().unwrap().unwrap().to_string(), "1|1");
    }

    #[test]
    fn builder_indices_match_parse() {
        let built = RecordBuilder::new()
            .set_chromosome("chr2")
            .set_position(42)
            .set_ids(["rs1", "rs2"])
            .set_reference_bases("AC")
            .set_alternate_bases(["A", "AT"])
            .set_quality_score(Some(12.5))
            .set_filters(["PASS"])
            .push_info("DP", Some(Value::Integer(8)))
            .set_format(["GT", "GQ"])
            .push_sample([Some(Value::String("0/1".into())), Some(Value::Integer(50))])
            .build()
            .unwrap();
        let parsed = Record::parse(built.as_str()).unwrap();
        assert_eq!(built.ends, parsed.ends);
        assert_eq!(built.col_count, parsed.col_count);
    }
}
