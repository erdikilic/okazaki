//! VCF header: meta-information lines, INFO/FORMAT/FILTER/contig definitions, and sample
//! names.
//!
//! [`Header::parse`] reads the text of a VCF header (all `##` lines and the `#CHROM` line).
//! Every meta line is kept in order as a [`HeaderRecord`], so [`Header::to_text`] writes a
//! parsed header back unchanged. Structured lines (`##KEY=<ID=...,...>`) are split into
//! key-value pairs; INFO, FORMAT, FILTER and contig lines are also available as typed
//! definitions ([`InfoDef`], [`FormatDef`], [`FilterDef`], [`Contig`]).

use std::collections::{BTreeMap, HashMap};
use std::str::FromStr;
use std::{fmt, io};

/// The fixed columns of the `#CHROM` header line, before `FORMAT` and the sample names.
const FIXED_COLUMNS: [&str; 8] = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"];

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// The `Number` attribute of an INFO or FORMAT definition.
///
/// Values of every kind but [`Number::Count`]`(1)` are typed as lists, except for `Flag` fields.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum Number {
    /// A fixed number of values.
    Count(usize),
    /// One value per alternate allele (`A`).
    AlternateBases,
    /// One value per allele, including the reference (`R`).
    ReferenceAlternateBases,
    /// One value per possible genotype (`G`).
    Samples,
    /// One value per local alternate allele (`LA`, VCF 4.5).
    LocalAlternateBases,
    /// One value per local allele, including the reference (`LR`, VCF 4.5).
    LocalReferenceAlternateBases,
    /// One value per possible genotype over the local alleles (`LG`, VCF 4.5).
    LocalSamples,
    /// One value per allele in the genotype, that is, per copy of the ploidy (`P`, VCF 4.4).
    Ploidy,
    /// One value per base modification (`M`, VCF 4.5).
    BaseModifications,
    /// An unknown or varying number of values (`.`).
    Unknown,
}

impl FromStr for Number {
    type Err = io::Error;

    fn from_str(s: &str) -> io::Result<Self> {
        match s {
            "A" => Ok(Self::AlternateBases),
            "R" => Ok(Self::ReferenceAlternateBases),
            "G" => Ok(Self::Samples),
            "LA" => Ok(Self::LocalAlternateBases),
            "LR" => Ok(Self::LocalReferenceAlternateBases),
            "LG" => Ok(Self::LocalSamples),
            "P" => Ok(Self::Ploidy),
            "M" => Ok(Self::BaseModifications),
            "." => Ok(Self::Unknown),
            _ => s
                .parse()
                .map(Self::Count)
                .map_err(|_| invalid(format!("invalid VCF header Number: {s}"))),
        }
    }
}

impl fmt::Display for Number {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Count(n) => write!(f, "{n}"),
            Self::AlternateBases => f.write_str("A"),
            Self::ReferenceAlternateBases => f.write_str("R"),
            Self::Samples => f.write_str("G"),
            Self::LocalAlternateBases => f.write_str("LA"),
            Self::LocalReferenceAlternateBases => f.write_str("LR"),
            Self::LocalSamples => f.write_str("LG"),
            Self::Ploidy => f.write_str("P"),
            Self::BaseModifications => f.write_str("M"),
            Self::Unknown => f.write_str("."),
        }
    }
}

/// The `Type` attribute of an INFO or FORMAT definition.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum Type {
    /// 32-bit signed integer.
    Integer,
    /// 32-bit IEEE float.
    Float,
    /// Presence flag without a value (INFO only).
    Flag,
    /// Single character.
    Character,
    /// String.
    String,
}

impl FromStr for Type {
    type Err = io::Error;

    fn from_str(s: &str) -> io::Result<Self> {
        match s {
            "Integer" => Ok(Self::Integer),
            "Float" => Ok(Self::Float),
            "Flag" => Ok(Self::Flag),
            "Character" => Ok(Self::Character),
            "String" => Ok(Self::String),
            _ => Err(invalid(format!("invalid VCF header Type: {s}"))),
        }
    }
}

impl fmt::Display for Type {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Integer => "Integer",
            Self::Float => "Float",
            Self::Flag => "Flag",
            Self::Character => "Character",
            Self::String => "String",
        })
    }
}

/// An INFO field definition (`##INFO=<ID=..,Number=..,Type=..,Description="..">`).
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct InfoDef {
    /// Field key.
    pub id: String,
    /// Number of values.
    pub number: Number,
    /// Value type.
    pub ty: Type,
    /// Description text.
    pub description: String,
}

/// A FORMAT field definition (`##FORMAT=<ID=..,Number=..,Type=..,Description="..">`).
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct FormatDef {
    /// Field key.
    pub id: String,
    /// Number of values per sample.
    pub number: Number,
    /// Value type.
    pub ty: Type,
    /// Description text.
    pub description: String,
}

/// A FILTER definition (`##FILTER=<ID=..,Description="..">`).
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct FilterDef {
    /// Filter name.
    pub id: String,
    /// Description text.
    pub description: String,
}

/// A contig definition (`##contig=<ID=..,length=..>`).
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct Contig {
    /// Contig name.
    pub id: String,
    /// Contig length, if given.
    pub length: Option<u64>,
}

/// The value of a meta-information line.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum HeaderValue {
    /// An unstructured value (`##KEY=value`).
    Text(String),
    /// A structured value (`##KEY=<k1=v1,k2="v 2">`) as key-value pairs in input order, with
    /// quotes and escapes removed.
    Map(Vec<(String, String)>),
}

/// One meta-information line (`##KEY=VALUE`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HeaderRecord {
    key: String,
    value: HeaderValue,
    /// The line as read, without `##` and the line terminator; `None` for built records.
    raw: Option<String>,
}

impl HeaderRecord {
    /// Creates a record with an unstructured value.
    pub fn text(key: impl Into<String>, value: impl Into<String>) -> Self {
        Self {
            key: key.into(),
            value: HeaderValue::Text(value.into()),
            raw: None,
        }
    }

    /// Creates a structured record from key-value pairs (written in the given order).
    pub fn map<K, V>(key: impl Into<String>, fields: impl IntoIterator<Item = (K, V)>) -> Self
    where
        K: Into<String>,
        V: Into<String>,
    {
        Self {
            key: key.into(),
            value: HeaderValue::Map(
                fields
                    .into_iter()
                    .map(|(k, v)| (k.into(), v.into()))
                    .collect(),
            ),
            raw: None,
        }
    }

    /// Parses a meta line without its leading `##`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the line has no `=`, or a structured value is
    /// not closed by `>` or contains a malformed field.
    pub fn parse(line: &str) -> io::Result<Self> {
        let (key, value) = line
            .split_once('=')
            .ok_or_else(|| invalid(format!("VCF meta line without '=': ##{line}")))?;
        let value = if value.starts_with('<') && key != "fileformat" {
            HeaderValue::Map(parse_map(value)?)
        } else {
            HeaderValue::Text(value.to_owned())
        };
        Ok(Self {
            key: key.to_owned(),
            value,
            raw: Some(line.to_owned()),
        })
    }

    /// Meta line key (for example `INFO` or `source`).
    pub fn key(&self) -> &str {
        &self.key
    }

    /// Meta line value.
    pub fn value(&self) -> &HeaderValue {
        &self.value
    }

    /// Returns the value of `field` in a structured record.
    pub fn get(&self, field: &str) -> Option<&str> {
        match &self.value {
            HeaderValue::Map(fields) => fields
                .iter()
                .find(|(k, _)| k == field)
                .map(|(_, v)| v.as_str()),
            HeaderValue::Text(_) => None,
        }
    }

    /// Returns the `ID` field of a structured record.
    pub fn id(&self) -> Option<&str> {
        self.get("ID")
    }

    /// Appends the line, including `##` and a newline, to `out`.
    fn write_line(&self, out: &mut String) {
        out.push_str("##");
        match (&self.raw, &self.value) {
            (Some(raw), _) => out.push_str(raw),
            (None, HeaderValue::Text(text)) => {
                out.push_str(&self.key);
                out.push('=');
                out.push_str(text);
            },
            (None, HeaderValue::Map(fields)) => {
                out.push_str(&self.key);
                out.push_str("=<");
                for (i, (k, v)) in fields.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    out.push_str(k);
                    out.push('=');
                    if needs_quotes(k, v) {
                        out.push('"');
                        for c in v.chars() {
                            if c == '"' || c == '\\' {
                                out.push('\\');
                            }
                            out.push(c);
                        }
                        out.push('"');
                    } else {
                        out.push_str(v);
                    }
                }
                out.push('>');
            },
        }
        out.push('\n');
    }
}

/// Description, Source and Version are always quoted (VCF 4.3 section 1.4); other values only
/// when they could not be read back unquoted.
fn needs_quotes(key: &str, value: &str) -> bool {
    matches!(key, "Description" | "Source" | "Version")
        || value.is_empty()
        || value
            .chars()
            .any(|c| matches!(c, ',' | '"' | '<' | '>' | '=' | '\\') || c.is_whitespace())
}

/// Parses `<k1=v1,k2="v 2",...>` into key-value pairs.
fn parse_map(value: &str) -> io::Result<Vec<(String, String)>> {
    let inner = value
        .strip_prefix('<')
        .and_then(|v| v.strip_suffix('>'))
        .ok_or_else(|| invalid(format!("unterminated structured VCF meta value: {value}")))?;
    let mut fields = Vec::new();
    let mut chars = inner.chars().peekable();
    while chars.peek().is_some() {
        let mut key = String::new();
        let mut found_eq = false;
        for c in chars.by_ref() {
            if c == '=' {
                found_eq = true;
                break;
            }
            if c == ',' {
                return Err(invalid(format!(
                    "missing '=' in structured VCF meta value: {value}"
                )));
            }
            key.push(c);
        }
        if !found_eq {
            return Err(invalid(format!(
                "missing '=' in structured VCF meta value: {value}"
            )));
        }
        let mut val = String::new();
        if chars.peek() == Some(&'"') {
            chars.next();
            let mut closed = false;
            while let Some(c) = chars.next() {
                match c {
                    '\\' => {
                        if let Some(escaped) = chars.next() {
                            val.push(escaped);
                        }
                    },
                    '"' => {
                        closed = true;
                        break;
                    },
                    c => val.push(c),
                }
            }
            if !closed {
                return Err(invalid(format!(
                    "unterminated quoted VCF meta value: {value}"
                )));
            }
            match chars.next() {
                None | Some(',') => {},
                Some(c) => {
                    return Err(invalid(format!(
                        "unexpected '{c}' after quoted VCF meta value: {value}"
                    )));
                },
            }
        } else {
            for c in chars.by_ref() {
                if c == ',' {
                    break;
                }
                val.push(c);
            }
        }
        if key.is_empty() {
            return Err(invalid(format!("empty key in VCF meta value: {value}")));
        }
        fields.push((key, val));
    }
    Ok(fields)
}

/// A VCF header: the file format, the meta-information lines with typed INFO, FORMAT, FILTER
/// and contig definitions, and the sample names of the `#CHROM` line.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Header {
    file_format: String,
    records: Vec<HeaderRecord>,
    samples: Vec<String>,
    infos: Vec<InfoDef>,
    formats: Vec<FormatDef>,
    filters: Vec<FilterDef>,
    contigs: Vec<Contig>,
}

impl Header {
    /// Creates an empty header with file format `VCFv4.3`.
    pub fn new() -> Self {
        Self {
            file_format: "VCFv4.3".to_owned(),
            ..Self::default()
        }
    }

    /// Parses header text: `##` meta lines followed by the `#CHROM` line.
    ///
    /// The first line must be `##fileformat=...`. Text after the `#CHROM` line, a trailing NUL
    /// (as stored in BCF), and `\r` line endings are accepted.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the text is not UTF-8, the `fileformat` line
    /// or the `#CHROM` line is missing or malformed, a meta line is malformed, or an INFO or
    /// FORMAT definition lacks a valid `ID`, `Number` or `Type`.
    pub fn parse(text: &[u8]) -> io::Result<Self> {
        let text = std::str::from_utf8(text).map_err(|_| invalid("VCF header is not UTF-8"))?;
        let mut header = Self::default();
        let mut saw_columns = false;
        for (i, line) in text.split('\n').enumerate() {
            let line = line.trim_end_matches(['\r', '\0']);
            if i == 0 {
                header.file_format = line
                    .strip_prefix("##fileformat=")
                    .ok_or_else(|| invalid("VCF header does not start with ##fileformat"))?
                    .to_owned();
                continue;
            }
            if let Some(meta) = line.strip_prefix("##") {
                let record = HeaderRecord::parse(meta)?;
                // As in htslib, the first definition of an INFO, FORMAT, FILTER or contig ID wins
                // and later ones are dropped.
                let duplicate = matches!(record.key(), "INFO" | "FORMAT" | "FILTER" | "contig")
                    && header
                        .records
                        .iter()
                        .any(|r| r.key() == record.key() && r.id() == record.id());
                if !duplicate {
                    header.push_record(record)?;
                }
            } else if line.starts_with('#') {
                header.samples = parse_column_line(line)?;
                saw_columns = true;
                break;
            } else if !line.is_empty() {
                return Err(invalid(format!("unexpected line in VCF header: {line}")));
            }
        }
        if !saw_columns {
            return Err(invalid("VCF header has no #CHROM line"));
        }
        Ok(header)
    }

    /// Appends a meta-information line. INFO, FORMAT, FILTER and contig lines also update the
    /// typed definitions; a definition with an existing ID replaces it.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if an INFO, FORMAT, FILTER or contig line has no
    /// `ID`, or an INFO or FORMAT line has an invalid `Number` or `Type`.
    pub fn push_record(&mut self, record: HeaderRecord) -> io::Result<()> {
        match record.key() {
            "fileformat" => {
                if let HeaderValue::Text(v) = record.value() {
                    self.file_format.clone_from(v);
                }
                return Ok(());
            },
            "INFO" => {
                let (id, number, ty, description) = typed_fields(&record)?;
                upsert(
                    &mut self.infos,
                    InfoDef {
                        id,
                        number,
                        ty,
                        description,
                    },
                    |d| &d.id,
                );
            },
            "FORMAT" => {
                let (id, number, ty, description) = typed_fields(&record)?;
                upsert(
                    &mut self.formats,
                    FormatDef {
                        id,
                        number,
                        ty,
                        description,
                    },
                    |d| &d.id,
                );
            },
            "FILTER" => {
                let id = required_id(&record)?;
                let description = record.get("Description").unwrap_or_default().to_owned();
                upsert(&mut self.filters, FilterDef { id, description }, |d| &d.id);
            },
            "contig" => {
                let id = required_id(&record)?;
                let length = record.get("length").and_then(|l| l.parse().ok());
                upsert(&mut self.contigs, Contig { id, length }, |d| &d.id);
            },
            _ => {},
        }
        if matches!(record.key(), "INFO" | "FORMAT" | "FILTER" | "contig")
            && let Some(slot) = self
                .records
                .iter_mut()
                .find(|r| r.key() == record.key() && r.id() == record.id())
        {
            *slot = record;
        } else {
            self.records.push(record);
        }
        Ok(())
    }

    /// File format version, for example `VCFv4.3`.
    pub fn file_format(&self) -> &str {
        &self.file_format
    }

    /// Sets the file format version written in the `##fileformat` line.
    pub fn set_file_format(&mut self, version: impl Into<String>) {
        self.file_format = version.into();
    }

    /// Meta-information lines in order, excluding `##fileformat`.
    pub fn records(&self) -> &[HeaderRecord] {
        &self.records
    }

    /// Sample names from the `#CHROM` line.
    pub fn samples(&self) -> &[String] {
        &self.samples
    }

    /// Replaces the sample names.
    pub fn set_samples(&mut self, samples: Vec<String>) {
        self.samples = samples;
    }

    /// INFO definitions in header order.
    pub fn infos(&self) -> &[InfoDef] {
        &self.infos
    }

    /// FORMAT definitions in header order.
    pub fn formats(&self) -> &[FormatDef] {
        &self.formats
    }

    /// FILTER definitions in header order.
    pub fn filters(&self) -> &[FilterDef] {
        &self.filters
    }

    /// Contig definitions in header order.
    pub fn contigs(&self) -> &[Contig] {
        &self.contigs
    }

    /// Removes the INFO definition with key `id` and its meta lines, returning the definition.
    pub fn remove_info(&mut self, id: &str) -> Option<InfoDef> {
        let i = self.infos.iter().position(|d| d.id == id)?;
        self.records
            .retain(|r| !(r.key() == "INFO" && r.id() == Some(id)));
        Some(self.infos.remove(i))
    }

    /// Removes the FORMAT definition with key `id` and its meta lines, returning the definition.
    pub fn remove_format(&mut self, id: &str) -> Option<FormatDef> {
        let i = self.formats.iter().position(|d| d.id == id)?;
        self.records
            .retain(|r| !(r.key() == "FORMAT" && r.id() == Some(id)));
        Some(self.formats.remove(i))
    }

    /// Replaces the sample names with `names`, a selection of the current ones in the new
    /// order, and returns the index of each in the current list. Pass the indices to
    /// [`RecordBuilder::select_samples`](crate::RecordBuilder::select_samples) to subset records
    /// to match.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if a name is not a sample of the header or
    /// appears twice. The header is unchanged on error.
    pub fn subset_samples<S: AsRef<str>>(&mut self, names: &[S]) -> io::Result<Vec<usize>> {
        let mut indices = Vec::with_capacity(names.len());
        for name in names {
            let name = name.as_ref();
            let i = self.samples.iter().position(|s| s == name).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("sample {name} is not in the header"),
                )
            })?;
            if indices.contains(&i) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("sample {name} is selected twice"),
                ));
            }
            indices.push(i);
        }
        self.samples = indices.iter().map(|&i| self.samples[i].clone()).collect();
        Ok(indices)
    }

    /// Adds the INFO `AC` and `AN` definitions that `bcftools view` adds when it recomputes
    /// them for a sample subset, each unless the header defines that INFO key already:
    ///
    /// ```text
    /// ##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count in genotypes">
    /// ##INFO=<ID=AN,Number=1,Type=Integer,Description="Total number of alleles in called genotypes">
    /// ```
    ///
    /// The lines are appended, so the BCF string dictionary keeps the indices of the existing
    /// keys.
    ///
    /// # Errors
    ///
    /// Returns the errors of [`push_record`](Self::push_record); none occur for these lines.
    pub fn add_ac_an_definitions(&mut self) -> io::Result<()> {
        for (id, line) in [
            (
                "AC",
                "INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes\">",
            ),
            (
                "AN",
                "INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">",
            ),
        ] {
            if self.info(id).is_none() {
                self.push_record(HeaderRecord::parse(line)?)?;
            }
        }
        Ok(())
    }

    /// Returns the INFO definition with key `id`.
    pub fn info(&self, id: &str) -> Option<&InfoDef> {
        self.infos.iter().find(|d| d.id == id)
    }

    /// Returns the FORMAT definition with key `id`.
    pub fn format(&self, id: &str) -> Option<&FormatDef> {
        self.formats.iter().find(|d| d.id == id)
    }

    /// Writes the header as VCF text, ending with the `#CHROM` line and a newline.
    pub fn to_text(&self) -> String {
        let mut out = String::new();
        out.push_str("##fileformat=");
        out.push_str(&self.file_format);
        out.push('\n');
        for record in &self.records {
            record.write_line(&mut out);
        }
        out.push('#');
        out.push_str(&FIXED_COLUMNS.join("\t"));
        if !self.samples.is_empty() {
            out.push_str("\tFORMAT");
            for s in &self.samples {
                out.push('\t');
                out.push_str(s);
            }
        }
        out.push('\n');
        out
    }

    /// Builds the BCF string dictionary: `PASS` at index 0, then the IDs of FILTER, INFO and
    /// FORMAT lines in header order, each once, honouring `IDX` fields.
    ///
    /// IDs are numbered in header order as htslib does: an explicit `IDX` is validated and used,
    /// and an ID without one takes the index after the highest assigned so far.
    pub(crate) fn string_dictionary(&self) -> io::Result<BTreeMap<usize, String>> {
        let entries = self.records.iter().filter_map(|r| {
            matches!(r.key(), "FILTER" | "INFO" | "FORMAT")
                .then(|| r.id().map(|id| (id, r.get("IDX"))))
                .flatten()
        });
        build_dictionary(entries, "string", true)
    }

    /// Builds the BCF contig dictionary from the contig lines, honouring `IDX` fields.
    ///
    /// Contigs are numbered in header order as htslib does: an explicit `IDX` is validated and
    /// used, and a contig without one takes the index after the highest assigned so far.
    pub(crate) fn contig_dictionary(&self) -> io::Result<BTreeMap<usize, String>> {
        let entries = self.records.iter().filter_map(|r| {
            (r.key() == "contig")
                .then(|| r.id().map(|id| (id, r.get("IDX"))))
                .flatten()
        });
        build_dictionary(entries, "contig", false)
    }
}

/// Parses a non-negative BCF `IDX` value fitting in `i32`.
fn parse_idx(raw: &str) -> io::Result<usize> {
    if raw.is_empty() || !raw.bytes().all(|b| b.is_ascii_digit()) {
        return Err(invalid(format!("invalid BCF IDX value: {raw}")));
    }
    let idx = raw
        .parse::<i32>()
        .map_err(|_| invalid(format!("BCF IDX value out of range: {raw}")))?;
    usize::try_from(idx).map_err(|_| invalid(format!("BCF IDX value out of range: {raw}")))
}

/// Builds a sparse BCF dictionary (`idx -> id`) in header order as htslib does: explicit `IDX`
/// entries are validated and placed at their requested slot, and unindexed IDs receive the index
/// after the highest assigned so far. When `reserve_pass` is true, slot 0 is reserved for `PASS`.
fn build_dictionary<'a>(
    entries: impl Iterator<Item = (&'a str, Option<&'a str>)>,
    what: &str,
    reserve_pass: bool,
) -> io::Result<BTreeMap<usize, String>> {
    let mut dict = BTreeMap::new();
    let mut id_to_idx: HashMap<&'a str, usize> = HashMap::new();
    if reserve_pass {
        dict.insert(0, "PASS".to_owned());
        id_to_idx.insert("PASS", 0);
    }

    // One pass in header order, as htslib does: an ID without IDX takes the index after the
    // highest one assigned so far.
    let mut next = usize::from(reserve_pass);
    for (id, idx) in entries {
        let Some(raw) = idx else {
            if id_to_idx.contains_key(id) {
                continue;
            }
            if i32::try_from(next).is_err() {
                return Err(invalid(format!(
                    "BCF {what} dictionary exceeds 2^31 - 1 entries"
                )));
            }
            if let Some(other) = dict.get(&next) {
                return Err(invalid(format!(
                    "BCF {what} dictionary IDX={next} is claimed by both {other} and {id}"
                )));
            }
            dict.insert(next, id.to_owned());
            id_to_idx.insert(id, next);
            next = next.saturating_add(1);
            continue;
        };
        let i = parse_idx(raw)?;
        if reserve_pass && i == 0 && id != "PASS" {
            return Err(invalid(format!(
                "BCF {what} dictionary IDX=0 is reserved for PASS, not {id}"
            )));
        }
        if let Some(&prev) = id_to_idx.get(id) {
            if prev != i {
                return Err(invalid(format!(
                    "BCF {what} dictionary ID {id} has conflicting IDX values {prev} and {i}"
                )));
            }
            continue;
        }
        if let Some(other) = dict.get(&i) {
            return Err(invalid(format!(
                "BCF {what} dictionary IDX={i} is claimed by both {other} and {id}"
            )));
        }
        dict.insert(i, id.to_owned());
        id_to_idx.insert(id, i);
        next = next.max(i.saturating_add(1));
    }
    Ok(dict)
}

/// Replaces the definition with the same ID as `def`, or appends `def`.
fn upsert<T>(defs: &mut Vec<T>, def: T, id: impl Fn(&T) -> &String) {
    match defs.iter_mut().find(|d| id(d) == id(&def)) {
        Some(slot) => *slot = def,
        None => defs.push(def),
    }
}

fn required_id(record: &HeaderRecord) -> io::Result<String> {
    record
        .id()
        .map(str::to_owned)
        .ok_or_else(|| invalid(format!("VCF {} line without ID", record.key())))
}

fn typed_fields(record: &HeaderRecord) -> io::Result<(String, Number, Type, String)> {
    let id = required_id(record)?;
    let number = record
        .get("Number")
        .ok_or_else(|| invalid(format!("VCF {} {id} without Number", record.key())))?
        .parse()?;
    let ty = record
        .get("Type")
        .ok_or_else(|| invalid(format!("VCF {} {id} without Type", record.key())))?
        .parse()?;
    let description = record.get("Description").unwrap_or_default().to_owned();
    Ok((id, number, ty, description))
}

/// Parses the `#CHROM` line and returns the sample names.
fn parse_column_line(line: &str) -> io::Result<Vec<String>> {
    let mut columns = line[1..].split('\t');
    for expected in FIXED_COLUMNS {
        if columns.next() != Some(expected) {
            return Err(invalid(format!("malformed VCF #CHROM line: {line}")));
        }
    }
    match columns.next() {
        None => Ok(Vec::new()),
        Some("FORMAT") => Ok(columns.map(str::to_owned).collect()),
        Some(_) => Err(invalid(format!("malformed VCF #CHROM line: {line}"))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ids_without_idx_follow_the_highest_index_as_in_htslib() {
        // bcftools 1.24 numbers this header PASS=0, C=1, A=3, B=4.
        let header = Header::parse(
            b"##fileformat=VCFv4.2\n\
              ##contig=<ID=1>\n\
              ##INFO=<ID=A,Number=1,Type=Integer,Description=\"a\",IDX=3>\n\
              ##INFO=<ID=B,Number=1,Type=Integer,Description=\"b\">\n\
              ##INFO=<ID=C,Number=1,Type=Integer,Description=\"c\",IDX=1>\n\
              #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        )
        .unwrap();
        let dict: Vec<(usize, String)> = header.string_dictionary().unwrap().into_iter().collect();
        let expected = [(0, "PASS"), (1, "C"), (3, "A"), (4, "B")];
        assert_eq!(dict, expected.map(|(i, id)| (i, id.to_owned())).to_vec());
    }
}
