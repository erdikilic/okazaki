//! SAM/BAM header model (`@HD`, `@SQ`, `@RG`, `@PG`, `@CO`).
//!
//! [`Header`] keeps every line in its original order, including custom record types, custom
//! fields, and comments, so that text round-trips unchanged. Its reference dictionary
//! ([`Header::references`]) and its `@SQ` lines always describe the same references in the
//! same order: every method that changes one changes the other, and there is no mutable access
//! to `@SQ` lines that could change a name or length behind the dictionary's back.

use std::collections::{HashMap, HashSet};
use std::fmt;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;

/// A reference sequence entry (`@SQ` / BAM binary reference table).
#[derive(Debug, Clone, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct ReferenceSequence {
    /// Reference name (`SN`), without a NUL terminator.
    pub name: Vec<u8>,
    /// Reference length in bases (`LN`).
    pub length: u32,
}

impl ReferenceSequence {
    /// Creates a reference sequence entry.
    pub fn new(name: impl Into<Vec<u8>>, length: u32) -> Self {
        Self {
            name: name.into(),
            length,
        }
    }
}

/// A parsed SAM header line (e.g., `@HD`, `@SQ`, `@RG`, `@PG`, `@CO`).
#[derive(Debug, Clone, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum HeaderRecord {
    /// Structured `@HD`, `@SQ`, `@RG`, `@PG` (or custom `@XX`) line with ordered `(tag, value)`
    /// fields.
    Fields {
        /// Two-letter record type following `@`, such as `HD` or `SQ`.
        kind: [u8; 2],
        /// `(tag, value)` pairs in line order; values exclude the `TAG:` prefix.
        fields: Vec<([u8; 2], Vec<u8>)>,
    },
    /// Free-text `@CO\t<comment>` line.
    Comment(Vec<u8>),
}

impl HeaderRecord {
    /// Returns the 2-byte record kind (`b"HD"`, `b"SQ"`, `b"RG"`, `b"PG"`, `b"CO"`).
    #[inline]
    pub fn kind(&self) -> [u8; 2] {
        match self {
            Self::Fields { kind, .. } => *kind,
            Self::Comment(_) => *b"CO",
        }
    }

    /// Returns the value of the first field with the given 2-byte tag, or `None` if absent or if
    /// this is a comment.
    pub fn get(&self, tag: &[u8; 2]) -> Option<&[u8]> {
        match self {
            Self::Fields { fields, .. } => fields
                .iter()
                .find(|(k, _)| k == tag)
                .map(|(_, v)| v.as_slice()),
            Self::Comment(_) => None,
        }
    }

    /// Replaces the value of the first field with the given tag, or appends a field if absent.
    ///
    /// Has no effect on [`Comment`](Self::Comment) records. The value is not validated, so a
    /// value with a TAB or line break yields invalid SAM text.
    pub fn set(&mut self, tag: [u8; 2], value: impl Into<Vec<u8>>) {
        if let Self::Fields { fields, .. } = self {
            let value = value.into();
            if let Some((_, slot)) = fields.iter_mut().find(|(k, _)| k == &tag) {
                *slot = value;
            } else {
                fields.push((tag, value));
            }
        }
    }

    /// Removes all fields with the given tag. Has no effect on [`Comment`](Self::Comment)
    /// records.
    pub fn remove(&mut self, tag: &[u8; 2]) {
        if let Self::Fields { fields, .. } = self {
            fields.retain(|(k, _)| k != tag);
        }
    }
}

/// Sort order of the alignments of a file, the `SO` field of the `@HD` line.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum SortOrder {
    /// `unknown`.
    Unknown,
    /// `unsorted`.
    Unsorted,
    /// `queryname`: sorted by read name.
    QueryName,
    /// `coordinate`: sorted by reference index and position.
    Coordinate,
}

impl SortOrder {
    /// Parses an `SO` value, returning `None` for a value outside the SAMv1 set.
    pub fn from_bytes(value: &[u8]) -> Option<Self> {
        match value {
            b"unknown" => Some(Self::Unknown),
            b"unsorted" => Some(Self::Unsorted),
            b"queryname" => Some(Self::QueryName),
            b"coordinate" => Some(Self::Coordinate),
            _ => None,
        }
    }

    /// Returns the `SO` value as written in SAM text.
    pub const fn as_bytes(self) -> &'static [u8] {
        match self {
            Self::Unknown => b"unknown",
            Self::Unsorted => b"unsorted",
            Self::QueryName => b"queryname",
            Self::Coordinate => b"coordinate",
        }
    }
}

/// One `@PG` record added by [`Header::push_program`].
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct AddedProgram {
    /// `ID` of the added record.
    pub id: Vec<u8>,
    /// `PP` of the added record: the `ID` of the program chain leaf it follows, or `None` when
    /// the header had no `@PG` record.
    pub previous_id: Option<Vec<u8>>,
}

/// The `(tag, value)` fields of a structured header line.
type Fields = Vec<([u8; 2], Vec<u8>)>;

/// Builds the reference entry for one `@SQ` line.
///
/// Every `@SQ` line must yield exactly one reference so that reference indices stay aligned
/// with the `@SQ` line order; lines lacking a non-empty `SN` or a valid `LN` are rejected with
/// `kind`.
fn parse_sq_reference(
    fields: &[([u8; 2], Vec<u8>)],
    kind: io::ErrorKind,
) -> io::Result<ReferenceSequence> {
    let invalid = |msg: &str| io::Error::new(kind, msg.to_owned());
    let name = fields
        .iter()
        .find(|(k, _)| k == b"SN")
        .map(|(_, v)| v.clone())
        .filter(|v| !v.is_empty())
        .ok_or_else(|| invalid("@SQ line missing SN field"))?;
    let raw_length = fields
        .iter()
        .find(|(k, _)| k == b"LN")
        .map(|(_, v)| v.as_slice())
        .ok_or_else(|| invalid("@SQ line missing LN field"))?;
    // SAMv1 restricts LN to 1..=2^31-1.
    let length = std::str::from_utf8(raw_length)
        .ok()
        .and_then(|s| s.parse::<u64>().ok())
        .filter(|n| (1..=i32::MAX as u64).contains(n))
        .and_then(|n| u32::try_from(n).ok())
        .ok_or_else(|| invalid("@SQ LN must be an integer in 1..=2147483647"))?;
    Ok(ReferenceSequence { name, length })
}

/// Builds the `@SQ` line of `reference`: `SN`, `LN`, then `extra` fields.
fn sq_record(reference: &ReferenceSequence, extra: Vec<([u8; 2], Vec<u8>)>) -> HeaderRecord {
    let mut fields = Vec::with_capacity(2 + extra.len());
    fields.push((*b"SN", reference.name.clone()));
    fields.push((*b"LN", reference.length.to_string().into_bytes()));
    fields.extend(extra);
    HeaderRecord::Fields {
        kind: *b"SQ",
        fields,
    }
}

/// Error for a duplicate reference name.
fn duplicate_reference(name: &[u8], kind: io::ErrorKind) -> io::Error {
    io::Error::new(
        kind,
        format!("duplicate @SQ SN:{}", String::from_utf8_lossy(name)),
    )
}

/// A SAM/BAM file header: the header lines in order and the reference dictionary.
///
/// The dictionary ([`references`](Self::references)) lists the references of the `@SQ` lines
/// in line order; reference indices in records (BAM `refID`, CRAM, the `reference_id` of the
/// record types) index into it. Reference names are unique.
#[derive(Clone, Default)]
pub struct Header {
    records: Vec<HeaderRecord>,
    references: Vec<ReferenceSequence>,
    reference_ids: HashMap<Vec<u8>, usize>,
}

impl fmt::Debug for Header {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Header")
            .field("records", &self.records)
            .field("references", &self.references)
            .finish()
    }
}

impl PartialEq for Header {
    fn eq(&self, other: &Self) -> bool {
        // `reference_ids` is derived from `references`.
        self.records == other.records && self.references == other.references
    }
}

impl Eq for Header {}

impl Header {
    /// Creates an empty SAM/BAM header.
    pub fn new() -> Self {
        Self::default()
    }

    /// Parses SAM header text (lines starting with `@`), stripping trailing NUL bytes if present.
    ///
    /// Lines may end in `\n` or `\r\n`; empty lines are skipped. Each `@SQ` line also adds one
    /// entry to [`references`](Self::references), in line order.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if a line does not start with `@` and a two-letter
    /// record type, a field is not `TAG:VALUE`, an `@SQ` line lacks a non-empty `SN` or has an `LN`
    /// outside `1..=2^31-1`, or two `@SQ` lines share the same `SN`.
    pub fn parse_sam_text(raw: &[u8]) -> io::Result<Self> {
        // Some older BAM writers include trailing NUL padding in `l_text`.
        let trimmed = match raw.iter().rposition(|&b| b != 0) {
            Some(last) => &raw[..=last],
            None => &[],
        };

        let mut header = Self::new();
        for mut line in trimmed.split(|&b| b == b'\n') {
            if line.ends_with(b"\r") {
                line = &line[..line.len() - 1];
            }
            if line.is_empty() {
                continue;
            }
            if !line.starts_with(b"@") || line.len() < 3 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid SAM header line",
                ));
            }
            let kind = [line[1], line[2]];
            if kind == *b"CO" {
                // The comment text normally follows a TAB; text that follows the tag
                // directly is kept as-is so no content is lost.
                let text = match &line[3..] {
                    [b'\t', rest @ ..] => rest.to_vec(),
                    rest => rest.to_vec(),
                };
                header.records.push(HeaderRecord::Comment(text));
                continue;
            }
            if line.len() > 3 && line[3] != b'\t' {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "expected TAB after SAM header record tag",
                ));
            }
            let mut fields = Vec::new();
            if line.len() >= 4 {
                for tok in line[4..].split(|&b| b == b'\t') {
                    if tok.len() < 3 || tok[2] != b':' {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "malformed SAM header field",
                        ));
                    }
                    fields.push(([tok[0], tok[1]], tok[3..].to_vec()));
                }
            }
            header.push_fields(kind, fields, io::ErrorKind::InvalidData)?;
        }
        Ok(header)
    }

    /// Appends a structured record, registering an `@SQ` line in the reference dictionary.
    /// Errors use `kind`; the header is unchanged on error.
    fn push_fields(
        &mut self,
        kind: [u8; 2],
        fields: Vec<([u8; 2], Vec<u8>)>,
        error_kind: io::ErrorKind,
    ) -> io::Result<()> {
        if kind == *b"SQ" {
            let reference = parse_sq_reference(&fields, error_kind)?;
            if self.reference_ids.contains_key(&reference.name) {
                return Err(duplicate_reference(&reference.name, error_kind));
            }
            self.reference_ids
                .insert(reference.name.clone(), self.references.len());
            self.references.push(reference);
        }
        self.records.push(HeaderRecord::Fields { kind, fields });
        Ok(())
    }

    /// Appends a header record. An `@SQ` line also appends its reference to the reference
    /// dictionary.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if an `@SQ` line lacks a non-empty `SN`, has an
    /// `LN` outside `1..=2^31-1`, or names a reference already in the header. The header is
    /// unchanged on error.
    pub fn push_record(&mut self, record: HeaderRecord) -> io::Result<()> {
        match record {
            HeaderRecord::Fields { kind, fields } => {
                self.push_fields(kind, fields, io::ErrorKind::InvalidInput)
            },
            HeaderRecord::Comment(_) => {
                self.records.push(record);
                Ok(())
            },
        }
    }

    /// Keeps the header records for which `keep` returns `true`, in order. Removing an `@SQ`
    /// line removes its reference from the dictionary, which shifts the indices of the
    /// references after it.
    pub fn retain_records(&mut self, mut keep: impl FnMut(&HeaderRecord) -> bool) {
        let mut sq_kept = Vec::with_capacity(self.references.len());
        self.records.retain(|record| {
            let kept = keep(record);
            if record.kind() == *b"SQ" {
                sq_kept.push(kept);
            }
            kept
        });
        if sq_kept.iter().all(|&kept| kept) {
            return;
        }
        let mut flags = sq_kept.into_iter();
        self.references.retain(|_| flags.next().unwrap_or(true));
        self.rebuild_reference_ids();
    }

    fn rebuild_reference_ids(&mut self) {
        self.reference_ids.clear();
        for (i, r) in self.references.iter().enumerate() {
            self.reference_ids.insert(r.name.clone(), i);
        }
    }

    /// Replaces the reference dictionary, such as with the one read from the BAM `n_ref` table,
    /// and the `@SQ` lines with one line per reference.
    ///
    /// The new `@SQ` lines take the place of the first existing one, or follow the `@HD` line
    /// when there is none. A new line for a reference whose name had an `@SQ` line keeps that
    /// line's other fields (such as `M5`, `UR` or `AS`) after `SN` and `LN`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if a name is empty or appears twice. The header
    /// is unchanged on error.
    pub fn set_references(&mut self, references: Vec<ReferenceSequence>) -> io::Result<()> {
        if references == self.references {
            return Ok(());
        }
        let mut reference_ids = HashMap::with_capacity(references.len());
        for (i, r) in references.iter().enumerate() {
            if r.name.is_empty() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "reference sequence name is empty",
                ));
            }
            if reference_ids.insert(r.name.clone(), i).is_some() {
                return Err(duplicate_reference(&r.name, io::ErrorKind::InvalidInput));
            }
        }

        let insert_at = self
            .records
            .iter()
            .position(|r| r.kind() == *b"SQ")
            .unwrap_or_else(|| {
                usize::from(self.records.first().is_some_and(|r| r.kind() == *b"HD"))
            });
        let mut extras: HashMap<Vec<u8>, Fields> = HashMap::new();
        self.records.retain_mut(|record| match record {
            HeaderRecord::Fields { kind, fields } if *kind == *b"SQ" => {
                let name = fields
                    .iter()
                    .find(|(k, _)| k == b"SN")
                    .map_or_else(Vec::new, |(_, v)| v.clone());
                let rest = std::mem::take(fields)
                    .into_iter()
                    .filter(|(k, _)| k != b"SN" && k != b"LN")
                    .collect();
                extras.insert(name, rest);
                false
            },
            _ => true,
        });
        let lines = references
            .iter()
            .map(|r| sq_record(r, extras.remove(&r.name).unwrap_or_default()));
        self.records.splice(insert_at..insert_at, lines);
        self.references = references;
        self.reference_ids = reference_ids;
        Ok(())
    }

    /// Returns the reference sequences (`@SQ` / BAM binary reference dictionary).
    #[inline]
    pub fn references(&self) -> &[ReferenceSequence] {
        &self.references
    }

    /// Returns the index of the reference named `name` in [`references`](Self::references).
    #[inline]
    pub fn reference_id(&self, name: &[u8]) -> Option<usize> {
        self.reference_ids.get(name).copied()
    }

    /// Returns the `@SQ` line of reference `i`, with fields such as `M5`, `UR` or `AS`.
    pub fn reference_sequence_record(&self, i: usize) -> Option<&HeaderRecord> {
        if i >= self.references.len() {
            return None;
        }
        self.records.iter().filter(|r| r.kind() == *b"SQ").nth(i)
    }

    /// Sets field `tag` of the `@SQ` line of reference `i` (see [`HeaderRecord::set`]).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `i` is not a reference index or `tag` is `SN`
    /// or `LN`, which change with [`set_references`](Self::set_references).
    pub fn set_reference_sequence_field(
        &mut self,
        i: usize,
        tag: [u8; 2],
        value: impl Into<Vec<u8>>,
    ) -> io::Result<()> {
        if tag == *b"SN" || tag == *b"LN" {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "@SQ SN and LN change through set_references",
            ));
        }
        if i >= self.references.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("reference index {i} is out of range"),
            ));
        }
        let record = self
            .records
            .iter_mut()
            .filter(|r| r.kind() == *b"SQ")
            .nth(i)
            .ok_or_else(|| io::Error::other("@SQ lines out of sync with the references"))?;
        record.set(tag, value);
        Ok(())
    }

    /// Appends a reference sequence to the reference dictionary and a matching `@SQ` line to the
    /// header records.
    ///
    /// SAMv1 limits `length` to `1..=2147483647`. Other lengths are stored, but writing the
    /// header as SAM or BAM fails with [`io::ErrorKind::InvalidInput`].
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `name` is empty or already names a reference.
    pub fn add_reference(&mut self, name: impl Into<Vec<u8>>, length: u32) -> io::Result<()> {
        let reference = ReferenceSequence::new(name, length);
        if reference.name.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "reference sequence name is empty",
            ));
        }
        if self.reference_ids.contains_key(&reference.name) {
            return Err(duplicate_reference(
                &reference.name,
                io::ErrorKind::InvalidInput,
            ));
        }
        self.records.push(sq_record(&reference, Vec::new()));
        self.reference_ids
            .insert(reference.name.clone(), self.references.len());
        self.references.push(reference);
        Ok(())
    }

    /// Returns all header records in order.
    #[inline]
    pub fn records(&self) -> &[HeaderRecord] {
        &self.records
    }

    /// Returns the first `@HD` header record, if present.
    pub fn hd(&self) -> Option<&HeaderRecord> {
        self.records.iter().find(|r| r.kind() == *b"HD")
    }

    /// Returns mutable access to the first `@HD` record, if present.
    pub fn hd_mut(&mut self) -> Option<&mut HeaderRecord> {
        self.records.iter_mut().find(|r| r.kind() == *b"HD")
    }

    /// Returns the sort order (`@HD SO`), or `None` if there is no `@HD` line, it has no `SO`,
    /// or the value is outside the SAMv1 set (see [`HeaderRecord::get`] for the raw value).
    pub fn sort_order(&self) -> Option<SortOrder> {
        self.hd()?.get(b"SO").and_then(SortOrder::from_bytes)
    }

    /// Sets the sort order (`@HD SO`) and removes `SS`, the sub-sort order that refines the
    /// previous one. A header without an `@HD` line gains `@HD VN:1.6 SO:...` as its first line.
    pub fn set_sort_order(&mut self, order: SortOrder) {
        match self.hd_mut() {
            Some(hd) => {
                hd.set(*b"SO", order.as_bytes());
                hd.remove(b"SS");
            },
            None => self.records.insert(
                0,
                HeaderRecord::Fields {
                    kind: *b"HD",
                    fields: vec![
                        (*b"VN", b"1.6".to_vec()),
                        (*b"SO", order.as_bytes().to_vec()),
                    ],
                },
            ),
        }
    }

    /// Iterates over all `@RG` read group records.
    pub fn read_groups(&self) -> impl Iterator<Item = &HeaderRecord> {
        self.records.iter().filter(|r| r.kind() == *b"RG")
    }

    /// Iterates mutably over all `@RG` read group records.
    pub fn read_groups_mut(&mut self) -> impl Iterator<Item = &mut HeaderRecord> {
        self.records.iter_mut().filter(|r| r.kind() == *b"RG")
    }

    /// Returns the first `@RG` record whose `ID` is `id`.
    pub fn read_group(&self, id: &[u8]) -> Option<&HeaderRecord> {
        self.read_groups().find(|r| r.get(b"ID") == Some(id))
    }

    /// Returns the first `@RG` record whose `ID` is `id`, mutably.
    pub fn read_group_mut(&mut self, id: &[u8]) -> Option<&mut HeaderRecord> {
        self.read_groups_mut().find(|r| r.get(b"ID") == Some(id))
    }

    /// Appends an `@RG` line with `ID:id` followed by `fields` in order.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `id` is empty, a read group with this `ID`
    /// exists, or `fields` contains `ID`.
    pub fn add_read_group(
        &mut self,
        id: impl Into<Vec<u8>>,
        fields: impl IntoIterator<Item = ([u8; 2], Vec<u8>)>,
    ) -> io::Result<()> {
        let id = id.into();
        let invalid = |msg: String| io::Error::new(io::ErrorKind::InvalidInput, msg);
        if id.is_empty() {
            return Err(invalid("read group ID is empty".to_owned()));
        }
        if self.read_group(&id).is_some() {
            return Err(invalid(format!(
                "duplicate @RG ID:{}",
                String::from_utf8_lossy(&id)
            )));
        }
        let mut all = vec![(*b"ID", id)];
        for (tag, value) in fields {
            if tag == *b"ID" {
                return Err(invalid("read group fields repeat ID".to_owned()));
            }
            all.push((tag, value));
        }
        self.records.push(HeaderRecord::Fields {
            kind: *b"RG",
            fields: all,
        });
        Ok(())
    }

    /// Appends an `@CO` comment line. The text is not validated, so text with a line break
    /// yields invalid SAM text.
    pub fn add_comment(&mut self, text: impl Into<Vec<u8>>) {
        self.records.push(HeaderRecord::Comment(text.into()));
    }

    /// Iterates over all `@PG` program records.
    pub fn programs(&self) -> impl Iterator<Item = &HeaderRecord> {
        self.records.iter().filter(|r| r.kind() == *b"PG")
    }

    /// Appends `@PG` records for a program run on this file, with fields in the order `ID`,
    /// `PN`, `PP`, `VN`, `CL`, and returns the records added.
    ///
    /// As htslib does, one record is added per leaf of the existing `@PG` chains (a program
    /// whose `ID` no `PP` names), in header order, each with `PP` set to its leaf; a header
    /// without `@PG` records gets one record without `PP`. Each `ID` is `base_id`, or
    /// `base_id.N` with the smallest `N >= 1` not already used.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `base_id` is empty, and
    /// [`io::ErrorKind::InvalidData`] if the existing records do not form valid chains: two `@PG`
    /// records share an `ID`, a `PP` names no `@PG` record, or `PP` links form a cycle. The header
    /// is unchanged on error, so a caller can warn and keep the header as it is, or add a record
    /// without `PP` with [`push_record`](Self::push_record).
    pub fn push_program(
        &mut self,
        base_id: &[u8],
        name: Option<&[u8]>,
        version: Option<&[u8]>,
        command_line: Option<&[u8]>,
    ) -> io::Result<Vec<AddedProgram>> {
        if base_id.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "program base ID is empty",
            ));
        }
        let broken = |msg: String| io::Error::new(io::ErrorKind::InvalidData, msg);
        let lossy = |b: &[u8]| String::from_utf8_lossy(b).into_owned();

        // `ID` -> `PP` of every `@PG` record with an `ID`, in header order.
        let mut chain: Vec<(&[u8], Option<&[u8]>)> = Vec::new();
        let mut previous: HashMap<&[u8], Option<&[u8]>> = HashMap::new();
        for pg in self.programs() {
            let Some(id) = pg.get(b"ID") else { continue };
            let pp = pg.get(b"PP");
            if previous.insert(id, pp).is_some() {
                return Err(broken(format!("duplicate @PG ID:{}", lossy(id))));
            }
            chain.push((id, pp));
        }
        for &(start, _) in &chain {
            let mut seen = HashSet::new();
            let mut id = start;
            while let Some(pp) = previous[id] {
                if !seen.insert(id) {
                    return Err(broken(format!(
                        "@PG PP chain from ID:{} forms a cycle",
                        lossy(start)
                    )));
                }
                if !previous.contains_key(pp) {
                    return Err(broken(format!(
                        "@PG ID:{} has PP:{}, which names no @PG record",
                        lossy(id),
                        lossy(pp)
                    )));
                }
                id = pp;
            }
        }
        let referenced: HashSet<&[u8]> = chain.iter().filter_map(|&(_, pp)| pp).collect();
        let leaves: Vec<Option<Vec<u8>>> = if chain.is_empty() {
            vec![None]
        } else {
            chain
                .iter()
                .filter(|(id, _)| !referenced.contains(id))
                .map(|(id, _)| Some(id.to_vec()))
                .collect()
        };
        let mut used: HashSet<Vec<u8>> = chain.iter().map(|(id, _)| id.to_vec()).collect();

        let mut added = Vec::with_capacity(leaves.len());
        let mut suffix = 1usize;
        for leaf in leaves {
            let mut id = base_id.to_vec();
            while used.contains(&id) {
                id.truncate(base_id.len());
                id.push(b'.');
                id.extend_from_slice(suffix.to_string().as_bytes());
                suffix += 1;
            }
            used.insert(id.clone());
            let mut fields = vec![(*b"ID", id.clone())];
            if let Some(pn) = name {
                fields.push((*b"PN", pn.to_vec()));
            }
            if let Some(pp) = &leaf {
                fields.push((*b"PP", pp.clone()));
            }
            if let Some(vn) = version {
                fields.push((*b"VN", vn.to_vec()));
            }
            if let Some(cl) = command_line {
                fields.push((*b"CL", cl.to_vec()));
            }
            self.records.push(HeaderRecord::Fields {
                kind: *b"PG",
                fields,
            });
            added.push(AddedProgram {
                id,
                previous_id: leaf,
            });
        }
        Ok(added)
    }

    /// Serializes the header as SAM text, one line per record, each terminated by `\n`.
    pub fn to_sam_text(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(self.records.len() * 64);
        for rec in &self.records {
            match rec {
                HeaderRecord::Fields { kind, fields } => {
                    out.push(b'@');
                    out.extend_from_slice(kind);
                    for (k, v) in fields {
                        out.push(b'\t');
                        out.extend_from_slice(k);
                        out.push(b':');
                        out.extend_from_slice(v);
                    }
                    out.push(b'\n');
                },
                HeaderRecord::Comment(text) => {
                    out.extend_from_slice(b"@CO\t");
                    out.extend_from_slice(text);
                    out.push(b'\n');
                },
            }
        }
        out
    }

    /// Reads a `.dict` sequence dictionary (SAM `@HD` and `@SQ` header text, as produced by
    /// Picard `CreateSequenceDictionary` and `samtools dict`) from `reader`.
    ///
    /// All `@SQ` fields (including `SN`, `LN`, `M5`, `UR`, `AS`, `SP`, and any extra tags) are
    /// preserved in [`records`](Self::records), and [`references`](Self::references) is populated
    /// in line order. Empty lines and `@CO` comment lines are accepted.
    ///
    /// # Example
    ///
    /// ```
    /// use std::io::Cursor;
    ///
    /// use okazaki_sam::Header;
    ///
    /// let dict = b"@HD\tVN:1.6\tSO:unsorted\n\
    ///              @SQ\tSN:chr1\tLN:1000\tM5:d41d8cd98f00b204e9800998ecf8427e\tAS:GRCh38\n";
    /// let header = Header::read_dict(Cursor::new(&dict[..]))?;
    /// assert_eq!(header.references().len(), 1);
    /// assert_eq!(header.references()[0].name, b"chr1");
    /// assert_eq!(header.references()[0].length, 1000);
    /// assert_eq!(
    ///     header.reference_sequence_record(0).unwrap().get(b"AS"),
    ///     Some(&b"GRCh38"[..])
    /// );
    /// # Ok::<(), std::io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the input is not valid SAM header text, contains
    /// duplicate `@HD` lines, contains a record kind other than `@HD`, `@SQ`, or `@CO`, or has an
    /// invalid or duplicate `@SQ` entry; and any I/O error from `reader`.
    pub fn read_dict<R: Read>(mut reader: R) -> io::Result<Self> {
        let mut raw = Vec::new();
        reader.read_to_end(&mut raw)?;
        let header = Self::parse_sam_text(&raw)?;
        let mut seen_hd = false;
        for rec in &header.records {
            match &rec.kind() {
                b"HD" => {
                    if seen_hd {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "duplicate @HD line in sequence dictionary",
                        ));
                    }
                    seen_hd = true;
                },
                b"SQ" | b"CO" => {},
                other => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "unexpected @{} record in sequence dictionary",
                            String::from_utf8_lossy(other)
                        ),
                    ));
                },
            }
        }
        Ok(header)
    }

    /// Reads a `.dict` sequence dictionary from `path`; see [`read_dict`](Self::read_dict).
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened, or any error listed for
    /// [`read_dict`](Self::read_dict).
    pub fn read_dict_from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        Self::read_dict(BufReader::new(File::open(path)?))
    }

    /// Writes this header's sequence dictionary (`@HD` and `@SQ` lines) in `.dict` format to
    /// `writer`.
    ///
    /// If the header contains an `@HD` record it is written verbatim as the first line; otherwise
    /// `@HD\tVN:1.6` is written. Every `@SQ` record is then written in order with all of its
    /// fields (`SN`, `LN`, `M5`, `UR`, `AS`, `SP`, and any extra tags) preserved. Non-dictionary
    /// lines (`@RG`, `@PG`, `@CO`) are omitted.
    ///
    /// # Example
    ///
    /// ```
    /// use okazaki_sam::Header;
    ///
    /// let mut header = Header::new();
    /// header.add_reference("chr1", 5000)?;
    /// header.set_reference_sequence_field(0, *b"AS", b"GRCh38")?;
    ///
    /// let mut out = Vec::new();
    /// header.write_dict(&mut out)?;
    /// assert_eq!(out, b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:5000\tAS:GRCh38\n");
    /// # Ok::<(), std::io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if any reference length is outside
    /// `1..=2147483647`, and any I/O error from `writer`.
    pub fn write_dict<W: Write>(&self, mut writer: W) -> io::Result<()> {
        for r in &self.references {
            if r.length == 0 || r.length > i32::MAX as u32 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "reference {} length {} is outside 1..=2147483647",
                        String::from_utf8_lossy(&r.name),
                        r.length
                    ),
                ));
            }
        }
        let mut out = Vec::with_capacity(64 + self.references.len() * 64);
        match self.hd() {
            Some(HeaderRecord::Fields { kind, fields }) => {
                out.push(b'@');
                out.extend_from_slice(kind);
                for (k, v) in fields {
                    out.push(b'\t');
                    out.extend_from_slice(k);
                    out.push(b':');
                    out.extend_from_slice(v);
                }
                out.push(b'\n');
            },
            _ => out.extend_from_slice(b"@HD\tVN:1.6\n"),
        }
        for rec in &self.records {
            if let HeaderRecord::Fields { kind, fields } = rec
                && kind == b"SQ"
            {
                out.extend_from_slice(b"@SQ");
                for (k, v) in fields {
                    out.push(b'\t');
                    out.extend_from_slice(k);
                    out.push(b':');
                    out.extend_from_slice(v);
                }
                out.push(b'\n');
            }
        }
        writer.write_all(&out)
    }

    /// Writes this header's sequence dictionary in `.dict` format to `path`; see
    /// [`write_dict`](Self::write_dict).
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be created, or any error listed for
    /// [`write_dict`](Self::write_dict).
    pub fn write_dict_to_path(&self, path: impl AsRef<Path>) -> io::Result<()> {
        let mut writer = BufWriter::new(File::create(path)?);
        self.write_dict(&mut writer)?;
        writer.flush()
    }
}
