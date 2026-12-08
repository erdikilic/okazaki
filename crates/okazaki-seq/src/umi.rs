//! UMI and barcode extraction with fgbio read structures, and moving the UMI into the read name.
//!
//! A [`ReadStructure`] describes the layout of a read in fgbio syntax: segments of
//! `<length><kind>`, where the kind is `T` (template), `B` (sample barcode), `M` (molecular
//! barcode, the UMI), `C` (cell barcode) or `S` (skipped bases), and one length may be `+` for
//! "the rest of the read". `8M+T` is an 8-base UMI followed by the template; `8B12M+T` adds a
//! sample barcode in front; `+T8M` takes the UMI from the 3' end.
//!
//! [`UmiExtractor`] applies one structure per read (or one per mate) and returns a new record
//! whose sequence and qualities hold only the template bases and whose name carries the barcodes,
//! in the style of `umi_tools extract`, fastp `--umi`, or SAM tags for `samtools import -T` and
//! `bwa mem -C` (the fgbio `RX`/`QX` convention).
//!
//! # Examples
//!
//! ```
//! use okazaki_seq::umi::{ReadStructure, UmiExtractor, UmiStyle};
//!
//! let structure: ReadStructure = "4M+T".parse()?;
//! let extractor = UmiExtractor::new(structure);
//! let out = extractor.extract(b"read1 1:N:0:ACGT", b"ACGTTTGGCCAA", Some(b"ABCDEFGHIJKL"))?;
//! assert_eq!(out.name, b"read1_ACGT 1:N:0:ACGT");
//! assert_eq!(out.seq, b"TTGGCCAA");
//! assert_eq!(out.qual.as_deref(), Some(&b"EFGHIJKL"[..]));
//!
//! let tags = UmiExtractor::new("4M+T".parse()?).style(UmiStyle::SamTags);
//! let out = tags.extract(b"read1 1:N:0:ACGT", b"ACGTTTGGCCAA", Some(b"ABCDEFGHIJKL"))?;
//! assert_eq!(out.name, b"read1\tRX:Z:ACGT\tQX:Z:ABCD");
//! # Ok::<(), okazaki_seq::umi::UmiError>(())
//! ```

use std::fmt;
use std::ops::Range;
use std::str::FromStr;

/// The kind of bases a [`ReadSegment`] holds, with fgbio's one-letter codes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum SegmentKind {
    /// `T`: template bases, kept in the output read.
    Template,
    /// `B`: sample barcode.
    SampleBarcode,
    /// `M`: molecular barcode (UMI).
    MolecularBarcode,
    /// `C`: cell barcode.
    CellBarcode,
    /// `S`: bases that are removed and discarded.
    Skip,
}

impl SegmentKind {
    /// Returns the fgbio code of the kind (`T`, `B`, `M`, `C` or `S`).
    #[must_use]
    pub const fn code(self) -> char {
        match self {
            Self::Template => 'T',
            Self::SampleBarcode => 'B',
            Self::MolecularBarcode => 'M',
            Self::CellBarcode => 'C',
            Self::Skip => 'S',
        }
    }

    /// Returns the kind of an fgbio code (case-insensitive), or `None` for another character.
    #[must_use]
    pub const fn from_code(code: char) -> Option<Self> {
        match code.to_ascii_uppercase() {
            'T' => Some(Self::Template),
            'B' => Some(Self::SampleBarcode),
            'M' => Some(Self::MolecularBarcode),
            'C' => Some(Self::CellBarcode),
            'S' => Some(Self::Skip),
            _ => None,
        }
    }
}

/// One `<length><kind>` segment of a [`ReadStructure`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct ReadSegment {
    len: Option<usize>,
    kind: SegmentKind,
}

impl ReadSegment {
    /// Creates a segment of `len` bases, or of the rest of the read when `len` is `None` (`+`).
    #[must_use]
    pub const fn new(len: Option<usize>, kind: SegmentKind) -> Self {
        Self { len, kind }
    }

    /// The fixed length, or `None` for the indefinite (`+`) segment.
    #[must_use]
    pub const fn length(&self) -> Option<usize> {
        self.len
    }

    /// The kind of bases in the segment.
    #[must_use]
    pub const fn kind(&self) -> SegmentKind {
        self.kind
    }
}

impl fmt::Display for ReadSegment {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.len {
            Some(len) => write!(f, "{len}{}", self.kind.code()),
            None => write!(f, "+{}", self.kind.code()),
        }
    }
}

/// An error parsing a read structure or extracting a read with it.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum UmiError {
    /// The read structure or pattern has no segments.
    Empty,
    /// The read structure string is malformed at byte `position`.
    Syntax {
        /// The structure string as given.
        structure: String,
        /// Byte offset of the problem.
        position: usize,
    },
    /// A segment has length 0.
    ZeroLength,
    /// More than one segment has the indefinite length `+`.
    MultipleIndefinite,
    /// The fixed segment lengths sum to more than [`usize::MAX`].
    LengthOverflow,
    /// The read length does not fit the structure: shorter than `expected`, or for a structure
    /// without `+`, different from `expected`.
    ReadLength {
        /// Length of the read.
        len: usize,
        /// Length the structure requires (the minimum when it has a `+` segment).
        expected: usize,
    },
    /// The quality string length differs from the sequence length.
    QualityLength {
        /// Sequence length.
        seq: usize,
        /// Quality length.
        qual: usize,
    },
}

impl fmt::Display for UmiError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => f.write_str("read structure has no segments"),
            Self::Syntax {
                structure,
                position,
            } => write!(
                f,
                "invalid read structure {structure:?} at position {position}"
            ),
            Self::ZeroLength => f.write_str("read structure has a zero-length segment"),
            Self::MultipleIndefinite => {
                f.write_str("read structure has more than one indefinite-length (+) segment")
            },
            Self::LengthOverflow => {
                f.write_str("read structure fixed segment lengths exceed usize::MAX")
            },
            Self::ReadLength { len, expected } => write!(
                f,
                "read length {len} does not fit the read structure (needs {expected})"
            ),
            Self::QualityLength { seq, qual } => write!(
                f,
                "sequence length {seq} differs from quality length {qual}"
            ),
        }
    }
}

impl std::error::Error for UmiError {}

/// The layout of a read as fgbio read-structure segments (`8M+T`, `8B12M+T`, `+T8M`).
///
/// Parsing follows fgbio's `ReadStructure`: whitespace is ignored, codes are case-insensitive,
/// lengths are positive, and at most one segment has the indefinite length `+`, which may
/// appear anywhere. Segments before the `+` are taken from the 5' end and segments after it from
/// the 3' end. A structure without `+` requires reads of exactly its length; one with `+`
/// requires at least the sum of its fixed lengths.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct ReadStructure {
    segments: Vec<ReadSegment>,
    plus: Option<usize>,
    fixed_len: usize,
}

impl ReadStructure {
    /// Creates a read structure from its segments.
    ///
    /// # Errors
    ///
    /// Returns [`UmiError::Empty`] without segments, [`UmiError::ZeroLength`] for a segment of
    /// length 0, [`UmiError::MultipleIndefinite`] for more than one `+` segment, and
    /// [`UmiError::LengthOverflow`] if the fixed segment lengths sum past [`usize::MAX`].
    pub fn new(segments: Vec<ReadSegment>) -> Result<Self, UmiError> {
        if segments.is_empty() {
            return Err(UmiError::Empty);
        }
        if segments.iter().any(|s| s.len == Some(0)) {
            return Err(UmiError::ZeroLength);
        }
        let mut plus = None;
        let mut fixed_len = 0usize;
        for (i, s) in segments.iter().enumerate() {
            match s.len {
                Some(len) => {
                    fixed_len = fixed_len.checked_add(len).ok_or(UmiError::LengthOverflow)?;
                },
                None if plus.is_some() => return Err(UmiError::MultipleIndefinite),
                None => plus = Some(i),
            }
        }
        Ok(Self {
            segments,
            plus,
            fixed_len,
        })
    }

    /// Converts a `umi_tools extract --extract-method=string` pattern to a read structure.
    ///
    /// `N` bases are the UMI, `C` bases the cell barcode and `X` bases stay in the read; the
    /// rest of the read follows as template, so `NNNNXX` is `4M2T+T`.
    ///
    /// # Errors
    ///
    /// Returns [`UmiError::Empty`] for an empty pattern and [`UmiError::Syntax`] for any other
    /// character.
    pub fn from_umi_tools_pattern(pattern: &str) -> Result<Self, UmiError> {
        let mut segments: Vec<ReadSegment> = Vec::new();
        for (position, c) in pattern.char_indices() {
            let kind = match c {
                'N' => SegmentKind::MolecularBarcode,
                'C' => SegmentKind::CellBarcode,
                'X' => SegmentKind::Template,
                _ => {
                    return Err(UmiError::Syntax {
                        structure: pattern.to_owned(),
                        position,
                    });
                },
            };
            match segments.last_mut() {
                Some(last) if last.kind == kind => {
                    last.len = last.len.map(|l| l + 1);
                },
                _ => segments.push(ReadSegment::new(Some(1), kind)),
            }
        }
        if segments.is_empty() {
            return Err(UmiError::Empty);
        }
        segments.push(ReadSegment::new(None, SegmentKind::Template));
        Self::new(segments)
    }

    /// The segments, in read order.
    #[must_use]
    pub fn segments(&self) -> &[ReadSegment] {
        &self.segments
    }

    /// Returns `true` if no segment has the indefinite length `+`.
    #[must_use]
    pub fn has_fixed_length(&self) -> bool {
        self.plus.is_none()
    }

    /// The sum of the fixed segment lengths: the exact read length for a structure without `+`,
    /// the minimum otherwise.
    #[must_use]
    pub fn fixed_len(&self) -> usize {
        self.fixed_len
    }

    /// Resolves the segments on a read of `read_len` bases, returning each segment's kind and
    /// half-open range, skipped segments included.
    ///
    /// # Errors
    ///
    /// Returns [`UmiError::ReadLength`] if the read does not fit the structure.
    pub fn spans(&self, read_len: usize) -> Result<Vec<(SegmentKind, Range<usize>)>, UmiError> {
        let fits = match self.plus {
            Some(_) => read_len >= self.fixed_len,
            None => read_len == self.fixed_len,
        };
        if !fits {
            return Err(UmiError::ReadLength {
                len: read_len,
                expected: self.fixed_len,
            });
        }
        let plus_len = read_len - self.fixed_len;
        let mut start = 0usize;
        Ok(self
            .segments
            .iter()
            .map(|s| {
                let len = s.len.unwrap_or(plus_len);
                let span = start..start + len;
                start += len;
                (s.kind, span)
            })
            .collect())
    }

    /// Splits a read into its segments.
    ///
    /// # Errors
    ///
    /// Returns [`UmiError::QualityLength`] if `qual` differs in length from `seq`, and
    /// [`UmiError::ReadLength`] if the read does not fit the structure.
    pub fn extract<'a>(
        &self,
        seq: &'a [u8],
        qual: Option<&'a [u8]>,
    ) -> Result<ExtractedRead<'a>, UmiError> {
        if let Some(q) = qual
            && q.len() != seq.len()
        {
            return Err(UmiError::QualityLength {
                seq: seq.len(),
                qual: q.len(),
            });
        }
        Ok(ExtractedRead {
            seq,
            qual,
            spans: self.spans(seq.len())?,
        })
    }
}

impl FromStr for ReadStructure {
    type Err = UmiError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let syntax = |position| UmiError::Syntax {
            structure: s.to_owned(),
            position,
        };
        let mut segments = Vec::new();
        let mut chars = s
            .char_indices()
            .filter(|(_, c)| !c.is_whitespace())
            .peekable();
        while let Some((position, c)) = chars.next() {
            let len = if c == '+' {
                None
            } else if let Some(d) = c.to_digit(10) {
                let mut len = d as usize;
                while let Some(&(p, c)) = chars.peek() {
                    let Some(d) = c.to_digit(10) else {
                        break;
                    };
                    len = len
                        .checked_mul(10)
                        .and_then(|l| l.checked_add(d as usize))
                        .ok_or_else(|| syntax(p))?;
                    chars.next();
                }
                Some(len)
            } else {
                return Err(syntax(position));
            };
            let (p, code) = chars.next().ok_or_else(|| syntax(s.len()))?;
            let kind = SegmentKind::from_code(code).ok_or_else(|| syntax(p))?;
            segments.push(ReadSegment::new(len, kind));
        }
        Self::new(segments)
    }
}

impl fmt::Display for ReadStructure {
    /// Formats the structure in fgbio syntax, so that it parses back.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for s in &self.segments {
            write!(f, "{s}")?;
        }
        Ok(())
    }
}

/// A read split into the segments of a [`ReadStructure`], borrowing the original buffers.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExtractedRead<'a> {
    seq: &'a [u8],
    qual: Option<&'a [u8]>,
    spans: Vec<(SegmentKind, Range<usize>)>,
}

impl<'a> ExtractedRead<'a> {
    /// Each segment's kind and half-open range in the original read, skipped segments included.
    #[must_use]
    pub fn spans(&self) -> &[(SegmentKind, Range<usize>)] {
        &self.spans
    }

    /// The `(bases, qualities)` of every segment of `kind`, in read order.
    pub fn segments(
        &self,
        kind: SegmentKind,
    ) -> impl Iterator<Item = (&'a [u8], Option<&'a [u8]>)> + '_ {
        let (seq, qual) = (self.seq, self.qual);
        self.spans
            .iter()
            .filter(move |(k, _)| *k == kind)
            .map(move |(_, r)| (&seq[r.clone()], qual.map(|q| &q[r.clone()])))
    }

    /// The bases of every segment of `kind`, concatenated.
    #[must_use]
    pub fn bases(&self, kind: SegmentKind) -> Vec<u8> {
        self.segments(kind).flat_map(|(s, _)| s).copied().collect()
    }

    /// The qualities of every segment of `kind`, concatenated, or `None` without qualities.
    #[must_use]
    pub fn quals(&self, kind: SegmentKind) -> Option<Vec<u8>> {
        self.qual?;
        Some(
            self.segments(kind)
                .flat_map(|(_, q)| q.unwrap_or_default())
                .copied()
                .collect(),
        )
    }
}

/// Where [`UmiExtractor`] writes the barcodes in the read name.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[non_exhaustive]
pub enum UmiStyle {
    /// `umi_tools extract`: `_UMI` is appended to the first word of the name (`_CELL_UMI` with a
    /// cell barcode) and the comment is kept. UMIs of both mates are concatenated, and a `/1` or
    /// `/2` suffix is dropped from pairs so both mates share one name, as with
    /// `umi_tools extract --ignore-read-pair-suffixes`.
    #[default]
    UmiTools,
    /// fastp `--umi`: `:UMI` is appended to the first word of the name and the comment is kept.
    /// UMIs of both mates are joined with `_`. Cell barcodes are not written. The `:` and an
    /// optional prefix written as `PREFIX_` before the UMI are set with
    /// [`UmiExtractor::umi_delimiter`] and [`UmiExtractor::umi_prefix`], as fastp's
    /// `--umi_delim` and `--umi_prefix`.
    Fastp,
    /// SAM tags for `samtools import -T` and `bwa mem -C`: the comment is replaced by
    /// tab-separated `RX:Z:` (UMI) and `QX:Z:` (its qualities), `BC:Z:`/`QT:Z:` (sample barcode)
    /// and `CB:Z:`/`CY:Z:` (cell barcode) tags. Several segments, within a read or across mates,
    /// are joined with `-` in the base tags and with a space in the quality tags, as in fgbio
    /// and the SAM tag specification; an empty segment still takes its place, so an empty `+M`
    /// next to `ACG` gives `RX:Z:-ACG` and `QX:Z: 123`. A tag whose segments are all absent, or
    /// a single empty segment, is omitted. As in fgbio, the read ID
    /// ends at the first space or tab and loses a `/1` or `/2` suffix. A read with no template
    /// bases left gets an empty sequence (fgbio writes a single `N`).
    SamTags,
}

/// A read given to [`UmiExtractor::extract_pair`], borrowing its name (the FASTQ header without
/// `@`), bases and qualities.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct UmiRead<'a> {
    /// The read name, including the comment.
    pub name: &'a [u8],
    /// The bases.
    pub seq: &'a [u8],
    /// The qualities, if any.
    pub qual: Option<&'a [u8]>,
}

impl<'a> UmiRead<'a> {
    /// Creates a read from its name, bases and qualities.
    #[must_use]
    pub const fn new(name: &'a [u8], seq: &'a [u8], qual: Option<&'a [u8]>) -> Self {
        Self { name, seq, qual }
    }
}

impl<'a> From<&'a UmiRecord> for UmiRead<'a> {
    fn from(rec: &'a UmiRecord) -> Self {
        Self::new(&rec.name, &rec.seq, rec.qual.as_deref())
    }
}

/// A record produced by [`UmiExtractor`]: the template bases and the rewritten name.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
#[non_exhaustive]
pub struct UmiRecord {
    /// The read name (FASTQ header without `@`), including the comment.
    pub name: Vec<u8>,
    /// The template bases.
    pub seq: Vec<u8>,
    /// The template qualities, when the input had qualities.
    pub qual: Option<Vec<u8>>,
}

/// Extracts UMIs and barcodes with a read structure per mate and moves them into the read name.
///
/// Sample-barcode and skipped bases are removed from the read like the UMI; only the
/// [`UmiStyle::SamTags`] style records the sample barcode. In the [`UmiStyle::UmiTools`] and
/// [`UmiStyle::Fastp`] styles a read pair without UMI bases (and, for `umi_tools`, without cell
/// barcode bases) keeps its names, as fastp does; `umi_tools` rejects such patterns.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UmiExtractor {
    read1: ReadStructure,
    read2: Option<ReadStructure>,
    style: UmiStyle,
    /// Bytes written before the UMI in the fastp style.
    delimiter: Vec<u8>,
    /// Prefix written as `PREFIX_` before the UMI in the fastp style.
    prefix: Vec<u8>,
}

impl UmiExtractor {
    /// Creates an extractor applying `read1` to single reads and to the first mate, in the
    /// [`UmiStyle::UmiTools`] style. The second mate is template only (`+T`) unless
    /// [`read2`](Self::read2) sets its structure.
    #[must_use]
    pub fn new(read1: ReadStructure) -> Self {
        Self {
            read1,
            read2: None,
            style: UmiStyle::default(),
            delimiter: b":".to_vec(),
            prefix: Vec::new(),
        }
    }

    /// Sets the read structure of the second mate.
    #[must_use]
    pub fn read2(mut self, read2: ReadStructure) -> Self {
        self.read2 = Some(read2);
        self
    }

    /// Sets where the barcodes are written in the name.
    #[must_use]
    pub fn style(mut self, style: UmiStyle) -> Self {
        self.style = style;
        self
    }

    /// Sets the bytes written between the read ID and the UMI in the [`UmiStyle::Fastp`] style
    /// (default `:`), as fastp `--umi_delim` does.
    #[must_use]
    pub fn umi_delimiter(mut self, delimiter: impl AsRef<[u8]>) -> Self {
        self.delimiter = delimiter.as_ref().to_vec();
        self
    }

    /// Sets a prefix written as `PREFIX_` before the UMI in the [`UmiStyle::Fastp`] style (none
    /// by default, and an empty prefix writes none), as fastp `--umi_prefix` does: `r1:UMI_ACGT`.
    #[must_use]
    pub fn umi_prefix(mut self, prefix: impl AsRef<[u8]>) -> Self {
        self.prefix = prefix.as_ref().to_vec();
        self
    }

    /// Extracts the barcodes of a single read; `name` is the FASTQ header without `@`.
    ///
    /// # Errors
    ///
    /// Returns the errors of [`ReadStructure::extract`]; a read shorter than the structure is an
    /// error, as in `umi_tools extract` with a string pattern and in fgbio (fastp instead keeps
    /// such reads with a truncated UMI).
    pub fn extract(
        &self,
        name: &[u8],
        seq: &[u8],
        qual: Option<&[u8]>,
    ) -> Result<UmiRecord, UmiError> {
        let read = self.read1.extract(seq, qual)?;
        let reads = [&read];
        Ok(record(&read, self.rewrite_name(name, &reads)))
    }

    /// Extracts the barcodes of a read pair, writing the combined barcodes into both names.
    ///
    /// ```
    /// use okazaki_seq::umi::{UmiExtractor, UmiRead};
    ///
    /// let extractor = UmiExtractor::new("3M+T".parse()?);
    /// let (a, b) = extractor.extract_pair(
    ///     UmiRead::new(b"p 1:N", b"AACCGG", None),
    ///     UmiRead::new(b"p 2:N", b"TTGG", None),
    /// )?;
    /// assert_eq!(
    ///     (a.name.as_slice(), b.name.as_slice()),
    ///     (&b"p_AAC 1:N"[..], &b"p_AAC 2:N"[..])
    /// );
    /// # Ok::<(), okazaki_seq::umi::UmiError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns the errors of [`ReadStructure::extract`] for either mate.
    pub fn extract_pair(
        &self,
        read1: UmiRead<'_>,
        read2: UmiRead<'_>,
    ) -> Result<(UmiRecord, UmiRecord), UmiError> {
        let r1 = self.read1.extract(read1.seq, read1.qual)?;
        let r2 = match &self.read2 {
            Some(structure) => structure.extract(read2.seq, read2.qual)?,
            None => template_only(read2.seq, read2.qual)?,
        };
        let reads = [&r1, &r2];
        Ok((
            record(&r1, self.rewrite_name(read1.name, &reads)),
            record(&r2, self.rewrite_name(read2.name, &reads)),
        ))
    }
}

/// A whole read as template, for a mate without a read structure.
fn template_only<'a>(seq: &'a [u8], qual: Option<&'a [u8]>) -> Result<ExtractedRead<'a>, UmiError> {
    if let Some(q) = qual
        && q.len() != seq.len()
    {
        return Err(UmiError::QualityLength {
            seq: seq.len(),
            qual: q.len(),
        });
    }
    Ok(ExtractedRead {
        seq,
        qual,
        spans: vec![(SegmentKind::Template, 0..seq.len())],
    })
}

fn record(read: &ExtractedRead<'_>, name: Vec<u8>) -> UmiRecord {
    UmiRecord {
        name,
        seq: read.bases(SegmentKind::Template),
        qual: read.quals(SegmentKind::Template),
    }
}

/// Joins the per-segment byte strings of `kind` across `reads` with `sep`, empty segments
/// included, as fgbio does; `quals` selects the qualities instead of the bases.
fn join(reads: &[&ExtractedRead<'_>], kind: SegmentKind, quals: bool, sep: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    let mut first = true;
    for read in reads {
        for (s, q) in read.segments(kind) {
            let part = if quals { q.unwrap_or_default() } else { s };
            if !first {
                out.extend_from_slice(sep);
            }
            out.extend_from_slice(part);
            first = false;
        }
    }
    out
}

impl UmiExtractor {
    fn rewrite_name(&self, name: &[u8], reads: &[&ExtractedRead<'_>]) -> Vec<u8> {
        rewrite_name(name, reads, self.style, &self.delimiter, &self.prefix)
    }
}

fn rewrite_name(
    name: &[u8],
    reads: &[&ExtractedRead<'_>],
    style: UmiStyle,
    delimiter: &[u8],
    prefix: &[u8],
) -> Vec<u8> {
    // umi_tools and fastp end the read ID at the first space; fgbio, whose tags SamTags writes,
    // also ends it at a tab, so a header that already carries SAM tags is not copied.
    let split = match style {
        UmiStyle::SamTags => name.iter().position(|&b| b == b' ' || b == b'\t'),
        UmiStyle::UmiTools | UmiStyle::Fastp => name.iter().position(|&b| b == b' '),
    }
    .unwrap_or(name.len());
    let (mut id, comment) = name.split_at(split);
    // fgbio drops a `/1` or `/2` suffix; umi_tools drops it from pairs
    // (`--ignore-read-pair-suffixes`), so both mates get the same name.
    if style == UmiStyle::SamTags || (style == UmiStyle::UmiTools && reads.len() == 2) {
        id = okazaki_core::seq::strip_mate_suffix(id);
    }
    let mut out = id.to_vec();
    match style {
        UmiStyle::UmiTools => {
            let cell = join(reads, SegmentKind::CellBarcode, false, b"");
            let umi = join(reads, SegmentKind::MolecularBarcode, false, b"");
            if cell.is_empty() && umi.is_empty() {
                return name.to_vec();
            }
            out.push(b'_');
            if !cell.is_empty() {
                out.extend_from_slice(&cell);
                out.push(b'_');
            }
            out.extend_from_slice(&umi);
            out.extend_from_slice(comment);
        },
        UmiStyle::Fastp => {
            let per_read: Vec<Vec<u8>> = reads
                .iter()
                .map(|r| r.bases(SegmentKind::MolecularBarcode))
                .filter(|u| !u.is_empty())
                .collect();
            if per_read.is_empty() {
                return name.to_vec();
            }
            out.extend_from_slice(delimiter);
            if !prefix.is_empty() {
                out.extend_from_slice(prefix);
                out.push(b'_');
            }
            out.extend_from_slice(&per_read.join(&b'_'));
            out.extend_from_slice(comment);
        },
        UmiStyle::SamTags => {
            let has_qual = reads.iter().all(|r| r.qual.is_some());
            for (kind, tag, qual_tag) in [
                (SegmentKind::MolecularBarcode, b"RX", b"QX"),
                (SegmentKind::SampleBarcode, b"BC", b"QT"),
                (SegmentKind::CellBarcode, b"CB", b"CY"),
            ] {
                let bases = join(reads, kind, false, b"-");
                if bases.is_empty() {
                    continue;
                }
                out.push(b'\t');
                out.extend_from_slice(tag);
                out.extend_from_slice(b":Z:");
                out.extend_from_slice(&bases);
                if has_qual {
                    out.push(b'\t');
                    out.extend_from_slice(qual_tag);
                    out.extend_from_slice(b":Z:");
                    out.extend_from_slice(&join(reads, kind, true, b" "));
                }
            }
        },
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rs(s: &str) -> ReadStructure {
        s.parse().unwrap()
    }

    #[test]
    fn parses_fgbio_syntax() {
        let r = rs("8B12M+T");
        assert_eq!(r.to_string(), "8B12M+T");
        assert_eq!(r.fixed_len(), 20);
        assert!(!r.has_fixed_length());
        assert_eq!(rs(" 4m 2s + t ").to_string(), "4M2S+T");
        assert_eq!(rs("10T").to_string(), "10T");
        assert!(rs("10T").has_fixed_length());
        for (bad, err) in [
            ("", UmiError::Empty),
            ("0M+T", UmiError::ZeroLength),
            ("+M+T", UmiError::MultipleIndefinite),
        ] {
            assert_eq!(bad.parse::<ReadStructure>(), Err(err), "{bad}");
        }
        for bad in ["M", "8", "8X", "8M+", "99999999999999999999999M"] {
            assert!(
                matches!(bad.parse::<ReadStructure>(), Err(UmiError::Syntax { .. })),
                "{bad}"
            );
        }
    }

    #[test]
    fn resolves_spans_like_fgbio() {
        // fgbio: segments before `+` from the 5' end, after it from the 3' end.
        assert_eq!(
            rs("2M+T3S").spans(10).unwrap(),
            vec![
                (SegmentKind::MolecularBarcode, 0..2),
                (SegmentKind::Template, 2..7),
                (SegmentKind::Skip, 7..10)
            ]
        );
        assert_eq!(
            rs("2M+T").spans(2).unwrap()[1],
            (SegmentKind::Template, 2..2)
        );
        assert_eq!(
            rs("2M+T").spans(1),
            Err(UmiError::ReadLength {
                len: 1,
                expected: 2
            })
        );
        assert!(rs("2M3T").spans(6).is_err());
        assert!(rs("2M3T").spans(5).is_ok());
    }

    #[test]
    fn umi_tools_pattern_converts() {
        let r = ReadStructure::from_umi_tools_pattern("NNNNXXCC").unwrap();
        assert_eq!(r.to_string(), "4M2T2C+T");
        let ext = r.extract(b"AAAATTGGCCCC", None).unwrap();
        assert_eq!(ext.bases(SegmentKind::Template), b"TTCCCC");
        assert!(ReadStructure::from_umi_tools_pattern("NNA").is_err());
        assert_eq!(
            ReadStructure::from_umi_tools_pattern(""),
            Err(UmiError::Empty)
        );
    }

    #[test]
    fn rewrites_names_in_each_style() {
        let seq = b"ACGTGGTTCCAA";
        let qual = b"ABCDEFGHIJKL";
        let name = b"r1 1:N:0:X";
        let s = rs("2C2M+T");
        let tools = UmiExtractor::new(s.clone());
        let out = tools.extract(name, seq, Some(qual)).unwrap();
        // umi_tools: `_CELL_UMI` before the first space.
        assert_eq!(out.name, b"r1_AC_GT 1:N:0:X");
        assert_eq!(out.seq, b"GGTTCCAA");
        assert_eq!(out.qual.as_deref(), Some(&b"EFGHIJKL"[..]));

        let fastp = UmiExtractor::new(s).style(UmiStyle::Fastp);
        assert_eq!(
            fastp.extract(name, seq, None).unwrap().name,
            b"r1:GT 1:N:0:X"
        );

        let tags = UmiExtractor::new(rs("2B2M+T")).style(UmiStyle::SamTags);
        let out = tags.extract(name, seq, Some(qual)).unwrap();
        assert_eq!(out.name, b"r1\tRX:Z:GT\tQX:Z:CD\tBC:Z:AC\tQT:Z:AB");
        let out = tags.extract(b"r1", seq, None).unwrap();
        assert_eq!(out.name, b"r1\tRX:Z:GT\tBC:Z:AC");
        assert_eq!(out.qual, None);

        assert_eq!(
            tools.extract(name, seq, Some(b"AB")),
            Err(UmiError::QualityLength { seq: 12, qual: 2 })
        );
    }

    #[test]
    fn sam_tags_end_the_id_at_a_tab_and_drop_mate_suffixes() {
        let ex = UmiExtractor::new(rs("4M+T")).style(UmiStyle::SamTags);
        // A header that already carries tags is not copied, so RX appears once.
        let out = ex
            .extract(b"r1\tRX:Z:OLD", b"ACGTTTGG", Some(b"ABCDEFGH"))
            .unwrap();
        assert_eq!(out.name, b"r1\tRX:Z:ACGT\tQX:Z:ABCD");
        // fgbio drops `/1` from single-end names too.
        let out = ex
            .extract(b"r2/1 c", b"ACGTTTGG", Some(b"ABCDEFGH"))
            .unwrap();
        assert_eq!(out.name, b"r2\tRX:Z:ACGT\tQX:Z:ABCD");
        // umi_tools keeps a single-end `/1` and splits on spaces only.
        let tools = UmiExtractor::new(rs("4M+T"));
        let out = tools.extract(b"r2/1 c", b"ACGTTTGG", None).unwrap();
        assert_eq!(out.name, b"r2/1_ACGT c");
    }

    #[test]
    fn paired_reads_share_the_combined_umi() {
        let r1 = UmiRead::new(b"p/1", b"AACCGGTT", Some(b"12345678"));
        let r2 = UmiRead::new(b"p/2 x", b"TTGGCCAA", Some(b"abcdefgh"));
        let ex = UmiExtractor::new(rs("3M+T")).read2(rs("2M+T"));
        let (a, b) = ex.extract_pair(r1, r2).unwrap();
        assert_eq!(a.name, b"p_AACTT");
        assert_eq!(b.name, b"p_AACTT x");
        assert_eq!(
            (a.seq.as_slice(), b.seq.as_slice()),
            (&b"CGGTT"[..], &b"GGCCAA"[..])
        );

        let (a, b) = ex
            .clone()
            .style(UmiStyle::Fastp)
            .extract_pair(r1, r2)
            .unwrap();
        assert_eq!(
            (a.name.as_slice(), b.name.as_slice()),
            (&b"p/1:AAC_TT"[..], &b"p/2:AAC_TT x"[..])
        );

        let (a, _) = ex.style(UmiStyle::SamTags).extract_pair(r1, r2).unwrap();
        assert_eq!(a.name, b"p\tRX:Z:AAC-TT\tQX:Z:123 ab");

        // Without a read-2 structure the mate is template only.
        let (_, b) = UmiExtractor::new(rs("3M+T")).extract_pair(r1, r2).unwrap();
        assert_eq!(b.seq, b"TTGGCCAA");
        assert_eq!(b.name, b"p_AAC x");
        let bad = UmiRead::new(b"q", b"ACGT", Some(b"II"));
        assert_eq!(
            UmiExtractor::new(rs("3M+T")).extract_pair(r1, bad),
            Err(UmiError::QualityLength { seq: 4, qual: 2 })
        );
    }

    /// fastp `--umi_delim` and `--umi_prefix` (`umiprocessor.cpp` `addUmiToName`), and a structure
    /// without UMI bases, which leaves the name as it is.
    #[test]
    fn fastp_delimiter_prefix_and_empty_umi() {
        let fastp = UmiExtractor::new(rs("4M+T")).style(UmiStyle::Fastp);
        let out = fastp.extract(b"r1 c", b"ACGTTT", None).unwrap();
        assert_eq!(out.name, b"r1:ACGT c");
        let out = fastp
            .clone()
            .umi_prefix("UMI")
            .extract(b"r1 c", b"ACGTTT", None)
            .unwrap();
        assert_eq!(out.name, b"r1:UMI_ACGT c");
        let out = fastp
            .umi_delimiter("#")
            .extract(b"r1", b"ACGTTT", None)
            .unwrap();
        assert_eq!(out.name, b"r1#ACGT");

        for style in [UmiStyle::UmiTools, UmiStyle::Fastp] {
            let ex = UmiExtractor::new(rs("2B+T")).style(style);
            let out = ex.extract(b"r1 c", b"ACGTTT", None).unwrap();
            assert_eq!(out.name, b"r1 c", "{style:?}");
            assert_eq!(out.seq, b"GTTT");
        }
    }

    #[test]
    fn sam_tags_keep_empty_umi_segments_like_fgbio() {
        // A 0-length trailing +M segment still takes its place, as in fgbio FastqToBam.
        let single = UmiExtractor::new(rs("2M4T+M")).style(UmiStyle::SamTags);
        let out = single.extract(b"r1", b"ACGTAC", Some(b"123456")).unwrap();
        assert_eq!(out.name, b"r1\tRX:Z:AC-\tQX:Z:12 ");

        // Mate 1 has an empty +M segment and mate 2 a 3-base UMI.
        let paired = UmiExtractor::new(rs("4T+M"))
            .read2(rs("3M+T"))
            .style(UmiStyle::SamTags);
        let r1 = UmiRead::new(b"p/1", b"TTTT", Some(b"IIII"));
        let r2 = UmiRead::new(b"p/2", b"ACGAAAA", Some(b"1235555"));
        let (a, b) = paired.extract_pair(r1, r2).unwrap();
        assert_eq!(a.name, b"p\tRX:Z:-ACG\tQX:Z: 123");
        assert_eq!(b.name, b"p\tRX:Z:-ACG\tQX:Z: 123");

        // Both mates empty: fgbio writes `RX:Z:-`.
        let both_empty = UmiExtractor::new(rs("4T+M"))
            .read2(rs("4T+M"))
            .style(UmiStyle::SamTags);
        let r2_short = UmiRead::new(b"p/2", b"AAAA", Some(b"JJJJ"));
        let (a, _) = both_empty.extract_pair(r1, r2_short).unwrap();
        assert!(a.name.starts_with(b"p\tRX:Z:-\tQX:Z:"));
    }

    #[test]
    fn read_structure_rejects_fixed_length_overflow() {
        let err = ReadStructure::new(vec![
            ReadSegment::new(Some(usize::MAX), SegmentKind::MolecularBarcode),
            ReadSegment::new(Some(1), SegmentKind::Template),
        ])
        .unwrap_err();
        assert_eq!(err, UmiError::LengthOverflow);
    }
}
