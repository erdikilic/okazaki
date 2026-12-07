//! Lightweight zero-copy BED (BED3 through BED12+) parser and writer.

use std::fmt;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Write};
use std::path::Path;
use std::str::FromStr;

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// Strand orientation of a BED feature.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Strand {
    /// Forward strand (`+`).
    Plus,
    /// Reverse strand (`-`).
    Minus,
    /// Unspecified strand (`.`).
    Unknown,
}

impl Strand {
    /// Returns the single-character BED representation (`'+'`, `'-'`, or `'.'`).
    #[inline]
    pub const fn as_char(self) -> char {
        match self {
            Self::Plus => '+',
            Self::Minus => '-',
            Self::Unknown => '.',
        }
    }
}

impl fmt::Display for Strand {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.as_char())
    }
}

impl FromStr for Strand {
    type Err = io::Error;

    fn from_str(s: &str) -> io::Result<Self> {
        match s {
            "+" => Ok(Self::Plus),
            "-" => Ok(Self::Minus),
            "." => Ok(Self::Unknown),
            _ => Err(invalid(format!("invalid BED strand: {s:?}"))),
        }
    }
}

/// Zero-copy view of a single BED record (BED3 through BED12, plus optional extra columns).
///
/// Coordinates are 0-based, half-open (`[start, end)`).
#[derive(Debug, Clone, PartialEq)]
pub struct BedRecord<'a> {
    /// Reference sequence / chromosome name (column 1).
    pub chrom: &'a str,
    /// 0-based inclusive start coordinate (column 2).
    pub start: u64,
    /// 0-based exclusive end coordinate (column 3).
    pub end: u64,
    /// Optional feature name (column 4; `None` if absent or `.`).
    pub name: Option<&'a str>,
    /// Optional feature score (column 5; `None` if absent or `.`).
    pub score: Option<f64>,
    /// Optional strand (column 6).
    pub strand: Option<Strand>,
    /// Optional thick-display start coordinate (column 7).
    pub thick_start: Option<u64>,
    /// Optional thick-display end coordinate (column 8).
    pub thick_end: Option<u64>,
    /// Optional RGB color specification (column 9).
    pub item_rgb: Option<&'a str>,
    /// Optional number of exon/sub-feature blocks (column 10).
    pub block_count: Option<u32>,
    /// Optional comma-separated block sizes (column 11).
    pub block_sizes: Option<&'a str>,
    /// Optional comma-separated block starts relative to `start` (column 12).
    pub block_starts: Option<&'a str>,
    /// Raw tab-separated extra columns beyond column 12 (empty if <= 12 columns).
    pub extra_fields: &'a str,
    /// Number of standard BED columns present (3..=12) to preserve BEDn width on output.
    col_count: u8,
}

impl<'a> BedRecord<'a> {
    /// Creates a minimal BED3 record.
    pub const fn new(chrom: &'a str, start: u64, end: u64) -> Self {
        Self {
            chrom,
            start,
            end,
            name: None,
            score: None,
            strand: None,
            thick_start: None,
            thick_end: None,
            item_rgb: None,
            block_count: None,
            block_sizes: None,
            block_starts: None,
            extra_fields: "",
            col_count: 3,
        }
    }

    /// Parses one BED data line (without its line terminator) without heap allocation.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the line has fewer than 3 tab-separated columns,
    /// an empty chromosome name, `end < start`, or malformed numeric/strand fields.
    pub fn parse(line: &'a str) -> io::Result<Self> {
        let mut fields = line.split('\t');
        let chrom = fields
            .next()
            .filter(|s| !s.is_empty())
            .ok_or_else(|| invalid("BED record missing chromosome"))?;
        let start_s = fields
            .next()
            .ok_or_else(|| invalid("BED record has fewer than 3 columns"))?;
        let end_s = fields
            .next()
            .ok_or_else(|| invalid("BED record has fewer than 3 columns"))?;
        let start: u64 = start_s
            .parse()
            .map_err(|_| invalid(format!("invalid BED start: {start_s:?}")))?;
        let end: u64 = end_s
            .parse()
            .map_err(|_| invalid(format!("invalid BED end: {end_s:?}")))?;
        if end < start {
            return Err(invalid(format!(
                "BED end ({end}) is less than start ({start})"
            )));
        }

        let mut col_count = 3u8;
        let mut name = None;
        let mut score = None;
        let mut strand = None;
        let mut thick_start = None;
        let mut thick_end = None;
        let mut item_rgb = None;
        let mut block_count = None;
        let mut block_sizes = None;
        let mut block_starts = None;

        if let Some(s) = fields.next() {
            col_count = 4;
            if s != "." {
                name = Some(s);
            }
        }
        if let Some(s) = fields.next() {
            col_count = 5;
            if s != "." {
                let v: f64 = s
                    .parse()
                    .map_err(|_| invalid(format!("invalid BED score: {s:?}")))?;
                if !v.is_finite() {
                    return Err(invalid(format!("non-finite BED score: {s:?}")));
                }
                score = Some(v);
            }
        }
        if let Some(s) = fields.next() {
            col_count = 6;
            strand = Some(Strand::from_str(s)?);
        }
        if let Some(s) = fields.next() {
            col_count = 7;
            if s != "." {
                thick_start = Some(
                    s.parse()
                        .map_err(|_| invalid(format!("invalid BED thickStart: {s:?}")))?,
                );
            }
        }
        if let Some(s) = fields.next() {
            col_count = 8;
            if s != "." {
                thick_end = Some(
                    s.parse()
                        .map_err(|_| invalid(format!("invalid BED thickEnd: {s:?}")))?,
                );
            }
        }
        if let Some(s) = fields.next() {
            col_count = 9;
            if s != "." {
                item_rgb = Some(s);
            }
        }
        if let Some(s) = fields.next() {
            col_count = 10;
            if s != "." {
                block_count = Some(
                    s.parse()
                        .map_err(|_| invalid(format!("invalid BED blockCount: {s:?}")))?,
                );
            }
        }
        if let Some(s) = fields.next() {
            col_count = 11;
            if s != "." {
                block_sizes = Some(s);
            }
        }
        if let Some(s) = fields.next() {
            col_count = 12;
            if s != "." {
                block_starts = Some(s);
            }
        }

        let extra_fields = if col_count == 12 {
            // Locate the byte offset right after the 12th tab, if present.
            memchr::memchr_iter(b'\t', line.as_bytes())
                .nth(11)
                .map_or("", |pos| &line[pos + 1..])
        } else {
            ""
        };

        Ok(Self {
            chrom,
            start,
            end,
            name,
            score,
            strand,
            thick_start,
            thick_end,
            item_rgb,
            block_count,
            block_sizes,
            block_starts,
            extra_fields,
            col_count,
        })
    }

    /// Length of the interval (`end - start`).
    #[inline]
    pub const fn len(&self) -> u64 {
        self.end.saturating_sub(self.start)
    }

    /// Returns `true` if `start >= end`.
    #[inline]
    pub const fn is_empty(&self) -> bool {
        self.start >= self.end
    }

    /// Iterates over extra columns beyond column 12.
    pub fn extra_fields_iter(&self) -> impl Iterator<Item = &'a str> {
        (!self.extra_fields.is_empty())
            .then(|| self.extra_fields.split('\t'))
            .into_iter()
            .flatten()
    }

    /// Iterates over parsed `block_sizes` integers (handling optional trailing commas).
    pub fn block_sizes_iter(&self) -> Option<impl Iterator<Item = io::Result<u64>> + 'a> {
        self.block_sizes.map(parse_csv_u64)
    }

    /// Iterates over parsed `block_starts` integers (handling optional trailing commas).
    pub fn block_starts_iter(&self) -> Option<impl Iterator<Item = io::Result<u64>> + 'a> {
        self.block_starts.map(parse_csv_u64)
    }

    /// Computes the number of standard BED columns (`3..=12`) needed to represent all populated
    /// fields.
    fn effective_cols(&self) -> u8 {
        let mut n = self.col_count.max(3);
        if !self.extra_fields.is_empty() || self.block_starts.is_some() {
            n = n.max(12);
        } else if self.block_sizes.is_some() {
            n = n.max(11);
        } else if self.block_count.is_some() {
            n = n.max(10);
        } else if self.item_rgb.is_some() {
            n = n.max(9);
        } else if self.thick_end.is_some() {
            n = n.max(8);
        } else if self.thick_start.is_some() {
            n = n.max(7);
        } else if self.strand.is_some() {
            n = n.max(6);
        } else if self.score.is_some() {
            n = n.max(5);
        } else if self.name.is_some() {
            n = n.max(4);
        }
        n
    }

    /// Writes this record as a tab-delimited BED line followed by `\n`.
    ///
    /// # Errors
    ///
    /// Returns any error from `w`.
    pub fn write_to<W: Write>(&self, w: &mut W) -> io::Result<()> {
        let cols = self.effective_cols();
        write!(w, "{}\t{}\t{}", self.chrom, self.start, self.end)?;
        if cols >= 4 {
            write!(w, "\t{}", self.name.unwrap_or("."))?;
        }
        if cols >= 5 {
            match self.score {
                Some(s) => write!(w, "\t{s}")?,
                None => w.write_all(b"\t.")?,
            }
        }
        if cols >= 6 {
            write!(w, "\t{}", self.strand.unwrap_or(Strand::Unknown))?;
        }
        if cols >= 7 {
            match self.thick_start {
                Some(v) => write!(w, "\t{v}")?,
                None => w.write_all(b"\t.")?,
            }
        }
        if cols >= 8 {
            match self.thick_end {
                Some(v) => write!(w, "\t{v}")?,
                None => w.write_all(b"\t.")?,
            }
        }
        if cols >= 9 {
            write!(w, "\t{}", self.item_rgb.unwrap_or("."))?;
        }
        if cols >= 10 {
            match self.block_count {
                Some(v) => write!(w, "\t{v}")?,
                None => w.write_all(b"\t.")?,
            }
        }
        if cols >= 11 {
            write!(w, "\t{}", self.block_sizes.unwrap_or("."))?;
        }
        if cols >= 12 {
            write!(w, "\t{}", self.block_starts.unwrap_or("."))?;
        }
        if !self.extra_fields.is_empty() {
            write!(w, "\t{}", self.extra_fields)?;
        }
        w.write_all(b"\n")
    }
}

fn parse_csv_u64(s: &str) -> impl Iterator<Item = io::Result<u64>> + '_ {
    s.trim_end_matches(',')
        .split(',')
        .filter(|part| !part.is_empty())
        .map(|part| {
            part.parse::<u64>()
                .map_err(|_| invalid(format!("invalid BED block integer: {part:?}")))
        })
}

/// Parses a single BED line into a zero-copy [`BedRecord`].
///
/// # Errors
///
/// Returns the errors listed for [`BedRecord::parse`].
pub fn parse_line(line: &str) -> io::Result<BedRecord<'_>> {
    BedRecord::parse(line)
}

/// Returns `true` if `line` is a BED comment, blank, `track`, or `browser` header line.
fn is_header_or_blank(line: &str) -> bool {
    line.is_empty()
        || line.starts_with('#')
        || line.starts_with("track ")
        || line.starts_with("track\t")
        || line == "track"
        || line.starts_with("browser ")
        || line.starts_with("browser\t")
        || line == "browser"
}

/// Streaming BED reader over any [`BufRead`] source.
///
/// Skips blank lines, `#` comments, and UCSC `track` / `browser` header lines.
#[derive(Debug)]
pub struct Reader<R> {
    inner: R,
}

impl Reader<BufReader<File>> {
    /// Opens a plain-text BED file at `path`.
    ///
    /// # Errors
    ///
    /// Returns any error from [`File::open`].
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        Ok(Self::new(BufReader::new(File::open(path)?)))
    }
}

impl<R> Reader<R> {
    /// Creates a BED reader over `inner`.
    pub fn new(inner: R) -> Self {
        Self { inner }
    }

    /// Returns a shared reference to the underlying stream.
    pub fn get_ref(&self) -> &R {
        &self.inner
    }

    /// Returns a mutable reference to the underlying stream.
    pub fn get_mut(&mut self) -> &mut R {
        &mut self.inner
    }

    /// Consumes the reader and returns the underlying stream.
    pub fn into_inner(self) -> R {
        self.inner
    }
}

impl<R: BufRead> Reader<R> {
    /// Reads the next BED data line into `buf` and returns a zero-copy [`BedRecord`] borrowing
    /// `buf`, or `Ok(None)` at end of input.
    ///
    /// # Errors
    ///
    /// Returns any I/O error from the underlying stream, or [`io::ErrorKind::InvalidData`] if a
    /// record line is malformed.
    pub fn read_record<'b>(&mut self, buf: &'b mut String) -> io::Result<Option<BedRecord<'b>>> {
        loop {
            buf.clear();
            if self.inner.read_line(buf)? == 0 {
                return Ok(None);
            }
            let trimmed = buf.trim_end_matches(['\n', '\r']).len();
            buf.truncate(trimmed);
            if is_header_or_blank(buf) {
                continue;
            }
            return BedRecord::parse(buf.as_str()).map(Some);
        }
    }

    /// Invokes `f` on every BED record in the stream, reusing a single internal line buffer.
    ///
    /// # Errors
    ///
    /// Returns the first error from reading, parsing, or `f`.
    pub fn for_each_record<F>(&mut self, mut f: F) -> io::Result<()>
    where
        F: FnMut(BedRecord<'_>) -> io::Result<()>,
    {
        let mut buf = String::new();
        while let Some(rec) = self.read_record(&mut buf)? {
            f(rec)?;
        }
        Ok(())
    }
}

/// Streaming BED writer over any [`Write`] sink.
#[derive(Debug)]
pub struct Writer<W> {
    inner: W,
}

impl<W: Write> Writer<W> {
    /// Creates a BED writer over `inner`.
    pub fn new(inner: W) -> Self {
        Self { inner }
    }

    /// Writes `record` followed by a newline.
    ///
    /// # Errors
    ///
    /// Returns any error from the underlying sink.
    pub fn write_record(&mut self, record: &BedRecord<'_>) -> io::Result<()> {
        record.write_to(&mut self.inner)
    }

    /// Flushes the underlying sink.
    ///
    /// # Errors
    ///
    /// Returns any error from the underlying sink.
    pub fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }

    /// Returns a shared reference to the underlying sink.
    pub fn get_ref(&self) -> &W {
        &self.inner
    }

    /// Returns a mutable reference to the underlying sink.
    pub fn get_mut(&mut self) -> &mut W {
        &mut self.inner
    }

    /// Consumes the writer and returns the underlying sink.
    pub fn into_inner(self) -> W {
        self.inner
    }
}
