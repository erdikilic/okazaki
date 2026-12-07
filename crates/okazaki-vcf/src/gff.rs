//! Lightweight zero-copy GFF3 and GTF parser and writer.

use std::fmt;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Write};
use std::path::Path;
use std::str::FromStr;

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// Strand orientation of a GFF3 / GTF feature.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Strand {
    /// Forward strand (`+`).
    Plus,
    /// Reverse strand (`-`).
    Minus,
    /// Feature is not stranded (`.`).
    Unstranded,
    /// Strand is relevant but unknown (`?`).
    Unknown,
}

impl Strand {
    /// Returns the single-character GFF representation (`'+'`, `'-'`, `'.'`, or `'?'`).
    #[inline]
    pub const fn as_char(self) -> char {
        match self {
            Self::Plus => '+',
            Self::Minus => '-',
            Self::Unstranded => '.',
            Self::Unknown => '?',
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
            "." => Ok(Self::Unstranded),
            "?" => Ok(Self::Unknown),
            _ => Err(invalid(format!("invalid GFF strand: {s:?}"))),
        }
    }
}

/// Zero-copy view of a single GFF3 or GTF feature line.
///
/// Coordinates are 1-based, inclusive (`[start, end]`). Both GFF3 (`key=value;...`) and GTF
/// (`key "value"; ...`) attribute formats are supported through [`attributes`](Self::attributes)
/// and [`attribute`](Self::attribute).
#[derive(Debug, Clone, PartialEq)]
pub struct GffRecord<'a> {
    /// Reference sequence ID (column 1).
    pub seqid: &'a str,
    /// Annotation source (column 2).
    pub source: &'a str,
    /// Feature type, e.g. `gene`, `exon`, `CDS` (column 3).
    pub feature_type: &'a str,
    /// 1-based inclusive start coordinate (column 4).
    pub start: u64,
    /// 1-based inclusive end coordinate (column 5).
    pub end: u64,
    /// Optional floating-point score (column 6; `None` for `.`).
    pub score: Option<f64>,
    /// Strand orientation (column 7).
    pub strand: Strand,
    /// Optional CDS phase (`0`, `1`, or `2`; column 8; `None` for `.`).
    pub phase: Option<u8>,
    /// Raw attributes column text (column 9).
    pub attributes_raw: &'a str,
}

impl<'a> GffRecord<'a> {
    /// Parses one GFF3 or GTF feature line (without its line terminator) without heap allocation.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the line does not have 9 tab-separated columns,
    /// has an empty sequence ID, invalid coordinates (`start == 0` or `end < start`), a non-finite
    /// score, an invalid strand, or a phase other than `.`, `0`, `1`, or `2`.
    pub fn parse(line: &'a str) -> io::Result<Self> {
        let mut fields = line.split('\t');
        let seqid = fields
            .next()
            .filter(|s| !s.is_empty())
            .ok_or_else(|| invalid("GFF record missing seqid"))?;
        let source = fields
            .next()
            .ok_or_else(|| invalid("GFF record has fewer than 9 columns"))?;
        let feature_type = fields
            .next()
            .ok_or_else(|| invalid("GFF record has fewer than 9 columns"))?;
        let start_s = fields
            .next()
            .ok_or_else(|| invalid("GFF record has fewer than 9 columns"))?;
        let end_s = fields
            .next()
            .ok_or_else(|| invalid("GFF record has fewer than 9 columns"))?;
        let score_s = fields
            .next()
            .ok_or_else(|| invalid("GFF record has fewer than 9 columns"))?;
        let strand_s = fields
            .next()
            .ok_or_else(|| invalid("GFF record has fewer than 9 columns"))?;
        let phase_s = fields
            .next()
            .ok_or_else(|| invalid("GFF record has fewer than 9 columns"))?;
        let attributes_raw = fields
            .next()
            .ok_or_else(|| invalid("GFF record has fewer than 9 columns"))?;
        if fields.next().is_some() {
            return Err(invalid("GFF record has more than 9 columns"));
        }

        let start: u64 = start_s
            .parse()
            .map_err(|_| invalid(format!("invalid GFF start: {start_s:?}")))?;
        let end: u64 = end_s
            .parse()
            .map_err(|_| invalid(format!("invalid GFF end: {end_s:?}")))?;
        if start == 0 || end < start {
            return Err(invalid(format!("invalid GFF interval {start}..={end}")));
        }
        let score = if score_s == "." {
            None
        } else {
            let v: f64 = score_s
                .parse()
                .map_err(|_| invalid(format!("invalid GFF score: {score_s:?}")))?;
            if !v.is_finite() {
                return Err(invalid(format!("non-finite GFF score: {score_s:?}")));
            }
            Some(v)
        };
        let strand = Strand::from_str(strand_s)?;
        let phase = match phase_s {
            "." => None,
            "0" => Some(0),
            "1" => Some(1),
            "2" => Some(2),
            _ => return Err(invalid(format!("invalid GFF phase: {phase_s:?}"))),
        };

        Ok(Self {
            seqid,
            source,
            feature_type,
            start,
            end,
            score,
            strand,
            phase,
            attributes_raw,
        })
    }

    /// Inclusive feature length (`end - start + 1`), or `0` if `end < start`.
    #[inline]
    pub const fn len(&self) -> u64 {
        if self.end < self.start {
            0
        } else {
            (self.end - self.start).saturating_add(1)
        }
    }

    /// Returns `true` if `end < start` (zero length).
    #[inline]
    pub const fn is_empty(&self) -> bool {
        self.end < self.start
    }

    /// Iterates over `(key, value)` pairs parsed from column 9, supporting both GFF3
    /// (`key=value;...`) and GTF (`key "value"; ...`) syntax without allocating.
    #[inline]
    pub fn attributes(&self) -> AttributesIter<'a> {
        let rest = self.attributes_raw.trim();
        AttributesIter {
            rest: if rest.is_empty() || rest == "." {
                ""
            } else {
                rest
            },
        }
    }

    /// Looks up the first attribute with key `key`, returning its value slice (with surrounding
    /// GTF quotes stripped).
    #[inline]
    pub fn attribute(&self, key: &str) -> Option<&'a str> {
        self.attributes().find_map(|(k, v)| (k == key).then_some(v))
    }

    /// Writes this record as a 9-column tab-delimited GFF/GTF line followed by `\n`.
    ///
    /// # Errors
    ///
    /// Returns any error from `w`.
    pub fn write_to<W: Write>(&self, w: &mut W) -> io::Result<()> {
        write!(
            w,
            "{}\t{}\t{}\t{}\t{}\t",
            self.seqid, self.source, self.feature_type, self.start, self.end
        )?;
        match self.score {
            Some(s) => write!(w, "{s}")?,
            None => w.write_all(b".")?,
        }
        write!(w, "\t{}\t", self.strand)?;
        match self.phase {
            Some(p) => write!(w, "{p}")?,
            None => w.write_all(b".")?,
        }
        let attrs = if self.attributes_raw.is_empty() {
            "."
        } else {
            self.attributes_raw
        };
        writeln!(w, "\t{attrs}")
    }
}

/// Zero-copy iterator over `(key, value)` attribute pairs in a GFF3 or GTF record.
#[derive(Debug, Clone)]
pub struct AttributesIter<'a> {
    rest: &'a str,
}

impl<'a> Iterator for AttributesIter<'a> {
    type Item = (&'a str, &'a str);

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            let trimmed = self.rest.trim_start();
            if trimmed.is_empty() {
                self.rest = "";
                return None;
            }
            // Inspect the entry prefix before splitting: if `=` appears before ASCII whitespace
            // and before `;` (GFF3 `key=value` syntax), split on literal `;` so unpaired `"`
            // inside GFF3 values do not swallow subsequent attributes; use quote-aware splitting
            // only for GTF entries (`key "value"`).
            let is_gff3 = {
                let mut found_eq = false;
                for b in trimmed.bytes() {
                    if b == b'=' {
                        found_eq = true;
                        break;
                    }
                    if b == b';' || b.is_ascii_whitespace() {
                        break;
                    }
                }
                found_eq
            };
            let split_at = if is_gff3 {
                memchr::memchr(b';', trimmed.as_bytes())
            } else {
                find_unquoted_semicolon(trimmed)
            };
            let (entry, next_rest) = match split_at {
                Some(idx) => (&trimmed[..idx], &trimmed[idx + 1..]),
                None => (trimmed, ""),
            };
            self.rest = next_rest;
            let entry = entry.trim();
            if entry.is_empty() {
                continue;
            }
            // Distinguish GFF3 (`key=value`) from GTF (`key "value"` or `key value`):
            // if `=` appears before any ASCII whitespace, treat as GFF3.
            let first_ws = entry.find(|c: char| c.is_ascii_whitespace());
            let first_eq = entry.find('=');
            if let Some(eq) = first_eq
                && first_ws.is_none_or(|ws| eq < ws)
            {
                let key = entry[..eq].trim();
                let val = entry[eq + 1..].trim();
                if !key.is_empty() {
                    return Some((key, val));
                }
            } else if let Some(ws) = first_ws {
                let key = &entry[..ws];
                let raw_val = entry[ws..].trim();
                let val = raw_val
                    .strip_prefix('"')
                    .and_then(|s| s.strip_suffix('"'))
                    .unwrap_or(raw_val);
                if !key.is_empty() {
                    return Some((key, val));
                }
            } else {
                return Some((entry, ""));
            }
        }
    }
}

/// Finds the byte index of the first `;` not enclosed in `"..."`.
fn find_unquoted_semicolon(s: &str) -> Option<usize> {
    let mut in_quotes = false;
    let mut escaped = false;
    for (i, b) in s.bytes().enumerate() {
        if escaped {
            escaped = false;
            continue;
        }
        match b {
            b'\\' if in_quotes => escaped = true,
            b'"' => in_quotes = !in_quotes,
            b';' if !in_quotes => return Some(i),
            _ => {},
        }
    }
    None
}

/// Parses a single GFF3/GTF line into a zero-copy [`GffRecord`].
///
/// # Errors
///
/// Returns the errors listed for [`GffRecord::parse`].
pub fn parse_line(line: &str) -> io::Result<GffRecord<'_>> {
    GffRecord::parse(line)
}

/// Streaming GFF3 / GTF reader over any [`BufRead`] source.
///
/// Skips `#` comments and keeps the `##` directives of the header, the ones before the first
/// feature line (see [`directives`](Self::directives)), so memory does not grow with the number
/// of features. Stops at a `##FASTA` directive, where embedded FASTA sequences begin in GFF3.
#[derive(Debug)]
pub struct Reader<R> {
    inner: R,
    directives: Vec<String>,
    /// Set once a feature line has been read; later directives are not kept.
    in_body: bool,
    hit_fasta: bool,
}

impl Reader<BufReader<File>> {
    /// Opens a plain-text GFF3 or GTF file at `path`.
    ///
    /// # Errors
    ///
    /// Returns any error from [`File::open`].
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        Ok(Self::new(BufReader::new(File::open(path)?)))
    }
}

impl<R> Reader<R> {
    /// Creates a GFF3 / GTF reader over `inner`.
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            directives: Vec::new(),
            in_body: false,
            hit_fasta: false,
        }
    }

    /// Returns the `##` directive lines read before the first feature line, and `##FASTA` once
    /// it is reached (without trailing line breaks). The GFF3 `###` separator is not a directive
    /// and is not kept, nor are directives between feature lines.
    pub fn directives(&self) -> &[String] {
        &self.directives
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
    /// Reads the next GFF3/GTF feature line into `buf` and returns a zero-copy [`GffRecord`]
    /// borrowing `buf`, or `Ok(None)` at end of input (or at `##FASTA`).
    ///
    /// # Errors
    ///
    /// Returns any I/O error from the underlying stream, or [`io::ErrorKind::InvalidData`] if a
    /// feature line is malformed.
    pub fn read_record<'b>(&mut self, buf: &'b mut String) -> io::Result<Option<GffRecord<'b>>> {
        if self.hit_fasta {
            return Ok(None);
        }
        loop {
            buf.clear();
            if self.inner.read_line(buf)? == 0 {
                return Ok(None);
            }
            let trimmed = buf.trim_end_matches(['\n', '\r']).len();
            buf.truncate(trimmed);
            if buf.is_empty() {
                continue;
            }
            if buf.starts_with("##") {
                let fasta = buf == "##FASTA";
                if fasta || !(self.in_body || buf.starts_with("###")) {
                    self.directives.push(buf.clone());
                }
                if fasta {
                    self.hit_fasta = true;
                    return Ok(None);
                }
                continue;
            }
            if buf.starts_with('#') {
                continue;
            }
            self.in_body = true;
            return GffRecord::parse(buf.as_str()).map(Some);
        }
    }

    /// Invokes `f` on every GFF3/GTF feature record in the stream, reusing one internal buffer.
    ///
    /// # Errors
    ///
    /// Returns the first error from reading, parsing, or `f`.
    pub fn for_each_record<F>(&mut self, mut f: F) -> io::Result<()>
    where
        F: FnMut(GffRecord<'_>) -> io::Result<()>,
    {
        let mut buf = String::new();
        while let Some(rec) = self.read_record(&mut buf)? {
            f(rec)?;
        }
        Ok(())
    }
}

/// Streaming GFF3 / GTF writer over any [`Write`] sink.
#[derive(Debug)]
pub struct Writer<W> {
    inner: W,
}

impl<W: Write> Writer<W> {
    /// Creates a GFF3 / GTF writer over `inner`.
    pub fn new(inner: W) -> Self {
        Self { inner }
    }

    /// Writes a `##` directive line followed by a newline. If `directive` does not already begin
    /// with `##`, the prefix is added automatically.
    ///
    /// # Errors
    ///
    /// Returns any error from the underlying sink.
    pub fn write_directive(&mut self, directive: &str) -> io::Result<()> {
        if directive.starts_with("##") {
            writeln!(self.inner, "{directive}")
        } else {
            writeln!(self.inner, "##{directive}")
        }
    }

    /// Writes `record` followed by a newline.
    ///
    /// # Errors
    ///
    /// Returns any error from the underlying sink.
    pub fn write_record(&mut self, record: &GffRecord<'_>) -> io::Result<()> {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gff3_unpaired_quote_does_not_swallow_attributes() {
        let line = "chr1\t.\texon\t10\t20\t.\t+\t.\tID=g1;Name=3\"-UTR;Parent=tx1";
        let rec = GffRecord::parse(line).unwrap();
        let attrs: Vec<_> = rec.attributes().collect();
        assert_eq!(
            attrs,
            vec![("ID", "g1"), ("Name", "3\"-UTR"), ("Parent", "tx1")]
        );
        assert_eq!(rec.attribute("Name"), Some("3\"-UTR"));
        assert_eq!(rec.attribute("Parent"), Some("tx1"));
    }

    #[test]
    fn gtf_quoted_semicolon_is_preserved() {
        let line = "chr1\t.\texon\t10\t20\t.\t+\t.\tgene_id \"G1\"; note \"a=b;c=d\"; transcript_id \"T1\";";
        let rec = GffRecord::parse(line).unwrap();
        let attrs: Vec<_> = rec.attributes().collect();
        assert_eq!(
            attrs,
            vec![
                ("gene_id", "G1"),
                ("note", "a=b;c=d"),
                ("transcript_id", "T1"),
            ]
        );
    }

    #[test]
    fn len_handles_empty_and_saturating_bounds() {
        let empty = GffRecord {
            seqid: "chr1",
            source: ".",
            feature_type: "region",
            start: 10,
            end: 5,
            score: None,
            strand: Strand::Unstranded,
            phase: None,
            attributes_raw: ".",
        };
        assert!(empty.is_empty());
        assert_eq!(empty.len(), 0);

        let full = GffRecord {
            start: 0,
            end: u64::MAX,
            ..empty
        };
        assert!(!full.is_empty());
        assert_eq!(full.len(), u64::MAX);

        let single = GffRecord {
            start: 10,
            end: 10,
            ..empty
        };
        assert!(!single.is_empty());
        assert_eq!(single.len(), 1);
    }
}
