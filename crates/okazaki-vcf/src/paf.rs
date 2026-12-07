//! Lightweight zero-copy minimap2 PAF (Pairwise mApping Format) parser and writer.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Write};
use std::path::Path;

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// One optional SAM-style `TAG:TYPE:VALUE` tag on a [`PafRecord`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct PafTag<'a> {
    /// Two-character tag name (e.g. `tp`, `AS`, `cg`).
    pub tag: &'a str,
    /// Single-character SAM tag type code (`A`, `i`, `f`, `Z`, `H`, `B`).
    pub ty: char,
    /// Raw value slice after the second `:`.
    pub value: &'a str,
}

impl<'a> PafTag<'a> {
    /// Parses the tag value as a signed 64-bit integer if `self.ty == 'i'`.
    #[inline]
    pub fn as_i64(&self) -> Option<i64> {
        (self.ty == 'i').then(|| self.value.parse().ok()).flatten()
    }

    /// Parses the tag value as an `f64` if `self.ty == 'f'`.
    #[inline]
    pub fn as_f64(&self) -> Option<f64> {
        (self.ty == 'f').then(|| self.value.parse().ok()).flatten()
    }

    /// Returns the raw value slice.
    #[inline]
    pub const fn as_str(&self) -> &'a str {
        self.value
    }
}

/// Zero-copy view of a minimap2 PAF alignment record (12 mandatory columns + optional tags).
///
/// Query and target intervals are 0-based, half-open (`[start, end)`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PafRecord<'a> {
    /// Query sequence name (column 1).
    pub query_name: &'a str,
    /// Query sequence length (column 2).
    pub query_len: u64,
    /// 0-based query start coordinate (column 3).
    pub query_start: u64,
    /// 0-based exclusive query end coordinate (column 4).
    pub query_end: u64,
    /// Relative strand (column 5): `'+'` or `'-'`, or `'*'` for an unmapped query, as minimap2
    /// `--paf-no-hit` writes it (with target name `*` and zero coordinates).
    pub strand: char,
    /// Target sequence name (column 6).
    pub target_name: &'a str,
    /// Target sequence length (column 7).
    pub target_len: u64,
    /// 0-based target start coordinate (column 8).
    pub target_start: u64,
    /// 0-based exclusive target end coordinate (column 9).
    pub target_end: u64,
    /// Number of residue matches (column 10).
    pub num_matches: u64,
    /// Alignment block length (column 11).
    pub alignment_block_len: u64,
    /// Mapping quality (`0..=255`, `255` for missing; column 12).
    pub mapq: u8,
    /// Raw tab-separated optional tags beyond column 12 (empty if none).
    pub tags_raw: &'a str,
}

impl<'a> PafRecord<'a> {
    /// Parses one PAF alignment line (without its line terminator) without heap allocation.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the line has fewer than 12 tab-separated columns,
    /// an empty query/target name, a strand other than `+`, `-` or `*`, malformed integers, invalid
    /// coordinate ordering (`start > end`), or malformed optional `TAG:TYPE:VALUE` fields.
    pub fn parse(line: &'a str) -> io::Result<Self> {
        let mut fields = line.split('\t');
        let next_col = |fields: &mut std::str::Split<'a, char>| -> io::Result<&'a str> {
            fields
                .next()
                .ok_or_else(|| invalid("PAF record has fewer than 12 columns"))
        };

        let query_name = next_col(&mut fields)?;
        if query_name.is_empty() {
            return Err(invalid("PAF record has empty query name"));
        }
        let query_len = parse_u64(next_col(&mut fields)?, "query_len")?;
        let query_start = parse_u64(next_col(&mut fields)?, "query_start")?;
        let query_end = parse_u64(next_col(&mut fields)?, "query_end")?;
        if query_end < query_start {
            return Err(invalid(format!(
                "PAF query_end ({query_end}) < query_start ({query_start})"
            )));
        }
        let strand_s = next_col(&mut fields)?;
        let strand = match strand_s {
            "+" => '+',
            "-" => '-',
            "*" => '*',
            _ => return Err(invalid(format!("invalid PAF strand: {strand_s:?}"))),
        };
        let target_name = next_col(&mut fields)?;
        if target_name.is_empty() {
            return Err(invalid("PAF record has empty target name"));
        }
        let target_len = parse_u64(next_col(&mut fields)?, "target_len")?;
        let target_start = parse_u64(next_col(&mut fields)?, "target_start")?;
        let target_end = parse_u64(next_col(&mut fields)?, "target_end")?;
        if target_end < target_start {
            return Err(invalid(format!(
                "PAF target_end ({target_end}) < target_start ({target_start})"
            )));
        }
        let num_matches = parse_u64(next_col(&mut fields)?, "num_matches")?;
        let alignment_block_len = parse_u64(next_col(&mut fields)?, "alignment_block_len")?;
        let mapq_s = next_col(&mut fields)?;
        let mapq: u8 = mapq_s
            .parse()
            .map_err(|_| invalid(format!("invalid PAF mapq: {mapq_s:?}")))?;

        let tags_raw = memchr::memchr_iter(b'\t', line.as_bytes())
            .nth(11)
            .map_or("", |pos| &line[pos + 1..]);

        if !tags_raw.is_empty() {
            for field in tags_raw.split('\t') {
                parse_tag(field)?;
            }
        }

        Ok(Self {
            query_name,
            query_len,
            query_start,
            query_end,
            strand,
            target_name,
            target_len,
            target_start,
            target_end,
            num_matches,
            alignment_block_len,
            mapq,
            tags_raw,
        })
    }

    /// Iterates over optional `TAG:TYPE:VALUE` tags without allocating.
    #[inline]
    pub fn tags(&self) -> PafTagsIter<'a> {
        PafTagsIter {
            rest: if self.tags_raw.is_empty() {
                None
            } else {
                Some(self.tags_raw)
            },
        }
    }

    /// Looks up the first optional tag with name `name` (e.g. `"cg"`, `"AS"`, `"tp"`).
    #[inline]
    pub fn tag(&self, name: &str) -> Option<PafTag<'a>> {
        self.tags().find(|t| t.tag == name)
    }

    /// Writes this record as a tab-delimited PAF line followed by `\n`.
    ///
    /// # Errors
    ///
    /// Returns any error from `w`.
    pub fn write_to<W: Write>(&self, w: &mut W) -> io::Result<()> {
        write!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            self.query_name,
            self.query_len,
            self.query_start,
            self.query_end,
            self.strand,
            self.target_name,
            self.target_len,
            self.target_start,
            self.target_end,
            self.num_matches,
            self.alignment_block_len,
            self.mapq,
        )?;
        if !self.tags_raw.is_empty() {
            write!(w, "\t{}", self.tags_raw)?;
        }
        w.write_all(b"\n")
    }
}

fn parse_u64(s: &str, name: &str) -> io::Result<u64> {
    s.parse()
        .map_err(|_| invalid(format!("invalid PAF {name}: {s:?}")))
}

fn parse_tag(field: &str) -> io::Result<PafTag<'_>> {
    let bytes = field.as_bytes();
    if bytes.len() < 5 || bytes[2] != b':' || bytes[4] != b':' {
        return Err(invalid(format!("malformed PAF optional tag: {field:?}")));
    }
    let tag = &field[..2];
    let ty = bytes[3] as char;
    if !matches!(ty, 'A' | 'i' | 'f' | 'Z' | 'H' | 'B') {
        return Err(invalid(format!("invalid PAF tag type {ty:?} in {field:?}")));
    }
    Ok(PafTag {
        tag,
        ty,
        value: &field[5..],
    })
}

/// Zero-copy iterator over optional [`PafTag`]s of a [`PafRecord`].
#[derive(Debug, Clone)]
pub struct PafTagsIter<'a> {
    rest: Option<&'a str>,
}

impl<'a> Iterator for PafTagsIter<'a> {
    type Item = PafTag<'a>;

    fn next(&mut self) -> Option<Self::Item> {
        let s = self.rest?;
        let (field, next_rest) = match memchr::memchr(b'\t', s.as_bytes()) {
            Some(pos) => (&s[..pos], Some(&s[pos + 1..])),
            None => (s, None),
        };
        self.rest = next_rest;
        parse_tag(field).ok()
    }
}

/// Parses a single PAF line into a zero-copy [`PafRecord`].
///
/// # Errors
///
/// Returns the errors listed for [`PafRecord::parse`].
pub fn parse_line(line: &str) -> io::Result<PafRecord<'_>> {
    PafRecord::parse(line)
}

/// Streaming PAF reader over any [`BufRead`] source.
#[derive(Debug)]
pub struct Reader<R> {
    inner: R,
}

impl Reader<BufReader<File>> {
    /// Opens a plain-text PAF file at `path`.
    ///
    /// # Errors
    ///
    /// Returns any error from [`File::open`].
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        Ok(Self::new(BufReader::new(File::open(path)?)))
    }
}

impl<R> Reader<R> {
    /// Creates a PAF reader over `inner`.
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
    /// Reads the next non-empty PAF line into `buf` and returns a zero-copy [`PafRecord`]
    /// borrowing `buf`, or `Ok(None)` at end of input.
    ///
    /// # Errors
    ///
    /// Returns any I/O error from the underlying stream, or [`io::ErrorKind::InvalidData`] if a
    /// record line is malformed.
    pub fn read_record<'b>(&mut self, buf: &'b mut String) -> io::Result<Option<PafRecord<'b>>> {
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
            return PafRecord::parse(buf.as_str()).map(Some);
        }
    }

    /// Invokes `f` on every PAF record in the stream, reusing one internal buffer.
    ///
    /// # Errors
    ///
    /// Returns the first error from reading, parsing, or `f`.
    pub fn for_each_record<F>(&mut self, mut f: F) -> io::Result<()>
    where
        F: FnMut(PafRecord<'_>) -> io::Result<()>,
    {
        let mut buf = String::new();
        while let Some(rec) = self.read_record(&mut buf)? {
            f(rec)?;
        }
        Ok(())
    }
}

/// Streaming PAF writer over any [`Write`] sink.
#[derive(Debug)]
pub struct Writer<W> {
    inner: W,
}

impl<W: Write> Writer<W> {
    /// Creates a PAF writer over `inner`.
    pub fn new(inner: W) -> Self {
        Self { inner }
    }

    /// Writes `record` followed by a newline.
    ///
    /// # Errors
    ///
    /// Returns any error from the underlying sink.
    pub fn write_record(&mut self, record: &PafRecord<'_>) -> io::Result<()> {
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
