//! FASTA index (`.fai`), as written by `samtools faidx`.
//!
//! An [`Index`] records, for every sequence, its length, the byte offset of its first base, and
//! its line layout (bases per line and bytes per line including the line terminator).
//! [`IndexedReader`](crate::IndexedReader) uses it to read any range of a sequence with a single
//! seek.
//!
//! # Example
//!
//! ```
//! use okazaki_fasta::fai;
//!
//! let fasta = b">chr1 first\nACGTA\nCGTAC\nGT\n>chr2\nTTTT\n";
//! let index = fai::Index::build(&fasta[..])?;
//! assert_eq!(index.get(b"chr2").map(|r| r.length), Some(4));
//!
//! let mut text = Vec::new();
//! index.write(&mut text)?;
//! assert_eq!(text, b"chr1\t12\t12\t5\t6\nchr2\t4\t33\t4\t5\n");
//! assert_eq!(fai::Index::read(text.as_slice())?, index);
//! # Ok::<(), std::io::Error>(())
//! ```

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Cursor, Read, Write};
use std::path::Path;

use okazaki_bgzf::{Reader as BgzfReader, is_bgzf};

/// One `.fai` line: the location and layout of a FASTA sequence.
///
/// Built by [`Index::build`] or read by [`Index::read`]; [`Record::new`] creates one from its
/// fields.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct Record {
    /// Sequence name: the definition line up to the first whitespace.
    pub name: Vec<u8>,
    /// Number of bases.
    pub length: u64,
    /// Byte offset of the first base in the (uncompressed) file.
    pub offset: u64,
    /// Bases per line; every line but the last of the sequence holds exactly this many. Zero for
    /// an empty sequence.
    pub line_bases: u64,
    /// Bytes per line including the line terminator. Zero for an empty sequence.
    pub line_width: u64,
}

impl Record {
    /// Creates a record from the five `.fai` columns: the sequence name, its length in bases, the
    /// byte offset of its first base, the bases per line, and the bytes per line including the
    /// line terminator.
    pub fn new(name: Vec<u8>, length: u64, offset: u64, line_bases: u64, line_width: u64) -> Self {
        Self {
            name,
            length,
            offset,
            line_bases,
            line_width,
        }
    }

    /// Returns the byte offset of 0-based base `pos` of this sequence, or `None` on overflow.
    pub(crate) fn base_offset(&self, pos: u64) -> Option<u64> {
        if self.line_bases == 0 {
            return Some(self.offset);
        }
        (pos / self.line_bases)
            .checked_mul(self.line_width)?
            .checked_add(pos % self.line_bases)?
            .checked_add(self.offset)
    }
}

/// Parsed or built FASTA index.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Index {
    records: Vec<Record>,
    by_name: HashMap<Vec<u8>, usize>,
}

fn invalid_data(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// One line of FASTA text after the first byte that classifies it, summarised as
/// `fai_build_core` sees it.
#[derive(Default)]
struct LineStat {
    /// Bytes before the `\n`.
    bytes: u64,
    /// First byte of the line.
    first: u8,
    /// Graphic (`[!-~]`) bytes before the first non-graphic byte.
    bases: u64,
    /// Whether a non-graphic byte has been seen.
    in_tail: bool,
    /// Whether a graphic byte follows a non-graphic byte.
    interior: bool,
}

impl LineStat {
    #[inline]
    fn feed(&mut self, chunk: &[u8]) {
        let Some(&first) = chunk.first() else {
            return;
        };
        if self.bytes == 0 {
            self.first = first;
        }
        self.bytes += chunk.len() as u64;
        let graphic = chunk.iter().filter(|b| b.is_ascii_graphic()).count();
        if self.in_tail {
            self.interior |= graphic > 0;
        } else if graphic == chunk.len() {
            self.bases += graphic as u64;
        } else {
            let p = chunk
                .iter()
                .position(|b| !b.is_ascii_graphic())
                .unwrap_or(chunk.len());
            self.interior |= graphic != p;
            self.bases += p as u64;
            self.in_tail = true;
        }
    }

    /// Whether the line is blank: empty, or a lone `\r` before `\n`.
    #[inline]
    fn is_blank(&self, has_nl: bool) -> bool {
        self.bytes == 0 || (has_nl && self.bytes == 1 && self.first == b'\r')
    }
}

/// A sequence being scanned by [`Index::build`].
struct PendingRecord {
    record: Record,
    /// Set once the sequence has a line other than an empty one; a sequence without one is not
    /// indexed.
    has_line: bool,
    /// Set once a line narrower than the first, or an empty line, has been seen; only blank lines
    /// may follow.
    ended: bool,
    /// Set once a line with fewer bases than the first has been seen; only lines without bases
    /// may follow.
    short: bool,
}

/// The state of [`Index::build`] between lines.
#[derive(Default)]
struct Builder {
    records: Vec<Record>,
    by_name: HashMap<Vec<u8>, usize>,
    pending: Option<PendingRecord>,
}

/// Whether `b` is whitespace for C `isspace` in the C locale.
#[inline]
fn is_c_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r')
}

impl Builder {
    /// Adds the pending sequence to the index if it has a sequence line and its name is new.
    fn flush(&mut self) {
        let Some(p) = self.pending.take() else {
            return;
        };
        if p.has_line && !self.by_name.contains_key(&p.record.name) {
            self.by_name
                .insert(p.record.name.clone(), self.records.len());
            self.records.push(p.record);
        }
    }

    /// Starts a sequence from its definition line (the bytes after `>`), whose first base is at
    /// `seq_offset`.
    fn header(&mut self, header: &[u8], seq_offset: u64) {
        self.flush();
        let start = header
            .iter()
            .position(|&b| !is_c_space(b))
            .unwrap_or(header.len());
        let name = &header[start..];
        let name = &name[..name
            .iter()
            .position(|&b| is_c_space(b))
            .unwrap_or(name.len())];
        self.pending = Some(PendingRecord {
            record: Record::new(name.to_vec(), 0, seq_offset, 0, 0),
            has_line: false,
            ended: false,
            short: false,
        });
    }

    /// Adds a line that does not start with `>`; `has_nl` is false for a last line without a
    /// terminator.
    fn line(&mut self, line: &LineStat, has_nl: bool) -> io::Result<()> {
        let p = match self.pending.as_mut() {
            Some(p) if !p.ended => p,
            pending => {
                if line.is_blank(has_nl) {
                    return Ok(());
                }
                return Err(match pending {
                    None => {
                        invalid_data("FASTA sequence data before the first '>' definition line")
                    },
                    Some(p) => different_line_length(&p.record),
                });
            },
        };
        if line.bytes == 0 {
            p.ended = true;
            return Ok(());
        }
        p.has_line = true;
        // The line width counts the terminator, which a last line without one is taken to have.
        let width = line.bytes + 1;
        let r = &mut p.record;
        if r.line_width == 0 {
            r.line_width = width;
            r.line_bases = line.bases;
        } else if width < r.line_width {
            p.ended = true;
        } else if width > r.line_width {
            return Err(different_line_length(r));
        }
        if line.interior {
            return Err(invalid_data(format!(
                "whitespace or another non-graphic byte between bases in FASTA sequence {}",
                String::from_utf8_lossy(&r.name)
            )));
        }
        if line.bases > r.line_bases || (p.short && line.bases > 0) {
            return Err(invalid_data(format!(
                "different number of bases per line in FASTA sequence {}",
                String::from_utf8_lossy(&r.name)
            )));
        }
        p.short |= line.bases < r.line_bases;
        r.length += line.bases;
        Ok(())
    }

    fn finish(mut self) -> io::Result<Index> {
        match &self.pending {
            Some(p) if p.has_line => {},
            Some(p) => {
                return Err(invalid_data(format!(
                    "FASTA file truncated: the last sequence, {}, has no sequence lines",
                    String::from_utf8_lossy(&p.record.name)
                )));
            },
            None => return Err(invalid_data("FASTA input has no sequences")),
        }
        self.flush();
        Ok(Index {
            records: self.records,
            by_name: self.by_name,
        })
    }
}

fn different_line_length(r: &Record) -> io::Error {
    invalid_data(format!(
        "different line length in FASTA sequence {}",
        String::from_utf8_lossy(&r.name)
    ))
}

impl Index {
    /// Bytes read from the start of the input to detect its compression.
    const MAGIC_LEN: usize = 64;

    /// Creates an index from records.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if two records share a name, or a record has
    /// `line_width < line_bases` or a non-zero length with zero `line_bases`.
    pub fn new(records: Vec<Record>) -> io::Result<Self> {
        let mut by_name = HashMap::with_capacity(records.len());
        for (i, r) in records.iter().enumerate() {
            if r.line_width < r.line_bases || (r.line_bases == 0 && r.length > 0) {
                return Err(invalid_data(format!(
                    "invalid FASTA index line layout ({} bases, {} bytes per line) for {}",
                    r.line_bases,
                    r.line_width,
                    String::from_utf8_lossy(&r.name)
                )));
            }
            if by_name.insert(r.name.clone(), i).is_some() {
                return Err(invalid_data(format!(
                    "duplicate sequence name in FASTA index: {}",
                    String::from_utf8_lossy(&r.name)
                )));
            }
        }
        Ok(Self { records, by_name })
    }

    /// Returns the records in file order.
    pub fn records(&self) -> &[Record] {
        &self.records
    }

    /// Returns the record named `name`.
    pub fn get(&self, name: &[u8]) -> Option<&Record> {
        self.by_name.get(name).map(|&i| &self.records[i])
    }

    /// Returns the ordinal index and record for `name`.
    pub(crate) fn get_with_index(&self, name: &[u8]) -> Option<(usize, &Record)> {
        self.by_name.get(name).map(|&i| (i, &self.records[i]))
    }

    /// Reads a `.fai` index from a file path.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened, or under the conditions listed for
    /// [`Index::read`].
    pub fn read_from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        Self::read(BufReader::new(File::open(path)?))
    }

    /// Reads a `.fai` index: one line per sequence with the five tab-separated fields name,
    /// length, offset, line bases and line width.
    ///
    /// Empty lines are skipped; a trailing `\r` is ignored.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if a line does not have exactly five fields (a
    /// six-field FASTQ index included), if a number does not parse, or under the conditions
    /// listed for [`Index::new`].
    pub fn read<R: BufRead>(mut reader: R) -> io::Result<Self> {
        let mut records = Vec::new();
        let mut line = Vec::new();
        let mut line_no = 0usize;
        loop {
            line.clear();
            if reader.read_until(b'\n', &mut line)? == 0 {
                break;
            }
            line_no += 1;
            let text = line.strip_suffix(b"\n").unwrap_or(&line);
            let text = text.strip_suffix(b"\r").unwrap_or(text);
            if text.is_empty() {
                continue;
            }
            let fields: Vec<&[u8]> = text.split(|&b| b == b'\t').collect();
            if fields.len() != 5 {
                return Err(invalid_data(format!(
                    "FASTA index line {line_no} has {} fields, expected 5{}",
                    fields.len(),
                    if fields.len() == 6 {
                        " (FASTQ indexes are not supported)"
                    } else {
                        ""
                    }
                )));
            }
            let num = |i: usize, what: &str| -> io::Result<u64> {
                std::str::from_utf8(fields[i])
                    .ok()
                    .and_then(|s| s.parse().ok())
                    .ok_or_else(|| {
                        invalid_data(format!("invalid {what} on FASTA index line {line_no}"))
                    })
            };
            records.push(Record {
                name: fields[0].to_vec(),
                length: num(1, "length")?,
                offset: num(2, "offset")?,
                line_bases: num(3, "line bases")?,
                line_width: num(4, "line width")?,
            });
        }
        Self::new(records)
    }

    /// Writes the index to a `.fai` file at `path` (see [`Index::write`]).
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be created, and the errors listed for
    /// [`Index::write`].
    pub fn write_to_path(&self, path: impl AsRef<Path>) -> io::Result<()> {
        let mut writer = BufWriter::new(File::create(path)?);
        self.write(&mut writer)?;
        writer.flush()
    }

    /// Writes the index in the `.fai` text format.
    ///
    /// # Errors
    ///
    /// Returns any error reported by `writer`.
    pub fn write<W: Write>(&self, mut writer: W) -> io::Result<()> {
        let writer = &mut writer;
        let mut out = Vec::with_capacity(64 * self.records.len());
        for r in &self.records {
            out.extend_from_slice(&r.name);
            writeln!(
                &mut out,
                "\t{}\t{}\t{}\t{}",
                r.length, r.offset, r.line_bases, r.line_width
            )?;
        }
        writer.write_all(&out)
    }

    /// Builds an index by scanning uncompressed FASTA text, giving the same index as
    /// `samtools faidx` (htslib `fai_build_core`) wherever that index reads the bases back
    /// correctly.
    ///
    /// As in `samtools faidx`:
    /// - the name of a sequence is its definition line after `>`, with leading whitespace skipped,
    ///   up to the next whitespace (C `isspace`: space, `\t`, `\n`, `\v`, `\f`, `\r`); it may be
    ///   empty;
    /// - bases are the graphic bytes (`[!-~]`) of a line; whitespace and other bytes after the last
    ///   base of a line count towards the line width, as a `\r` before `\n` does;
    /// - every line of a sequence but the last must have the same width in bytes; the last may be
    ///   narrower, and only empty lines (or lone `\r`) may follow it before the next definition
    ///   line;
    /// - a sequence with no line other than empty ones is left out of the index;
    /// - of two sequences with the same name, only the first is indexed.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] in the cases where `samtools faidx` fails: an
    /// irregular line width, text before the first definition line, a last sequence with no
    /// sequence lines (or no sequences at all). Also returns it where `samtools faidx` would
    /// write an index that reads the wrong bases: a non-graphic byte between two bases of a
    /// line, or a line other than the last with fewer bases than the first line, or a line with
    /// more. Any I/O error from `reader` is returned as is.
    pub fn build<R: BufRead>(mut reader: R) -> io::Result<Self> {
        let mut builder = Builder::default();
        let mut offset = 0u64;
        // The current line, which may span several `fill_buf()` refills.
        let mut in_line = false;
        let mut in_header = false;
        let mut header = Vec::with_capacity(256);
        let mut line = LineStat::default();

        loop {
            let buf = match reader.fill_buf() {
                Ok(buf) => buf,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            };
            if buf.is_empty() {
                if in_line {
                    if in_header {
                        builder.header(&header, offset);
                    } else {
                        builder.line(&line, false)?;
                    }
                }
                break;
            }

            let mut pos = 0usize;
            while pos < buf.len() {
                if !in_line {
                    in_line = true;
                    in_header = buf[pos] == b'>';
                    if in_header {
                        header.clear();
                        pos += 1;
                    } else {
                        line = LineStat::default();
                    }
                }
                let rest = &buf[pos..];
                let Some(nl) = memchr::memchr(b'\n', rest) else {
                    if in_header {
                        header.extend_from_slice(rest);
                    } else {
                        line.feed(rest);
                    }
                    pos = buf.len();
                    break;
                };
                pos += nl + 1;
                in_line = false;
                if in_header {
                    header.extend_from_slice(&rest[..nl]);
                    builder.header(&header, offset + pos as u64);
                } else {
                    line.feed(&rest[..nl]);
                    builder.line(&line, true)?;
                }
            }
            offset += pos as u64;
            reader.consume(pos);
        }
        builder.finish()
    }

    /// Builds an index for the FASTA file at `path`, which may be BGZF-compressed; offsets then
    /// refer to the uncompressed text.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] for plain gzip input, and the errors of
    /// [`Index::build`].
    pub fn build_from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        Self::build_from_reader(File::open(path)?)
    }

    fn build_from_reader<R: Read>(mut reader: R) -> io::Result<Self> {
        let mut head = Vec::with_capacity(Self::MAGIC_LEN);
        (&mut reader)
            .take(Self::MAGIC_LEN as u64)
            .read_to_end(&mut head)?;
        let bgzf = is_bgzf(&head);
        let gzip = head.starts_with(&[0x1f, 0x8b]);
        let stream = BufReader::with_capacity(1 << 20, Cursor::new(head).chain(reader));
        if bgzf {
            Self::build(BgzfReader::new(stream))
        } else if gzip {
            Err(invalid_data(
                "gzip-compressed FASTA must be BGZF-compressed (bgzip) to be indexed",
            ))
        } else {
            Self::build(stream)
        }
    }
}

#[cfg(test)]
mod tests {
    use std::io::{self, Read, Write};

    use okazaki_bgzf::{CompressionLevel, Writer as BgzfWriter};

    use super::*;

    /// Reader that delivers at most `step` bytes per `read` call, mimicking short FIFO/pipe reads.
    struct ShortReader {
        data: Vec<u8>,
        pos: usize,
        step: usize,
    }

    impl Read for ShortReader {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let rem = self.data.len() - self.pos;
            if rem == 0 {
                return Ok(0);
            }
            let n = buf.len().min(self.step).min(rem);
            buf[..n].copy_from_slice(&self.data[self.pos..self.pos + n]);
            self.pos += n;
            Ok(n)
        }
    }

    #[test]
    fn build_from_reader_handles_short_reads_on_plain_bgzf_and_gzip() {
        let fasta = b">chr1\nACGT\nACGT\n>chr2\nTT\n";
        let expected = Index::build(&fasta[..]).unwrap();

        let mut bgzf = BgzfWriter::with_level(Vec::new(), CompressionLevel::FAST);
        bgzf.write_all(fasta).unwrap();
        let bgzf_bytes = bgzf.finish().unwrap();

        for step in [1, 2, 7, 17] {
            let idx_plain = Index::build_from_reader(ShortReader {
                data: fasta.to_vec(),
                pos: 0,
                step,
            })
            .unwrap();
            assert_eq!(idx_plain, expected, "plain step {step}");

            let idx_bgzf = Index::build_from_reader(ShortReader {
                data: bgzf_bytes.clone(),
                pos: 0,
                step,
            })
            .unwrap();
            assert_eq!(idx_bgzf, expected, "bgzf step {step}");
        }

        // Plain gzip delivered in 1-byte reads is still rejected cleanly.
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        gz.write_all(fasta).unwrap();
        let gz_bytes = gz.finish().unwrap();
        let err = Index::build_from_reader(ShortReader {
            data: gz_bytes,
            pos: 0,
            step: 1,
        })
        .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }

    #[test]
    fn build_handles_split_crlf_and_eof_lines_across_small_buffers() {
        let fasta = b"\r\n>chr1 desc\r\nACGT\r\nACGT\r\nAC\r\n\r\n>empty\r\n>chr2\tinfo\nTTTT\nTT";
        let expected = Index::build(&fasta[..]).unwrap();
        for step in [1, 2, 3, 5, 11] {
            let reader = BufReader::with_capacity(
                step,
                ShortReader {
                    data: fasta.to_vec(),
                    pos: 0,
                    step,
                },
            );
            let got = Index::build(reader).unwrap();
            assert_eq!(got, expected, "step {step}");
        }
    }

    #[test]
    fn build_retries_interrupted_fill_buf() {
        struct InterruptingBufReader<'a> {
            data: &'a [u8],
            pos: usize,
            step: usize,
            interrupt_next: bool,
        }

        impl Read for InterruptingBufReader<'_> {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                let avail = self.fill_buf()?;
                let n = avail.len().min(buf.len());
                buf[..n].copy_from_slice(&avail[..n]);
                self.consume(n);
                Ok(n)
            }
        }

        impl BufRead for InterruptingBufReader<'_> {
            fn fill_buf(&mut self) -> io::Result<&[u8]> {
                if self.interrupt_next {
                    self.interrupt_next = false;
                    return Err(io::Error::new(io::ErrorKind::Interrupted, "EINTR"));
                }
                self.interrupt_next = true;
                let end = (self.pos + self.step).min(self.data.len());
                Ok(&self.data[self.pos..end])
            }

            fn consume(&mut self, amt: usize) {
                self.pos = (self.pos + amt).min(self.data.len());
            }
        }

        let fasta = b">chr1 desc\r\nACGT\r\nACGT\r\n>chr2\nTTTT\nTT\n";
        let expected = Index::build(&fasta[..]).unwrap();
        let src = InterruptingBufReader {
            data: fasta,
            pos: 0,
            step: 3,
            interrupt_next: true,
        };
        let got = Index::build(src).unwrap();
        assert_eq!(got, expected);
    }
}
