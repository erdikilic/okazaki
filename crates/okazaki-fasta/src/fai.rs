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

/// A sequence being scanned by [`Index::build`].
struct PendingRecord {
    record: Record,
    /// Set once a line shorter than `line_bases` (or an empty line) has been seen; any further
    /// bases make the layout irregular.
    ended: bool,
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
            out.extend_from_slice(
                format!(
                    "\t{}\t{}\t{}\t{}\n",
                    r.length, r.offset, r.line_bases, r.line_width
                )
                .as_bytes(),
            );
        }
        writer.write_all(&out)
    }

    /// Builds an index by scanning uncompressed FASTA text.
    ///
    /// The name of a sequence is its definition line after `>` up to the first space or tab.
    /// Within a sequence every line but the last must have the same number of bases and the same
    /// terminator (`\n` or `\r\n`); the last line may be shorter, and empty lines may follow it
    /// before the next definition line. An empty sequence gets `line_bases` and `line_width` of
    /// zero.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the line layout of a sequence is irregular, if
    /// non-empty text precedes the first definition line, if a name is empty, or if two
    /// sequences share a name; and any I/O error from `reader`.
    pub fn build<R: BufRead>(mut reader: R) -> io::Result<Self> {
        let mut records = Vec::new();
        let mut pending: Option<PendingRecord> = None;
        let mut offset = 0u64;
        let mut line = Vec::new();
        loop {
            line.clear();
            let n = reader.read_until(b'\n', &mut line)?;
            if n == 0 {
                break;
            }
            offset += n as u64;

            if line[0] == b'>' {
                records.extend(pending.take().map(|p| p.record));
                let header = line.strip_suffix(b"\n").unwrap_or(&line);
                let header = header.strip_suffix(b"\r").unwrap_or(header);
                let name: Vec<u8> = header[1..]
                    .iter()
                    .copied()
                    .take_while(|&b| b != b' ' && b != b'\t')
                    .collect();
                if name.is_empty() {
                    return Err(invalid_data(format!(
                        "empty FASTA sequence name at byte offset {}",
                        offset - n as u64
                    )));
                }
                pending = Some(PendingRecord {
                    record: Record {
                        name,
                        length: 0,
                        offset,
                        line_bases: 0,
                        line_width: 0,
                    },
                    ended: false,
                });
                continue;
            }

            let content = line.strip_suffix(b"\n").unwrap_or(&line);
            let bases = content.strip_suffix(b"\r").unwrap_or(content).len() as u64;
            let Some(p) = pending.as_mut() else {
                if bases == 0 {
                    continue;
                }
                return Err(invalid_data(
                    "FASTA sequence data before the first '>' definition line",
                ));
            };
            if bases == 0 {
                p.ended = true;
                continue;
            }
            let r = &mut p.record;
            let width = n as u64;
            let irregular = if p.ended {
                true
            } else if r.line_bases == 0 {
                r.line_bases = bases;
                r.line_width = width;
                false
            } else if bases < r.line_bases || (bases == r.line_bases && !line.ends_with(b"\n")) {
                // A shorter line, or a full line without a terminator at the end of the input,
                // can only be the last line of the sequence.
                p.ended = true;
                false
            } else {
                bases > r.line_bases || width != r.line_width
            };
            if irregular {
                return Err(invalid_data(format!(
                    "different line length in FASTA sequence {}",
                    String::from_utf8_lossy(&r.name)
                )));
            }
            r.length += bases;
        }
        records.extend(pending.map(|p| p.record));
        Self::new(records)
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
}
