//! Sequence dictionaries (`.dict`, as written by `samtools dict` and Picard
//! `CreateSequenceDictionary`).
//!
//! A `.dict` file is a SAM header consisting of an optional `@HD` line followed by one `@SQ` line
//! per reference sequence with name (`SN`), length (`LN`), optional MD5 digest (`M5`), URI (`UR`),
//! assembly (`AS`), species (`SP`), and any additional tags.
//!
//! [`Dictionary::from_fasta`] writes the same text as `samtools dict` (with `-u` for the URI),
//! except that text before the first `>` is an error rather than skipped.
//!
//! # Example
//!
//! ```
//! use std::io::Cursor;
//!
//! use okazaki_fasta::{Reader, dict};
//!
//! let fasta = b">chr1 first\nacgt\n>chr2\nGGGG\n";
//! let mut reader = Reader::new(Cursor::new(&fasta[..]));
//! let dictionary = dict::Dictionary::from_fasta(&mut reader, Some(b"file:///ref.fa"))?;
//!
//! let chr1 = dictionary.get(b"chr1").unwrap();
//! assert_eq!(chr1.length, 4);
//! assert_eq!(
//!     chr1.md5_hex().as_deref(),
//!     Some("f1f8f4bf413b16ad135722aa4591043e")
//! );
//!
//! let mut text = Vec::new();
//! dictionary.write(&mut text)?;
//! assert_eq!(dict::Dictionary::read(text.as_slice())?, dictionary);
//! # Ok::<(), std::io::Error>(())
//! ```

use std::fmt::Write as _;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use md5::{Digest, Md5};

use crate::{Reader, Record, fai};

fn invalid_data(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// One `@SQ` sequence entry in a `.dict` sequence dictionary.
///
/// Created with [`SequenceRecord::new`]; the optional fields can then be set directly.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct SequenceRecord {
    /// Sequence name (`SN`).
    pub name: Vec<u8>,
    /// Sequence length in bases (`LN`).
    pub length: u64,
    /// Optional RFC 1321 MD5 digest of the uppercase ASCII graphic sequence (`[!-~]`, `M5`).
    pub md5: Option<[u8; 16]>,
    /// Optional URI pointing to the sequence resource (`UR`).
    pub uri: Option<Vec<u8>>,
    /// Optional genome assembly identifier (`AS`).
    pub assembly: Option<Vec<u8>>,
    /// Optional species name (`SP`).
    pub species: Option<Vec<u8>>,
    /// Additional `@SQ` tags beyond `SN`, `LN`, `M5`, `UR`, `AS`, and `SP`.
    pub extra: Vec<([u8; 2], Vec<u8>)>,
}

impl SequenceRecord {
    /// Creates a sequence record with `name` and `length` and all optional fields unset.
    pub fn new(name: impl Into<Vec<u8>>, length: u64) -> Self {
        Self {
            name: name.into(),
            length,
            md5: None,
            uri: None,
            assembly: None,
            species: None,
            extra: Vec::new(),
        }
    }

    /// Returns the sequence name as a UTF-8 string slice.
    ///
    /// # Errors
    ///
    /// Returns [`std::str::Utf8Error`] if `self.name` is not valid UTF-8.
    #[inline]
    pub fn name_str(&self) -> Result<&str, std::str::Utf8Error> {
        std::str::from_utf8(&self.name)
    }

    /// Returns the MD5 digest formatted as 32 lowercase hexadecimal digits, if present.
    pub fn md5_hex(&self) -> Option<String> {
        let md5 = self.md5?;
        let mut s = String::with_capacity(32);
        for byte in md5 {
            let _ = write!(&mut s, "{byte:02x}");
        }
        Some(s)
    }
}

/// A `.dict` sequence dictionary (`@HD` header and `@SQ` sequence records).
///
/// Created with [`Dictionary::new`], [`Dictionary::default`], or by reading or building one; the
/// fields can then be set directly.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct Dictionary {
    /// Format version from `@HD\tVN:...` (defaults to `b"1.6"`).
    pub version: Vec<u8>,
    /// Optional alignment sort order from `@HD\tSO:...`.
    pub sort_order: Option<Vec<u8>>,
    /// Additional `@HD` tags beyond `VN` and `SO` (e.g. `GO`, `SS`).
    pub header_extra: Vec<([u8; 2], Vec<u8>)>,
    /// Sequence records in dictionary order.
    pub sequences: Vec<SequenceRecord>,
}

impl Default for Dictionary {
    fn default() -> Self {
        Self {
            version: b"1.6".to_vec(),
            sort_order: None,
            header_extra: Vec::new(),
            sequences: Vec::new(),
        }
    }
}

impl Dictionary {
    /// Creates a dictionary of `sequences` with the default `@HD` line, `@HD\tVN:1.6`.
    pub fn new(sequences: Vec<SequenceRecord>) -> Self {
        Self {
            sequences,
            ..Self::default()
        }
    }

    /// Reads a `.dict` sequence dictionary from a file path.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened, or under the conditions listed for
    /// [`Dictionary::read`].
    pub fn read_from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        Self::read(BufReader::new(File::open(path)?))
    }

    /// Reads a `.dict` sequence dictionary in SAM header format from `reader`.
    ///
    /// Empty lines and SAM header lines other than `@HD` and `@SQ` (such as `@RG`, `@PG` and
    /// `@CO`) are skipped; trailing `\r` is stripped. An empty `SN` value, which `samtools dict`
    /// writes for a definition line starting with whitespace, is accepted.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if a line does not start with a two-letter record
    /// type such as `@SQ`, an `@HD` or `@SQ` field is malformed, an `@SQ` line is missing `SN` or
    /// `LN`, a length does not parse as `u64`, or an `M5` tag is not 32 hexadecimal
    /// characters; and any I/O error from `reader`.
    pub fn read<R: BufRead>(mut reader: R) -> io::Result<Self> {
        let mut dict = Self::default();
        let mut line = Vec::new();
        let mut line_no = 0usize;
        let mut seen_hd = false;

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
            let mut fields = text.split(|&b| b == b'\t');
            let Some(record_type) = fields.next() else {
                continue;
            };
            match record_type {
                b"@HD" => {
                    if seen_hd {
                        return Err(invalid_data(format!(
                            "duplicate @HD header on line {line_no}"
                        )));
                    }
                    seen_hd = true;
                    let mut version = None;
                    for field in fields {
                        let (tag, value) = split_tag(field, line_no)?;
                        match tag {
                            [b'V', b'N'] => version = Some(value.to_vec()),
                            [b'S', b'O'] => dict.sort_order = Some(value.to_vec()),
                            other => dict.header_extra.push((other, value.to_vec())),
                        }
                    }
                    if let Some(v) = version {
                        dict.version = v;
                    }
                },
                b"@SQ" => {
                    let mut name: Option<Vec<u8>> = None;
                    let mut length: Option<u64> = None;
                    let mut md5: Option<[u8; 16]> = None;
                    let mut uri: Option<Vec<u8>> = None;
                    let mut assembly: Option<Vec<u8>> = None;
                    let mut species: Option<Vec<u8>> = None;
                    let mut extra: Vec<([u8; 2], Vec<u8>)> = Vec::new();

                    for field in fields {
                        let (tag, value) = split_tag(field, line_no)?;
                        match tag {
                            [b'S', b'N'] => name = Some(value.to_vec()),
                            [b'L', b'N'] => {
                                let len = std::str::from_utf8(value)
                                    .ok()
                                    .and_then(|s| s.parse::<u64>().ok())
                                    .ok_or_else(|| {
                                        invalid_data(format!(
                                            "invalid LN value on dictionary line {line_no}"
                                        ))
                                    })?;
                                length = Some(len);
                            },
                            [b'M', b'5'] => md5 = Some(parse_md5_hex(value, line_no)?),
                            [b'U', b'R'] => uri = Some(value.to_vec()),
                            [b'A', b'S'] => assembly = Some(value.to_vec()),
                            [b'S', b'P'] => species = Some(value.to_vec()),
                            other => extra.push((other, value.to_vec())),
                        }
                    }

                    let name = name.ok_or_else(|| {
                        invalid_data(format!("@SQ line {line_no} is missing SN tag"))
                    })?;
                    let length = length.ok_or_else(|| {
                        invalid_data(format!("@SQ line {line_no} is missing LN tag"))
                    })?;
                    dict.sequences.push(SequenceRecord {
                        name,
                        length,
                        md5,
                        uri,
                        assembly,
                        species,
                        extra,
                    });
                },
                _ if record_type.len() == 3 && record_type[0] == b'@' => {},
                _ => {
                    return Err(invalid_data(format!(
                        "unexpected record type on dictionary line {line_no}: {}",
                        String::from_utf8_lossy(record_type)
                    )));
                },
            }
        }
        Ok(dict)
    }

    /// Writes this dictionary to `path` in SAM header `.dict` format.
    ///
    /// # Errors
    ///
    /// Returns any error from creating or writing the file.
    pub fn write_to_path(&self, path: impl AsRef<Path>) -> io::Result<()> {
        let mut writer = BufWriter::new(File::create(path)?);
        self.write(&mut writer)?;
        writer.flush()
    }

    /// Writes this dictionary in SAM header `.dict` format to `writer`.
    ///
    /// # Errors
    ///
    /// Returns any error reported by `writer`.
    pub fn write<W: Write>(&self, mut writer: W) -> io::Result<()> {
        let mut out = Vec::with_capacity(64 + self.sequences.len() * 96);
        out.extend_from_slice(b"@HD\tVN:");
        out.extend_from_slice(&self.version);
        if let Some(so) = &self.sort_order {
            out.extend_from_slice(b"\tSO:");
            out.extend_from_slice(so);
        }
        for (tag, value) in &self.header_extra {
            out.push(b'\t');
            out.extend_from_slice(tag);
            out.push(b':');
            out.extend_from_slice(value);
        }
        out.push(b'\n');

        for seq in &self.sequences {
            out.extend_from_slice(b"@SQ\tSN:");
            out.extend_from_slice(&seq.name);
            let _ = write!(&mut out, "\tLN:{}", seq.length);
            if let Some(md5) = &seq.md5 {
                out.extend_from_slice(b"\tM5:");
                for &b in md5 {
                    out.push(HEX_LOWER[usize::from(b >> 4)]);
                    out.push(HEX_LOWER[usize::from(b & 0x0f)]);
                }
            }
            if let Some(uri) = &seq.uri {
                out.extend_from_slice(b"\tUR:");
                out.extend_from_slice(uri);
            }
            if let Some(assembly) = &seq.assembly {
                out.extend_from_slice(b"\tAS:");
                out.extend_from_slice(assembly);
            }
            if let Some(species) = &seq.species {
                out.extend_from_slice(b"\tSP:");
                out.extend_from_slice(species);
            }
            for (tag, value) in &seq.extra {
                out.push(b'\t');
                out.extend_from_slice(tag);
                out.push(b':');
                out.extend_from_slice(value);
            }
            out.push(b'\n');
        }
        writer.write_all(&out)
    }

    /// Returns an empty dictionary with the `@HD` line `samtools dict` writes,
    /// `@HD\tVN:1.0\tSO:unsorted`.
    fn samtools_dict() -> Self {
        Self {
            version: b"1.0".to_vec(),
            sort_order: Some(b"unsorted".to_vec()),
            ..Self::default()
        }
    }

    /// Builds a dictionary from a `.fai` index.
    ///
    /// Sequences inherit their names and lengths in index order; optional fields (`md5`, `uri`,
    /// `assembly`, `species`) are left unset because `.fai` does not store them. The `@HD` line
    /// is the one `samtools dict` writes, `@HD\tVN:1.0\tSO:unsorted`.
    pub fn from_fai(index: &fai::Index) -> Self {
        let sequences = index
            .records()
            .iter()
            .map(|rec| SequenceRecord::new(rec.name.clone(), rec.length))
            .collect();
        Self {
            sequences,
            ..Self::samtools_dict()
        }
    }

    /// Builds a dictionary by streaming all records from a FASTA [`Reader`], as `samtools dict`
    /// does, computing each sequence's base count (`LN`) and RFC 1321 MD5 digest (`M5`) over
    /// uppercase ASCII graphic characters (`[!-~]`, SAMv1 §1.3.2).
    ///
    /// As in `samtools dict`, the `@HD` line is `@HD\tVN:1.0\tSO:unsorted`; the name (`SN`) is the
    /// definition line up to its first whitespace (C `isspace`), so it is empty when the line
    /// starts with whitespace; and every record is listed, including empty sequences and repeated
    /// names. When `uri` is `Some`, it is stored as the `UR` tag on every sequence record.
    ///
    /// # Errors
    ///
    /// Returns any read or parse error from `reader`, such as
    /// [`io::ErrorKind::InvalidData`] for text before the first `>` (which `samtools dict`
    /// skips).
    pub fn from_fasta<R: BufRead>(reader: &mut Reader<R>, uri: Option<&[u8]>) -> io::Result<Self> {
        let mut sequences = Vec::new();
        let mut record = Record::default();
        let mut scratch = Vec::new();

        while reader.read_record(&mut record)? {
            let head = record.as_ref().head();
            let id = &head[..head
                .iter()
                .position(|&b| is_c_space(b))
                .unwrap_or(head.len())];
            let (md5, len) = sequence_md5(&record.sequence, &mut scratch);
            let mut rec = SequenceRecord::new(id.to_vec(), len);
            rec.md5 = Some(md5);
            rec.uri = uri.map(<[u8]>::to_vec);
            sequences.push(rec);
        }

        Ok(Self {
            sequences,
            ..Self::samtools_dict()
        })
    }

    /// Returns the first sequence record whose name equals `name`.
    pub fn get(&self, name: &[u8]) -> Option<&SequenceRecord> {
        self.sequences.iter().find(|s| s.name == name)
    }

    /// Returns the first sequence record whose MD5 digest equals `md5`.
    pub fn find_by_md5(&self, md5: &[u8; 16]) -> Option<&SequenceRecord> {
        self.sequences.iter().find(|s| s.md5.as_ref() == Some(md5))
    }
}

const HEX_LOWER: &[u8; 16] = b"0123456789abcdef";

/// Whether `b` is whitespace for C `isspace` in the C locale.
fn is_c_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r')
}

fn split_tag(field: &[u8], line_no: usize) -> io::Result<([u8; 2], &[u8])> {
    if field.len() < 3 || field[2] != b':' {
        return Err(invalid_data(format!(
            "malformed tag field on dictionary line {line_no}: {}",
            String::from_utf8_lossy(field)
        )));
    }
    Ok(([field[0], field[1]], &field[3..]))
}

fn parse_hex_nibble(b: u8) -> Option<u8> {
    match b {
        b'0'..=b'9' => Some(b - b'0'),
        b'a'..=b'f' => Some(b - b'a' + 10),
        b'A'..=b'F' => Some(b - b'A' + 10),
        _ => None,
    }
}

fn parse_md5_hex(hex: &[u8], line_no: usize) -> io::Result<[u8; 16]> {
    if hex.len() != 32 {
        return Err(invalid_data(format!(
            "invalid M5 length {} on dictionary line {line_no} (expected 32 hex digits)",
            hex.len()
        )));
    }
    let mut out = [0u8; 16];
    for (i, pair) in hex.as_chunks::<2>().0.iter().enumerate() {
        let hi = parse_hex_nibble(pair[0]).ok_or_else(|| {
            invalid_data(format!(
                "invalid hex digit in M5 tag on dictionary line {line_no}"
            ))
        })?;
        let lo = parse_hex_nibble(pair[1]).ok_or_else(|| {
            invalid_data(format!(
                "invalid hex digit in M5 tag on dictionary line {line_no}"
            ))
        })?;
        out[i] = (hi << 4) | lo;
    }
    Ok(out)
}

/// Computes the RFC 1321 MD5 digest and base count over uppercase ASCII graphic sequence bytes
/// (`[!-~]`, SAMv1 §1.3.2).
fn sequence_md5(seq: &[u8], scratch: &mut Vec<u8>) -> ([u8; 16], u64) {
    let mut hasher = Md5::new();
    let len = if seq
        .iter()
        .all(|b| b.is_ascii_graphic() && !b.is_ascii_lowercase())
    {
        hasher.update(seq);
        seq.len() as u64
    } else {
        scratch.clear();
        scratch.reserve(seq.len());
        for &b in seq {
            if b.is_ascii_graphic() {
                scratch.push(b.to_ascii_uppercase());
            }
        }
        hasher.update(&*scratch);
        scratch.len() as u64
    };
    (hasher.finalize().into(), len)
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;

    use super::*;

    #[test]
    fn from_fasta_md5_round_trip_and_lookups() {
        let fasta = b">chr1 first contig\nacgt\n>chr2 second\nGG cc\n";
        let mut reader = Reader::new(Cursor::new(&fasta[..]));
        let mut dict = Dictionary::from_fasta(&mut reader, Some(b"file:///ref.fa")).unwrap();
        dict.sort_order = Some(b"unsorted".to_vec());
        dict.sequences[0].assembly = Some(b"GRCh38".to_vec());
        dict.sequences[0].species = Some(b"Homo sapiens".to_vec());
        dict.sequences[0].extra.push((*b"AH", b"chr1:1-4".to_vec()));

        // MD5("ACGT") = f1f8f4bf413b16ad135722aa4591043e
        let expected_md5 = [
            0xf1, 0xf8, 0xf4, 0xbf, 0x41, 0x3b, 0x16, 0xad, 0x13, 0x57, 0x22, 0xaa, 0x45, 0x91,
            0x04, 0x3e,
        ];
        let chr1 = dict.get(b"chr1").unwrap();
        assert_eq!(chr1.name_str().unwrap(), "chr1");
        assert_eq!(chr1.length, 4);
        assert_eq!(chr1.md5, Some(expected_md5));
        assert_eq!(
            chr1.md5_hex().as_deref(),
            Some("f1f8f4bf413b16ad135722aa4591043e")
        );
        assert_eq!(dict.find_by_md5(&expected_md5), Some(chr1));
        assert!(dict.get(b"missing").is_none());

        // `>chr2 second\nGG cc\n` strips whitespace so LN matches the digested graphic bases.
        let chr2 = dict.get(b"chr2").unwrap();
        assert_eq!(chr2.length, 4);
        assert_eq!(chr2.md5, Some(Md5::digest(b"GGCC").into()));

        // Write and re-read round-trip.
        let mut buf = Vec::new();
        dict.write(&mut buf).unwrap();
        let parsed = Dictionary::read(buf.as_slice()).unwrap();
        assert_eq!(parsed, dict);

        // Path round-trip.
        let path =
            std::env::temp_dir().join(format!("okazaki-fasta-dict-{}.dict", std::process::id()));
        dict.write_to_path(&path).unwrap();
        assert_eq!(Dictionary::read_from_path(&path).unwrap(), dict);
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn from_fai_and_malformed_dict() {
        let fasta = b">s1\nACGT\n>s2\nGGCCAA\n";
        let index = fai::Index::build(&fasta[..]).unwrap();
        let dict = Dictionary::from_fai(&index);
        assert_eq!(dict.sequences.len(), 2);
        let built = Dictionary::new(dict.sequences.clone());
        assert_eq!(
            (built.version.as_slice(), built.sort_order),
            (&b"1.6"[..], None)
        );
        assert_eq!(built.sequences, dict.sequences);
        assert_eq!(dict.sequences[0].name, b"s1");
        assert_eq!(dict.sequences[0].length, 4);
        assert_eq!(dict.sequences[0].md5, None);
        assert_eq!(dict.sequences[1].name, b"s2");
        assert_eq!(dict.sequences[1].length, 6);

        // Accepts uppercase hex in M5 and @CO comments.
        let text = b"@HD\tVN:1.6\r\n@CO\tcomment\r\n@SQ\tSN:c1\tLN:4\tM5:F1F8F4BF413B16AD135722AA4591043E\r\n";
        let parsed = Dictionary::read(&text[..]).unwrap();
        assert_eq!(parsed.sequences.len(), 1);
        assert_eq!(
            parsed.sequences[0].md5_hex().as_deref(),
            Some("f1f8f4bf413b16ad135722aa4591043e")
        );

        // Rejects malformed entries.
        for bad in [
            &b"@SQ\tLN:10\n"[..],
            b"@SQ\tSN:chr1\n",
            b"@SQ\tSN:chr1\tLN:notanumber\n",
            b"@SQ\tSN:chr1\tLN:10\tM5:1234\n",
            b"@SQ\tSN:chr1\tLN:10\tM5:zzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzz\n",
            b"@SQ\tBADTAG\n",
            b"SQ\tSN:chr1\tLN:10\n",
            b"@SQX\tSN:chr1\tLN:10\n",
        ] {
            assert_eq!(
                Dictionary::read(bad).unwrap_err().kind(),
                io::ErrorKind::InvalidData,
                "{}",
                String::from_utf8_lossy(bad)
            );
        }
    }

    #[test]
    fn from_fasta_filters_non_graphic_bytes() {
        let fasta = b">chr1\n a\x01c\x7fg\tT\x80\n";
        let mut reader = Reader::new(Cursor::new(&fasta[..]));
        let dict = Dictionary::from_fasta(&mut reader, None).unwrap();
        assert_eq!(dict.sequences.len(), 1);
        assert_eq!(dict.sequences[0].length, 4);
        assert_eq!(
            dict.sequences[0].md5_hex().as_deref(),
            Some("f1f8f4bf413b16ad135722aa4591043e")
        );
    }

    #[test]
    fn header_extra_tags_round_trip() {
        let text = b"@HD\tVN:1.6\tSO:coordinate\tGO:query\tSS:coordinate:queryname\n@SQ\tSN:chr1\tLN:100\n";
        let parsed = Dictionary::read(&text[..]).unwrap();
        assert_eq!(parsed.version, b"1.6");
        assert_eq!(parsed.sort_order.as_deref(), Some(&b"coordinate"[..]));
        assert_eq!(
            parsed.header_extra,
            vec![
                (*b"GO", b"query".to_vec()),
                (*b"SS", b"coordinate:queryname".to_vec()),
            ]
        );

        let mut out = Vec::new();
        parsed.write(&mut out).unwrap();
        assert_eq!(out, text);
        assert_eq!(Dictionary::read(out.as_slice()).unwrap(), parsed);
    }

    #[test]
    fn from_fasta_matches_samtools_dict() {
        let fasta = b">chr1 first\nacgt\n>chr2\nGG cc\n> desc\nACGT\n>empty\n>chr1\nGG\n>a\x0bb\nAC\r\n>\nA C\x01\x7f\x80g\n>last\n";
        // `samtools dict -u file:///ref.fa` 1.24.
        let samtools = "@HD\tVN:1.0\tSO:unsorted\n\
            @SQ\tSN:chr1\tLN:4\tM5:f1f8f4bf413b16ad135722aa4591043e\tUR:file:///ref.fa\n\
            @SQ\tSN:chr2\tLN:4\tM5:1ab520b9a89ee12d10dfc2391db04ff4\tUR:file:///ref.fa\n\
            @SQ\tSN:\tLN:4\tM5:f1f8f4bf413b16ad135722aa4591043e\tUR:file:///ref.fa\n\
            @SQ\tSN:empty\tLN:0\tM5:d41d8cd98f00b204e9800998ecf8427e\tUR:file:///ref.fa\n\
            @SQ\tSN:chr1\tLN:2\tM5:86d8d92aba9ecf9bbf89f69cb3e49588\tUR:file:///ref.fa\n\
            @SQ\tSN:a\tLN:2\tM5:4144e097d2fa7a491cec2a7a4322f2bc\tUR:file:///ref.fa\n\
            @SQ\tSN:\tLN:3\tM5:33f786e15eb427ffd3edec16cfdc0cd2\tUR:file:///ref.fa\n\
            @SQ\tSN:last\tLN:0\tM5:d41d8cd98f00b204e9800998ecf8427e\tUR:file:///ref.fa\n";
        let mut reader = Reader::new(Cursor::new(&fasta[..]));
        let dict = Dictionary::from_fasta(&mut reader, Some(b"file:///ref.fa")).unwrap();
        let mut text = Vec::new();
        dict.write(&mut text).unwrap();
        assert_eq!(String::from_utf8(text).unwrap(), samtools);
        assert_eq!(Dictionary::read(samtools.as_bytes()).unwrap(), dict);

        let index = fai::Index::build(&b">s1\nACGT\n"[..]).unwrap();
        let mut text = Vec::new();
        Dictionary::from_fai(&index).write(&mut text).unwrap();
        assert_eq!(text, b"@HD\tVN:1.0\tSO:unsorted\n@SQ\tSN:s1\tLN:4\n");
    }

    #[test]
    fn read_skips_other_header_records() {
        // A dictionary cut from `samtools view -H`.
        let text = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n\
            @RG\tID:rg1\tSM:s1\n@PG\tID:minimap2\tPN:minimap2\tCL:minimap2 -a ref.fa\n\
            @CO\tfree text\n@SQ\tSN:chr2\tLN:50\n";
        let dict = Dictionary::read(&text[..]).unwrap();
        let names: Vec<&[u8]> = dict.sequences.iter().map(|s| &s.name[..]).collect();
        assert_eq!(names, [&b"chr1"[..], b"chr2"]);
        assert_eq!(dict.sequences[1].length, 50);
    }
}
