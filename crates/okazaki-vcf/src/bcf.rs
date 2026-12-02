//! BCF 2.2 reading and writing.
//!
//! [`Reader`] reads the binary header and records of a BCF file and decodes each record into a
//! VCF [`Record`], formatting its typed values as VCF text: integers in decimal, floats as the
//! shortest decimal that reads back as the same `f32`, genotypes as allele indices separated by
//! `/` or `|`. All accessors of [`Record`], including typed INFO and FORMAT values, therefore
//! work the same for VCF and BCF input. Missing values become `.`; a FORMAT field that a
//! sample does not carry (its vector starts with the end-of-vector marker) is written as `.`,
//! or omitted when no later field of the sample is present.
//!
//! [`Writer`] encodes VCF [`Record`]s as BCF, BGZF-compressed or uncompressed, choosing the
//! smallest integer type for each value and padding per-sample vectors as BCF 2.2 specifies.
//! [`IndexedReader`] reads the records overlapping a region with a CSI index (see
//! [`crate::csi`]).
//!
//! The header's string and contig dictionaries are built as BCF 2.2 specifies: `PASS` first,
//! then FILTER, INFO and FORMAT IDs in header order, with `IDX` fields taking precedence. The
//! writer stores the header text unchanged and encodes records with the same dictionaries.
//!
//! ```
//! use okazaki_vcf::bcf;
//!
//! // A BCF file without records: magic, header length and header text.
//! let text = b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\0";
//! let mut raw = b"BCF\x02\x02".to_vec();
//! raw.extend_from_slice(&(text.len() as u32).to_le_bytes());
//! raw.extend_from_slice(text);
//!
//! let mut reader = bcf::Reader::from_decompressed(raw.as_slice());
//! let header = reader.read_header()?;
//! assert_eq!(header.file_format(), "VCFv4.3");
//! assert!(!reader.read_record(&mut okazaki_vcf::Record::default())?);
//! # Ok::<(), std::io::Error>(())
//! ```

use std::fmt::Write as _;
use std::io::{self, BufRead, Read};
use std::path::Path;

use crate::header::{Header, Type};
use crate::record::Record;
use crate::value::write_float;

mod indexed_reader;
mod reader_builder;
mod writer;

pub use indexed_reader::{IndexedReader, Query};
pub use reader_builder::ReaderBuilder;
pub use writer::{Writer, WriterBuilder};

/// Upper bound on bytes reserved up front from a length field read from untrusted input.
const MAX_PREALLOC_BYTES: usize = 1 << 22;

const TYPE_MISSING: u8 = 0;
const TYPE_INT8: u8 = 1;
const TYPE_INT16: u8 = 2;
const TYPE_INT32: u8 = 3;
const TYPE_FLOAT: u8 = 5;
const TYPE_CHAR: u8 = 7;

const FLOAT_MISSING: u32 = 0x7f80_0001;
const FLOAT_END_OF_VECTOR: u32 = 0x7f80_0002;

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// One decoded integer or float element of a typed vector.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Element {
    Int(i32),
    Float(f32),
    Missing,
    EndOfVector,
}

/// Size in bytes of one element of BCF type `ty`.
fn type_size(ty: u8) -> io::Result<usize> {
    match ty {
        TYPE_MISSING => Ok(0),
        TYPE_INT8 | TYPE_CHAR => Ok(1),
        TYPE_INT16 => Ok(2),
        TYPE_INT32 | TYPE_FLOAT => Ok(4),
        _ => Err(invalid(format!("invalid BCF value type {ty}"))),
    }
}

/// Decodes element `i` of a vector of numeric type `ty` stored in `raw`.
fn element(ty: u8, raw: &[u8], i: usize) -> Element {
    match ty {
        TYPE_INT8 => match raw[i] as i8 {
            i8::MIN => Element::Missing,
            -127 => Element::EndOfVector,
            v => Element::Int(i32::from(v)),
        },
        TYPE_INT16 => match i16::from_le_bytes([raw[2 * i], raw[2 * i + 1]]) {
            i16::MIN => Element::Missing,
            -32767 => Element::EndOfVector,
            v => Element::Int(i32::from(v)),
        },
        TYPE_INT32 => {
            let b = &raw[4 * i..4 * i + 4];
            match i32::from_le_bytes([b[0], b[1], b[2], b[3]]) {
                i32::MIN => Element::Missing,
                -2_147_483_647 => Element::EndOfVector,
                v => Element::Int(v),
            }
        },
        TYPE_FLOAT => {
            let b = &raw[4 * i..4 * i + 4];
            match u32::from_le_bytes([b[0], b[1], b[2], b[3]]) {
                FLOAT_MISSING => Element::Missing,
                FLOAT_END_OF_VECTOR => Element::EndOfVector,
                bits => Element::Float(f32::from_bits(bits)),
            }
        },
        _ => Element::Missing,
    }
}

/// A bounds-checked cursor over a record's shared or individual data.
struct Cursor<'a> {
    data: &'a [u8],
    pos: usize,
}

impl<'a> Cursor<'a> {
    fn take(&mut self, n: usize) -> io::Result<&'a [u8]> {
        let end = self
            .pos
            .checked_add(n)
            .filter(|&end| end <= self.data.len())
            .ok_or_else(|| invalid("truncated BCF record"))?;
        let s = &self.data[self.pos..end];
        self.pos = end;
        Ok(s)
    }

    fn u32(&mut self) -> io::Result<u32> {
        let b = self.take(4)?;
        Ok(u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }

    /// Reads a type descriptor byte (and an overflow count) and returns `(type, count)`.
    fn descriptor(&mut self) -> io::Result<(u8, usize)> {
        let b = self.take(1)?[0];
        let ty = b & 0x0f;
        type_size(ty)?;
        let mut count = usize::from(b >> 4);
        if count == 15 {
            count = usize::try_from(self.typed_int()?)
                .map_err(|_| invalid("negative BCF vector length"))?;
        }
        Ok((ty, count))
    }

    /// Reads a typed vector and returns `(type, count, raw element bytes)`.
    fn typed(&mut self) -> io::Result<(u8, usize, &'a [u8])> {
        let (ty, count) = self.descriptor()?;
        let len = count
            .checked_mul(type_size(ty)?)
            .ok_or_else(|| invalid("BCF vector length overflow"))?;
        Ok((ty, count, self.take(len)?))
    }

    /// Reads a typed single integer (a dictionary key or a vector length).
    fn typed_int(&mut self) -> io::Result<i32> {
        let b = self.take(1)?[0];
        let ty = b & 0x0f;
        if b >> 4 != 1 || !matches!(ty, TYPE_INT8 | TYPE_INT16 | TYPE_INT32) {
            return Err(invalid("expected a typed BCF integer"));
        }
        let raw = self.take(type_size(ty)?)?;
        match element(ty, raw, 0) {
            Element::Int(v) => Ok(v),
            _ => Err(invalid("missing BCF integer")),
        }
    }

    /// Reads a typed string; returns it without NUL padding.
    fn typed_str(&mut self) -> io::Result<&'a str> {
        let (ty, count, raw) = self.typed()?;
        if count == 0 || ty == TYPE_MISSING {
            return Ok("");
        }
        if ty != TYPE_CHAR {
            return Err(invalid("expected a BCF character vector"));
        }
        trim_nul(raw)
    }
}

/// Returns `raw` up to its first NUL byte as UTF-8.
fn trim_nul(raw: &[u8]) -> io::Result<&str> {
    let end = memchr::memchr(0, raw).unwrap_or(raw.len());
    std::str::from_utf8(&raw[..end]).map_err(|_| invalid("BCF string is not UTF-8"))
}

/// Looks up dictionary entry `idx`.
fn lookup<'d>(dict: &'d [Option<String>], idx: i32, what: &str) -> io::Result<&'d str> {
    usize::try_from(idx)
        .ok()
        .and_then(|i| dict.get(i))
        .and_then(Option::as_deref)
        .ok_or_else(|| {
            invalid(format!(
                "BCF {what} index {idx} not in the header dictionary"
            ))
        })
}

/// Appends a numeric vector as comma-separated VCF text, stopping at the end-of-vector marker.
/// Returns the number of elements written.
fn push_numbers(out: &mut String, ty: u8, count: usize, raw: &[u8]) -> usize {
    let mut n = 0;
    for i in 0..count {
        let e = element(ty, raw, i);
        if e == Element::EndOfVector {
            break;
        }
        if n > 0 {
            out.push(',');
        }
        match e {
            Element::Int(v) => {
                let _ = write!(out, "{v}");
            },
            Element::Float(x) => write_float(out, x),
            Element::Missing | Element::EndOfVector => out.push('.'),
        }
        n += 1;
    }
    n
}

/// Appends one typed vector as VCF text: numbers, or a string for character vectors. Writes `.`
/// for a vector without elements.
fn push_vector(out: &mut String, ty: u8, count: usize, raw: &[u8]) -> io::Result<()> {
    let written = match ty {
        TYPE_CHAR => {
            let s = trim_nul(raw)?;
            out.push_str(s);
            s.len()
        },
        TYPE_MISSING => 0,
        _ => push_numbers(out, ty, count, raw),
    };
    if written == 0 {
        out.push('.');
    }
    Ok(())
}

/// Appends a BCF genotype vector (`(allele + 1) << 1 | phased`) as VCF text. Returns `false`
/// if the vector holds no alleles.
fn push_genotype(out: &mut String, ty: u8, count: usize, raw: &[u8]) -> bool {
    let mut n = 0;
    for i in 0..count {
        let v = match element(ty, raw, i) {
            Element::EndOfVector => break,
            Element::Int(v) => v,
            Element::Missing | Element::Float(_) => 0,
        };
        if n > 0 {
            out.push(if v & 1 == 1 { '|' } else { '/' });
        }
        match (v >> 1) - 1 {
            a if a < 0 => out.push('.'),
            a => {
                let _ = write!(out, "{a}");
            },
        }
        n += 1;
    }
    n > 0
}

/// Decoding tables derived from the header.
#[derive(Debug, Default)]
struct Dictionaries {
    strings: Vec<Option<String>>,
    contigs: Vec<Option<String>>,
    /// INFO and FORMAT key types by string dictionary index.
    info_types: Vec<Option<Type>>,
}

impl Dictionaries {
    fn new(header: &Header) -> Self {
        let strings = header.string_dictionary();
        let info_types = strings
            .iter()
            .map(|s| s.as_deref().and_then(|id| header.info(id)).map(|d| d.ty))
            .collect();
        Self {
            strings,
            contigs: header.contig_dictionary(),
            info_types,
        }
    }
}

/// A BCF reader.
///
/// Call [`Reader::read_header`] once, then [`Reader::read_record`] until it returns
/// `Ok(false)`.
#[derive(Debug)]
pub struct Reader<R> {
    inner: R,
    dicts: Dictionaries,
    shared: Vec<u8>,
    indiv: Vec<u8>,
}

impl<R: Read> Reader<okazaki_bgzf::Reader<R>> {
    /// Creates a reader over BGZF-compressed BCF data.
    pub fn new(inner: R) -> Self {
        Self::from_decompressed(okazaki_bgzf::Reader::new(inner))
    }
}

impl Reader<Box<dyn BufRead + Send>> {
    /// Opens a BCF file, compressed with BGZF or uncompressed, detected from its first bytes, and
    /// decodes it on the calling thread; see [`ReaderBuilder`] for other settings.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened or its first bytes cannot be read.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        ReaderBuilder::new().build_from_path(path)
    }
}

impl<R> Reader<R> {
    /// Creates a reader over uncompressed BCF data.
    pub fn from_decompressed(inner: R) -> Self {
        Self {
            inner,
            dicts: Dictionaries::default(),
            shared: Vec::new(),
            indiv: Vec::new(),
        }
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

impl<R: Read> Reader<R> {
    /// Reads the BCF magic number and header text, and builds the dictionaries used to decode
    /// records.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the magic number is not `BCF\2\1` or
    /// `BCF\2\2`, [`io::ErrorKind::UnexpectedEof`] if the stream ends inside the header, and the
    /// errors listed for [`Header::parse`].
    pub fn read_header(&mut self) -> io::Result<Header> {
        let mut magic = [0u8; 9];
        self.inner.read_exact(&mut magic)?;
        if &magic[..4] != b"BCF\x02" || !matches!(magic[4], 1 | 2) {
            return Err(invalid("invalid BCF magic number (expected BCF\\2\\2)"));
        }
        let l_text = u32::from_le_bytes([magic[5], magic[6], magic[7], magic[8]]) as usize;
        let mut text = Vec::new();
        read_exact_into(&mut self.inner, &mut text, l_text)?;
        let header = Header::parse(&text)?;
        self.dicts = Dictionaries::new(&header);
        Ok(header)
    }

    /// Returns an iterator over the remaining records as owned [`Record`]s.
    ///
    /// Each item allocates a record; [`read_record`](Self::read_record) with a reused
    /// [`Record`] avoids that. The iterator ends after the first error.
    pub fn records(&mut self) -> Records<'_, R> {
        Records {
            reader: self,
            done: false,
        }
    }

    /// Reads the next record and stores it in `record` as a VCF data line. Returns `Ok(false)`
    /// at end of input.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::UnexpectedEof`] if the stream ends inside a record, and
    /// [`io::ErrorKind::InvalidData`] if the record is malformed or refers to a contig, filter,
    /// INFO or FORMAT key missing from the header dictionaries.
    pub fn read_record(&mut self, record: &mut Record) -> io::Result<bool> {
        if !self.read_raw()? {
            return Ok(false);
        }
        self.decode_raw(record)?;
        Ok(true)
    }

    /// Reads the next record into the site and sample buffers without decoding it. Returns
    /// `Ok(false)` at end of input.
    fn read_raw(&mut self) -> io::Result<bool> {
        let mut lengths = [0u8; 8];
        let mut n = 0;
        while n < lengths.len() {
            match self.inner.read(&mut lengths[n..]) {
                Ok(0) if n == 0 => return Ok(false),
                Ok(0) => {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated BCF record lengths",
                    ));
                },
                Ok(k) => n += k,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {},
                Err(e) => return Err(e),
            }
        }
        let l_shared = u32::from_le_bytes([lengths[0], lengths[1], lengths[2], lengths[3]]);
        let l_indiv = u32::from_le_bytes([lengths[4], lengths[5], lengths[6], lengths[7]]);
        self.shared.clear();
        read_exact_into(&mut self.inner, &mut self.shared, l_shared as usize)?;
        self.indiv.clear();
        read_exact_into(&mut self.inner, &mut self.indiv, l_indiv as usize)?;
        Ok(true)
    }
}

/// Iterator over the records of a [`Reader`], returned by [`Reader::records`].
#[derive(Debug)]
pub struct Records<'a, R> {
    reader: &'a mut Reader<R>,
    done: bool,
}

impl<R: Read> Iterator for Records<'_, R> {
    type Item = io::Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let mut record = Record::default();
        match self.reader.read_record(&mut record) {
            Ok(true) => Some(Ok(record)),
            Ok(false) => {
                self.done = true;
                None
            },
            Err(e) => {
                self.done = true;
                Some(Err(e))
            },
        }
    }
}

impl<R> Reader<R> {
    /// Decodes the record held in the site and sample buffers into `record`.
    fn decode_raw(&self, record: &mut Record) -> io::Result<()> {
        let line = record.buf_mut();
        if let Err(e) = decode(&self.dicts, &self.shared, &self.indiv, line) {
            line.clear();
            return Err(e);
        }
        record.index()
    }

    /// Returns the contig index, 0-based position and reference length of the record held in
    /// the site buffer.
    fn raw_site(&self) -> io::Result<(i32, i32, i32)> {
        let field = |i: usize| {
            self.shared
                .get(4 * i..4 * i + 4)
                .map(|b| i32::from_le_bytes([b[0], b[1], b[2], b[3]]))
                .ok_or_else(|| invalid("truncated BCF record"))
        };
        Ok((field(0)?, field(1)?, field(2)?))
    }
}

/// Appends exactly `len` bytes from `reader` to `dst`.
fn read_exact_into<R: Read>(reader: &mut R, dst: &mut Vec<u8>, len: usize) -> io::Result<()> {
    dst.reserve(len.min(MAX_PREALLOC_BYTES));
    let read = reader.take(len as u64).read_to_end(dst)?;
    if read < len {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "unexpected EOF inside BCF data",
        ));
    }
    Ok(())
}

/// Decodes one BCF record into a VCF data line.
fn decode(dicts: &Dictionaries, shared: &[u8], indiv: &[u8], line: &mut String) -> io::Result<()> {
    let mut c = Cursor {
        data: shared,
        pos: 0,
    };
    let chrom = c.u32()? as i32;
    let pos = c.u32()? as i32;
    let _rlen = c.u32()?;
    let qual = c.u32()?;
    let n_allele_info = c.u32()?;
    let n_fmt_sample = c.u32()?;
    let n_info = n_allele_info & 0xffff;
    let n_allele = n_allele_info >> 16;
    let n_sample = (n_fmt_sample & 0x00ff_ffff) as usize;
    let n_fmt = n_fmt_sample >> 24;

    line.push_str(lookup(&dicts.contigs, chrom, "contig")?);
    let pos = i64::from(pos) + 1;
    if pos < 0 {
        return Err(invalid(format!("invalid BCF position {}", pos - 1)));
    }
    let _ = write!(line, "\t{pos}\t");

    let id = c.typed_str()?;
    line.push_str(if id.is_empty() { "." } else { id });

    line.push('\t');
    if n_allele == 0 {
        line.push_str(".\t.");
    }
    for i in 0..n_allele {
        let allele = c.typed_str()?;
        match i {
            0 => line.push_str(if allele.is_empty() { "." } else { allele }),
            1 => {
                line.push('\t');
                line.push_str(allele);
            },
            _ => {
                line.push(',');
                line.push_str(allele);
            },
        }
    }
    if n_allele == 1 {
        line.push_str("\t.");
    }

    line.push('\t');
    match qual {
        FLOAT_MISSING | FLOAT_END_OF_VECTOR => line.push('.'),
        bits => write_float(line, f32::from_bits(bits)),
    }

    line.push('\t');
    let (ty, count, raw) = c.typed()?;
    let mut n_filters = 0;
    for i in 0..count {
        match element(ty, raw, i) {
            Element::Int(idx) => {
                if n_filters > 0 {
                    line.push(';');
                }
                line.push_str(lookup(&dicts.strings, idx, "FILTER")?);
                n_filters += 1;
            },
            Element::EndOfVector => break,
            Element::Missing | Element::Float(_) => {},
        }
    }
    if n_filters == 0 {
        line.push('.');
    }

    line.push('\t');
    if n_info == 0 {
        line.push('.');
    }
    for i in 0..n_info {
        let key = c.typed_int()?;
        let name = lookup(&dicts.strings, key, "INFO")?;
        if i > 0 {
            line.push(';');
        }
        line.push_str(name);
        let (ty, count, raw) = c.typed()?;
        let is_flag = usize::try_from(key)
            .ok()
            .and_then(|k| dicts.info_types.get(k).copied().flatten())
            == Some(Type::Flag);
        if !is_flag {
            line.push('=');
            push_vector(line, ty, count, raw)?;
        }
    }

    if n_fmt == 0 {
        return Ok(());
    }
    decode_samples(dicts, indiv, n_fmt as usize, n_sample, line)
}

/// One FORMAT field of all samples: its key and typed per-sample vectors.
struct Field<'a> {
    name: &'a str,
    ty: u8,
    count: usize,
    raw: &'a [u8],
}

/// Decodes the individual (FORMAT and sample) data of a record into the FORMAT and sample
/// columns.
fn decode_samples(
    dicts: &Dictionaries,
    indiv: &[u8],
    n_fmt: usize,
    n_sample: usize,
    line: &mut String,
) -> io::Result<()> {
    let mut c = Cursor {
        data: indiv,
        pos: 0,
    };
    let mut fields = Vec::with_capacity(n_fmt);
    for _ in 0..n_fmt {
        let key = c.typed_int()?;
        let name = lookup(&dicts.strings, key, "FORMAT")?;
        let (ty, count) = c.descriptor()?;
        let len = count
            .checked_mul(type_size(ty)?)
            .and_then(|n| n.checked_mul(n_sample))
            .ok_or_else(|| invalid("BCF FORMAT data length overflow"))?;
        fields.push(Field {
            name,
            ty,
            count,
            raw: c.take(len)?,
        });
    }

    line.push('\t');
    for (i, f) in fields.iter().enumerate() {
        if i > 0 {
            line.push(':');
        }
        line.push_str(f.name);
    }

    for s in 0..n_sample {
        line.push('\t');
        let sample_start = line.len();
        // Length of the sample text up to its last present field.
        let mut keep = sample_start;
        for (i, f) in fields.iter().enumerate() {
            if i > 0 {
                line.push(':');
            }
            let size = type_size(f.ty)?;
            let raw = &f.raw[s * f.count * size..(s + 1) * f.count * size];
            let field_start = line.len();
            let present = if f.name == "GT" && matches!(f.ty, TYPE_INT8 | TYPE_INT16 | TYPE_INT32) {
                push_genotype(line, f.ty, f.count, raw)
            } else if f.ty == TYPE_CHAR {
                let s = trim_nul(raw)?;
                line.push_str(s);
                !s.is_empty()
            } else {
                push_numbers(line, f.ty, f.count, raw) > 0
            };
            if present {
                keep = line.len();
            } else {
                line.truncate(field_start);
                line.push('.');
            }
        }
        line.truncate(keep.max(sample_start));
        if line.len() == sample_start {
            line.push('.');
        }
    }
    Ok(())
}
