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

use std::collections::HashMap;
use std::io::{self, BufRead, Read};
use std::path::Path;

use okazaki_bgzf::EofBlockStatus;

use crate::header::{Header, Type};
use crate::record::Record;
use crate::value::write_float;

mod editor;
mod indexed_reader;
#[cfg(feature = "rayon")]
pub(crate) mod parallel;
mod reader_builder;
mod record_ref;
mod writer;

pub use editor::{OwnedBcfRecord, RecordEditor};
pub use indexed_reader::{IndexedReader, MultiQuery, Query};
#[cfg(feature = "rayon")]
pub use parallel::{BcfBatch, ParallelReader};
pub use reader_builder::ReaderBuilder;
pub use record_ref::{
    AltAllelesIter, BcfAllele, BcfAllelesIter, BcfGenotype, BcfGenotypesIter, BcfType,
    FilterIdsIter, FormatFieldRef, FormatIter, InfoIter, RecordRef, TypedFloatsIter, TypedIntsIter,
    TypedValueRef,
};
pub use writer::{Writer, WriterBuilder};

/// Upper bound on bytes reserved up front from a length field read from untrusted input.
pub(crate) const MAX_PREALLOC_BYTES: usize = 1 << 22;

const TYPE_MISSING: u8 = 0;
const TYPE_INT8: u8 = 1;
const TYPE_INT16: u8 = 2;
const TYPE_INT32: u8 = 3;
const TYPE_FLOAT: u8 = 5;
const TYPE_CHAR: u8 = 7;

const FLOAT_MISSING: u32 = 0x7f80_0001;
const FLOAT_END_OF_VECTOR: u32 = 0x7f80_0002;
const CHAR_MISSING: u8 = 0x07;
const INT8_END_OF_VECTOR: u8 = 0x81;

const DIGIT_PAIRS: [[u8; 2]; 100] = {
    let mut t = [[0u8; 2]; 100];
    let mut i = 0;
    while i < 100 {
        t[i] = [b'0' + (i / 10) as u8, b'0' + (i % 10) as u8];
        i += 1;
    }
    t
};

/// Builds a lookup table of VCF text for all diploid `TYPE_INT8` genotypes where both encoded
/// bytes are `< 16` (missing `.` and alleles `0..=6`, phased or unphased).
///
/// When `explicit_phase` is `true` (VCF 4.4 or later), a leading `|` or `/` is emitted when the
/// first allele's phasing bit differs from the second allele's separator phase. When `false`, no
/// leading separator is emitted.
const fn build_diploid_gt_table(explicit_phase: bool) -> [([u8; 4], u8); 256] {
    let mut table = [([0u8; 4], 0u8); 256];
    let mut b0 = 0usize;
    while b0 < 16 {
        let mut b1 = 0usize;
        while b1 < 16 {
            let mut buf = [0u8; 4];
            let mut n = 0usize;
            let p0 = b0 & 1 == 1;
            let p1 = b1 & 1 == 1;
            if explicit_phase && p0 != p1 {
                buf[n] = if p0 { b'|' } else { b'/' };
                n += 1;
            }
            buf[n] = if b0 < 2 {
                b'.'
            } else {
                b'0' + ((b0 >> 1) - 1) as u8
            };
            n += 1;
            buf[n] = if p1 { b'|' } else { b'/' };
            n += 1;
            buf[n] = if b1 < 2 {
                b'.'
            } else {
                b'0' + ((b1 >> 1) - 1) as u8
            };
            n += 1;
            table[(b0 << 4) | b1] = (buf, n as u8);
            b1 += 1;
        }
        b0 += 1;
    }
    table
}

const DIPLOID_GT_TABLE_PLAIN: [([u8; 4], u8); 256] = build_diploid_gt_table(false);
const DIPLOID_GT_TABLE_EXPLICIT: [([u8; 4], u8); 256] = build_diploid_gt_table(true);

#[inline]
fn push_u32_str(out: &mut String, mut n: u32) {
    // SAFETY: Only ASCII digits are appended to the UTF-8 buffer.
    let dst = unsafe { out.as_mut_vec() };
    if n < 10 {
        dst.push(b'0' + n as u8);
        return;
    }
    if n < 100 {
        dst.extend_from_slice(&DIGIT_PAIRS[n as usize]);
        return;
    }
    let mut buf = [0u8; 10];
    let mut i = buf.len();
    while n >= 100 {
        let rem = (n % 100) as usize;
        n /= 100;
        i -= 2;
        let pair = DIGIT_PAIRS[rem];
        buf[i] = pair[0];
        buf[i + 1] = pair[1];
    }
    if n >= 10 {
        let pair = DIGIT_PAIRS[n as usize];
        i -= 2;
        buf[i] = pair[0];
        buf[i + 1] = pair[1];
    } else {
        i -= 1;
        buf[i] = b'0' + n as u8;
    }
    dst.extend_from_slice(&buf[i..]);
}

#[inline]
fn push_i32_str(out: &mut String, n: i32) {
    if n < 0 {
        out.push('-');
    }
    push_u32_str(out, n.unsigned_abs());
}

#[inline]
fn push_u64_str(out: &mut String, mut n: u64) {
    if n <= u64::from(u32::MAX) {
        push_u32_str(out, n as u32);
        return;
    }
    // SAFETY: Only ASCII digits are appended to the UTF-8 buffer.
    let dst = unsafe { out.as_mut_vec() };
    let mut buf = [0u8; 20];
    let mut i = buf.len();
    while n >= 100 {
        let rem = (n % 100) as usize;
        n /= 100;
        i -= 2;
        let pair = DIGIT_PAIRS[rem];
        buf[i] = pair[0];
        buf[i + 1] = pair[1];
    }
    if n >= 10 {
        let pair = DIGIT_PAIRS[n as usize];
        i -= 2;
        buf[i] = pair[0];
        buf[i + 1] = pair[1];
    } else {
        i -= 1;
        buf[i] = b'0' + n as u8;
    }
    dst.extend_from_slice(&buf[i..]);
}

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
        if ty == TYPE_MISSING && count != 0 {
            return Err(invalid("BCF missing type with non-zero length"));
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
        let s = trim_nul(raw)?;
        check_field_str(s)?;
        Ok(s)
    }
}

/// Returns `raw` up to its first NUL byte as UTF-8.
fn trim_nul(raw: &[u8]) -> io::Result<&str> {
    let end = memchr::memchr(0, raw).unwrap_or(raw.len());
    std::str::from_utf8(&raw[..end]).map_err(|_| invalid("BCF string is not UTF-8"))
}

/// Rejects tabs, line breaks and NUL bytes that would shift VCF columns or inject lines.
fn check_field_str(s: &str) -> io::Result<()> {
    if s.bytes().any(|b| matches!(b, b'\t' | b'\n' | b'\r' | 0)) {
        return Err(invalid("BCF string contains a tab, line break or NUL byte"));
    }
    Ok(())
}

/// Appends a NUL-terminated BCF character vector to `out`, translating `0x07` (`bcf_str_missing`)
/// to `.`. Returns the number of bytes appended.
fn push_bcf_str(out: &mut String, raw: &[u8]) -> io::Result<usize> {
    let s = trim_nul(raw)?;
    check_field_str(s)?;
    if memchr::memchr(CHAR_MISSING, s.as_bytes()).is_some() {
        for c in s.chars() {
            out.push(if c == '\x07' { '.' } else { c });
        }
    } else {
        out.push_str(s);
    }
    Ok(s.len())
}

/// Looks up dictionary entry `idx`.
#[inline]
fn lookup<'d>(dict: &'d DenseMap<String>, idx: i32, what: &str) -> io::Result<&'d str> {
    dict.get(idx).map(String::as_str).ok_or_else(|| {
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
            Element::Int(v) => push_i32_str(out, v),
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
        TYPE_CHAR => push_bcf_str(out, raw)?,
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
///
/// As in htslib, the first allele's phasing bit is written as a VCF 4.4 leading `|` or `/` only
/// when `explicit_phase` is set (header version 4.4 or later) and the bit differs from the phase
/// the text implies: set for a non-missing haploid allele, otherwise set when every separator
/// is `|`. Earlier versions never get a leading separator, so BCF written by htslib releases
/// that left the bit clear decodes the same.
fn push_genotype(out: &mut String, ty: u8, count: usize, raw: &[u8], explicit_phase: bool) -> bool {
    if ty == TYPE_INT8
        && count >= 2
        && (raw[0] | raw[1]) < 16
        && (count == 2 || raw[2] == INT8_END_OF_VECTOR)
    {
        let table = if explicit_phase {
            &DIPLOID_GT_TABLE_EXPLICIT
        } else {
            &DIPLOID_GT_TABLE_PLAIN
        };
        let (bytes, len) = table[(usize::from(raw[0]) << 4) | usize::from(raw[1])];
        // SAFETY: Both diploid GT tables hold only ASCII genotype bytes.
        unsafe {
            out.as_mut_vec()
                .extend_from_slice(&bytes[..usize::from(len)]);
        }
        return true;
    }
    let code = |i: usize| match element(ty, raw, i) {
        Element::EndOfVector => None,
        Element::Int(v) => Some(v),
        Element::Missing | Element::Float(_) => Some(0),
    };
    if explicit_phase && let Some(first) = (count > 0).then(|| code(0)).flatten() {
        let mut ploidy = 1;
        let mut rest_phased = true;
        while let Some(v) = (ploidy < count).then(|| code(ploidy)).flatten() {
            rest_phased &= v & 1 == 1;
            ploidy += 1;
        }
        let implied = if ploidy == 1 {
            first >> 1 != 0
        } else {
            rest_phased
        };
        let phased = first & 1 == 1;
        if phased != implied {
            out.push(if phased { '|' } else { '/' });
        }
    }
    let mut n = 0;
    for i in 0..count {
        let Some(v) = code(i) else {
            break;
        };
        if n > 0 {
            out.push(if v & 1 == 1 { '|' } else { '/' });
        }
        match (v >> 1) - 1 {
            a if a < 0 => out.push('.'),
            a => push_u32_str(out, a as u32),
        }
        n += 1;
    }
    n > 0
}

/// Returns the 0-based half-open interval `[beg, end)` of a BCF record from its stored `pos`
/// (0-based, at least -1) and `rlen`, as htslib indexes it: `end = pos + rlen`, with `beg`
/// clamped to 0 and the interval at least one base long.
pub(crate) fn site_interval(pos: i32, rlen: i32) -> (u64, u64) {
    let beg = u64::try_from(pos).unwrap_or(0);
    let end = u64::try_from(i64::from(pos) + i64::from(rlen.max(1))).unwrap_or(0);
    (beg, end.max(beg + 1))
}

/// Upper bound (exclusive) on dictionary IDs stored in dense vectors for O(1) indexing.
const DENSE_LIMIT: usize = 65_536;

/// Dictionary indexed by non-negative `i32` IDs using dense storage below [`DENSE_LIMIT`] and a
/// sparse hash map fallback for larger or negative keys.
#[derive(Debug)]
struct DenseMap<V> {
    dense: Vec<Option<V>>,
    sparse: HashMap<i32, V>,
}

impl<V> Default for DenseMap<V> {
    fn default() -> Self {
        Self {
            dense: Vec::new(),
            sparse: HashMap::new(),
        }
    }
}

impl<V> DenseMap<V> {
    fn insert(&mut self, key: i32, value: V) {
        if let Ok(idx) = usize::try_from(key)
            && idx < DENSE_LIMIT
        {
            if idx >= self.dense.len() {
                self.dense.resize_with(idx + 1, || None);
            }
            self.dense[idx] = Some(value);
        } else {
            self.sparse.insert(key, value);
        }
    }

    #[inline]
    fn get(&self, key: i32) -> Option<&V> {
        if let Ok(idx) = usize::try_from(key)
            && idx < DENSE_LIMIT
        {
            self.dense.get(idx).and_then(Option::as_ref)
        } else {
            self.sparse.get(&key)
        }
    }
}

/// Decoding tables derived from a VCF [`Header`], mapping BCF dictionary IDs to names and back.
#[derive(Debug, Default)]
pub struct BcfDicts {
    strings: DenseMap<String>,
    contigs: DenseMap<String>,
    /// INFO key types by string dictionary index.
    info_types: DenseMap<Type>,
    /// FORMAT key types by string dictionary index.
    format_types: DenseMap<Type>,
    /// String dictionary indices of FILTER IDs, `PASS` included.
    filters: DenseMap<()>,
    string_ids: HashMap<String, i32>,
    contig_ids: HashMap<String, i32>,
    /// Sample columns declared by the header.
    samples: usize,
    /// Whether the header version (VCF 4.4 or later) allows a leading genotype phase.
    explicit_phase: bool,
}

impl BcfDicts {
    /// Builds the BCF 2.2 string and contig dictionaries from `header`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if a header dictionary entry is malformed or
    /// contains a tab, line break, or NUL byte.
    pub fn new(header: &Header) -> io::Result<Self> {
        let raw_strings = header.string_dictionary()?;
        let raw_contigs = header.contig_dictionary()?;
        let mut strings = DenseMap::default();
        let mut info_types = DenseMap::default();
        let mut format_types = DenseMap::default();
        let mut filters = DenseMap::default();
        let filter_names: std::collections::HashSet<&str> =
            header.filters().iter().map(|f| f.id.as_str()).collect();
        let mut string_ids = HashMap::with_capacity(raw_strings.len());
        for (idx, name) in raw_strings {
            check_field_str(&name)?;
            let key = idx as i32;
            if let Some(def) = header.info(&name) {
                info_types.insert(key, def.ty);
            }
            if let Some(def) = header.format(&name) {
                format_types.insert(key, def.ty);
            }
            if name == "PASS" || filter_names.contains(name.as_str()) {
                filters.insert(key, ());
            }
            string_ids.entry(name.clone()).or_insert(key);
            strings.insert(key, name);
        }
        let mut contigs = DenseMap::default();
        let mut contig_ids = HashMap::with_capacity(raw_contigs.len());
        for (idx, name) in raw_contigs {
            check_field_str(&name)?;
            let key = idx as i32;
            contig_ids.entry(name.clone()).or_insert(key);
            contigs.insert(key, name);
        }
        Ok(Self {
            strings,
            contigs,
            info_types,
            format_types,
            filters,
            string_ids,
            contig_ids,
            samples: header.samples().len(),
            explicit_phase: allows_explicit_phase(header.file_format()),
        })
    }

    /// Returns the number of sample columns declared by the header.
    #[inline]
    #[cfg(feature = "rayon")]
    pub(crate) fn samples(&self) -> usize {
        self.samples
    }

    /// Returns the contig name for BCF contig index `id`, if present.
    #[inline]
    pub fn contig_name(&self, id: i32) -> Option<&str> {
        self.contigs.get(id).map(String::as_str)
    }

    /// Returns the BCF contig index for contig `name`, if present.
    #[inline]
    pub fn contig_id(&self, name: &str) -> Option<i32> {
        self.contig_ids.get(name).copied()
    }

    /// Returns the FILTER/INFO/FORMAT name for string dictionary index `id`, if present.
    #[inline]
    pub fn string_name(&self, id: i32) -> Option<&str> {
        self.strings.get(id).map(String::as_str)
    }

    /// Returns the string dictionary index for FILTER/INFO/FORMAT `name`, if present.
    #[inline]
    pub fn string_id(&self, name: &str) -> Option<i32> {
        self.string_ids.get(name).copied()
    }

    /// Returns the declared VCF INFO [`Type`] for string dictionary index `key_id`, if present.
    #[inline]
    pub fn info_type(&self, key_id: i32) -> Option<Type> {
        self.info_types.get(key_id).copied()
    }

    /// Returns the declared VCF FORMAT [`Type`] for string dictionary index `key_id`, if
    /// present.
    #[inline]
    pub fn format_type(&self, key_id: i32) -> Option<Type> {
        self.format_types.get(key_id).copied()
    }

    /// Returns whether string dictionary index `key_id` is a FILTER ID of the header, or
    /// `PASS`.
    #[inline]
    pub fn is_filter(&self, key_id: i32) -> bool {
        self.filters.get(key_id).is_some()
    }
}

/// Whether a `##fileformat` version such as `VCFv4.4` is VCF 4.4 or later.
fn allows_explicit_phase(file_format: &str) -> bool {
    let Some(version) = file_format.strip_prefix("VCFv") else {
        return false;
    };
    let mut parts = version.split('.').map(|p| p.parse::<u32>().ok());
    match (parts.next().flatten(), parts.next().flatten()) {
        (Some(major), Some(minor)) => (major, minor) >= (4, 4),
        (Some(major), None) => major > 4,
        _ => false,
    }
}

/// Metadata of one FORMAT field decoded across all samples of a record.
#[derive(Debug, Clone, Copy)]
pub(crate) struct DecodedField {
    ty: u8,
    count: usize,
    stride: usize,
    raw_start: usize,
    is_gt: bool,
}

/// A BCF reader.
///
/// Call [`Reader::read_header`] once, then [`Reader::read_record`] until it returns
/// `Ok(false)`.
///
/// BGZF input that ends without the BGZF end-of-file marker block is read to its end, as htslib
/// reads it with a warning; [`eof_block_missing`](Reader::eof_block_missing) then reports it,
/// and [`ReaderBuilder::set_require_eof_block`] makes it an error.
#[derive(Debug)]
pub struct Reader<R> {
    inner: R,
    dicts: BcfDicts,
    shared: Vec<u8>,
    indiv: Vec<u8>,
    fields: Vec<DecodedField>,
    /// Whether BGZF input ended without the end-of-file marker block.
    eof_status: EofBlockStatus,
}

impl<R: Read> Reader<okazaki_bgzf::Reader<R>> {
    /// Creates a reader over BGZF-compressed BCF data. Input without the end-of-file marker
    /// block is read to its end and reported by [`eof_block_missing`](Reader::eof_block_missing);
    /// `get_mut().set_require_eof_block(true)` makes it an error.
    pub fn new(inner: R) -> Self {
        let bgzf = okazaki_bgzf::Reader::new(inner);
        let status = bgzf.eof_block_status();
        Self::with_eof_status(bgzf, status)
    }
}

impl Reader<Box<dyn BufRead + Send>> {
    /// Opens a BCF file, compressed with BGZF or uncompressed, detected from its first bytes, and
    /// decodes it on the calling thread; see [`ReaderBuilder`] for other settings. BGZF input
    /// without the end-of-file marker block is read to its end and reported by
    /// [`eof_block_missing`](Reader::eof_block_missing).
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
        Self::with_eof_status(inner, EofBlockStatus::default())
    }

    pub(crate) fn with_eof_status(inner: R, eof_status: EofBlockStatus) -> Self {
        Self {
            inner,
            dicts: BcfDicts::default(),
            shared: Vec::new(),
            indiv: Vec::new(),
            fields: Vec::new(),
            eof_status,
        }
    }

    /// Returns `true` if the input is BGZF decoded by this crate ([`Reader::new`],
    /// [`Reader::from_path`] or a [`ReaderBuilder`]), has been read to its end, and ended right
    /// after a block holding data, without the BGZF end-of-file marker block.
    ///
    /// The records read are complete, but the file may have been cut short at a block boundary;
    /// htslib reads such a file with the warning "EOF marker is absent". Such input is read by
    /// default; [`ReaderBuilder::set_require_eof_block`] makes it an error instead. Always
    /// `false` for uncompressed input and for a reader created with
    /// [`from_decompressed`](Self::from_decompressed).
    pub fn eof_block_missing(&self) -> bool {
        self.eof_status.eof_block_missing()
    }

    /// Returns a handle that reports what [`eof_block_missing`](Self::eof_block_missing) does,
    /// and stays valid after this reader is moved or consumed.
    pub fn eof_block_status(&self) -> EofBlockStatus {
        self.eof_status.clone()
    }

    /// Returns the BCF header dictionaries populated by [`Reader::read_header`].
    pub fn dicts(&self) -> &BcfDicts {
        &self.dicts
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
        let end = memchr::memchr(0, &text).unwrap_or(text.len());
        let header = Header::parse(&text[..end])?;
        self.dicts = BcfDicts::new(&header)?;
        Ok(header)
    }

    /// Reads the next binary BCF record into the reader's internal buffers and returns a
    /// zero-copy [`RecordRef`] borrowing them, or `Ok(None)` at end of input.
    ///
    /// No per-record heap allocation or VCF text formatting is performed.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::UnexpectedEof`] if the stream ends inside a record, and
    /// [`io::ErrorKind::InvalidData`] if the record payload is malformed.
    pub fn read_record_ref(&mut self) -> io::Result<Option<RecordRef<'_>>> {
        if !self.read_raw()? {
            return Ok(None);
        }
        let rec = RecordRef::parse(&self.shared, &self.indiv)?;
        if rec.n_fmt() > 0 && rec.n_sample() != self.dicts.samples {
            return Err(invalid(format!(
                "BCF record has {} samples, the header declares {}",
                rec.n_sample(),
                self.dicts.samples
            )));
        }
        Ok(Some(rec))
    }

    /// Invokes `f` on every remaining record as a zero-copy [`RecordRef`], reusing the reader's
    /// internal buffers across records.
    ///
    /// # Errors
    ///
    /// Returns the first error from reading, validating a record, or `f`.
    pub fn for_each_record_ref<F>(&mut self, mut f: F) -> io::Result<()>
    where
        F: FnMut(RecordRef<'_>) -> io::Result<()>,
    {
        while let Some(rec) = self.read_record_ref()? {
            f(rec)?;
        }
        Ok(())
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
        self.read_record_samples(record, None)
    }

    /// [`read_record`](Self::read_record) decoding only the sample columns at `samples`, in
    /// that order, when given; FORMAT is omitted when `samples` is empty. Each index must be
    /// below the header's sample count.
    pub(crate) fn read_record_samples(
        &mut self,
        record: &mut Record,
        samples: Option<&[usize]>,
    ) -> io::Result<bool> {
        if !self.read_raw()? {
            return Ok(false);
        }
        self.decode_raw(record, samples)?;
        Ok(true)
    }

    /// Returns `true` if the last raw BCF record read by this reader has a `GT` FORMAT field.
    pub(crate) fn last_record_has_gt(&self) -> bool {
        let Some(gt_id) = self.dicts.string_id("GT") else {
            return false;
        };
        RecordRef::parse(&self.shared, &self.indiv).is_ok_and(|rec| rec.format_raw(gt_id).is_some())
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
    fn decode_raw(&mut self, record: &mut Record, samples: Option<&[usize]>) -> io::Result<()> {
        let (line, ends, col_count) = record.parts_mut();
        if let Err(e) = decode(
            &self.dicts,
            &self.shared,
            &self.indiv,
            &mut self.fields,
            line,
            ends,
            col_count,
            samples,
        ) {
            line.clear();
            *col_count = 0;
            return Err(e);
        }
        Ok(())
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

/// Decodes one BCF record into a VCF data line and records the column end offsets directly,
/// with only the sample columns at `samples` when given (and no FORMAT when it is empty).
#[allow(clippy::too_many_arguments)]
pub(crate) fn decode(
    dicts: &BcfDicts,
    shared: &[u8],
    indiv: &[u8],
    fields: &mut Vec<DecodedField>,
    line: &mut String,
    ends: &mut [usize; 9],
    col_count: &mut u8,
    samples: Option<&[usize]>,
) -> io::Result<()> {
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
    if n_fmt > 0 && n_sample != dicts.samples {
        return Err(invalid(format!(
            "BCF record has {n_sample} samples, the header declares {}",
            dicts.samples
        )));
    }

    line.push_str(lookup(&dicts.contigs, chrom, "contig")?);
    ends[0] = line.len();
    let pos = i64::from(pos) + 1;
    if pos < 0 {
        return Err(invalid(format!("invalid BCF position {}", pos - 1)));
    }
    line.push('\t');
    push_u64_str(line, pos as u64);
    ends[1] = line.len();
    line.push('\t');

    let id = c.typed_str()?;
    line.push_str(if id.is_empty() { "." } else { id });
    ends[2] = line.len();

    line.push('\t');
    if n_allele == 0 {
        line.push('.');
        ends[3] = line.len();
        line.push_str("\t.");
    } else {
        for i in 0..n_allele {
            let allele = c.typed_str()?;
            match i {
                0 => {
                    line.push_str(if allele.is_empty() { "." } else { allele });
                    ends[3] = line.len();
                },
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
    }
    ends[4] = line.len();

    line.push('\t');
    match qual {
        FLOAT_MISSING | FLOAT_END_OF_VECTOR => line.push('.'),
        bits => write_float(line, f32::from_bits(bits)),
    }
    ends[5] = line.len();

    line.push('\t');
    let (ty, count, raw) = c.typed()?;
    if !matches!(ty, TYPE_MISSING | TYPE_INT8 | TYPE_INT16 | TYPE_INT32) {
        return Err(invalid("expected integer or missing BCF FILTER vector"));
    }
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
    ends[6] = line.len();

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
        // As in htslib, a key stored without values (a flag, or a key written without `=value`)
        // is printed alone; a flag given a value in the text (`DB=1`) prints it back.
        if ty != TYPE_MISSING && count > 0 {
            line.push('=');
            push_vector(line, ty, count, raw)?;
        }
    }
    ends[7] = line.len();

    if n_fmt == 0 || samples.is_some_and(<[usize]>::is_empty) {
        *col_count = 8;
        return Ok(());
    }
    decode_samples(
        dicts,
        indiv,
        n_fmt as usize,
        n_sample,
        samples,
        fields,
        line,
        ends,
    )?;
    *col_count = 9;
    Ok(())
}

/// Decodes the individual (FORMAT and sample) data of a record into the FORMAT and sample
/// columns, of the samples at `samples` when given.
#[allow(clippy::too_many_arguments)]
fn decode_samples(
    dicts: &BcfDicts,
    indiv: &[u8],
    n_fmt: usize,
    n_sample: usize,
    samples: Option<&[usize]>,
    fields: &mut Vec<DecodedField>,
    line: &mut String,
    ends: &mut [usize; 9],
) -> io::Result<()> {
    let mut c = Cursor {
        data: indiv,
        pos: 0,
    };
    fields.clear();
    fields.reserve(n_fmt);
    line.push('\t');
    for i in 0..n_fmt {
        let key = c.typed_int()?;
        let name = lookup(&dicts.strings, key, "FORMAT")?;
        if i > 0 {
            line.push(':');
        }
        line.push_str(name);
        let (ty, count) = c.descriptor()?;
        let stride = count
            .checked_mul(type_size(ty)?)
            .ok_or_else(|| invalid("BCF FORMAT data length overflow"))?;
        let len = stride
            .checked_mul(n_sample)
            .ok_or_else(|| invalid("BCF FORMAT data length overflow"))?;
        let raw_start = c.pos;
        let _ = c.take(len)?;
        let is_gt = name == "GT" && matches!(ty, TYPE_INT8 | TYPE_INT16 | TYPE_INT32);
        fields.push(DecodedField {
            ty,
            count,
            stride,
            raw_start,
            is_gt,
        });
    }
    ends[8] = line.len();

    let subset = samples.map(|indices| indices.iter().copied());
    let all = samples.is_none().then_some(0..n_sample);
    for s in subset
        .into_iter()
        .flatten()
        .chain(all.into_iter().flatten())
    {
        if s >= n_sample {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("sample index {s} out of bounds for a record with {n_sample} samples"),
            ));
        }
        line.push('\t');
        let sample_start = line.len();
        // Length of the sample text up to its last present field.
        let mut keep = sample_start;
        for (i, f) in fields.iter().enumerate() {
            if i > 0 {
                line.push(':');
            }
            let off = f.raw_start + s * f.stride;
            let raw = &indiv[off..off + f.stride];
            let field_start = line.len();
            let present = if f.ty == TYPE_MISSING {
                false
            } else if f.is_gt {
                push_genotype(line, f.ty, f.count, raw, dicts.explicit_phase)
            } else if f.ty == TYPE_CHAR {
                // An empty string is a present value, printed empty as htslib does.
                push_bcf_str(line, raw)?;
                f.count > 0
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn diploid_gt_table_matches_general_decoder() {
        for explicit_phase in [false, true] {
            for b0 in 0u8..16 {
                for b1 in 0u8..16 {
                    let mut fast = String::new();
                    assert!(push_genotype(
                        &mut fast,
                        TYPE_INT8,
                        2,
                        &[b0, b1],
                        explicit_phase
                    ));

                    let mut slow = String::new();
                    // Encode the same two values as INT16 to exercise the general loop.
                    let raw16 = [b0, 0, b1, 0];
                    assert!(push_genotype(
                        &mut slow,
                        TYPE_INT16,
                        2,
                        &raw16,
                        explicit_phase
                    ));
                    assert_eq!(
                        fast, slow,
                        "explicit_phase={explicit_phase}, b0={b0}, b1={b1}"
                    );
                }
            }
        }
    }

    #[test]
    fn genotype_phasing_matches_htslib() {
        let text = |codes: &[u8], explicit_phase: bool| {
            let mut out = String::new();
            assert!(push_genotype(
                &mut out,
                TYPE_INT8,
                codes.len(),
                codes,
                explicit_phase
            ));
            out
        };
        // (bytes, text under a VCF 4.4 header, text under VCF 4.3 or earlier), as printed by
        // bcftools 1.24.
        let cases: &[(&[u8], &str, &str)] = &[
            (&[0x03, 0x05], "0|1", "0|1"),
            (&[0x02, 0x05], "/0|1", "0|1"),
            (&[0x02, 0x04], "0/1", "0/1"),
            (&[0x03, 0x04], "|0/1", "0/1"),
            (&[0x03], "0", "0"),
            (&[0x02], "/0", "0"),
            (&[0x05], "1", "1"),
            (&[0x00], ".", "."),
            (&[0x01], "|.", "."),
            (&[0x01, 0x01], ".|.", ".|."),
            (&[0x00, 0x00], "./.", "./."),
            (&[0x00, 0x01], "/.|.", ".|."),
            (&[0x01, 0x00], "|./.", "./."),
            (&[0x02, 0x05, 0x04], "0|1/1", "0|1/1"),
            (&[0x05, 0x02, 0x05], "|1/0|1", "1/0|1"),
            (&[0x04, 0x03, 0x05], "/1|0|1", "1|0|1"),
            (&[0x03, 0x04, 0x81], "|0/1", "0/1"),
        ];
        for &(codes, v44, v43) in cases {
            assert_eq!(text(codes, true), v44, "{codes:02x?}");
            assert_eq!(text(codes, false), v43, "{codes:02x?}");
        }
    }

    #[test]
    fn explicit_phase_follows_the_header_version() {
        for (version, expected) in [
            ("VCFv4.4", true),
            ("VCFv4.5", true),
            ("VCFv5.0", true),
            ("VCFv5", true),
            ("VCFv4.3", false),
            ("VCFv4.2", false),
            ("VCFv4", false),
            ("", false),
            ("4.4", false),
        ] {
            assert_eq!(allows_explicit_phase(version), expected, "{version}");
        }
    }

    #[test]
    fn dense_map_handles_dense_and_sparse_keys() {
        let mut map = DenseMap::default();
        map.insert(0, "PASS");
        map.insert(1024, "DP");
        map.insert(DENSE_LIMIT as i32, "SPARSE");
        map.insert(-1, "NEG");
        assert_eq!(map.get(0), Some(&"PASS"));
        assert_eq!(map.get(1024), Some(&"DP"));
        assert_eq!(map.get(DENSE_LIMIT as i32), Some(&"SPARSE"));
        assert_eq!(map.get(-1), Some(&"NEG"));
        assert_eq!(map.get(5), None);
    }
}
