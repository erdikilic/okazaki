//! Zero-copy binary view of a BCF 2.2 record and its typed INFO/FORMAT values.

use std::io;

use super::{
    BcfDicts, CHAR_MISSING, Cursor, Element, FLOAT_END_OF_VECTOR, FLOAT_MISSING, TYPE_CHAR,
    TYPE_FLOAT, TYPE_INT8, TYPE_INT16, TYPE_INT32, TYPE_MISSING, check_field_str, decode, element,
    invalid, trim_nul, type_size,
};
use crate::genotype::{Allele, Genotype, GenotypeClass, Phasing};
use crate::record::Record;

/// Primitive element type of a BCF typed vector (BCF 2.2 §6.3.3).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BcfType {
    /// Type 0: missing / zero-length placeholder.
    Missing,
    /// Type 1: 8-bit signed integer.
    Int8,
    /// Type 2: 16-bit signed little-endian integer.
    Int16,
    /// Type 3: 32-bit signed little-endian integer.
    Int32,
    /// Type 5: 32-bit IEEE 754 float.
    Float,
    /// Type 7: UTF-8 character byte.
    Char,
}

impl BcfType {
    /// Converts a 4-bit BCF type code to [`BcfType`].
    pub(crate) fn from_code(code: u8) -> io::Result<Self> {
        match code {
            TYPE_MISSING => Ok(Self::Missing),
            TYPE_INT8 => Ok(Self::Int8),
            TYPE_INT16 => Ok(Self::Int16),
            TYPE_INT32 => Ok(Self::Int32),
            TYPE_FLOAT => Ok(Self::Float),
            TYPE_CHAR => Ok(Self::Char),
            _ => Err(invalid(format!("invalid BCF value type {code}"))),
        }
    }

    /// Returns the raw 4-bit BCF type code.
    #[inline]
    pub(crate) const fn code(self) -> u8 {
        match self {
            Self::Missing => TYPE_MISSING,
            Self::Int8 => TYPE_INT8,
            Self::Int16 => TYPE_INT16,
            Self::Int32 => TYPE_INT32,
            Self::Float => TYPE_FLOAT,
            Self::Char => TYPE_CHAR,
        }
    }

    /// Size in bytes of a single element of this type.
    #[inline]
    pub const fn element_size(self) -> usize {
        match self {
            Self::Missing => 0,
            Self::Int8 | Self::Char => 1,
            Self::Int16 => 2,
            Self::Int32 | Self::Float => 4,
        }
    }
}

/// Zero-copy view of a single BCF typed value vector (used for INFO fields and per-sample FORMAT
/// slices).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TypedValueRef<'a> {
    ty: BcfType,
    count: usize,
    raw: &'a [u8],
}

impl<'a> TypedValueRef<'a> {
    #[inline]
    pub(crate) fn new(ty: BcfType, count: usize, raw: &'a [u8]) -> Self {
        Self { ty, count, raw }
    }

    /// Element type of this vector.
    #[inline]
    pub const fn bcf_type(&self) -> BcfType {
        self.ty
    }

    /// Encoded vector length (number of element slots, including trailing end-of-vector markers).
    #[inline]
    pub const fn len(&self) -> usize {
        self.count
    }

    /// Returns `true` if the vector has zero slots.
    #[inline]
    pub const fn is_empty(&self) -> bool {
        self.count == 0
    }

    /// Raw little-endian payload bytes of this vector.
    #[inline]
    pub const fn raw_bytes(&self) -> &'a [u8] {
        self.raw
    }

    /// Decodes element `idx` as an `i32`, returning `None` if this is not an integer vector, `idx`
    /// is out of bounds, or the element is missing or an end-of-vector marker.
    #[inline]
    pub fn int_value(&self, idx: usize) -> Option<i32> {
        if idx >= self.count {
            return None;
        }
        match self.ty {
            BcfType::Int8 | BcfType::Int16 | BcfType::Int32 => {
                match element(self.ty.code(), self.raw, idx) {
                    Element::Int(v) => Some(v),
                    Element::Missing | Element::EndOfVector | Element::Float(_) => None,
                }
            },
            _ => None,
        }
    }

    /// Returns the first element as an `i8` if this vector has type [`BcfType::Int8`] and the
    /// first element is present.
    #[inline]
    pub fn as_i8(&self) -> Option<i8> {
        if self.ty != BcfType::Int8 {
            return None;
        }
        self.int_value(0).and_then(|v| i8::try_from(v).ok())
    }

    /// Returns the first element as an `i16` if this vector has type [`BcfType::Int8`] or
    /// [`BcfType::Int16`] and the first element is present.
    #[inline]
    pub fn as_i16(&self) -> Option<i16> {
        if !matches!(self.ty, BcfType::Int8 | BcfType::Int16) {
            return None;
        }
        self.int_value(0).and_then(|v| i16::try_from(v).ok())
    }

    /// Returns the first element as an `i32` if this is an integer vector and the first element is
    /// present.
    #[inline]
    pub fn as_i32(&self) -> Option<i32> {
        self.int_value(0)
    }

    /// Iterates over integer elements of this vector (`Some(v)` for values, `None` for missing),
    /// stopping at the first end-of-vector marker. Yields nothing for non-integer vectors.
    #[inline]
    pub fn ints(&self) -> TypedIntsIter<'a> {
        let count = if matches!(self.ty, BcfType::Int8 | BcfType::Int16 | BcfType::Int32) {
            self.count
        } else {
            0
        };
        TypedIntsIter {
            ty: self.ty.code(),
            raw: self.raw,
            index: 0,
            count,
        }
    }

    /// Decodes element `idx` as an `f32`, returning `None` if this is not a float vector, `idx` is
    /// out of bounds, or the element is missing or an end-of-vector marker.
    #[inline]
    pub fn float_value(&self, idx: usize) -> Option<f32> {
        if self.ty != BcfType::Float || idx >= self.count {
            return None;
        }
        match element(TYPE_FLOAT, self.raw, idx) {
            Element::Float(x) => Some(x),
            Element::Missing | Element::EndOfVector | Element::Int(_) => None,
        }
    }

    /// Returns the first element as an `f32` if this is a float vector and the first element is
    /// present.
    #[inline]
    pub fn as_f32(&self) -> Option<f32> {
        self.float_value(0)
    }

    /// Iterates over float elements of this vector (`Some(x)` for values, `None` for missing),
    /// stopping at the first end-of-vector marker. Yields nothing for non-float vectors.
    #[inline]
    pub fn floats(&self) -> TypedFloatsIter<'a> {
        let count = if self.ty == BcfType::Float {
            self.count
        } else {
            0
        };
        TypedFloatsIter {
            raw: self.raw,
            index: 0,
            count,
        }
    }

    /// Returns the NUL-trimmed raw bytes of a [`BcfType::Char`] vector, or `None` for other types
    /// or the BCF 2.2 missing-string sentinel (`\x07`).
    #[inline]
    pub fn as_bytes(&self) -> Option<&'a [u8]> {
        if self.ty != BcfType::Char {
            return None;
        }
        let end = memchr::memchr(0, self.raw).unwrap_or(self.raw.len());
        let bytes = &self.raw[..end];
        if bytes == [CHAR_MISSING] {
            return None;
        }
        Some(bytes)
    }

    /// Returns the NUL-trimmed UTF-8 string of a [`BcfType::Char`] vector, or `None` for other
    /// types, the BCF 2.2 missing-string sentinel (`\x07`), or invalid UTF-8.
    #[inline]
    pub fn as_str(&self) -> Option<&'a str> {
        self.as_bytes().and_then(|b| std::str::from_utf8(b).ok())
    }

    /// Interprets an integer vector as a BCF 2.2 §6.3.3 genotype vector, or `None` for non-integer
    /// types.
    #[inline]
    pub fn as_genotype(&self) -> Option<BcfGenotype<'a>> {
        if matches!(self.ty, BcfType::Int8 | BcfType::Int16 | BcfType::Int32) {
            Some(BcfGenotype {
                ty: self.ty.code(),
                count: self.count,
                raw: self.raw,
            })
        } else {
            None
        }
    }
}

/// Iterator over integer elements of a [`TypedValueRef`], stopping at end-of-vector.
#[derive(Debug, Clone)]
pub struct TypedIntsIter<'a> {
    ty: u8,
    raw: &'a [u8],
    index: usize,
    count: usize,
}

impl Iterator for TypedIntsIter<'_> {
    type Item = Option<i32>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if self.index >= self.count {
            return None;
        }
        let e = element(self.ty, self.raw, self.index);
        self.index += 1;
        match e {
            Element::Int(v) => Some(Some(v)),
            Element::Missing => Some(None),
            Element::EndOfVector | Element::Float(_) => {
                self.index = self.count;
                None
            },
        }
    }
}

/// Iterator over float elements of a [`TypedValueRef`], stopping at end-of-vector.
#[derive(Debug, Clone)]
pub struct TypedFloatsIter<'a> {
    raw: &'a [u8],
    index: usize,
    count: usize,
}

impl Iterator for TypedFloatsIter<'_> {
    type Item = Option<f32>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if self.index >= self.count {
            return None;
        }
        let e = element(TYPE_FLOAT, self.raw, self.index);
        self.index += 1;
        match e {
            Element::Float(x) => Some(Some(x)),
            Element::Missing => Some(None),
            Element::EndOfVector | Element::Int(_) => {
                self.index = self.count;
                None
            },
        }
    }
}

/// One allele decoded from a BCF 2.2 §6.3.3 genotype vector.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct BcfAllele {
    /// Allele index (`0` for REF, `n` for the `n`-th ALT), or `None` for a missing call (`.`).
    pub index: Option<u32>,
    /// Raw BCF phasing bit (LSB) of this allele.
    ///
    /// For alleles after the first, `true` means `|` and `false` means `/`.
    /// For the first allele, htslib sets this bit when the genotype is phased (all separators
    /// `|`, a non-missing haploid call, or an explicit VCF 4.4 leading `|`).
    pub phased: bool,
}

/// Zero-copy view of one sample's BCF 2.2 §6.3.3 genotype (`GT`) vector.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BcfGenotype<'a> {
    ty: u8,
    count: usize,
    raw: &'a [u8],
}

impl<'a> BcfGenotype<'a> {
    /// Iterates over the alleles of this genotype, stopping at the end-of-vector marker.
    #[inline]
    pub fn alleles(&self) -> BcfAllelesIter<'a> {
        BcfAllelesIter {
            ty: self.ty,
            raw: self.raw,
            index: 0,
            count: self.count,
        }
    }

    /// Number of alleles carried by this sample (excluding trailing end-of-vector padding).
    #[inline]
    pub fn ploidy(&self) -> usize {
        self.alleles().count()
    }

    /// Returns `true` if the sample has no alleles (its GT vector begins with end-of-vector).
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.alleles().next().is_none()
    }

    /// Returns `true` if the genotype has no alleles or every allele is missing (`.`).
    #[deprecated(since = "0.3.0", note = "use `is_all_missing` or `is_any_missing`")]
    #[inline]
    pub fn is_missing(&self) -> bool {
        self.is_all_missing()
    }

    /// Returns `true` if the genotype has no allele or every allele is missing (`.`), as for
    /// `./.` and `.` but not `0/.`.
    #[inline]
    pub fn is_all_missing(&self) -> bool {
        self.alleles().all(|a| a.index.is_none())
    }

    /// Returns `true` if the genotype has no allele or any allele is missing (`.`), as for
    /// `./.`, `0/.` and `./1`; the genotypes that [`classify`](Self::classify) as
    /// [`GenotypeClass::Missing`].
    #[inline]
    pub fn is_any_missing(&self) -> bool {
        let mut alleles = self.alleles().peekable();
        alleles.peek().is_none() || alleles.any(|a| a.index.is_none())
    }

    /// Classifies this zero-copy BCF genotype into [`GenotypeClass`] without allocating.
    #[inline]
    #[must_use]
    pub fn classify(&self) -> GenotypeClass {
        let mut first: Option<u32> = None;
        let mut het = false;
        let mut any = false;
        for a in self.alleles() {
            any = true;
            let Some(idx) = a.index else {
                return GenotypeClass::Missing;
            };
            match first {
                None => first = Some(idx),
                Some(f) if f != idx => het = true,
                Some(_) => {},
            }
        }
        if !any {
            GenotypeClass::Missing
        } else if het {
            GenotypeClass::Het
        } else if first == Some(0) {
            GenotypeClass::HomRef
        } else {
            GenotypeClass::HomAlt
        }
    }

    /// Returns `true` if the genotype is non-empty and every allele separator is phased (`|`).
    #[inline]
    pub fn is_phased(&self) -> bool {
        let mut iter = self.alleles();
        if iter.next().is_none() {
            return false;
        }
        iter.all(|a| a.phased)
    }

    /// Converts this zero-copy BCF genotype to an owned [`Genotype`] using VCF <= 4.3 phasing
    /// rules (when the first allele's phase bit is clear, its phasing is inferred from the other
    /// alleles so legacy BCF files that leave the first bit unset decode identically).
    ///
    /// For VCF 4.4 files that use explicit leading `/` prefixes (`/0|1`, `/0`), call
    /// [`to_genotype_with_explicit_phase`](Self::to_genotype_with_explicit_phase) with `true`.
    /// Returns `None` if the sample's GT vector is empty (missing field).
    pub fn to_genotype(&self) -> Option<Genotype> {
        self.to_genotype_with_explicit_phase(false)
    }

    /// Converts this zero-copy BCF genotype to an owned [`Genotype`].
    ///
    /// When `explicit_phase` is `true` (VCF 4.4+), the first allele's raw BCF phasing bit is
    /// respected directly so explicit leading `/` and `|` prefixes (`/0|1`, `/0`, `|0/1`) are
    /// preserved. When `false` (VCF <= 4.3), a clear bit on the first allele falls back to the
    /// phasing implied by the remaining alleles.
    ///
    /// A haploid missing allele is phased with the bit set (`|.`) or clear (`.`, as htslib stores
    /// it): VCF 4.4 implies phasing for a haploid call, so both are the same [`Genotype`], and its
    /// [`Display`](std::fmt::Display) writes `.`, where bcftools writes `|.` for the set bit.
    ///
    /// Returns `None` if the sample's GT vector is empty (missing field).
    pub fn to_genotype_with_explicit_phase(&self, explicit_phase: bool) -> Option<Genotype> {
        let raw_alleles: Vec<BcfAllele> = self.alleles().collect();
        if raw_alleles.is_empty() {
            return None;
        }
        let haploid = raw_alleles.len() == 1;
        let implied_first = if raw_alleles[1..].iter().any(|a| !a.phased) {
            Phasing::Unphased
        } else {
            Phasing::Phased
        };
        let alleles = raw_alleles
            .into_iter()
            .enumerate()
            .map(|(i, a)| {
                let phasing = if i == 0 {
                    if a.phased {
                        Phasing::Phased
                    } else if explicit_phase {
                        if haploid && a.index.is_none() {
                            Phasing::Phased
                        } else {
                            Phasing::Unphased
                        }
                    } else {
                        implied_first
                    }
                } else if a.phased {
                    Phasing::Phased
                } else {
                    Phasing::Unphased
                };
                Allele {
                    index: a.index.map(|n| n as usize),
                    phasing,
                }
            })
            .collect();
        Some(Genotype::new(alleles))
    }
}

/// Iterator over [`BcfAllele`]s of a [`BcfGenotype`].
#[derive(Debug, Clone)]
pub struct BcfAllelesIter<'a> {
    ty: u8,
    raw: &'a [u8],
    index: usize,
    count: usize,
}

impl Iterator for BcfAllelesIter<'_> {
    type Item = BcfAllele;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if self.index >= self.count {
            return None;
        }
        let v = match element(self.ty, self.raw, self.index) {
            Element::EndOfVector => {
                self.index = self.count;
                return None;
            },
            Element::Int(v) => v,
            Element::Missing | Element::Float(_) => 0,
        };
        self.index += 1;
        let phased = (v & 1) == 1;
        let allele = (v >> 1) - 1;
        let index = if allele < 0 {
            None
        } else {
            Some(allele as u32)
        };
        Some(BcfAllele { index, phased })
    }
}

/// Zero-copy view of one FORMAT field across all samples of a BCF record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FormatFieldRef<'a> {
    key_id: i32,
    ty: BcfType,
    count: usize,
    stride: usize,
    n_sample: usize,
    raw: &'a [u8],
}

impl<'a> FormatFieldRef<'a> {
    /// String dictionary index of this FORMAT key.
    #[inline]
    pub const fn key_id(&self) -> i32 {
        self.key_id
    }

    /// Element type of this FORMAT field.
    #[inline]
    pub const fn bcf_type(&self) -> BcfType {
        self.ty
    }

    /// Number of element slots allocated per sample.
    #[inline]
    pub const fn values_per_sample(&self) -> usize {
        self.count
    }

    /// Number of samples in the record.
    #[inline]
    pub const fn n_sample(&self) -> usize {
        self.n_sample
    }

    /// Raw packed bytes across all samples (`n_sample * stride`).
    #[inline]
    pub const fn raw_bytes(&self) -> &'a [u8] {
        self.raw
    }

    /// Returns the [`TypedValueRef`] for sample `sample_idx`, or `None` if out of bounds.
    #[inline]
    pub fn sample_value(&self, sample_idx: usize) -> Option<TypedValueRef<'a>> {
        if sample_idx >= self.n_sample {
            return None;
        }
        let start = sample_idx * self.stride;
        Some(TypedValueRef::new(
            self.ty,
            self.count,
            &self.raw[start..start + self.stride],
        ))
    }

    /// Decodes element `elem_idx` of sample `sample_idx` as an `i32`.
    #[inline]
    pub fn int_value(&self, sample_idx: usize, elem_idx: usize) -> Option<i32> {
        self.sample_value(sample_idx)?.int_value(elem_idx)
    }

    /// Decodes the first element of sample `sample_idx` as an `i8`.
    #[inline]
    pub fn as_i8(&self, sample_idx: usize) -> Option<i8> {
        self.sample_value(sample_idx)?.as_i8()
    }

    /// Decodes the first element of sample `sample_idx` as an `i16`.
    #[inline]
    pub fn as_i16(&self, sample_idx: usize) -> Option<i16> {
        self.sample_value(sample_idx)?.as_i16()
    }

    /// Decodes the first element of sample `sample_idx` as an `i32`.
    #[inline]
    pub fn as_i32(&self, sample_idx: usize) -> Option<i32> {
        self.sample_value(sample_idx)?.as_i32()
    }

    /// Decodes element `elem_idx` of sample `sample_idx` as an `f32`.
    #[inline]
    pub fn float_value(&self, sample_idx: usize, elem_idx: usize) -> Option<f32> {
        self.sample_value(sample_idx)?.float_value(elem_idx)
    }

    /// Decodes the first element of sample `sample_idx` as an `f32`.
    #[inline]
    pub fn as_f32(&self, sample_idx: usize) -> Option<f32> {
        self.sample_value(sample_idx)?.as_f32()
    }

    /// Returns the NUL-trimmed UTF-8 string value for sample `sample_idx`.
    #[inline]
    pub fn as_str(&self, sample_idx: usize) -> Option<&'a str> {
        self.sample_value(sample_idx)?.as_str()
    }

    /// Returns the NUL-trimmed raw bytes of a character FORMAT field for sample `sample_idx`.
    #[inline]
    pub fn as_bytes(&self, sample_idx: usize) -> Option<&'a [u8]> {
        self.sample_value(sample_idx)?.as_bytes()
    }

    /// Returns the zero-copy [`BcfGenotype`] for sample `sample_idx`, or `None` if `sample_idx` is
    /// out of bounds or this FORMAT field is not an integer vector.
    #[inline]
    pub fn genotype(&self, sample_idx: usize) -> Option<BcfGenotype<'a>> {
        self.sample_value(sample_idx)?.as_genotype()
    }

    /// Iterates over the [`BcfGenotype`] of every sample in order. Yields nothing if this FORMAT
    /// field is not an integer vector.
    #[inline]
    pub fn as_genotypes(&self) -> BcfGenotypesIter<'a> {
        let n_sample = if matches!(self.ty, BcfType::Int8 | BcfType::Int16 | BcfType::Int32) {
            self.n_sample
        } else {
            0
        };
        BcfGenotypesIter {
            ty: self.ty.code(),
            count: self.count,
            stride: self.stride,
            raw: self.raw,
            sample_idx: 0,
            n_sample,
        }
    }
}

/// Iterator over per-sample [`BcfGenotype`]s of a [`FormatFieldRef`].
#[derive(Debug, Clone)]
pub struct BcfGenotypesIter<'a> {
    ty: u8,
    count: usize,
    stride: usize,
    raw: &'a [u8],
    sample_idx: usize,
    n_sample: usize,
}

impl<'a> Iterator for BcfGenotypesIter<'a> {
    type Item = BcfGenotype<'a>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if self.sample_idx >= self.n_sample {
            return None;
        }
        let start = self.sample_idx * self.stride;
        self.sample_idx += 1;
        Some(BcfGenotype {
            ty: self.ty,
            count: self.count,
            raw: &self.raw[start..start + self.stride],
        })
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let rem = self.n_sample - self.sample_idx;
        (rem, Some(rem))
    }
}

impl ExactSizeIterator for BcfGenotypesIter<'_> {}

/// Zero-copy view of a validated BCF 2.2 record borrowing its raw `(shared, indiv)` byte slices.
///
/// All fixed fields, alleles, filters, INFO entries, and FORMAT fields can be inspected directly
/// from the binary payload without formatting to VCF text or allocating on the heap. Call
/// [`to_vcf_record_into`](Self::to_vcf_record_into) to materialize a text [`Record`] when needed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RecordRef<'a> {
    shared: &'a [u8],
    indiv: &'a [u8],
    chrom: i32,
    pos: i32,
    rlen: i32,
    qual_bits: u32,
    n_allele: usize,
    n_info: usize,
    n_fmt: usize,
    n_sample: usize,
    id_range: (usize, usize),
    ref_range: (usize, usize),
    alt_start: usize,
    filter_ty: u8,
    filter_count: usize,
    filter_desc_start: usize,
    filter_range: (usize, usize),
    info_start: usize,
}

impl<'a> RecordRef<'a> {
    /// Validates and parses a raw BCF record from its `(shared, indiv)` byte slices.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the record is truncated, has an invalid position
    /// (`< -1`), has invalid type descriptors or vector lengths, or contains non-UTF-8 or control
    /// characters in ID or allele strings.
    pub fn parse(shared: &'a [u8], indiv: &'a [u8]) -> io::Result<Self> {
        let mut c = Cursor {
            data: shared,
            pos: 0,
        };
        let chrom = c.u32()? as i32;
        let pos = c.u32()? as i32;
        if pos < -1 {
            return Err(invalid(format!("invalid BCF position {pos}")));
        }
        let rlen = c.u32()? as i32;
        let qual_bits = c.u32()?;
        let n_allele_info = c.u32()?;
        let n_fmt_sample = c.u32()?;
        let n_info = (n_allele_info & 0xffff) as usize;
        let n_allele = (n_allele_info >> 16) as usize;
        let n_sample = (n_fmt_sample & 0x00ff_ffff) as usize;
        let n_fmt = (n_fmt_sample >> 24) as usize;

        let id_range = read_validated_str_range(&mut c)?;

        let ref_range;
        let alt_start;
        if n_allele == 0 {
            ref_range = (c.pos, c.pos);
            alt_start = c.pos;
        } else {
            ref_range = read_validated_str_range(&mut c)?;
            alt_start = c.pos;
            for _ in 1..n_allele {
                let _ = read_validated_str_range(&mut c)?;
            }
        }

        let filter_desc_start = c.pos;
        let (filter_ty, filter_count, filter_raw_start, filter_raw_end) = {
            let (ty, count) = c.descriptor()?;
            if !matches!(ty, TYPE_MISSING | TYPE_INT8 | TYPE_INT16 | TYPE_INT32) {
                return Err(invalid("expected integer or missing BCF FILTER vector"));
            }
            let len = count
                .checked_mul(type_size(ty)?)
                .ok_or_else(|| invalid("BCF vector length overflow"))?;
            let start = c.pos;
            let _ = c.take(len)?;
            (ty, count, start, c.pos)
        };

        let info_start = c.pos;
        for _ in 0..n_info {
            let _key = c.typed_int()?;
            let _val = c.typed()?;
        }

        if n_fmt > 0 {
            let mut ic = Cursor {
                data: indiv,
                pos: 0,
            };
            for _ in 0..n_fmt {
                let _key = ic.typed_int()?;
                let (ty, count) = ic.descriptor()?;
                let stride = count
                    .checked_mul(type_size(ty)?)
                    .ok_or_else(|| invalid("BCF FORMAT data length overflow"))?;
                let len = stride
                    .checked_mul(n_sample)
                    .ok_or_else(|| invalid("BCF FORMAT data length overflow"))?;
                let _ = ic.take(len)?;
            }
        }

        Ok(Self {
            shared,
            indiv,
            chrom,
            pos,
            rlen,
            qual_bits,
            n_allele,
            n_info,
            n_fmt,
            n_sample,
            id_range,
            ref_range,
            alt_start,
            filter_ty,
            filter_count,
            filter_desc_start,
            filter_range: (filter_raw_start, filter_raw_end),
            info_start,
        })
    }

    #[inline]
    pub(super) const fn filter_descriptor_offset(&self) -> usize {
        self.filter_desc_start
    }

    #[inline]
    pub(super) const fn info_offset(&self) -> usize {
        self.info_start
    }

    /// Raw shared-site bytes of this BCF record.
    #[inline]
    pub const fn shared_bytes(&self) -> &'a [u8] {
        self.shared
    }

    /// Raw per-sample (individual) bytes of this BCF record.
    #[inline]
    pub const fn indiv_bytes(&self) -> &'a [u8] {
        self.indiv
    }

    /// Contig dictionary index (`chrom`).
    #[inline]
    pub const fn contig_id(&self) -> i32 {
        self.chrom
    }

    /// 0-based position (`pos`; `-1` for a VCF telomere at POS 0).
    #[inline]
    pub const fn pos_0based(&self) -> i32 {
        self.pos
    }

    /// 1-based VCF position (`0` for a telomere).
    #[inline]
    pub const fn pos_1based(&self) -> u64 {
        (self.pos as i64 + 1) as u64
    }

    /// Reference span length (`rlen`) stored in the BCF fixed header.
    #[inline]
    pub const fn rlen(&self) -> i32 {
        self.rlen
    }

    /// Quality score (`QUAL`), or `None` when missing.
    #[inline]
    pub const fn qual(&self) -> Option<f32> {
        match self.qual_bits {
            FLOAT_MISSING | FLOAT_END_OF_VECTOR => None,
            bits => Some(f32::from_bits(bits)),
        }
    }

    /// Total number of alleles (REF + ALTs).
    #[inline]
    pub const fn n_allele(&self) -> usize {
        self.n_allele
    }

    /// Number of INFO entries.
    #[inline]
    pub const fn n_info(&self) -> usize {
        self.n_info
    }

    /// Number of FORMAT fields.
    #[inline]
    pub const fn n_fmt(&self) -> usize {
        self.n_fmt
    }

    /// Number of samples.
    #[inline]
    pub const fn n_sample(&self) -> usize {
        self.n_sample
    }

    /// Variant identifier bytes (`ID`), empty when missing (`.` in VCF).
    #[inline]
    pub fn id_bytes(&self) -> &'a [u8] {
        &self.shared[self.id_range.0..self.id_range.1]
    }

    /// Variant identifier string (`ID`), empty when missing (`.` in VCF).
    #[inline]
    pub fn id(&self) -> &'a str {
        // SAFETY: Validated as UTF-8 in `RecordRef::parse`.
        unsafe { std::str::from_utf8_unchecked(self.id_bytes()) }
    }

    /// Reference allele bytes (`REF`), empty if `n_allele == 0`.
    #[inline]
    pub fn ref_allele_bytes(&self) -> &'a [u8] {
        &self.shared[self.ref_range.0..self.ref_range.1]
    }

    /// Reference allele string (`REF`), empty if `n_allele == 0`.
    #[inline]
    pub fn ref_allele(&self) -> &'a str {
        // SAFETY: Validated as UTF-8 in `RecordRef::parse`.
        unsafe { std::str::from_utf8_unchecked(self.ref_allele_bytes()) }
    }

    /// Iterates over alternate allele byte slices (`ALT`) without allocating.
    #[inline]
    pub fn alt_alleles(&self) -> AltAllelesIter<'a> {
        AltAllelesIter {
            shared: self.shared,
            pos: self.alt_start,
            remaining: self.n_allele.saturating_sub(1),
        }
    }

    /// Iterates over FILTER string dictionary IDs without allocating.
    #[inline]
    pub fn filter_ids(&self) -> FilterIdsIter<'a> {
        FilterIdsIter {
            ty: self.filter_ty,
            raw: &self.shared[self.filter_range.0..self.filter_range.1],
            index: 0,
            count: self.filter_count,
        }
    }

    /// Iterates over `(key_id, TypedValueRef)` pairs of the INFO section.
    #[inline]
    pub fn info_iter(&self) -> InfoIter<'a> {
        InfoIter {
            shared: self.shared,
            pos: self.info_start,
            remaining: self.n_info,
        }
    }

    /// Returns the raw INFO value for string dictionary key `key_id`, if present.
    #[inline]
    pub fn info_raw(&self, key_id: i32) -> Option<TypedValueRef<'a>> {
        self.info_iter()
            .find_map(|(k, v)| (k == key_id).then_some(v))
    }

    /// Iterates over `(key_id, FormatFieldRef)` pairs of the FORMAT / sample section.
    #[inline]
    pub fn format_iter(&self) -> FormatIter<'a> {
        FormatIter {
            indiv: self.indiv,
            pos: 0,
            remaining: self.n_fmt,
            n_sample: self.n_sample,
        }
    }

    /// Returns the FORMAT field for string dictionary key `key_id`, if present.
    #[inline]
    pub fn format_raw(&self, key_id: i32) -> Option<FormatFieldRef<'a>> {
        self.format_iter()
            .find_map(|(k, f)| (k == key_id).then_some(f))
    }

    /// Decodes this binary BCF record into a text VCF [`Record`], reusing `out`'s buffer.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the record refers to a contig, FILTER, INFO, or
    /// FORMAT key missing from `dicts`, or if a string field is not valid UTF-8 or contains
    /// forbidden control characters.
    pub fn to_vcf_record_into(&self, dicts: &BcfDicts, out: &mut Record) -> io::Result<()> {
        let mut fields = Vec::new();
        let (line, ends, col_count) = out.parts_mut();
        if let Err(e) = decode(
            dicts,
            self.shared,
            self.indiv,
            &mut fields,
            line,
            ends,
            col_count,
            None,
        ) {
            line.clear();
            *col_count = 0;
            return Err(e);
        }
        Ok(())
    }

    /// Decodes this binary BCF record into a newly allocated text VCF [`Record`].
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`Self::to_vcf_record_into`].
    pub fn to_vcf_record(&self, dicts: &BcfDicts) -> io::Result<Record> {
        let mut out = Record::default();
        self.to_vcf_record_into(dicts, &mut out)?;
        Ok(out)
    }
}

/// Validates a typed string at `c` and returns its NUL-trimmed byte range inside `c.data`.
fn read_validated_str_range(c: &mut Cursor<'_>) -> io::Result<(usize, usize)> {
    let (ty, count) = c.descriptor()?;
    let len = count
        .checked_mul(type_size(ty)?)
        .ok_or_else(|| invalid("BCF vector length overflow"))?;
    let start = c.pos;
    let raw = c.take(len)?;
    if count == 0 || ty == TYPE_MISSING {
        return Ok((start, start));
    }
    if ty != TYPE_CHAR {
        return Err(invalid("expected a BCF character vector"));
    }
    let s = trim_nul(raw)?;
    check_field_str(s)?;
    Ok((start, start + s.len()))
}

/// Iterator over alternate allele byte slices of a [`RecordRef`].
#[derive(Debug, Clone)]
pub struct AltAllelesIter<'a> {
    shared: &'a [u8],
    pos: usize,
    remaining: usize,
}

impl<'a> Iterator for AltAllelesIter<'a> {
    type Item = &'a [u8];

    fn next(&mut self) -> Option<Self::Item> {
        if self.remaining == 0 {
            return None;
        }
        self.remaining -= 1;
        let mut c = Cursor {
            data: self.shared,
            pos: self.pos,
        };
        let (ty, count, raw) = c.typed().ok()?;
        self.pos = c.pos;
        if count == 0 || ty == TYPE_MISSING {
            return Some(&[]);
        }
        let end = memchr::memchr(0, raw).unwrap_or(raw.len());
        Some(&raw[..end])
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        (self.remaining, Some(self.remaining))
    }
}

impl ExactSizeIterator for AltAllelesIter<'_> {}

/// Iterator over FILTER string dictionary IDs of a [`RecordRef`].
#[derive(Debug, Clone)]
pub struct FilterIdsIter<'a> {
    ty: u8,
    raw: &'a [u8],
    index: usize,
    count: usize,
}

impl Iterator for FilterIdsIter<'_> {
    type Item = i32;

    fn next(&mut self) -> Option<Self::Item> {
        while self.index < self.count {
            let e = element(self.ty, self.raw, self.index);
            self.index += 1;
            match e {
                Element::Int(id) => return Some(id),
                Element::EndOfVector => {
                    self.index = self.count;
                    return None;
                },
                Element::Missing | Element::Float(_) => {},
            }
        }
        None
    }
}

/// Iterator over `(key_id, TypedValueRef)` pairs in the INFO section of a [`RecordRef`].
#[derive(Debug, Clone)]
pub struct InfoIter<'a> {
    shared: &'a [u8],
    pos: usize,
    remaining: usize,
}

impl<'a> Iterator for InfoIter<'a> {
    type Item = (i32, TypedValueRef<'a>);

    fn next(&mut self) -> Option<Self::Item> {
        if self.remaining == 0 {
            return None;
        }
        self.remaining -= 1;
        let mut c = Cursor {
            data: self.shared,
            pos: self.pos,
        };
        let key = c.typed_int().ok()?;
        let (ty_code, count, raw) = c.typed().ok()?;
        self.pos = c.pos;
        let ty = BcfType::from_code(ty_code).ok()?;
        Some((key, TypedValueRef::new(ty, count, raw)))
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        (self.remaining, Some(self.remaining))
    }
}

impl ExactSizeIterator for InfoIter<'_> {}

/// Iterator over `(key_id, FormatFieldRef)` pairs in the FORMAT section of a [`RecordRef`].
#[derive(Debug, Clone)]
pub struct FormatIter<'a> {
    indiv: &'a [u8],
    pos: usize,
    remaining: usize,
    n_sample: usize,
}

impl<'a> Iterator for FormatIter<'a> {
    type Item = (i32, FormatFieldRef<'a>);

    fn next(&mut self) -> Option<Self::Item> {
        if self.remaining == 0 {
            return None;
        }
        self.remaining -= 1;
        let mut c = Cursor {
            data: self.indiv,
            pos: self.pos,
        };
        let key_id = c.typed_int().ok()?;
        let (ty_code, count) = c.descriptor().ok()?;
        let ty = BcfType::from_code(ty_code).ok()?;
        let stride = count * ty.element_size();
        let len = stride * self.n_sample;
        let raw = c.take(len).ok()?;
        self.pos = c.pos;
        Some((
            key_id,
            FormatFieldRef {
                key_id,
                ty,
                count,
                stride,
                n_sample: self.n_sample,
                raw,
            },
        ))
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        (self.remaining, Some(self.remaining))
    }
}

impl ExactSizeIterator for FormatIter<'_> {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn char_missing_sentinel_is_none_in_as_bytes_and_as_str() {
        let missing = TypedValueRef {
            ty: BcfType::Char,
            count: 3,
            raw: b"\x07\x00\x00",
        };
        assert_eq!(missing.as_bytes(), None);
        assert_eq!(missing.as_str(), None);

        let present = TypedValueRef {
            ty: BcfType::Char,
            count: 5,
            raw: b"PASS\x00",
        };
        assert_eq!(present.as_bytes(), Some(b"PASS".as_slice()));
        assert_eq!(present.as_str(), Some("PASS"));

        let dot = TypedValueRef {
            ty: BcfType::Char,
            count: 2,
            raw: b".\x00",
        };
        assert_eq!(dot.as_bytes(), Some(b".".as_slice()));
        assert_eq!(dot.as_str(), Some("."));
    }

    #[test]
    fn haploid_missing_genotypes_are_phased() {
        // htslib stores `.` as 0x00 and `|.` as 0x01; both are the phased haploid missing call.
        for raw in [[0x00u8], [0x01]] {
            let gt = BcfGenotype {
                ty: TYPE_INT8,
                count: 1,
                raw: &raw,
            };
            for explicit_phase in [false, true] {
                let genotype = gt.to_genotype_with_explicit_phase(explicit_phase).unwrap();
                assert_eq!(genotype, Genotype::parse(".").unwrap());
                assert_eq!(genotype.to_string(), ".");
            }
        }
    }

    #[test]
    fn genotype_explicit_phase_handles_vcf44_leading_slash() {
        // `/0|1`: BCF bytes [0x02, 0x05]
        let unphased_first_phased_second = BcfGenotype {
            ty: TYPE_INT8,
            count: 2,
            raw: &[0x02, 0x05],
        };
        assert_eq!(
            unphased_first_phased_second.to_genotype().unwrap(),
            Genotype::parse("0|1").unwrap()
        );
        let explicit = unphased_first_phased_second
            .to_genotype_with_explicit_phase(true)
            .unwrap();
        assert_eq!(explicit, Genotype::parse("/0|1").unwrap());
        assert_eq!(explicit.to_string(), "/0|1");

        // `/0`: BCF byte [0x02]
        let unphased_haploid = BcfGenotype {
            ty: TYPE_INT8,
            count: 1,
            raw: &[0x02],
        };
        assert_eq!(
            unphased_haploid.to_genotype().unwrap(),
            Genotype::parse("0").unwrap()
        );
        let explicit_haploid = unphased_haploid
            .to_genotype_with_explicit_phase(true)
            .unwrap();
        assert_eq!(explicit_haploid, Genotype::parse("/0").unwrap());
        assert_eq!(explicit_haploid.to_string(), "/0");

        // `.`: BCF byte [0x00] remains `.` under both modes.
        let missing_haploid = BcfGenotype {
            ty: TYPE_INT8,
            count: 1,
            raw: &[0x00],
        };
        assert_eq!(
            missing_haploid
                .to_genotype_with_explicit_phase(true)
                .unwrap()
                .to_string(),
            "."
        );

        // `|0/1`: BCF bytes [0x03, 0x04]
        let phased_first_unphased_second = BcfGenotype {
            ty: TYPE_INT8,
            count: 2,
            raw: &[0x03, 0x04],
        };
        assert_eq!(
            phased_first_unphased_second
                .to_genotype_with_explicit_phase(true)
                .unwrap()
                .to_string(),
            "|0/1"
        );
    }
}
