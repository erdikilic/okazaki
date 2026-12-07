//! Record encoding: the dictionaries derived from the header, the site (shared) data and the
//! per-sample (individual) data.

use std::collections::{BTreeMap, HashMap};
use std::io;

use super::typed::{
    Element, GT_MISSING, INT8_END_OF_VECTOR, INT8_MISSING, INT16_END_OF_VECTOR, INT16_MISSING,
    INT32_END_OF_VECTOR, INT32_MISSING, int_type, parse_floats, parse_genotype, parse_ints,
    put_descriptor, put_element, put_typed_int, put_typed_ints, put_typed_str,
};
use super::{invalid_data, invalid_input};
use crate::bcf::{
    FLOAT_END_OF_VECTOR, FLOAT_MISSING, TYPE_CHAR, TYPE_FLOAT, TYPE_INT8, TYPE_INT16, TYPE_INT32,
    TYPE_MISSING,
};
use crate::header::{Header, Type};
use crate::indexing::{is_reference_block, svlen_on_ref};
use crate::record::Record;

/// A FORMAT or INFO key: its string dictionary index and value type.
#[derive(Debug, Clone, Copy)]
struct Key {
    idx: i32,
    ty: Type,
}

/// Encoding tables derived from the header.
#[derive(Debug)]
pub(super) struct Dictionaries {
    contigs: HashMap<String, i32>,
    filters: HashMap<String, i32>,
    infos: HashMap<String, Key>,
    formats: HashMap<String, Key>,
    n_samples: usize,
}

/// Maps the names of a BCF dictionary to their indices.
fn invert(dict: BTreeMap<usize, String>) -> HashMap<String, i32> {
    dict.into_iter().map(|(i, name)| (name, i as i32)).collect()
}

impl Dictionaries {
    pub(super) fn new(header: &Header) -> io::Result<Self> {
        let n_samples = header.samples().len();
        if n_samples >= 1 << 24 {
            return Err(invalid_input(format!(
                "BCF holds at most 2^24 - 1 samples, the header has {n_samples}"
            )));
        }
        let strings = invert(header.string_dictionary()?);
        let keys = |id: &str, ty: Type| strings.get(id).map(|&idx| Key { idx, ty });
        let infos = header
            .infos()
            .iter()
            .filter_map(|d| Some((d.id.clone(), keys(&d.id, d.ty)?)))
            .collect();
        let formats = header
            .formats()
            .iter()
            .filter_map(|d| Some((d.id.clone(), keys(&d.id, d.ty)?)))
            .collect();
        let filters = header
            .filters()
            .iter()
            .map(|d| d.id.as_str())
            .chain(["PASS"])
            .filter_map(|id| Some((id.to_owned(), *strings.get(id)?)))
            .collect();
        Ok(Self {
            contigs: invert(header.contig_dictionary()?),
            filters,
            infos,
            formats,
            n_samples,
        })
    }
}

/// Reusable buffers for the values of one INFO or FORMAT field.
#[derive(Debug, Default)]
pub(super) struct Scratch {
    ints: Vec<Option<i32>>,
    floats: Vec<Option<f32>>,
    gts: Vec<i32>,
    /// Per-sample `(start, len)` ranges into `ints`, `floats` or `gts`; `None` for a sample that
    /// omits the field.
    spans: Vec<Option<(usize, usize)>>,
    /// Per sample, the byte range of the sample text not yet split into fields, or `None` once
    /// every field of the sample has been taken.
    sample_rest: Vec<Option<(usize, usize)>>,
    /// Per sample, the `(start, end)` byte range of the current FORMAT field, or `None` for a
    /// sample that omits it.
    field_row: Vec<Option<(usize, usize)>>,
}

impl Dictionaries {
    /// Returns whether the INFO key `key` is defined with `Type=Integer`.
    fn info_is_int(&self, key: &str) -> bool {
        self.infos.get(key).is_some_and(|k| k.ty == Type::Integer)
    }
}

/// Returns the largest of the integer values of `text`, missing values counting as 0, applying
/// `map` to each value and considering only the values for which `keep(i)` holds.
fn max_int(
    text: &str,
    ints: &mut Vec<Option<i32>>,
    keep: impl Fn(usize) -> bool,
    map: impl Fn(i64) -> i64,
) -> io::Result<i64> {
    ints.clear();
    parse_ints(text, ints)?;
    Ok(ints
        .iter()
        .enumerate()
        .filter(|&(i, _)| keep(i))
        .map(|(_, v)| map(v.map_or(0, i64::from)))
        .fold(0, i64::max))
}

/// Returns the reference length of `record` stored as `rlen`, as htslib 1.24 computes it
/// (`vcf.c` `get_rlen`) whatever the VCF version. With `pos0 = POS - 1`, the record ends at the
/// largest of:
/// - INFO `END`;
/// - `pos0 + max|SVLEN| + 1` over the ALT alleles for which SVLEN gives the reference length
///   (`<DEL>`, `<DUP>`, `<CNV>`, `<INV>` and their subtypes), or `END` when there is no such value;
/// - `pos0 + max LEN` over the FORMAT `LEN` values of the samples when an ALT allele is `<*>` or
///   `<NON_REF>`, or `END` when there is no such value;
///
/// and `rlen` is that end minus `pos0`, but at least the length of REF. `END`, `SVLEN` and `LEN`
/// count only when the header defines them with `Type=Integer`; `END` must hold a single value,
/// and missing values count as 0. So `POS=0`, `END=10` gives 11.
fn reference_length(
    dicts: &Dictionaries,
    record: &Record,
    pos: u64,
    ints: &mut Vec<Option<i32>>,
) -> io::Result<i32> {
    let too_long = || {
        invalid_data(format!(
            "VCF record at {}:{pos} is too long for BCF",
            record.chromosome()
        ))
    };
    let pos0 = i64::try_from(pos).map_err(|_| too_long())? - 1;
    let len_ref = i64::try_from(record.reference_bases().len()).map_err(|_| too_long())?;
    let alts: Vec<&str> = record.alternate_bases().collect();
    let sv_alt = |i: usize| alts.get(i).is_some_and(|a| svlen_on_ref(a.as_bytes()));
    let info = record.info();

    let mut end = 0;
    if dicts.info_is_int("END")
        && let Some(Some(text)) = info.get("END")
    {
        ints.clear();
        parse_ints(text, ints)?;
        if let [value] = ints[..] {
            end = value.map_or(0, i64::from);
        }
    }

    let mut len = 0;
    if (0..alts.len()).any(sv_alt)
        && dicts.info_is_int("SVLEN")
        && let Some(Some(text)) = info.get("SVLEN")
    {
        len = max_int(text, ints, sv_alt, i64::abs)?;
    }
    if len == 0 && end != 0 {
        len = if end > pos0 { end - pos0 - 1 } else { 0 };
    }
    let end_svlen = pos0 + len + 1;

    let mut len = 0;
    if alts.iter().any(|a| is_reference_block(a.as_bytes()))
        && dicts
            .formats
            .get("LEN")
            .is_some_and(|k| k.ty == Type::Integer)
        && record.format().any(|k| k == "LEN")
    {
        for sample in record.samples().iter() {
            if let Some(text) = sample.get("LEN") {
                len = len.max(max_int(text, ints, |_| true, |v| v)?);
            }
        }
    }
    if len == 0 && end != 0 {
        len = if end > pos0 { end - pos0 } else { 0 };
    }
    let end_fmtlen = pos0 + len;

    let rlen = (end.max(end_svlen).max(end_fmtlen) - pos0).max(len_ref);
    i32::try_from(rlen).map_err(|_| too_long())
}

/// Encodes the site (shared) data: fixed fields, ID, alleles, FILTER and INFO.
pub(super) fn encode_shared(
    dicts: &Dictionaries,
    record: &Record,
    out: &mut Vec<u8>,
    scratch: &mut Scratch,
) -> io::Result<()> {
    let chrom = record.chromosome();
    let contig = *dicts.contigs.get(chrom).ok_or_else(|| {
        invalid_input(format!(
            "contig {chrom} is not defined in the VCF header; BCF needs a ##contig line"
        ))
    })?;
    let pos = record.position()?;
    let pos0 = i64::try_from(pos)
        .ok()
        .and_then(|p| i32::try_from(p - 1).ok())
        .ok_or_else(|| invalid_data(format!("VCF POS {pos} exceeds the BCF limit of 2^31")))?;
    let rlen = reference_length(dicts, record, pos, &mut scratch.ints)?;
    let qual = record.quality_score()?.map_or(FLOAT_MISSING, f32::to_bits);

    let n_allele = 1 + record.alternate_bases().count();
    let n_allele =
        u16::try_from(n_allele).map_err(|_| invalid_input("BCF holds at most 65 535 alleles"))?;
    let n_info = u16::try_from(record.info().iter().count())
        .map_err(|_| invalid_input("BCF holds at most 65 535 INFO fields"))?;
    let n_fmt = u8::try_from(record.format().count())
        .map_err(|_| invalid_input("BCF holds at most 255 FORMAT keys"))?;

    out.extend_from_slice(&contig.to_le_bytes());
    out.extend_from_slice(&pos0.to_le_bytes());
    out.extend_from_slice(&rlen.to_le_bytes());
    out.extend_from_slice(&qual.to_le_bytes());
    out.extend_from_slice(&(u32::from(n_allele) << 16 | u32::from(n_info)).to_le_bytes());
    out.extend_from_slice(&(u32::from(n_fmt) << 24 | dicts.n_samples as u32).to_le_bytes());

    let id = record.id_str();
    put_typed_str(out, if id == "." { b"" } else { id.as_bytes() })?;
    put_typed_str(out, record.reference_bases().as_bytes())?;
    for alt in record.alternate_bases() {
        put_typed_str(out, alt.as_bytes())?;
    }

    scratch.ints.clear();
    for name in record.filters().into_iter().flatten() {
        let idx = dicts.filters.get(name).ok_or_else(|| {
            invalid_input(format!("FILTER {name} is not defined in the VCF header"))
        })?;
        scratch.ints.push(Some(*idx));
    }
    if scratch.ints.is_empty() {
        put_descriptor(out, TYPE_MISSING, 0)?;
    } else {
        put_typed_ints(out, &scratch.ints)?;
    }

    for (key, text) in record.info().iter() {
        let def = dicts
            .infos
            .get(key)
            .ok_or_else(|| invalid_input(format!("INFO {key} is not defined in the VCF header")))?;
        put_typed_int(out, def.idx);
        encode_info_value(def.ty, text, out, scratch)?;
    }
    Ok(())
}

/// Encodes the typed value of one INFO field.
fn encode_info_value(
    ty: Type,
    text: Option<&str>,
    out: &mut Vec<u8>,
    scratch: &mut Scratch,
) -> io::Result<()> {
    // A key without `=value` is stored with no values whatever its type, as htslib stores it.
    let Some(text) = text else {
        return put_descriptor(out, TYPE_MISSING, 0);
    };
    if ty == Type::Flag {
        // htslib keeps a value given to a flag (`DB=1`) as a character vector.
        return put_typed_str(out, text.as_bytes());
    }
    match ty {
        Type::Integer => {
            scratch.ints.clear();
            parse_ints(text, &mut scratch.ints)?;
            put_typed_ints(out, &scratch.ints)
        },
        Type::Float => {
            scratch.floats.clear();
            parse_floats(text, &mut scratch.floats)?;
            put_descriptor(out, TYPE_FLOAT, scratch.floats.len())?;
            for x in &scratch.floats {
                put_element(out, TYPE_FLOAT, x.map_or(Element::Missing, Element::Float));
            }
            Ok(())
        },
        Type::String | Type::Character | Type::Flag => put_typed_str(out, text.as_bytes()),
    }
}

/// Encodes the FORMAT keys and per-sample values.
pub(super) fn encode_indiv(
    dicts: &Dictionaries,
    record: &Record,
    out: &mut Vec<u8>,
    scratch: &mut Scratch,
) -> io::Result<()> {
    let samples = record.samples();
    let mut keys = record.format().peekable();
    let has_fmt = keys.peek().is_some();
    if has_fmt && dicts.n_samples == 0 {
        return Err(invalid_input(
            "VCF record has FORMAT keys, but the header has no samples",
        ));
    }
    if (has_fmt || !samples.is_empty()) && samples.len() != dicts.n_samples {
        return Err(invalid_input(format!(
            "VCF record has {} sample columns, the header has {}",
            samples.len(),
            dicts.n_samples
        )));
    }
    if !has_fmt {
        return Ok(());
    }

    // Byte ranges into `rest`, split one FORMAT field at a time, so the scratch memory grows with
    // the number of samples and not with the number of FORMAT keys times samples.
    let rest = samples.rest();
    let rest_bytes = rest.as_bytes();
    let n_samples = dicts.n_samples;
    scratch.sample_rest.clear();
    let mut sample_start = 0usize;
    for _ in 0..n_samples {
        let sample_end = memchr::memchr(b'\t', &rest_bytes[sample_start..])
            .map_or(rest_bytes.len(), |rel| sample_start + rel);
        scratch.sample_rest.push(Some((sample_start, sample_end)));
        sample_start = (sample_end + 1).min(rest_bytes.len());
    }

    for key in keys {
        let def = dicts.formats.get(key).ok_or_else(|| {
            invalid_input(format!("FORMAT {key} is not defined in the VCF header"))
        })?;
        put_typed_int(out, def.idx);
        scratch.field_row.clear();
        for sample in &mut scratch.sample_rest {
            let field = sample.map(|(start, end)| {
                let f_end =
                    memchr::memchr(b':', &rest_bytes[start..end]).map_or(end, |rel| start + rel);
                *sample = (f_end < end).then_some((f_end + 1, end));
                (start, f_end)
            });
            scratch.field_row.push(field);
        }
        let row = &scratch.field_row;
        if key == "GT" {
            encode_genotypes(rest, row, out, &mut scratch.gts, &mut scratch.spans)?;
        } else {
            match def.ty {
                Type::Integer => {
                    encode_sample_ints(rest, row, out, &mut scratch.ints, &mut scratch.spans)?;
                },
                Type::Float => {
                    encode_sample_floats(rest, row, out, &mut scratch.floats, &mut scratch.spans)?;
                },
                Type::String | Type::Character => {
                    encode_sample_strings(rest, row, out)?;
                },
                Type::Flag => {
                    // htslib rejects FORMAT flags in records too; it accepts them only in the
                    // header.
                    return Err(invalid_data(format!(
                        "FORMAT {key} has Type=Flag, which BCF cannot store"
                    )));
                },
            }
        }
    }
    Ok(())
}

/// Writes the descriptor and padded per-sample vectors of a numeric FORMAT field. `spans` holds
/// each sample's `(start, len)` range of elements, `None` for a sample that omits the field, and
/// `get(j)` returns element `j`. An omitted field is stored as `missing` followed by
/// end-of-vector markers.
fn put_sample_vectors(
    out: &mut Vec<u8>,
    ty: u8,
    spans: &[Option<(usize, usize)>],
    missing: Element,
    get: impl Fn(usize) -> Element,
) -> io::Result<()> {
    let width = spans
        .iter()
        .map(|s| s.map_or(0, |(_, len)| len))
        .max()
        .unwrap_or(0)
        .max(1);
    put_descriptor(out, ty, width)?;
    let total_elems = spans.len() * width;
    match ty {
        TYPE_INT8 => {
            out.reserve(total_elems);
            let miss_b = match missing {
                Element::Int(v) => v as i8 as u8,
                _ => INT8_MISSING,
            };
            for span in spans {
                let Some((start, len)) = *span else {
                    out.push(miss_b);
                    out.resize(out.len() + width - 1, INT8_END_OF_VECTOR);
                    continue;
                };
                for j in 0..len {
                    out.push(match get(start + j) {
                        Element::Int(v) => v as i8 as u8,
                        Element::Missing | Element::Float(_) => INT8_MISSING,
                    });
                }
                if len < width {
                    out.resize(out.len() + width - len, INT8_END_OF_VECTOR);
                }
            }
        },
        TYPE_INT16 => {
            out.reserve(total_elems * 2);
            let miss_b = match missing {
                Element::Int(v) => v as i16,
                _ => INT16_MISSING,
            }
            .to_le_bytes();
            let eov_b = INT16_END_OF_VECTOR.to_le_bytes();
            for span in spans {
                let Some((start, len)) = *span else {
                    out.extend_from_slice(&miss_b);
                    for _ in 1..width {
                        out.extend_from_slice(&eov_b);
                    }
                    continue;
                };
                for j in 0..len {
                    let v = match get(start + j) {
                        Element::Int(v) => v as i16,
                        Element::Missing | Element::Float(_) => INT16_MISSING,
                    };
                    out.extend_from_slice(&v.to_le_bytes());
                }
                for _ in len..width {
                    out.extend_from_slice(&eov_b);
                }
            }
        },
        TYPE_INT32 => {
            out.reserve(total_elems * 4);
            let miss_b = match missing {
                Element::Int(v) => v,
                _ => INT32_MISSING,
            }
            .to_le_bytes();
            let eov_b = INT32_END_OF_VECTOR.to_le_bytes();
            for span in spans {
                let Some((start, len)) = *span else {
                    out.extend_from_slice(&miss_b);
                    for _ in 1..width {
                        out.extend_from_slice(&eov_b);
                    }
                    continue;
                };
                for j in 0..len {
                    let v = match get(start + j) {
                        Element::Int(v) => v,
                        Element::Missing | Element::Float(_) => INT32_MISSING,
                    };
                    out.extend_from_slice(&v.to_le_bytes());
                }
                for _ in len..width {
                    out.extend_from_slice(&eov_b);
                }
            }
        },
        _ => {
            out.reserve(total_elems * 4);
            let miss_b = FLOAT_MISSING.to_le_bytes();
            let eov_b = FLOAT_END_OF_VECTOR.to_le_bytes();
            for span in spans {
                let Some((start, len)) = *span else {
                    out.extend_from_slice(&miss_b);
                    for _ in 1..width {
                        out.extend_from_slice(&eov_b);
                    }
                    continue;
                };
                for j in 0..len {
                    let bits = match get(start + j) {
                        Element::Float(x) => x.to_bits(),
                        Element::Int(_) | Element::Missing => FLOAT_MISSING,
                    };
                    out.extend_from_slice(&bits.to_le_bytes());
                }
                for _ in len..width {
                    out.extend_from_slice(&eov_b);
                }
            }
        },
    }
    Ok(())
}

fn encode_genotypes(
    rest: &str,
    row: &[Option<(usize, usize)>],
    out: &mut Vec<u8>,
    gts: &mut Vec<i32>,
    spans: &mut Vec<Option<(usize, usize)>>,
) -> io::Result<()> {
    gts.clear();
    spans.clear();
    for range in row {
        spans.push(match *range {
            Some((s, e)) => {
                let start = gts.len();
                parse_genotype(&rest[s..e], gts)?;
                Some((start, gts.len() - start))
            },
            None => None,
        });
    }
    let max = gts.iter().copied().max().unwrap_or(0);
    put_sample_vectors(
        out,
        int_type(0, max),
        spans,
        Element::Int(GT_MISSING),
        |j| Element::Int(gts[j]),
    )
}

fn encode_sample_ints(
    rest: &str,
    row: &[Option<(usize, usize)>],
    out: &mut Vec<u8>,
    ints: &mut Vec<Option<i32>>,
    spans: &mut Vec<Option<(usize, usize)>>,
) -> io::Result<()> {
    ints.clear();
    spans.clear();
    for range in row {
        spans.push(match *range {
            Some((s, e)) => {
                let start = ints.len();
                parse_ints(&rest[s..e], ints)?;
                Some((start, ints.len() - start))
            },
            None => None,
        });
    }
    let (min, max) = ints
        .iter()
        .flatten()
        .fold((0, 0), |(lo, hi), &v| (lo.min(v), hi.max(v)));
    put_sample_vectors(out, int_type(min, max), spans, Element::Missing, |j| {
        ints[j].map_or(Element::Missing, Element::Int)
    })
}

fn encode_sample_floats(
    rest: &str,
    row: &[Option<(usize, usize)>],
    out: &mut Vec<u8>,
    floats: &mut Vec<Option<f32>>,
    spans: &mut Vec<Option<(usize, usize)>>,
) -> io::Result<()> {
    floats.clear();
    spans.clear();
    for range in row {
        spans.push(match *range {
            Some((s, e)) => {
                let start = floats.len();
                parse_floats(&rest[s..e], floats)?;
                Some((start, floats.len() - start))
            },
            None => None,
        });
    }
    put_sample_vectors(out, TYPE_FLOAT, spans, Element::Missing, |j| {
        floats[j].map_or(Element::Missing, Element::Float)
    })
}

/// Writes a string FORMAT field: each sample's text, NUL-padded to the longest, and `.` for a
/// sample that omits the field.
fn encode_sample_strings(
    rest: &str,
    row: &[Option<(usize, usize)>],
    out: &mut Vec<u8>,
) -> io::Result<()> {
    let width = row
        .iter()
        .map(|r| r.map_or(1, |(s, e)| e - s))
        .max()
        .unwrap_or(0)
        .max(1);
    put_descriptor(out, TYPE_CHAR, width)?;
    out.reserve(row.len() * width);
    let rest_bytes = rest.as_bytes();
    for range in row {
        let s = match *range {
            Some((s, e)) => &rest_bytes[s..e],
            None => b".",
        };
        out.extend_from_slice(s);
        out.resize(out.len() + width - s.len(), 0);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Splitting the sample columns needs scratch memory per sample, not per FORMAT key and
    /// sample: a record whose samples omit all of many FORMAT keys stays cheap to encode.
    #[test]
    fn sample_scratch_grows_with_samples_not_keys() {
        let (n_keys, n_samples) = (100, 1_000);
        let mut text = String::from("##fileformat=VCFv4.3\n##contig=<ID=c>\n");
        for k in 0..n_keys {
            text += &format!("##FORMAT=<ID=F{k},Number=1,Type=Integer,Description=\"x\">\n");
        }
        text += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
        for s in 0..n_samples {
            text += &format!("\ts{s}");
        }
        text.push('\n');
        let header = Header::parse(text.as_bytes()).unwrap();
        let keys: Vec<String> = (0..n_keys).map(|k| format!("F{k}")).collect();
        let mut line = format!("c\t1\t.\tA\tC\t.\t.\t.\t{}", keys.join(":"));
        line += &"\t.".repeat(n_samples - 1);
        line += "\t1:2";
        let record = Record::parse(&line).unwrap();

        let dicts = Dictionaries::new(&header).unwrap();
        let mut scratch = Scratch::default();
        let mut out = Vec::new();
        encode_indiv(&dicts, &record, &mut out, &mut scratch).unwrap();
        assert!(scratch.sample_rest.capacity() < 2 * n_samples);
        assert!(scratch.field_row.capacity() < 2 * n_samples);
        // Each key: typed key, int8 descriptor, one byte per sample.
        assert_eq!(out.len(), n_keys * (2 + 1 + n_samples));
        // The last sample holds F0=1, F1=2; every other value is missing.
        assert_eq!(out[2 + n_samples], 1);
        assert_eq!(out[2 + 1 + n_samples + 2 + n_samples], 2);
    }
}
