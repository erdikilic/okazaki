//! Record encoding: the dictionaries derived from the header, the site (shared) data and the
//! per-sample (individual) data.

use std::collections::HashMap;
use std::io;

use super::typed::{
    Element, GT_MISSING, int_type, parse_floats, parse_genotype, parse_ints, put_descriptor,
    put_element, put_typed_int, put_typed_ints, put_typed_str,
};
use super::{invalid_data, invalid_input};
use crate::bcf::{FLOAT_MISSING, TYPE_CHAR, TYPE_FLOAT, TYPE_MISSING};
use crate::header::{Header, Type};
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
fn invert(dict: Vec<Option<String>>) -> HashMap<String, i32> {
    dict.into_iter()
        .enumerate()
        .filter_map(|(i, name)| Some((name?, i as i32)))
        .collect()
}

impl Dictionaries {
    pub(super) fn new(header: &Header) -> io::Result<Self> {
        let n_samples = header.samples().len();
        if n_samples >= 1 << 24 {
            return Err(invalid_input(format!(
                "BCF holds at most 2^24 - 1 samples, the header has {n_samples}"
            )));
        }
        let strings = invert(header.string_dictionary());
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
            contigs: invert(header.contig_dictionary()),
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
    /// Sample columns of the record being encoded, split at `:`.
    fields: Vec<Vec<(usize, usize)>>,
}

/// Returns the reference length of `record` stored as `rlen`.
fn reference_length(record: &Record, pos: u64) -> u64 {
    let end = record
        .info()
        .get("END")
        .flatten()
        .and_then(|e| e.parse::<u64>().ok())
        .filter(|&end| end >= pos);
    match end {
        Some(end) => end - pos + 1,
        None => record.reference_bases().len() as u64,
    }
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
    let pos0 = i32::try_from(pos)
        .map(|p| p - 1)
        .map_err(|_| invalid_data(format!("VCF POS {pos} exceeds the BCF limit of 2^31 - 1")))?;
    let rlen = i32::try_from(reference_length(record, pos))
        .map_err(|_| invalid_data(format!("VCF record at {chrom}:{pos} is too long for BCF")))?;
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

    let ids: Vec<&str> = record.ids().collect();
    put_typed_str(out, ids.join(";").as_bytes())?;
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
        encode_info_value(key, def.ty, text, out, scratch)?;
    }
    Ok(())
}

/// Encodes the typed value of one INFO field.
fn encode_info_value(
    key: &str,
    ty: Type,
    text: Option<&str>,
    out: &mut Vec<u8>,
    scratch: &mut Scratch,
) -> io::Result<()> {
    if ty == Type::Flag {
        if text.is_some() {
            return Err(invalid_data(format!("INFO flag {key} has a value")));
        }
        return put_descriptor(out, TYPE_MISSING, 0);
    }
    let text = text.ok_or_else(|| invalid_data(format!("INFO {key} has no value")))?;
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
    if keys.peek().is_none() {
        return Ok(());
    }
    if samples.len() != dicts.n_samples {
        return Err(invalid_input(format!(
            "VCF record has {} sample columns, the header has {}",
            samples.len(),
            dicts.n_samples
        )));
    }

    // Field boundaries of every sample, as byte ranges into the sample text.
    let texts: Vec<&str> = samples.iter().map(|s| s.as_str()).collect();
    scratch.fields.resize_with(texts.len(), Vec::new);
    for (fields, text) in scratch.fields.iter_mut().zip(&texts) {
        fields.clear();
        let mut start = 0;
        for part in text.split(':') {
            fields.push((start, part.len()));
            start += part.len() + 1;
        }
    }

    for (i, key) in keys.enumerate() {
        let def = dicts.formats.get(key).ok_or_else(|| {
            invalid_input(format!("FORMAT {key} is not defined in the VCF header"))
        })?;
        put_typed_int(out, def.idx);
        let field = |s: usize| {
            scratch.fields[s]
                .get(i)
                .map(|&(start, len)| &texts[s][start..start + len])
        };
        let values: Vec<Option<&str>> = (0..texts.len()).map(field).collect();
        if key == "GT" {
            encode_genotypes(&values, out, scratch)?;
        } else {
            match def.ty {
                Type::Integer => encode_sample_ints(&values, out, scratch)?,
                Type::Float => encode_sample_floats(&values, out, scratch)?,
                Type::String | Type::Character | Type::Flag => encode_sample_strings(&values, out)?,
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
    for span in spans {
        let Some((start, len)) = *span else {
            put_element(out, ty, missing);
            for _ in 1..width {
                put_element(out, ty, Element::EndOfVector);
            }
            continue;
        };
        for j in 0..width {
            put_element(
                out,
                ty,
                if j < len {
                    get(start + j)
                } else {
                    Element::EndOfVector
                },
            );
        }
    }
    Ok(())
}

fn encode_genotypes(
    values: &[Option<&str>],
    out: &mut Vec<u8>,
    scratch: &mut Scratch,
) -> io::Result<()> {
    scratch.gts.clear();
    scratch.spans.clear();
    for v in values {
        scratch.spans.push(match v {
            Some(text) => {
                let start = scratch.gts.len();
                parse_genotype(text, &mut scratch.gts)?;
                Some((start, scratch.gts.len() - start))
            },
            None => None,
        });
    }
    let max = scratch.gts.iter().copied().max().unwrap_or(0);
    let gts = &scratch.gts;
    put_sample_vectors(
        out,
        int_type(0, max),
        &scratch.spans,
        Element::Int(GT_MISSING),
        |j| Element::Int(gts[j]),
    )
}

fn encode_sample_ints(
    values: &[Option<&str>],
    out: &mut Vec<u8>,
    scratch: &mut Scratch,
) -> io::Result<()> {
    scratch.ints.clear();
    scratch.spans.clear();
    for v in values {
        scratch.spans.push(match v {
            Some(text) => {
                let start = scratch.ints.len();
                parse_ints(text, &mut scratch.ints)?;
                Some((start, scratch.ints.len() - start))
            },
            None => None,
        });
    }
    let (min, max) = scratch
        .ints
        .iter()
        .flatten()
        .fold((0, 0), |(lo, hi), &v| (lo.min(v), hi.max(v)));
    let ints = &scratch.ints;
    put_sample_vectors(
        out,
        int_type(min, max),
        &scratch.spans,
        Element::Missing,
        |j| ints[j].map_or(Element::Missing, Element::Int),
    )
}

fn encode_sample_floats(
    values: &[Option<&str>],
    out: &mut Vec<u8>,
    scratch: &mut Scratch,
) -> io::Result<()> {
    scratch.floats.clear();
    scratch.spans.clear();
    for v in values {
        scratch.spans.push(match v {
            Some(text) => {
                let start = scratch.floats.len();
                parse_floats(text, &mut scratch.floats)?;
                Some((start, scratch.floats.len() - start))
            },
            None => None,
        });
    }
    let floats = &scratch.floats;
    put_sample_vectors(out, TYPE_FLOAT, &scratch.spans, Element::Missing, |j| {
        floats[j].map_or(Element::Missing, Element::Float)
    })
}

/// Writes a string FORMAT field: each sample's text, NUL-padded to the longest, and `.` for a
/// sample that omits the field.
fn encode_sample_strings(values: &[Option<&str>], out: &mut Vec<u8>) -> io::Result<()> {
    let width = values
        .iter()
        .map(|v| v.map_or(1, str::len))
        .max()
        .unwrap_or(0)
        .max(1);
    put_descriptor(out, TYPE_CHAR, width)?;
    for v in values {
        let s = v.unwrap_or(".").as_bytes();
        out.extend_from_slice(s);
        out.resize(out.len() + width - s.len(), 0);
    }
    Ok(())
}
