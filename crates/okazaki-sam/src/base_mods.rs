//! Base modification (`MM`/`ML` and legacy `Mm`/`Ml`) decoding per the SAMtags specification.
//!
//! The `MM` auxiliary tag encodes modified base positions as delta skip counts in the original
//! un-reverse-complemented 5'->3' read orientation, and the optional `ML` tag stores one
//! `u8` likelihood per emitted modification (`0..=255`, representing probabilities in
//! `[p/256, (p+1)/256)`).
//!
//! # Example
//!
//! ```
//! use okazaki_sam::base_mods::{
//!     BaseModification, ModCode, ModMode, ModStrand, decode_base_modifications,
//! };
//!
//! // Sequence "ACGTCC": the 1st and 3rd 'C' (indices 1 and 5) carry 5mC ('m').
//! let mods = decode_base_modifications(b"C+m?,0,1;", Some(&[200, 50]), b"ACGTCC", false)?;
//! assert_eq!(
//!     mods,
//!     vec![
//!         BaseModification {
//!             query_pos: 1,
//!             canonical_base: b'C',
//!             strand: ModStrand::Top,
//!             code: ModCode::Code(b'm'),
//!             mode: ModMode::Explicit,
//!             likelihood: Some(200),
//!         },
//!         BaseModification {
//!             query_pos: 5,
//!             canonical_base: b'C',
//!             strand: ModStrand::Top,
//!             code: ModCode::Code(b'm'),
//!             mode: ModMode::Explicit,
//!             likelihood: Some(50),
//!         },
//!     ]
//! );
//! # Ok::<(), std::io::Error>(())
//! ```

use std::io;

use crate::aux::{AuxArrayBuf, AuxValueBuf, Tag};
use crate::record::Record;

/// Legacy base modification tag (`Mm`).
const LEGACY_MM: Tag = Tag::new(b'M', b'm');
/// Legacy base modification probability tag (`Ml`).
const LEGACY_ML: Tag = Tag::new(b'M', b'l');

/// Upper bound (exclusive) on the number of modification codes across all `MM` series of one
/// record, as htslib's `MAX_BASE_MOD`.
const MAX_BASE_MOD: usize = 256;

/// Strand on which a base modification was observed (`+` or `-` in `MM`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ModStrand {
    /// Top / sequenced strand (`+`).
    Top,
    /// Bottom / opposite strand (`-`).
    Bottom,
}

/// Modification identifier from an `MM` series header.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ModCode {
    /// Single-letter SAMtags modification code (for example `b'm'` for 5mC, `b'h'` for 5hmC,
    /// `b'a'` for 6mA).
    Code(u8),
    /// Numeric ChEBI accession (for example `76792`).
    Chebi(u32),
}

/// Interpretation of unlisted canonical bases in an `MM` series (`.` or omitted vs `?`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ModMode {
    /// Unlisted canonical bases are assumed to have low modification probability (`.` or omitted).
    Implicit,
    /// Unlisted canonical bases have unknown modification status (`?`).
    Explicit,
}

/// A single decoded base modification call on a read.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct BaseModification {
    /// 0-based base index in the stored forward-strand record sequence (`SEQ`).
    pub query_pos: usize,
    /// Canonical unmodified base letter from the `MM` header (`A`, `C`, `G`, `T`, `U`, or `N`).
    pub canonical_base: u8,
    /// Strand of the modification (`+` or `-`).
    pub strand: ModStrand,
    /// Modification code or ChEBI identifier.
    pub code: ModCode,
    /// Implicit (`.`) or explicit (`?`) reporting mode for the series.
    pub mode: ModMode,
    /// Raw 8-bit likelihood from `ML` (`None` when `ML` is not provided).
    pub likelihood: Option<u8>,
}

fn invalid_data(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

#[inline]
fn complement_upper(base: u8) -> u8 {
    match base {
        b'A' | b'a' => b'T',
        b'T' | b't' | b'U' | b'u' => b'A',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        other => other.to_ascii_uppercase(),
    }
}

#[inline]
fn base_matches(canonical: u8, read_base_upper: u8) -> bool {
    match canonical {
        b'N' => true,
        b'U' => read_base_upper == b'T' || read_base_upper == b'U',
        other => read_base_upper == other,
    }
}

fn parse_usize_ascii(raw: &[u8]) -> io::Result<usize> {
    if raw.is_empty() {
        return Err(invalid_data("empty delta in MM tag"));
    }
    let mut acc: usize = 0;
    for &b in raw {
        let d = b.wrapping_sub(b'0');
        if d > 9 {
            return Err(invalid_data(format!("invalid digit 0x{b:02x} in MM delta")));
        }
        acc = acc
            .checked_mul(10)
            .and_then(|v| v.checked_add(usize::from(d)))
            .ok_or_else(|| invalid_data("MM delta overflows usize"))?;
    }
    Ok(acc)
}

fn parse_u32_ascii(raw: &[u8]) -> io::Result<u32> {
    if raw.is_empty() {
        return Err(invalid_data("empty ChEBI code in MM tag"));
    }
    let mut acc: u32 = 0;
    for &b in raw {
        let d = b.wrapping_sub(b'0');
        if d > 9 {
            return Err(invalid_data("invalid digit in MM ChEBI code"));
        }
        acc = acc
            .checked_mul(10)
            .and_then(|v| v.checked_add(u32::from(d)))
            .ok_or_else(|| invalid_data("MM ChEBI code overflows u32"))?;
    }
    Ok(acc)
}

/// Parses an `MM` series header `<base><strand><mods>[.|?]` into its components.
fn parse_series_header(
    header: &[u8],
    codes: &mut Vec<ModCode>,
) -> io::Result<(u8, ModStrand, ModMode)> {
    codes.clear();
    if header.len() < 3 {
        return Err(invalid_data("MM series header is shorter than 3 bytes"));
    }
    let canonical_base = header[0];
    if !matches!(canonical_base, b'A' | b'C' | b'G' | b'T' | b'U' | b'N') {
        return Err(invalid_data(format!(
            "invalid canonical base '{}' in MM series header",
            canonical_base as char
        )));
    }
    let strand = match header[1] {
        b'+' => ModStrand::Top,
        b'-' => ModStrand::Bottom,
        other => {
            return Err(invalid_data(format!(
                "invalid strand '{}' in MM series header",
                other as char
            )));
        },
    };
    let rest = &header[2..];
    let (mod_bytes, mode) = match rest.last() {
        Some(&b'?') => (&rest[..rest.len() - 1], ModMode::Explicit),
        Some(&b'.') => (&rest[..rest.len() - 1], ModMode::Implicit),
        _ => (rest, ModMode::Implicit),
    };
    if mod_bytes.is_empty() {
        return Err(invalid_data(
            "missing modification code in MM series header",
        ));
    }
    if mod_bytes.iter().all(u8::is_ascii_digit) {
        codes.push(ModCode::Chebi(parse_u32_ascii(mod_bytes)?));
    } else if mod_bytes.iter().all(u8::is_ascii_alphabetic) {
        codes.extend(mod_bytes.iter().map(|&b| ModCode::Code(b)));
    } else {
        return Err(invalid_data(
            "MM modification code must be ASCII letters or a numeric ChEBI code",
        ));
    }
    Ok((canonical_base, strand, mode))
}

/// Decodes `MM`/`ML` base modification tags against a stored record sequence `seq`.
///
/// Delta skip counts in `mm` are evaluated in the original un-reverse-complemented 5'->3' read
/// orientation. When `is_reverse` is `true`, `seq` is scanned right-to-left while complementing
/// bases (`A<->T`, `C<->G`), and each returned [`BaseModification::query_pos`] is reported as the
/// 0-based index in the stored forward-strand `seq`.
///
/// Multiple modification series, each terminated by `;`, and multi-code series sharing a delta
/// list (such as `C+mh?,0,1;`) are supported. For multi-code series, each listed base emits one
/// [`BaseModification`] per code in header order, consuming consecutive entries from `ml`.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] if any series header or delta is malformed, if a series
/// is not terminated by `;`, if the series list more than 255 modification codes in total (the
/// htslib limit, which also bounds the output to 255 entries per base of `seq`), if a skip count
/// runs past the end of `seq`, or if `ml` is `Some` and its length does not equal the total
/// number of emitted modifications.
pub fn decode_base_modifications(
    mm: &[u8],
    ml: Option<&[u8]>,
    seq: &[u8],
    is_reverse: bool,
) -> io::Result<Vec<BaseModification>> {
    if mm.is_empty() {
        if let Some(probs) = ml
            && !probs.is_empty()
        {
            return Err(invalid_data(format!(
                "ML length {} does not match 0 MM modifications",
                probs.len()
            )));
        }
        return Ok(Vec::new());
    }
    if mm == b";" {
        return Err(invalid_data("empty series in MM tag"));
    }

    let body = mm
        .strip_suffix(b";")
        .ok_or_else(|| invalid_data("MM tag does not end with ';'"))?;
    let mut out = Vec::with_capacity(ml.map_or(0, <[u8]>::len));
    let mut codes = Vec::with_capacity(4);
    let mut total_codes = 0usize;
    let mut ml_idx = 0usize;

    for series in body.split(|&b| b == b';') {
        if series.is_empty() {
            return Err(invalid_data("empty series in MM tag"));
        }
        let (header, deltas_raw) = match memchr::memchr(b',', series) {
            Some(comma) => (&series[..comma], Some(&series[comma + 1..])),
            None => (series, None),
        };
        let (canonical_base, strand, mode) = parse_series_header(header, &mut codes)?;
        total_codes += codes.len();
        if total_codes >= MAX_BASE_MOD {
            return Err(invalid_data(format!(
                "MM tag lists more than {} modification codes",
                MAX_BASE_MOD - 1
            )));
        }

        let Some(deltas_raw) = deltas_raw else {
            continue;
        };
        if deltas_raw.is_empty() {
            return Err(invalid_data("trailing comma in MM series"));
        }

        let mut fwd_cursor = 0usize;
        let mut rev_remaining = seq.len();

        for delta_tok in deltas_raw.split(|&b| b == b',') {
            let mut skips = parse_usize_ascii(delta_tok)?;
            let query_pos = if !is_reverse {
                let mut found = None;
                while fwd_cursor < seq.len() {
                    let pos = fwd_cursor;
                    fwd_cursor += 1;
                    if base_matches(canonical_base, seq[pos].to_ascii_uppercase()) {
                        if skips == 0 {
                            found = Some(pos);
                            break;
                        }
                        skips -= 1;
                    }
                }
                found
            } else {
                let mut found = None;
                while rev_remaining > 0 {
                    rev_remaining -= 1;
                    let pos = rev_remaining;
                    if base_matches(canonical_base, complement_upper(seq[pos])) {
                        if skips == 0 {
                            found = Some(pos);
                            break;
                        }
                        skips -= 1;
                    }
                }
                found
            };

            let Some(query_pos) = query_pos else {
                return Err(invalid_data(
                    "MM skip count exceeds canonical bases in sequence",
                ));
            };

            for &code in &codes {
                let likelihood = match ml {
                    Some(probs) => {
                        let &p = probs.get(ml_idx).ok_or_else(|| {
                            invalid_data("ML array has fewer entries than MM modifications")
                        })?;
                        ml_idx += 1;
                        Some(p)
                    },
                    None => None,
                };
                out.push(BaseModification {
                    query_pos,
                    canonical_base,
                    strand,
                    code,
                    mode,
                    likelihood,
                });
            }
        }
    }

    if let Some(probs) = ml
        && ml_idx != probs.len()
    {
        return Err(invalid_data(format!(
            "ML length {} does not match {} MM modifications",
            probs.len(),
            ml_idx
        )));
    }

    Ok(out)
}

/// Decodes base modifications from an owned SAM [`Record`].
///
/// Selects `MM` (or legacy `Mm` when `MM` is absent) and, independently, `ML` (or legacy `Ml`
/// when `ML` is absent), as htslib does, so `MM` may pair with `Ml`. Decodes the selected tags
/// against [`Record::sequence`] and
/// [`Flags::is_reverse_complemented`](crate::Flags::is_reverse_complemented). Returns an empty
/// `Vec` if neither `MM` nor `Mm` is present.
///
/// When an `MN` tag is present and `SEQ` is not empty, `MN` must be an integer equal to the
/// `SEQ` length; otherwise the `MM` deltas were computed against a different (for example
/// unclipped) sequence and the record is rejected.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] if `MM`/`Mm` is not a `Z` string, if `MN` does not
/// match the `SEQ` length, if `ML`/`Ml` is not a `B:C` (`UInt8`) array, or under any error
/// condition of [`decode_base_modifications`].
pub fn parse_record_base_modifications(record: &Record) -> io::Result<Vec<BaseModification>> {
    let Some(mm_val) = record
        .aux_get(Tag::BASE_MODIFICATIONS)
        .or_else(|| record.aux_get(LEGACY_MM))
    else {
        return Ok(Vec::new());
    };
    let mm = match mm_val {
        AuxValueBuf::String(s) => s.as_slice(),
        _ => return Err(invalid_data("MM/Mm auxiliary tag must be a Z string")),
    };

    let seq_len = record.sequence.len();
    if let Some(mn) = record.aux_get(Tag::BASE_MODIFICATION_SEQUENCE_LENGTH)
        && seq_len != 0
        && mn.as_int() != i64::try_from(seq_len).ok()
    {
        return Err(invalid_data(
            "MM/MN data length is incompatible with SEQ length",
        ));
    }

    let ml = match record
        .aux_get(Tag::BASE_MODIFICATION_PROBABILITIES)
        .or_else(|| record.aux_get(LEGACY_ML))
    {
        None => None,
        Some(AuxValueBuf::Array(AuxArrayBuf::UInt8(arr))) => Some(arr.as_slice()),
        Some(_) => return Err(invalid_data("ML/Ml auxiliary tag must be a B:C array")),
    };

    decode_base_modifications(
        mm,
        ml,
        &record.sequence,
        record.flags.is_reverse_complemented(),
    )
}
