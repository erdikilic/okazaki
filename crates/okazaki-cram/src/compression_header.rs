//! Compression header: preservation map, data series encodings and tag encodings.

use std::collections::HashMap;
use std::io;

use okazaki_sam::Tag;

use crate::num::{
    MAX_PREALLOC_ITEMS, invalid_data, read_array, read_itf8, read_itf8_usize, read_u8, split_off,
    write_itf8,
};

/// Maps a reference base and a 2-bit substitution code to the read base.
///
/// Rows are the reference bases `A`, `C`, `G`, `T` and `N`; each row lists the read base for
/// codes 0 to 3.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct SubstitutionMatrix(pub [[u8; 4]; 5]);

const BASES: [u8; 5] = *b"ACGTN";

impl Default for SubstitutionMatrix {
    fn default() -> Self {
        Self([
            *b"CGTN", // A
            *b"AGTN", // C
            *b"ACTN", // G
            *b"ACGN", // T
            *b"ACGT", // N
        ])
    }
}

impl SubstitutionMatrix {
    /// Parses the 5-byte matrix of the preservation map. For each reference base, the byte
    /// assigns a 2-bit code to each of the other four bases, in `ACGTN` order, most significant
    /// bits first.
    fn parse(bytes: [u8; 5]) -> Self {
        let mut rows = [[b'N'; 4]; 5];
        for (r, (&byte, row)) in bytes.iter().zip(&mut rows).enumerate() {
            let alternatives = BASES.iter().enumerate().filter(|&(i, _)| i != r);
            for (k, (_, &base)) in alternatives.enumerate() {
                let code = (byte >> (6 - 2 * k)) & 3;
                row[usize::from(code)] = base;
            }
        }
        Self(rows)
    }

    /// Returns the code that turns `reference_base` into `read_base`, or `None` if the matrix
    /// has no such substitution (for example when both are equal, or the read base is not one of
    /// `A`, `C`, `G`, `T` and `N`). Reference bases other than `A`, `C`, `G` and `T` use the `N`
    /// row; bases are compared in upper case.
    pub(crate) fn code(&self, reference_base: u8, read_base: u8) -> Option<u8> {
        let row = match reference_base.to_ascii_uppercase() {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => 4,
        };
        let read_base = read_base.to_ascii_uppercase();
        if BASES[row] == read_base {
            return None;
        }
        self.0[row]
            .iter()
            .position(|&b| b == read_base)
            .map(|i| i as u8)
    }

    /// Returns the 5-byte form stored in the preservation map; see [`SubstitutionMatrix::parse`].
    pub(crate) fn to_bytes(self) -> [u8; 5] {
        let mut bytes = [0u8; 5];
        for (r, (byte, row)) in bytes.iter_mut().zip(&self.0).enumerate() {
            let alternatives = BASES.iter().enumerate().filter(|&(i, _)| i != r);
            for (k, (_, base)) in alternatives.enumerate() {
                let code = row.iter().position(|b| b == base).unwrap_or(0) as u8;
                *byte |= code << (6 - 2 * k);
            }
        }
        bytes
    }

    /// Returns the read base for a substitution of `reference_base` with `code`. Reference bases
    /// other than `A`, `C`, `G` and `T` (in either case) use the `N` row.
    pub(crate) fn read_base(&self, reference_base: u8, code: u8) -> u8 {
        let row = match reference_base.to_ascii_uppercase() {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => 4,
        };
        self.0[row][usize::from(code & 3)]
    }
}

/// An auxiliary field key of a tag set: the tag and its BAM value type.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) struct TagKey {
    /// Two-character tag.
    pub(crate) tag: Tag,
    /// BAM type character (`A`, `c`, `C`, `s`, `S`, `i`, `I`, `f`, `Z`, `H` or `B`).
    pub(crate) ty: u8,
}

impl TagKey {
    /// Returns the id under which the tag's encoding is stored: the tag characters and type
    /// packed into 24 bits.
    pub(crate) fn id(self) -> i32 {
        let [a, b]: [u8; 2] = self.tag.into();
        (i32::from(a) << 16) | (i32::from(b) << 8) | i32::from(self.ty)
    }
}

/// Settings that apply to all records of a container.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct PreservationMap {
    /// `RN`: read names are stored. Otherwise names are generated on decoding.
    pub(crate) read_names: bool,
    /// `AP`: alignment starts are stored as deltas from the previous record.
    pub(crate) alignment_start_deltas: bool,
    /// `RR`: an external reference sequence is needed to reconstruct the bases.
    pub(crate) reference_required: bool,
    /// `SM`: substitution matrix.
    pub(crate) substitution_matrix: SubstitutionMatrix,
    /// `TD`: tag sets; each record names one by index.
    pub(crate) tag_sets: Vec<Vec<TagKey>>,
}

impl PreservationMap {
    fn parse(src: &mut &[u8]) -> io::Result<Self> {
        let size = read_itf8_usize(src)?;
        let mut src = split_off(src, size)?;
        let count = read_itf8_usize(&mut src)?;
        let mut map = Self {
            read_names: true,
            alignment_start_deltas: true,
            reference_required: true,
            substitution_matrix: SubstitutionMatrix::default(),
            tag_sets: Vec::new(),
        };
        let mut have_tag_sets = false;
        for _ in 0..count {
            let key: [u8; 2] = read_array(&mut src)?;
            match &key {
                b"RN" => map.read_names = read_bool(&mut src)?,
                b"AP" => map.alignment_start_deltas = read_bool(&mut src)?,
                b"RR" => map.reference_required = read_bool(&mut src)?,
                b"SM" => map.substitution_matrix = SubstitutionMatrix::parse(read_array(&mut src)?),
                b"TD" => {
                    map.tag_sets = parse_tag_sets(&mut src)?;
                    have_tag_sets = true;
                },
                _ => {
                    return Err(invalid_data(format!(
                        "unknown preservation map key {}",
                        String::from_utf8_lossy(&key)
                    )));
                },
            }
        }
        if !have_tag_sets {
            return Err(invalid_data(
                "preservation map lacks the tag dictionary (TD)",
            ));
        }
        Ok(map)
    }
}

fn read_bool(src: &mut &[u8]) -> io::Result<bool> {
    match read_u8(src)? {
        0 => Ok(false),
        1 => Ok(true),
        n => Err(invalid_data(format!(
            "invalid boolean value {n} in preservation map"
        ))),
    }
}

fn parse_tag_sets(src: &mut &[u8]) -> io::Result<Vec<Vec<TagKey>>> {
    let len = read_itf8_usize(src)?;
    let data = split_off(src, len)?;
    let mut sets = Vec::new();
    let mut rest = data;
    while let Some(end) = rest.iter().position(|&b| b == 0) {
        let line = &rest[..end];
        rest = &rest[end + 1..];
        let (chunks, []) = line.as_chunks::<3>() else {
            return Err(invalid_data(
                "tag dictionary entry is not a list of 3-byte keys",
            ));
        };
        let keys = chunks
            .iter()
            .map(|c| TagKey {
                tag: Tag::from([c[0], c[1]]),
                ty: c[2],
            })
            .collect();
        sets.push(keys);
    }
    Ok(sets)
}

/// Encoding of a data series or tag value.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub(crate) enum Encoding {
    /// No data (`NULL`).
    Null,
    /// Values stored in an external block (`EXTERNAL`): integers as ITF8, bytes as raw bytes.
    External {
        /// Content id of the external block.
        block: i32,
    },
    /// Canonical Huffman code over the core block (`HUFFMAN`).
    Huffman {
        /// Symbols.
        alphabet: Vec<i32>,
        /// Code length of each symbol, in bits.
        lengths: Vec<u32>,
    },
    /// A length followed by that many bytes (`BYTE_ARRAY_LEN`).
    ByteArrayLen {
        /// Encoding of the length.
        len: Box<Encoding>,
        /// Encoding of each byte.
        value: Box<Encoding>,
    },
    /// Bytes up to a stop byte in an external block (`BYTE_ARRAY_STOP`).
    ByteArrayStop {
        /// Terminating byte.
        stop: u8,
        /// Content id of the external block.
        block: i32,
    },
    /// Fixed-width binary over the core block (`BETA`).
    Beta {
        /// Value subtracted from the decoded number.
        offset: i32,
        /// Number of bits.
        bits: u32,
    },
    /// Sub-exponential code over the core block (`SUBEXP`).
    Subexp {
        /// Value subtracted from the decoded number.
        offset: i32,
        /// Number of low bits stored directly.
        k: i32,
    },
    /// Elias gamma code over the core block (`GAMMA`).
    Gamma {
        /// Value subtracted from the decoded number.
        offset: i32,
    },
    /// Golomb code (`GOLOMB`, deprecated); decoding it is not supported.
    Golomb {
        /// Value subtracted from the decoded number.
        offset: i32,
        /// Divisor.
        m: i32,
    },
    /// Golomb-Rice code (`GOLOMB_RICE`, deprecated); decoding it is not supported.
    GolombRice {
        /// Value subtracted from the decoded number.
        offset: i32,
        /// Base-2 logarithm of the divisor.
        log2_m: i32,
    },
    /// An encoding id this crate does not know; decoding it fails.
    Other(i32),
}

/// Maximum nesting depth of [`Encoding::ByteArrayLen`] descriptors.
const MAX_ENCODING_DEPTH: usize = 8;

impl Encoding {
    /// Parses an encoding: an ITF8 id followed by an ITF8 length and that many parameter bytes.
    fn parse(src: &mut &[u8]) -> io::Result<Self> {
        Self::parse_depth(src, 0)
    }

    fn parse_depth(src: &mut &[u8], depth: usize) -> io::Result<Self> {
        if depth > MAX_ENCODING_DEPTH {
            return Err(invalid_data("nested encoding exceeds maximum depth"));
        }
        let id = read_itf8(src)?;
        let len = read_itf8_usize(src)?;
        let mut p = split_off(src, len)?;
        let enc = match id {
            0 => Self::Null,
            1 => Self::External {
                block: read_itf8(&mut p)?,
            },
            2 => Self::Golomb {
                offset: read_itf8(&mut p)?,
                m: read_itf8(&mut p)?,
            },
            3 => {
                let n = read_itf8_usize(&mut p)?;
                let alphabet = (0..n)
                    .map(|_| read_itf8(&mut p))
                    .collect::<io::Result<Vec<_>>>()?;
                let m = read_itf8_usize(&mut p)?;
                let lengths = (0..m)
                    .map(|_| {
                        let l = read_itf8(&mut p)?;
                        u32::try_from(l)
                            .ok()
                            .filter(|&l| l <= 31)
                            .ok_or_else(|| invalid_data(format!("invalid Huffman code length {l}")))
                    })
                    .collect::<io::Result<Vec<_>>>()?;
                if alphabet.len() != lengths.len() {
                    return Err(invalid_data(
                        "Huffman alphabet and code lengths differ in size",
                    ));
                }
                Self::Huffman { alphabet, lengths }
            },
            4 => Self::ByteArrayLen {
                len: Box::new(Self::parse_depth(&mut p, depth + 1)?),
                value: Box::new(Self::parse_depth(&mut p, depth + 1)?),
            },
            5 => Self::ByteArrayStop {
                stop: read_u8(&mut p)?,
                block: read_itf8(&mut p)?,
            },
            6 => {
                let offset = read_itf8(&mut p)?;
                let bits = read_itf8(&mut p)?;
                let bits = u32::try_from(bits)
                    .ok()
                    .filter(|&b| b <= 32)
                    .ok_or_else(|| invalid_data(format!("invalid BETA width {bits}")))?;
                Self::Beta { offset, bits }
            },
            7 => Self::Subexp {
                offset: read_itf8(&mut p)?,
                k: read_itf8(&mut p)?,
            },
            8 => Self::GolombRice {
                offset: read_itf8(&mut p)?,
                log2_m: read_itf8(&mut p)?,
            },
            9 => Self::Gamma {
                offset: read_itf8(&mut p)?,
            },
            n => Self::Other(n),
        };
        Ok(enc)
    }
}

impl Encoding {
    /// Appends the encoding: its ITF8 id, the ITF8 length of its parameters and the parameters.
    pub(crate) fn write(&self, dst: &mut Vec<u8>) {
        let mut p = Vec::new();
        let id = match self {
            Self::Null => 0,
            Self::External { block } => {
                write_itf8(&mut p, *block);
                1
            },
            Self::Golomb { offset, m } => {
                write_itf8(&mut p, *offset);
                write_itf8(&mut p, *m);
                2
            },
            Self::Huffman { alphabet, lengths } => {
                write_itf8(&mut p, alphabet.len() as i32);
                for &a in alphabet {
                    write_itf8(&mut p, a);
                }
                write_itf8(&mut p, lengths.len() as i32);
                for &l in lengths {
                    write_itf8(&mut p, l as i32);
                }
                3
            },
            Self::ByteArrayLen { len, value } => {
                len.write(&mut p);
                value.write(&mut p);
                4
            },
            Self::ByteArrayStop { stop, block } => {
                p.push(*stop);
                write_itf8(&mut p, *block);
                5
            },
            Self::Beta { offset, bits } => {
                write_itf8(&mut p, *offset);
                write_itf8(&mut p, *bits as i32);
                6
            },
            Self::Subexp { offset, k } => {
                write_itf8(&mut p, *offset);
                write_itf8(&mut p, *k);
                7
            },
            Self::GolombRice { offset, log2_m } => {
                write_itf8(&mut p, *offset);
                write_itf8(&mut p, *log2_m);
                8
            },
            Self::Gamma { offset } => {
                write_itf8(&mut p, *offset);
                9
            },
            Self::Other(id) => *id,
        };
        write_itf8(dst, id);
        write_itf8(dst, p.len() as i32);
        dst.extend_from_slice(&p);
    }
}

/// Data series of the CRAM record layout.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(usize)]
pub(crate) enum DataSeries {
    BamFlags,
    CramFlags,
    ReferenceId,
    ReadLength,
    AlignmentStart,
    ReadGroup,
    ReadName,
    MateFlags,
    MateReferenceId,
    MateAlignmentStart,
    TemplateLength,
    MateDistance,
    TagSetId,
    FeatureCount,
    FeatureCode,
    FeaturePosition,
    DeletionLength,
    Bases,
    Scores,
    SubstitutionCode,
    Insertion,
    ReferenceSkip,
    Padding,
    HardClip,
    SoftClip,
    MappingQuality,
    Base,
    QualityScore,
}

const DATA_SERIES_COUNT: usize = DataSeries::QualityScore as usize + 1;

impl DataSeries {
    pub(crate) const ALL: [Self; DATA_SERIES_COUNT] = [
        Self::BamFlags,
        Self::CramFlags,
        Self::ReferenceId,
        Self::ReadLength,
        Self::AlignmentStart,
        Self::ReadGroup,
        Self::ReadName,
        Self::MateFlags,
        Self::MateReferenceId,
        Self::MateAlignmentStart,
        Self::TemplateLength,
        Self::MateDistance,
        Self::TagSetId,
        Self::FeatureCount,
        Self::FeatureCode,
        Self::FeaturePosition,
        Self::DeletionLength,
        Self::Bases,
        Self::Scores,
        Self::SubstitutionCode,
        Self::Insertion,
        Self::ReferenceSkip,
        Self::Padding,
        Self::HardClip,
        Self::SoftClip,
        Self::MappingQuality,
        Self::Base,
        Self::QualityScore,
    ];

    fn from_key(key: [u8; 2]) -> Option<Self> {
        Some(match &key {
            b"BF" => Self::BamFlags,
            b"CF" => Self::CramFlags,
            b"RI" => Self::ReferenceId,
            b"RL" => Self::ReadLength,
            b"AP" => Self::AlignmentStart,
            b"RG" => Self::ReadGroup,
            b"RN" => Self::ReadName,
            b"MF" => Self::MateFlags,
            b"NS" => Self::MateReferenceId,
            b"NP" => Self::MateAlignmentStart,
            b"TS" => Self::TemplateLength,
            b"NF" => Self::MateDistance,
            b"TL" => Self::TagSetId,
            b"FN" => Self::FeatureCount,
            b"FC" => Self::FeatureCode,
            b"FP" => Self::FeaturePosition,
            b"DL" => Self::DeletionLength,
            b"BB" => Self::Bases,
            b"QQ" => Self::Scores,
            b"BS" => Self::SubstitutionCode,
            b"IN" => Self::Insertion,
            b"RS" => Self::ReferenceSkip,
            b"PD" => Self::Padding,
            b"HC" => Self::HardClip,
            b"SC" => Self::SoftClip,
            b"MQ" => Self::MappingQuality,
            b"BA" => Self::Base,
            b"QS" => Self::QualityScore,
            _ => return None,
        })
    }

    pub(crate) fn key(self) -> &'static str {
        const KEYS: [&str; DATA_SERIES_COUNT] = [
            "BF", "CF", "RI", "RL", "AP", "RG", "RN", "MF", "NS", "NP", "TS", "NF", "TL", "FN",
            "FC", "FP", "DL", "BB", "QQ", "BS", "IN", "RS", "PD", "HC", "SC", "MQ", "BA", "QS",
        ];
        KEYS[self as usize]
    }
}

/// The compression header of a data container.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct CompressionHeader {
    /// Preservation map.
    pub(crate) preservation: PreservationMap,
    data_series: Vec<Option<Encoding>>,
    tag_encodings: HashMap<i32, Encoding>,
}

impl CompressionHeader {
    /// Parses a decompressed compression header block.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] for malformed content.
    pub(crate) fn parse(mut src: &[u8]) -> io::Result<Self> {
        let preservation = PreservationMap::parse(&mut src)?;

        let size = read_itf8_usize(&mut src)?;
        let mut ds = split_off(&mut src, size)?;
        let count = read_itf8_usize(&mut ds)?;
        let mut data_series = vec![None; DATA_SERIES_COUNT];
        for _ in 0..count {
            let key: [u8; 2] = read_array(&mut ds)?;
            let encoding = Encoding::parse(&mut ds)?;
            // Unknown keys, such as the obsolete TC and TN, are skipped.
            if let Some(series) = DataSeries::from_key(key) {
                data_series[series as usize] = Some(encoding);
            }
        }

        let size = read_itf8_usize(&mut src)?;
        let mut tags = split_off(&mut src, size)?;
        let count = read_itf8_usize(&mut tags)?;
        let mut tag_encodings = HashMap::with_capacity(count.min(MAX_PREALLOC_ITEMS));
        for _ in 0..count {
            let id = read_itf8(&mut tags)?;
            tag_encodings.insert(id, Encoding::parse(&mut tags)?);
        }

        Ok(Self {
            preservation,
            data_series,
            tag_encodings,
        })
    }

    /// Returns the encoding of the values of a tag.
    pub(crate) fn tag_encoding(&self, key: TagKey) -> Option<&Encoding> {
        self.tag_encodings.get(&key.id())
    }

    pub(crate) fn series(&self, series: DataSeries) -> Option<&Encoding> {
        self.data_series[series as usize].as_ref()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::num::write_itf8;

    fn itf8(n: i32) -> Vec<u8> {
        let mut out = Vec::new();
        write_itf8(&mut out, n);
        out
    }

    /// A tag encoding map that declares 2^28 - 1 entries in a few bytes is rejected without
    /// reserving memory for them.
    #[test]
    fn hostile_tag_encoding_count_does_not_allocate() {
        // A preservation map with one empty tag set, no data series, and the tag encoding map.
        let preservation = [itf8(1), b"TD".to_vec(), itf8(1), vec![0]].concat();
        let tags = itf8(0x0fff_ffff);
        let header = [
            itf8(preservation.len() as i32),
            preservation,
            itf8(1),
            itf8(0),
            itf8(tags.len() as i32),
            tags,
        ]
        .concat();
        let err = CompressionHeader::parse(&header).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof, "{err}");
    }

    #[test]
    fn substitution_matrix_round_trip() {
        // The htslib default matrix: for each reference base, codes 0-3 name the other bases
        // in ACGTN order.
        let bytes = [0x1b, 0x1b, 0x1b, 0x1b, 0x1b];
        let m = SubstitutionMatrix::parse(bytes);
        assert_eq!(m, SubstitutionMatrix::default());
        assert_eq!(m.read_base(b'a', 0), b'C');
        assert_eq!(m.read_base(b'N', 3), b'T');
        assert_eq!(m.read_base(b'R', 0), b'A');

        let m = SubstitutionMatrix::parse([0xe4, 0, 0, 0, 0]);
        assert_eq!(m.0[0], *b"NTGC");
    }

    #[test]
    fn substitution_codes_and_bytes() {
        let m = SubstitutionMatrix::default();
        assert_eq!(m.to_bytes(), [0x1b; 5]);
        assert_eq!(m.code(b'A', b'C'), Some(0));
        assert_eq!(m.code(b'a', b'n'), Some(3));
        assert_eq!(m.code(b'N', b'T'), Some(3));
        assert_eq!(m.code(b'R', b'A'), Some(0));
        assert_eq!(m.code(b'A', b'A'), None);
        assert_eq!(m.code(b'A', b'R'), None);
        let shuffled = SubstitutionMatrix::parse([0xe4, 0x1b, 0x4e, 0x93, 0x39]);
        assert_eq!(SubstitutionMatrix::parse(shuffled.to_bytes()), shuffled);
        for (r, &reference) in BASES.iter().enumerate() {
            for code in 0..4 {
                let read = shuffled.read_base(reference, code);
                assert_ne!(read, BASES[r]);
                assert_eq!(shuffled.code(reference, read), Some(code));
            }
        }
    }

    #[test]
    fn encodings_round_trip() {
        let encodings = [
            Encoding::Null,
            Encoding::External { block: 70_000 },
            Encoding::Huffman {
                alphabet: vec![4],
                lengths: vec![0],
            },
            Encoding::ByteArrayLen {
                len: Box::new(Encoding::External { block: 3 }),
                value: Box::new(Encoding::External { block: 4 }),
            },
            Encoding::ByteArrayStop {
                stop: b'\t',
                block: 0x4e_4d_63,
            },
            Encoding::Beta {
                offset: -1,
                bits: 7,
            },
            Encoding::Subexp { offset: 0, k: 2 },
            Encoding::Gamma { offset: 1 },
        ];
        for e in encodings {
            let mut buf = Vec::new();
            e.write(&mut buf);
            let mut src = buf.as_slice();
            assert_eq!(Encoding::parse(&mut src).unwrap(), e);
            assert!(src.is_empty());
        }
    }

    #[test]
    fn tag_key_id() {
        let key = TagKey {
            tag: Tag::from(*b"NM"),
            ty: b'c',
        };
        assert_eq!(
            key.id(),
            (i32::from(b'N') << 16) | (i32::from(b'M') << 8) | i32::from(b'c')
        );
    }

    #[test]
    fn deeply_nested_byte_array_len_is_rejected() {
        let mut enc = Encoding::External { block: 1 };
        for _ in 0..=MAX_ENCODING_DEPTH + 1 {
            enc = Encoding::ByteArrayLen {
                len: Box::new(Encoding::External { block: 2 }),
                value: Box::new(enc),
            };
        }
        let mut buf = Vec::new();
        enc.write(&mut buf);
        let mut src = buf.as_slice();
        let err = Encoding::parse(&mut src).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }
}
