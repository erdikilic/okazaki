//! Aux field tags ([`Tag`]) and `B` array element subtypes ([`ArraySubtype`]).

use std::fmt;
use std::str::FromStr;

/// A 2-byte SAM/BAM auxiliary tag (e.g. `MM`, `ML`, `RG`, `mv`, `qs`).
///
/// With the `serde` feature a tag serializes as its 2-character string (`"NM"`), and both
/// serializing and deserializing accept any two printable ASCII characters (`!` to `~`) other
/// than `:`, covering all SAMv1 `[A-Za-z][A-Za-z0-9]` tags and non-standard BAM tags such as
/// `X-`. `:` is excluded because the SAMv1 tag grammar excludes it; in SAM text it separates
/// the tag from the type.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Tag([u8; 2]);

impl Tag {
    /// `AS`: alignment score.
    pub const ALIGNMENT_SCORE: Self = Self(*b"AS");
    /// `MM`: base modifications.
    pub const BASE_MODIFICATIONS: Self = Self(*b"MM");
    /// `ML`: base modification probabilities.
    pub const BASE_MODIFICATION_PROBABILITIES: Self = Self(*b"ML");
    /// `MN`: sequence length the `MM`/`ML` tags were computed against.
    pub const BASE_MODIFICATION_SEQUENCE_LENGTH: Self = Self(*b"MN");
    // --- Single-cell and UMI tags (SAMtags, plus the 10x Genomics `UB`) ---
    /// `CB`: cell identifier, the optionally corrected cellular barcode bases with an optional
    /// suffix (`Z`).
    pub const CELL_BARCODE: Self = Self(*b"CB");
    /// `CR`: cellular barcode bases as sequenced, uncorrected (`Z`).
    pub const CELL_BARCODE_BASES: Self = Self(*b"CR");
    /// `CY`: Phred+33 qualities of the `CR` bases (`Z`).
    pub const CELL_BARCODE_QUALITY: Self = Self(*b"CY");
    /// `CG`: full CIGAR (`B:I` array) for BAM records with more than 65535 operations.
    pub const CIGAR_OVERFLOW: Self = Self(*b"CG");
    /// `UB`: corrected UMI written by 10x Genomics Cell Ranger (`Z`); not a SAMtags tag.
    pub const CORRECTED_UMI: Self = Self(*b"UB");
    /// `NM`: edit distance to the reference.
    pub const EDIT_DISTANCE: Self = Self(*b"NM");
    /// `MD`: mismatching positions/bases string.
    pub const MISMATCH_STRING: Self = Self(*b"MD");
    /// `MI`: molecular identifier, a string that is the same for reads of one molecule (`Z`).
    pub const MOLECULAR_IDENTIFIER: Self = Self(*b"MI");
    // --- Oxford Nanopore (Dorado / Guppy) tags ---
    /// `ch`: ONT sequencing channel (`i`).
    pub const ONT_CHANNEL: Self = Self(*b"ch");
    /// `dx`: ONT duplex flag (`i`: `1` = duplex, `0` = simplex, `-1` = duplex parent).
    pub const ONT_DUPLEX: Self = Self(*b"dx");
    /// `du`: ONT read duration in seconds (`f`).
    pub const ONT_DURATION: Self = Self(*b"du");
    /// `qs`: ONT mean read Q-score (`f`, or `i` from older basecallers). PacBio uses `qs` (`i`)
    /// for the 0-based start of a segmented read in its CCS read, which is not a Q-score.
    pub const ONT_MEAN_QSCORE: Self = Self(*b"qs");
    /// `mv`: ONT basecaller move table (`B:c`).
    pub const ONT_MOVE_TABLE: Self = Self(*b"mv");
    /// `ns`: ONT end of the basecalled signal interval in samples, reflecting any rear trimming
    /// (`i`).
    pub const ONT_NUM_SAMPLES: Self = Self(*b"ns");
    /// `pi`: ONT parent read ID for split reads (`Z`).
    pub const ONT_PARENT_ID: Self = Self(*b"pi");
    /// `pt`: ONT estimated poly(A) tail length (`i`).
    pub const ONT_POLYA_TAIL: Self = Self(*b"pt");
    /// `sp`: ONT split offset in raw samples (`i`).
    pub const ONT_SPLIT_OFFSET: Self = Self(*b"sp");
    /// `st`: ONT read start timestamp (`Z`, ISO-8601).
    pub const ONT_START_TIME: Self = Self(*b"st");
    /// `ts`: ONT trimmed raw signal start samples (`i`).
    pub const ONT_TRIM_START: Self = Self(*b"ts");
    /// `OQ`: original base qualities (`Z`, Phred+33), in the orientation of `QUAL`.
    pub const ORIGINAL_QUALITY: Self = Self(*b"OQ");
    /// `OX`: UMI bases as sequenced, when `RX` holds corrected bases (`Z`).
    pub const ORIGINAL_UMI_BASES: Self = Self(*b"OX");
    /// `BZ`: Phred+33 qualities of the `OX` bases (`Z`).
    pub const ORIGINAL_UMI_QUALITY: Self = Self(*b"BZ");
    // --- PacBio HiFi / CCS tags ---
    /// `bc`: PacBio barcode index pair (`B:S`).
    pub const PB_BARCODE: Self = Self(*b"bc");
    /// `bq`: PacBio barcode quality score (`i`).
    pub const PB_BARCODE_QUAL: Self = Self(*b"bq");
    /// `ec`: PacBio average effective coverage (`f`).
    pub const PB_EFFECTIVE_COVERAGE: Self = Self(*b"ec");
    /// PacBio kinetics tags, often stripped to reduce file size: the CCS kinetics `fi`, `fp`,
    /// `ri`, `rp` (forward and reverse IPD and pulse width) and the subread kinetics `ip`, `pw`.
    pub const PB_KINETICS: [Self; 6] = [
        Self(*b"fi"),
        Self(*b"fp"),
        Self(*b"ri"),
        Self(*b"rp"),
        Self(*b"ip"),
        Self(*b"pw"),
    ];
    /// `np`: PacBio number of subread passes (`i`).
    pub const PB_NUM_PASSES: Self = Self(*b"np");
    /// `rq`: PacBio predicted read accuracy (`f`, `0.0..=1.0`).
    pub const PB_READ_QUAL: Self = Self(*b"rq");
    /// `sn`: PacBio channel signal-to-noise ratios (`B:f`, 4 elements).
    pub const PB_SNR: Self = Self(*b"sn");
    /// `zm`: PacBio ZMW hole number (`i`).
    pub const PB_ZMW: Self = Self(*b"zm");
    /// `RG`: read group identifier.
    pub const READ_GROUP: Self = Self(*b"RG");
    /// `RX`: UMI bases, possibly corrected (`Z`).
    pub const UMI_BASES: Self = Self(*b"RX");
    /// `QX`: Phred+33 qualities of the `RX` bases (`Z`).
    pub const UMI_QUALITY: Self = Self(*b"QX");

    /// Creates a tag from two ASCII bytes. The bytes are not validated; see
    /// [`is_valid`](Self::is_valid).
    #[inline]
    pub const fn new(a: u8, b: u8) -> Self {
        Self([a, b])
    }

    /// Returns the raw 2-byte array.
    #[inline]
    pub const fn as_bytes(&self) -> &[u8; 2] {
        &self.0
    }

    /// Returns whether this tag conforms to SAMv1 `[A-Za-z][A-Za-z0-9]`.
    #[inline]
    pub const fn is_valid(&self) -> bool {
        self.0[0].is_ascii_alphabetic() && self.0[1].is_ascii_alphanumeric()
    }
}

impl From<[u8; 2]> for Tag {
    #[inline]
    fn from(b: [u8; 2]) -> Self {
        Self(b)
    }
}

impl From<Tag> for [u8; 2] {
    #[inline]
    fn from(t: Tag) -> Self {
        t.0
    }
}

impl AsRef<[u8]> for Tag {
    #[inline]
    fn as_ref(&self) -> &[u8] {
        &self.0
    }
}

impl fmt::Debug for Tag {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Tag({}{})", self.0[0] as char, self.0[1] as char)
    }
}

impl fmt::Display for Tag {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}{}", self.0[0] as char, self.0[1] as char)
    }
}

impl FromStr for Tag {
    type Err = std::io::Error;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let bytes = s.as_bytes();
        if bytes.len() != 2 {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                format!("SAM tag must be exactly 2 bytes, got {s:?}"),
            ));
        }
        let tag = Self([bytes[0], bytes[1]]);
        if !tag.is_valid() {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                format!("invalid SAM tag {s:?}"),
            ));
        }
        Ok(tag)
    }
}

impl TryFrom<&str> for Tag {
    type Error = std::io::Error;

    #[inline]
    fn try_from(s: &str) -> Result<Self, Self::Error> {
        s.parse()
    }
}

/// Whether `bytes` can be written as a tag in serde: two printable ASCII characters (`!` to
/// `~`) other than `:`, which the SAMv1 tag grammar `[A-Za-z][A-Za-z0-9]` excludes. Every tag
/// of that grammar qualifies, and so do other tags that BAM files carry, such as `X-`.
#[cfg(feature = "serde")]
fn is_serde_tag(bytes: &[u8]) -> bool {
    bytes.len() == 2 && bytes.iter().all(|&b| b.is_ascii_graphic() && b != b':')
}

#[cfg(feature = "serde")]
impl serde::Serialize for Tag {
    /// Serializes the tag as a two-character string. Both bytes must be printable ASCII (`!` to
    /// `~`) other than `:`, the rule [`Deserialize`](serde::Deserialize) applies, so every
    /// serialized tag reads back; any other tag is an error.
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        if !is_serde_tag(&self.0) {
            return Err(serde::ser::Error::custom(format!(
                "tag {:?} is not two printable ASCII characters",
                self.0
            )));
        }
        let s = std::str::from_utf8(&self.0).map_err(serde::ser::Error::custom)?;
        serializer.serialize_str(s)
    }
}

#[cfg(feature = "serde")]
impl<'de> serde::Deserialize<'de> for Tag {
    /// Reads a two-character string of printable ASCII (`!` to `~`) other than `:`, the rule
    /// [`Serialize`](serde::Serialize) applies.
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        struct TagVisitor;

        impl serde::de::Visitor<'_> for TagVisitor {
            type Value = Tag;

            fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.write_str("a SAM tag of two printable ASCII characters")
            }

            fn visit_str<E: serde::de::Error>(self, v: &str) -> Result<Tag, E> {
                let b = v.as_bytes();
                if is_serde_tag(b) {
                    Ok(Tag::new(b[0], b[1]))
                } else {
                    Err(E::invalid_value(serde::de::Unexpected::Str(v), &self))
                }
            }
        }

        deserializer.deserialize_str(TagVisitor)
    }
}

/// Element subtype of a BAM/SAM `B` auxiliary array.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[repr(u8)]
pub enum ArraySubtype {
    /// `c`: signed 8-bit integer.
    Int8 = b'c',
    /// `C`: unsigned 8-bit integer.
    UInt8 = b'C',
    /// `s`: signed 16-bit integer.
    Int16 = b's',
    /// `S`: unsigned 16-bit integer.
    UInt16 = b'S',
    /// `i`: signed 32-bit integer.
    Int32 = b'i',
    /// `I`: unsigned 32-bit integer.
    UInt32 = b'I',
    /// `f`: 32-bit IEEE 754 float.
    Float = b'f',
}

impl ArraySubtype {
    /// Parses a BAM/SAM array subtype byte, returning `None` for bytes other than
    /// `cCsSiIf`.
    #[inline]
    pub const fn from_byte(b: u8) -> Option<Self> {
        match b {
            b'c' => Some(Self::Int8),
            b'C' => Some(Self::UInt8),
            b's' => Some(Self::Int16),
            b'S' => Some(Self::UInt16),
            b'i' => Some(Self::Int32),
            b'I' => Some(Self::UInt32),
            b'f' => Some(Self::Float),
            _ => None,
        }
    }

    /// Size of one element in bytes.
    #[inline]
    pub const fn elem_size(self) -> usize {
        match self {
            Self::Int8 | Self::UInt8 => 1,
            Self::Int16 | Self::UInt16 => 2,
            Self::Int32 | Self::UInt32 | Self::Float => 4,
        }
    }

    /// Returns the subtype character byte.
    #[inline]
    pub const fn as_byte(self) -> u8 {
        self as u8
    }
}
