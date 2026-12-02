//! Aux field tags ([`Tag`]) and `B` array element subtypes ([`ArraySubtype`]).

use std::fmt;

/// A 2-byte SAM/BAM auxiliary tag (e.g. `MM`, `ML`, `RG`, `mv`, `qs`).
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
    /// `CG`: full CIGAR (`B:I` array) for BAM records with more than 65535 operations.
    pub const CIGAR_OVERFLOW: Self = Self(*b"CG");
    /// `NM`: edit distance to the reference.
    pub const EDIT_DISTANCE: Self = Self(*b"NM");
    /// `RG`: read group identifier.
    pub const READ_GROUP: Self = Self(*b"RG");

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

/// Element subtype of a BAM/SAM `B` auxiliary array.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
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
