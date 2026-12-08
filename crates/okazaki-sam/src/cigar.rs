//! SAM/BAM CIGAR operations (SAMv1 section 1.4.6 & 4.2).

use std::{fmt, io};

/// A CIGAR operation kind (`MIDNSHP=X`), numerically matching BAM's 4-bit op code.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[repr(u8)]
pub enum CigarKind {
    /// Alignment match (`M`, code 0). Consumes query & reference.
    Match = 0,
    /// Insertion to the reference (`I`, code 1). Consumes query.
    Insertion = 1,
    /// Deletion from the reference (`D`, code 2). Consumes reference.
    Deletion = 2,
    /// Skipped region from the reference (`N`, code 3). Consumes reference.
    Skip = 3,
    /// Soft clipping (`S`, code 4). Consumes query.
    SoftClip = 4,
    /// Hard clipping (`H`, code 5). Consumes neither.
    HardClip = 5,
    /// Padding (`P`, code 6). Consumes neither.
    Pad = 6,
    /// Sequence match (`=`, code 7). Consumes query & reference.
    SequenceMatch = 7,
    /// Sequence mismatch (`X`, code 8). Consumes query & reference.
    SequenceMismatch = 8,
}

/// 256-entry lookup table mapping SAM CIGAR ASCII bytes to [`CigarKind`].
const CIGAR_BYTE_LUT: [Option<CigarKind>; 256] = {
    let mut t = [None; 256];
    t[b'M' as usize] = Some(CigarKind::Match);
    t[b'I' as usize] = Some(CigarKind::Insertion);
    t[b'D' as usize] = Some(CigarKind::Deletion);
    t[b'N' as usize] = Some(CigarKind::Skip);
    t[b'S' as usize] = Some(CigarKind::SoftClip);
    t[b'H' as usize] = Some(CigarKind::HardClip);
    t[b'P' as usize] = Some(CigarKind::Pad);
    t[b'=' as usize] = Some(CigarKind::SequenceMatch);
    t[b'X' as usize] = Some(CigarKind::SequenceMismatch);
    t
};

impl CigarKind {
    /// Decodes a 4-bit BAM CIGAR op code, returning `None` for codes outside `0..=8`.
    #[inline]
    pub const fn from_bam_code(code: u32) -> Option<Self> {
        match code {
            0 => Some(Self::Match),
            1 => Some(Self::Insertion),
            2 => Some(Self::Deletion),
            3 => Some(Self::Skip),
            4 => Some(Self::SoftClip),
            5 => Some(Self::HardClip),
            6 => Some(Self::Pad),
            7 => Some(Self::SequenceMatch),
            8 => Some(Self::SequenceMismatch),
            _ => None,
        }
    }

    /// Parses a single SAM CIGAR character (`M`, `I`, `D`, `N`, `S`, `H`, `P`, `=`, `X`), returning
    /// `None` for any other byte.
    #[inline]
    pub const fn from_byte(b: u8) -> Option<Self> {
        CIGAR_BYTE_LUT[b as usize]
    }

    /// Returns the SAM ASCII letter for this operation.
    #[inline]
    pub const fn as_byte(self) -> u8 {
        match self {
            Self::Match => b'M',
            Self::Insertion => b'I',
            Self::Deletion => b'D',
            Self::Skip => b'N',
            Self::SoftClip => b'S',
            Self::HardClip => b'H',
            Self::Pad => b'P',
            Self::SequenceMatch => b'=',
            Self::SequenceMismatch => b'X',
        }
    }

    /// Whether this operation consumes query (SEQ) bases.
    #[inline]
    pub const fn consumes_query(self) -> bool {
        matches!(
            self,
            Self::Match
                | Self::Insertion
                | Self::SoftClip
                | Self::SequenceMatch
                | Self::SequenceMismatch
        )
    }

    /// Whether this operation consumes reference bases.
    #[inline]
    pub const fn consumes_reference(self) -> bool {
        matches!(
            self,
            Self::Match
                | Self::Deletion
                | Self::Skip
                | Self::SequenceMatch
                | Self::SequenceMismatch
        )
    }
}

/// A single CIGAR operation (`(kind, len)`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct CigarOp {
    kind: CigarKind,
    len: u32,
}

impl CigarOp {
    /// Maximum length representable in a BAM 28-bit CIGAR op length (`2^28 - 1`).
    pub const MAX_LEN: u32 = (1 << 28) - 1;

    /// Creates a CIGAR operation. `len` is not checked against [`MAX_LEN`](Self::MAX_LEN) here;
    /// [`to_bam_u32`](Self::to_bam_u32) enforces it.
    #[inline]
    pub const fn new(kind: CigarKind, len: u32) -> Self {
        Self { kind, len }
    }

    /// Decodes a BAM 32-bit packed CIGAR word (`(len << 4) | op`).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the low 4 bits are not a valid op code (`0..=8`).
    #[inline]
    pub fn from_bam_u32(word: u32) -> io::Result<Self> {
        let kind = CigarKind::from_bam_code(word & 0x0f).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid BAM CIGAR op code {}", word & 0x0f),
            )
        })?;
        Ok(Self {
            kind,
            len: word >> 4,
        })
    }

    /// Encodes this operation as a BAM 32-bit packed word (`(len << 4) | op`).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the length exceeds [`MAX_LEN`](Self::MAX_LEN).
    #[inline]
    pub fn to_bam_u32(self) -> io::Result<u32> {
        if self.len > Self::MAX_LEN {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "CIGAR op length exceeds 28-bit BAM limit",
            ));
        }
        Ok((self.len << 4) | (self.kind as u32))
    }

    /// Returns the operation kind.
    #[inline]
    pub const fn kind(self) -> CigarKind {
        self.kind
    }

    /// Returns the operation length in bases.
    #[inline]
    pub const fn len(self) -> u32 {
        self.len
    }

    /// Returns `true` if the operation length is zero.
    #[inline]
    pub const fn is_empty(self) -> bool {
        self.len == 0
    }
}

impl fmt::Display for CigarOp {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}{}", self.len, self.kind.as_byte() as char)
    }
}
