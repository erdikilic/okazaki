//! SAM/BAM alignment bitflags (SAMv1 section 1.4).

use std::fmt;
use std::ops::{BitAnd, BitAndAssign, BitOr, BitOrAssign, BitXor, BitXorAssign, Not};

/// 16-bit SAM/BAM alignment flags.
#[derive(Clone, Copy, Default, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Flags(u16);

impl Flags {
    /// PCR or optical duplicate (`0x400`).
    pub const DUPLICATE: Self = Self(0x0400);
    /// The first segment in the template (`0x40`).
    pub const FIRST_SEGMENT: Self = Self(0x0040);
    /// The last segment in the template (`0x80`).
    pub const LAST_SEGMENT: Self = Self(0x0080);
    /// SEQ of the next segment in the template being reverse complemented (`0x20`).
    pub const MATE_REVERSE_COMPLEMENTED: Self = Self(0x0020);
    /// Next segment in the template unmapped (`0x8`).
    pub const MATE_UNMAPPED: Self = Self(0x0008);
    /// Each segment properly aligned according to the aligner (`0x2`).
    pub const PROPERLY_SEGMENTED: Self = Self(0x0002);
    /// Not passing filters, such as platform/vendor quality controls (`0x200`).
    pub const QC_FAIL: Self = Self(0x0200);
    /// SEQ being reverse complemented (`0x10`).
    pub const REVERSE_COMPLEMENTED: Self = Self(0x0010);
    /// Secondary alignment (`0x100`).
    pub const SECONDARY: Self = Self(0x0100);
    /// Template having multiple segments in sequencing (`0x1`).
    pub const SEGMENTED: Self = Self(0x0001);
    /// Supplementary alignment (`0x800`).
    pub const SUPPLEMENTARY: Self = Self(0x0800);
    /// Segment unmapped (`0x4`).
    pub const UNMAPPED: Self = Self(0x0004);

    /// Empty flags (`0`).
    #[inline]
    pub const fn empty() -> Self {
        Self(0)
    }

    /// Creates `Flags` from a raw `u16` bitmask.
    #[inline]
    pub const fn from_bits(bits: u16) -> Self {
        Self(bits)
    }

    /// Returns the raw `u16` bitmask.
    #[inline]
    pub const fn bits(self) -> u16 {
        self.0
    }

    /// Returns `true` if all bits in `other` are set.
    #[inline]
    pub const fn contains(self, other: Self) -> bool {
        (self.0 & other.0) == other.0
    }

    /// Returns `true` if any bit in `other` is set.
    #[inline]
    pub const fn intersects(self, other: Self) -> bool {
        (self.0 & other.0) != 0
    }

    /// Returns `true` if [`SEGMENTED`](Self::SEGMENTED) (`0x1`) is set.
    #[inline]
    pub const fn is_segmented(self) -> bool {
        self.contains(Self::SEGMENTED)
    }

    /// Returns `true` if [`PROPERLY_SEGMENTED`](Self::PROPERLY_SEGMENTED) (`0x2`) is set.
    #[inline]
    pub const fn is_properly_segmented(self) -> bool {
        self.contains(Self::PROPERLY_SEGMENTED)
    }

    /// Returns `true` if [`UNMAPPED`](Self::UNMAPPED) (`0x4`) is set.
    #[inline]
    pub const fn is_unmapped(self) -> bool {
        self.contains(Self::UNMAPPED)
    }

    /// Returns `true` if [`MATE_UNMAPPED`](Self::MATE_UNMAPPED) (`0x8`) is set.
    #[inline]
    pub const fn is_mate_unmapped(self) -> bool {
        self.contains(Self::MATE_UNMAPPED)
    }

    /// Returns `true` if [`REVERSE_COMPLEMENTED`](Self::REVERSE_COMPLEMENTED) (`0x10`) is set.
    #[inline]
    pub const fn is_reverse_complemented(self) -> bool {
        self.contains(Self::REVERSE_COMPLEMENTED)
    }

    /// Returns `true` if [`MATE_REVERSE_COMPLEMENTED`](Self::MATE_REVERSE_COMPLEMENTED) (`0x20`) is set.
    #[inline]
    pub const fn is_mate_reverse_complemented(self) -> bool {
        self.contains(Self::MATE_REVERSE_COMPLEMENTED)
    }

    /// Returns `true` if [`FIRST_SEGMENT`](Self::FIRST_SEGMENT) (`0x40`) is set.
    #[inline]
    pub const fn is_first_segment(self) -> bool {
        self.contains(Self::FIRST_SEGMENT)
    }

    /// Returns `true` if [`LAST_SEGMENT`](Self::LAST_SEGMENT) (`0x80`) is set.
    #[inline]
    pub const fn is_last_segment(self) -> bool {
        self.contains(Self::LAST_SEGMENT)
    }

    /// Returns `true` if [`SECONDARY`](Self::SECONDARY) (`0x100`) is set.
    #[inline]
    pub const fn is_secondary(self) -> bool {
        self.contains(Self::SECONDARY)
    }

    /// Returns `true` if [`QC_FAIL`](Self::QC_FAIL) (`0x200`) is set.
    #[inline]
    pub const fn is_qc_fail(self) -> bool {
        self.contains(Self::QC_FAIL)
    }

    /// Returns `true` if [`DUPLICATE`](Self::DUPLICATE) (`0x400`) is set.
    #[inline]
    pub const fn is_duplicate(self) -> bool {
        self.contains(Self::DUPLICATE)
    }

    /// Returns `true` if [`SUPPLEMENTARY`](Self::SUPPLEMENTARY) (`0x800`) is set.
    #[inline]
    pub const fn is_supplementary(self) -> bool {
        self.contains(Self::SUPPLEMENTARY)
    }
}

impl From<u16> for Flags {
    #[inline]
    fn from(bits: u16) -> Self {
        Self(bits)
    }
}

impl From<Flags> for u16 {
    #[inline]
    fn from(flags: Flags) -> Self {
        flags.0
    }
}

impl BitOr for Flags {
    type Output = Self;

    #[inline]
    fn bitor(self, rhs: Self) -> Self {
        Self(self.0 | rhs.0)
    }
}

impl BitOrAssign for Flags {
    #[inline]
    fn bitor_assign(&mut self, rhs: Self) {
        self.0 |= rhs.0;
    }
}

impl BitAnd for Flags {
    type Output = Self;

    #[inline]
    fn bitand(self, rhs: Self) -> Self {
        Self(self.0 & rhs.0)
    }
}

impl BitAndAssign for Flags {
    #[inline]
    fn bitand_assign(&mut self, rhs: Self) {
        self.0 &= rhs.0;
    }
}

impl BitXor for Flags {
    type Output = Self;

    #[inline]
    fn bitxor(self, rhs: Self) -> Self {
        Self(self.0 ^ rhs.0)
    }
}

impl BitXorAssign for Flags {
    #[inline]
    fn bitxor_assign(&mut self, rhs: Self) {
        self.0 ^= rhs.0;
    }
}

impl Not for Flags {
    type Output = Self;

    #[inline]
    fn not(self) -> Self {
        Self(!self.0)
    }
}

impl fmt::Debug for Flags {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Flags(0x{:04x})", self.0)
    }
}
