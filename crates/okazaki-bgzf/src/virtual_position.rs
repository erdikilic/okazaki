//! BGZF virtual file offsets (SAMv1 section 4.1.1).

use std::fmt;

/// A 64-bit BGZF virtual position: 48-bit compressed block offset in the upper
/// bits and 16-bit uncompressed offset within that block in the lower bits.
#[derive(Clone, Copy, Default, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct VirtualPosition(u64);

impl VirtualPosition {
    /// The maximum virtual position.
    pub const MAX: Self = Self(u64::MAX);
    /// Maximum compressed offset representable in 48 bits.
    pub const MAX_COMPRESSED: u64 = (1u64 << 48) - 1;
    /// The minimum virtual position (`(0, 0)`).
    pub const MIN: Self = Self(0);

    /// Constructs a virtual position from a 48-bit compressed offset and a
    /// 16-bit uncompressed offset. Returns `None` if `compressed` exceeds 48 bits.
    #[inline]
    pub const fn new(compressed: u64, uncompressed: u16) -> Option<Self> {
        if compressed > Self::MAX_COMPRESSED {
            return None;
        }
        Some(Self((compressed << 16) | (uncompressed as u64)))
    }

    /// Constructs a virtual position from its raw packed `u64` representation.
    #[inline]
    pub const fn from_raw(raw: u64) -> Self {
        Self(raw)
    }

    /// Returns the raw packed `u64` representation.
    #[inline]
    pub const fn as_raw(self) -> u64 {
        self.0
    }

    /// Returns the 48-bit compressed file offset of the BGZF block.
    #[inline]
    pub const fn compressed(self) -> u64 {
        self.0 >> 16
    }

    /// Returns the 16-bit uncompressed offset within the BGZF block.
    #[inline]
    pub const fn uncompressed(self) -> u16 {
        (self.0 & 0xffff) as u16
    }
}

impl From<u64> for VirtualPosition {
    #[inline]
    fn from(raw: u64) -> Self {
        Self(raw)
    }
}

impl From<VirtualPosition> for u64 {
    #[inline]
    fn from(vpos: VirtualPosition) -> Self {
        vpos.0
    }
}

impl fmt::Debug for VirtualPosition {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("VirtualPosition")
            .field("compressed", &self.compressed())
            .field("uncompressed", &self.uncompressed())
            .finish()
    }
}
