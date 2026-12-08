//! [`RecordFilter`]: record selection by flags and mapping quality.

use okazaki_sam::Flags;

use crate::RecordRef;

/// Selects records by flags and mapping quality, as `samtools view -f`, `-F` and `-q` do.
///
/// A record passes when it has every required flag, none of the excluded flags, and a stored
/// MAPQ of at least the minimum. As in htslib, the stored MAPQ is compared, so a record with
/// MAPQ 255 (unavailable) passes any minimum.
///
/// ```
/// use okazaki_bam::RecordFilter;
/// use okazaki_sam::Flags;
///
/// let filter = RecordFilter::new()
///     .min_mapping_quality(30)
///     .exclude_flags(Flags::UNMAPPED | Flags::SECONDARY);
/// assert!(filter.matches_fields(Flags::empty(), 60));
/// assert!(filter.matches_fields(Flags::empty(), 255));
/// assert!(!filter.matches_fields(Flags::empty(), 10));
/// assert!(!filter.matches_fields(Flags::SECONDARY, 60));
/// ```
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct RecordFilter {
    /// Minimum stored MAPQ (`samtools view -q`; default 0).
    pub min_mapping_quality: u8,
    /// Flags that must all be set (`samtools view -f`; default none).
    pub required_flags: Flags,
    /// Flags of which none may be set (`samtools view -F`; default none).
    pub excluded_flags: Flags,
}

impl RecordFilter {
    /// Creates a filter that passes every record.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            min_mapping_quality: 0,
            required_flags: Flags::empty(),
            excluded_flags: Flags::empty(),
        }
    }

    /// Sets the minimum stored MAPQ (`samtools view -q`).
    #[must_use]
    pub const fn min_mapping_quality(mut self, min: u8) -> Self {
        self.min_mapping_quality = min;
        self
    }

    /// Sets the flags that must all be set (`samtools view -f`).
    #[must_use]
    pub const fn require_flags(mut self, flags: Flags) -> Self {
        self.required_flags = flags;
        self
    }

    /// Sets the flags of which none may be set (`samtools view -F`).
    #[must_use]
    pub const fn exclude_flags(mut self, flags: Flags) -> Self {
        self.excluded_flags = flags;
        self
    }

    /// Returns `true` if a record with `flags` and stored MAPQ `raw_mapping_quality` (255 when
    /// unavailable) passes.
    #[must_use]
    pub const fn matches_fields(&self, flags: Flags, raw_mapping_quality: u8) -> bool {
        flags.contains(self.required_flags)
            && !flags.intersects(self.excluded_flags)
            && raw_mapping_quality >= self.min_mapping_quality
    }

    /// Returns `true` if `record` passes.
    #[must_use]
    pub fn matches(&self, record: RecordRef<'_>) -> bool {
        self.matches_fields(record.flags(), record.raw_mapping_quality())
    }
}
