//! Bin arithmetic of the CSI scheme (CSIv1 section 3).
//!
//! Coordinates are 0-based and intervals half-open. A scheme has bins of `2^min_shift` bases on
//! its lowest level and `depth` levels below the root bin 0, each level splitting a bin into
//! eight. BAI and tabix use `min_shift = 14` and `depth = 5`. The functions require
//! `depth <= `[`MAX_DEPTH`] and `min_shift + 3 * depth <= `[`MAX_TOTAL_SHIFT`].

use std::io;

/// Default size of the smallest bin, as a power of two (16 kbp).
pub const DEFAULT_MIN_SHIFT: u8 = 14;

/// Default number of bin levels below the root.
pub const DEFAULT_DEPTH: u8 = 5;

/// Largest supported depth; deeper hierarchies have bin IDs that do not fit in 32 bits.
pub const MAX_DEPTH: u8 = 10;

/// Largest supported `min_shift + 3 * depth`, keeping every coordinate within `u64`.
pub const MAX_TOTAL_SHIFT: u32 = 62;

/// Checks `min_shift` and `depth` against [`MAX_DEPTH`] and [`MAX_TOTAL_SHIFT`].
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidInput`] if a limit is exceeded.
pub fn check_parameters(min_shift: u8, depth: u8) -> io::Result<()> {
    if depth > MAX_DEPTH || u32::from(min_shift) + 3 * u32::from(depth) > MAX_TOTAL_SHIFT {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "unsupported CSI parameters min_shift={min_shift}, depth={depth} (depth must be \
                 at most {MAX_DEPTH} and min_shift + 3 * depth at most {MAX_TOTAL_SHIFT})"
            ),
        ));
    }
    Ok(())
}

/// ID of the first bin on `level` (the root is level 0), saturating at `u32::MAX`.
#[inline]
pub(crate) fn level_first_bin(level: u8) -> u32 {
    1u64.checked_shl(3 * u32::from(level))
        .and_then(|n| u32::try_from((n - 1) / 7).ok())
        .unwrap_or(u32::MAX)
}

/// Returns the number of regular bins for `depth`: `((1 << 3 * (depth + 1)) - 1) / 7`,
/// saturating at `u32::MAX` when `depth > `[`MAX_DEPTH`].
///
/// Valid bin IDs are `0..bin_count(depth)`.
pub fn bin_count(depth: u8) -> u32 {
    level_first_bin(depth.saturating_add(1))
}

/// Returns the ID of the metadata pseudo-bin for `depth`: [`bin_count`]` + 1` (37450 for the
/// BAI depth of 5), saturating at `u32::MAX` when `depth > `[`MAX_DEPTH`].
pub fn metadata_bin(depth: u8) -> u32 {
    bin_count(depth).saturating_add(1)
}

/// Returns the exclusive upper bound on coordinates addressable with `min_shift` and `depth`:
/// `2^(min_shift + 3 * depth)`, saturating at `u64::MAX`.
pub fn max_position(min_shift: u8, depth: u8) -> u64 {
    1u64.checked_shl(u32::from(min_shift) + 3 * u32::from(depth))
        .unwrap_or(u64::MAX)
}

/// Returns the smallest depth whose coordinate range, with bins of `2^min_shift` bases at the
/// lowest level, covers `length` bases, capped by [`MAX_DEPTH`] and [`MAX_TOTAL_SHIFT`].
pub fn depth_for_length(min_shift: u8, length: u64) -> u8 {
    let mut depth = 0u8;
    while depth < MAX_DEPTH
        && u32::from(min_shift) + 3 * (u32::from(depth) + 1) <= MAX_TOTAL_SHIFT
        && max_position(min_shift, depth) < length
    {
        depth += 1;
    }
    depth
}

/// Computes the smallest bin containing `[beg, end)`. An empty interval is treated as the
/// single position `beg`.
///
/// Returns `0` if `min_shift` and `depth` are outside the limits of [`check_parameters`] or
/// if `beg` is at or beyond [`max_position`]`(min_shift, depth)`.
pub fn reg2bin(beg: u64, end: u64, min_shift: u8, depth: u8) -> u32 {
    if check_parameters(min_shift, depth).is_err() || beg >= max_position(min_shift, depth) {
        return 0;
    }
    let end = end.saturating_sub(1).max(beg);
    let mut shift = u32::from(min_shift);
    for level in (1..=depth).rev() {
        if beg >> shift == end >> shift {
            return level_first_bin(level) + (beg >> shift) as u32;
        }
        shift += 3;
    }
    0
}

/// Computes all bins overlapping `[beg, end)`, level by level starting with bin `0`.
///
/// Returns an empty vector when `beg >= end` or when `min_shift` and `depth` are outside the
/// limits of [`check_parameters`]; `end` is clamped to [`max_position`]`(min_shift, depth)`.
pub fn reg2bins(beg: u64, end: u64, min_shift: u8, depth: u8) -> Vec<u32> {
    let mut bins = Vec::new();
    for_each_level_range(beg, end, min_shift, depth, |first, last| {
        bins.extend(first..=last);
    });
    bins
}

/// Calls `f(first, last)` with the inclusive range of bin IDs overlapping `[beg, end)` on each
/// level, root first. `end` is clamped to the coordinate range of the scheme.
pub(crate) fn for_each_level_range(
    beg: u64,
    end: u64,
    min_shift: u8,
    depth: u8,
    mut f: impl FnMut(u32, u32),
) {
    if check_parameters(min_shift, depth).is_err() {
        return;
    }
    let end = end.min(max_position(min_shift, depth));
    if beg >= end {
        return;
    }
    let last = end - 1;
    for level in 0..=depth {
        let shift = u32::from(min_shift) + 3 * u32::from(depth - level);
        let first_bin = level_first_bin(level);
        f(
            first_bin + (beg >> shift) as u32,
            first_bin + (last >> shift) as u32,
        );
    }
}

/// Returns the level of `bin` (the root is level 0).
pub(crate) fn bin_level(bin: u32) -> u8 {
    let mut level = 0u8;
    while level < MAX_DEPTH && bin >= level_first_bin(level + 1) {
        level += 1;
    }
    level
}

/// Returns the index of the first `2^min_shift`-base window covered by `bin` in a scheme of
/// `depth` levels.
pub(crate) fn bin_first_window(bin: u32, depth: u8) -> u64 {
    let level = bin_level(bin);
    u64::from(bin - level_first_bin(level)) << (3 * u32::from(depth.saturating_sub(level)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_parameters_match_bai() {
        assert_eq!(bin_count(DEFAULT_DEPTH), 37449);
        assert_eq!(metadata_bin(DEFAULT_DEPTH), 37450);
        assert_eq!(metadata_bin(6), 299_594);
        assert_eq!(max_position(DEFAULT_MIN_SHIFT, DEFAULT_DEPTH), 1 << 29);
        assert_eq!(reg2bin(0, 1, 14, 5), 4681);
        assert_eq!(reg2bin(16_383, 16_385, 14, 5), 585);
        assert_eq!(reg2bin(0, 1 << 29, 14, 5), 0);
        assert_eq!(reg2bin(5, 5, 14, 5), 4681);
        assert_eq!(reg2bins(0, 1, 14, 5), [0, 1, 9, 73, 585, 4681]);
        assert!(reg2bins(5, 5, 14, 5).is_empty());
    }

    #[test]
    fn deeper_hierarchy_addresses_long_references() {
        assert_eq!(max_position(14, 6), 1 << 32);
        let beg = 3u64 << 30;
        let bin = reg2bin(beg, beg + 10, 14, 6);
        assert_eq!(bin, level_first_bin(6) + (beg >> 14) as u32);
        assert_eq!(bin_first_window(bin, 6), beg >> 14);
        assert_eq!(reg2bin(0, 1 << 32, 14, 6), 0);
        assert_eq!(reg2bin(0, 1 << 29, 14, 6), 1);
    }

    #[test]
    fn depth_for_length_matches_htslib_rule() {
        assert_eq!(depth_for_length(14, 0), 0);
        assert_eq!(depth_for_length(14, 1 << 14), 0);
        assert_eq!(depth_for_length(14, (1 << 14) + 1), 1);
        assert_eq!(depth_for_length(14, 249_000_000 + 256), 5);
        assert_eq!(depth_for_length(14, (1 << 29) + 1), 6);
        assert_eq!(depth_for_length(14, u64::from(u32::MAX) + 256), 7);
    }

    #[test]
    fn bin_levels_and_windows() {
        assert_eq!(bin_level(0), 0);
        assert_eq!(bin_level(1), 1);
        assert_eq!(bin_level(8), 1);
        assert_eq!(bin_level(9), 2);
        assert_eq!(bin_level(4681), 5);
        assert_eq!(bin_first_window(0, 5), 0);
        assert_eq!(bin_first_window(2, 5), 8 * 8 * 8 * 8);
        assert_eq!(bin_first_window(4681 + 7, 5), 7);
    }

    #[test]
    fn parameter_limits() {
        assert!(check_parameters(14, 5).is_ok());
        assert!(check_parameters(0, MAX_DEPTH).is_ok());
        assert!(check_parameters(14, MAX_DEPTH + 1).is_err());
        assert!(check_parameters(40, 8).is_err());
        assert_eq!(max_position(62, 0), 1 << 62);
    }

    #[test]
    fn depth_for_length_respects_parameter_limits() {
        assert_eq!(depth_for_length(0, u64::MAX), MAX_DEPTH);
        assert_eq!(depth_for_length(14, u64::MAX), MAX_DEPTH);
        assert_eq!(depth_for_length(40, u64::MAX), 7);
        assert_eq!(depth_for_length(62, u64::MAX), 0);
        assert_eq!(depth_for_length(63, u64::MAX), 0);
        for min_shift in 0..=62 {
            let depth = depth_for_length(min_shift, u64::MAX);
            assert!(check_parameters(min_shift, depth).is_ok());
        }
    }

    #[test]
    fn reg2bin_handles_out_of_range_and_invalid_parameters() {
        let max = max_position(14, 5);
        assert_eq!(reg2bin(max, max + 1, 14, 5), 0);
        assert_eq!(reg2bin(max + (1 << 14), max + (1 << 14) + 1, 14, 5), 0);
        assert_eq!(reg2bin(max - 1, max + 1, 14, 5), 0);
        assert_eq!(reg2bin(u64::MAX, u64::MAX, 14, 5), 0);
        assert_eq!(reg2bin(0, 1, 14, MAX_DEPTH + 1), 0);
        assert_eq!(reg2bin(0, 1, 14, u8::MAX), 0);
        assert_eq!(reg2bin(0, 1, 60, 5), 0);
        assert_ne!(
            reg2bin(max + (1 << 14), max + (1 << 14) + 1, 14, 5),
            metadata_bin(5)
        );
    }

    #[test]
    fn invalid_parameters_do_not_overflow_bin_queries() {
        assert_eq!(bin_count(MAX_DEPTH + 1), u32::MAX);
        assert_eq!(bin_count(22), u32::MAX);
        assert_eq!(bin_count(u8::MAX), u32::MAX);
        assert_eq!(metadata_bin(u8::MAX), u32::MAX);
        assert!(reg2bins(0, 100, 14, MAX_DEPTH + 1).is_empty());
        assert!(reg2bins(0, 100, 14, 22).is_empty());
        assert!(reg2bins(0, 100, 14, u8::MAX).is_empty());
        assert!(reg2bins(0, 100, 60, 5).is_empty());
    }
}
