//! Genomic interval sets and maps using 0-based half-open `[start, end)` BED coordinates.
//!
//! [`IntervalSet`] stores per-contig sorted, merged non-overlapping intervals with O(log n)
//! overlap and point queries and set algebra (`union`, `intersect`, `subtract`, `complement`,
//! `merge_within`, `closest`), and converts to [`Region`] lists for indexed BAM/CRAM/VCF
//! multi-region queries.
//!
//! [`IntervalMap`] stores possibly overlapping intervals carrying values `V`, in the implicit
//! augmented interval tree of cgranges: intervals sorted by start, each implicit tree node
//! holding the largest end of its subtree. An overlap query visits the O(log n) nodes on the
//! search paths plus the paths to its k hits, at most O(log n) nodes per hit and O(log n + k)
//! when the hits are close together in start order; one long interval does not make other
//! queries slower. A closest-interval query is O(log n).
//!
//! Both build from any iterator of `(contig, start, end)` or `(contig, Interval)` (and a value
//! for maps), so records of a BED, GFF or PAF reader collect directly:
//!
//! ```
//! use okazaki_core::IntervalSet;
//!
//! let bed = "chr1\t100\t200\nchr1\t150\t300\nchr2\t10\t50\n";
//! let set: IntervalSet = bed
//!     .lines()
//!     .map(|line| {
//!         let f: Vec<&str> = line.split('\t').collect();
//!         (
//!             f[0],
//!             f[1].parse::<u64>().unwrap(),
//!             f[2].parse::<u64>().unwrap(),
//!         )
//!     })
//!     .collect();
//! assert_eq!(set.len(), 2);
//! assert!(set.contains("chr1", 250));
//! ```
//!
//! # Conventions
//!
//! - Empty intervals (`start >= end`) are dropped on insertion and overlap nothing; a query
//!   `[start, end)` with `start >= end` matches nothing. Use [`IntervalSet::contains`] or
//!   [`IntervalMap::find_at`] for a single position (bedtools treats a zero-length BED record such
//!   as `chr1 35 35` as the insertion point overlapping `[30, 40)`).
//! - `closest` reports the gap in bases, `0` for overlapping and for book-ended intervals;
//!   `bedtools closest -d` reports book-ended intervals as 1 and other gaps as gap + 1. An
//!   overlapping interval is returned ahead of a book-ended one; on other equal distances the
//!   upstream (left) interval is returned, where bedtools reports every tie.
//!
//! # Serialized form
//!
//! With the `serde` feature an [`Interval`] is `{"start": s, "end": e}`, an [`IntervalSet`] a
//! list of `{"contig", "start", "end"}` records and an [`IntervalMap`] a list of
//! `{"contig", "start", "end", "value"}` records. Deserializing rejects `start > end` and
//! rebuilds the sorted, merged or indexed form, so no internal invariant is taken from the input.

use std::collections::BTreeMap;
use std::iter::FusedIterator;
use std::ops::Range;

use crate::Region;
use crate::region::Error as RegionError;

/// A 0-based half-open genomic interval `[start, end)`.
///
/// An interval with `start >= end` is empty and overlaps no bases. The fields are public, so a
/// literal such as `Interval { start: 10, end: 5 }` bypasses [`Interval::new`]; it is treated as
/// empty everywhere.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
pub struct Interval {
    /// 0-based inclusive start coordinate.
    pub start: u64,
    /// 0-based exclusive end coordinate.
    pub end: u64,
}

impl Interval {
    /// Creates a new half-open interval `[start, end)`, returning `None` if `start > end`.
    #[inline]
    #[must_use]
    pub const fn new(start: u64, end: u64) -> Option<Self> {
        if start > end {
            None
        } else {
            Some(Self { start, end })
        }
    }

    /// Length of the interval in bases (`end - start`).
    #[inline]
    #[must_use]
    pub const fn len(self) -> u64 {
        self.end.saturating_sub(self.start)
    }

    /// Returns `true` when `start >= end`.
    #[inline]
    #[must_use]
    pub const fn is_empty(self) -> bool {
        self.start >= self.end
    }

    /// Returns `true` if `self` and `other` share at least one base.
    #[inline]
    #[must_use]
    pub const fn overlaps(self, other: Self) -> bool {
        !self.is_empty() && !other.is_empty() && self.start < other.end && other.start < self.end
    }

    /// Returns `true` if `pos` lies in `[self.start, self.end)`.
    #[inline]
    #[must_use]
    pub const fn contains(self, pos: u64) -> bool {
        pos >= self.start && pos < self.end
    }

    /// Returns the number of bases shared by `self` and `other`.
    #[inline]
    #[must_use]
    pub fn overlap_len(self, other: Self) -> u64 {
        let s = self.start.max(other.start);
        let e = self.end.min(other.end);
        e.saturating_sub(s)
    }

    /// Returns the intersection `[max(start), min(end))`, or `None` if disjoint.
    #[inline]
    #[must_use]
    pub fn intersect(self, other: Self) -> Option<Self> {
        let s = self.start.max(other.start);
        let e = self.end.min(other.end);
        if s < e {
            Some(Self { start: s, end: e })
        } else {
            None
        }
    }

    /// Gap in bases between two non-empty intervals (`0` if overlapping or book-ended).
    #[inline]
    #[must_use]
    pub const fn distance(self, other: Self) -> u64 {
        if self.end <= other.start {
            other.start - self.end
        } else {
            self.start.saturating_sub(other.end)
        }
    }
}

impl From<Range<u64>> for Interval {
    /// Converts `start..end`; a reversed range becomes the empty interval `[start, start)`, as
    /// a reversed `Range` is empty.
    fn from(r: Range<u64>) -> Self {
        Self {
            start: r.start,
            end: r.end.max(r.start),
        }
    }
}

/// Merges intervals in place into sorted, non-empty intervals, joining those whose gap is at most
/// `distance` (`0` joins overlapping and book-ended intervals, as `bedtools merge`).
fn sort_and_merge(intervals: &mut Vec<Interval>, distance: u64) {
    intervals.retain(|iv| !iv.is_empty());
    if intervals.len() <= 1 {
        return;
    }
    intervals.sort_unstable();
    let mut write = 0usize;
    for read in 1..intervals.len() {
        let next = intervals[read];
        if next.start <= intervals[write].end.saturating_add(distance) {
            intervals[write].end = intervals[write].end.max(next.end);
        } else {
            write += 1;
            intervals[write] = next;
        }
    }
    intervals.truncate(write + 1);
}

/// A per-contig set of sorted, merged, non-overlapping 0-based half-open intervals `[start, end)`.
///
/// Overlapping and book-ended intervals are merged.
///
/// # Examples
///
/// ```
/// use okazaki_core::intervals::{Interval, IntervalSet};
///
/// let set: IntervalSet = [("chr1", 100, 200), ("chr1", 150, 300), ("chr2", 10, 50)]
///     .into_iter()
///     .collect();
/// assert!(set.overlaps("chr1", 250, 260));
/// assert!(!set.overlaps("chr1", 300, 400));
/// assert!(set.contains("chr2", 10));
/// assert_eq!(set.total_len(), 240);
/// assert_eq!(set.overlapping("chr1", 0, 120), &[Interval::from(100..300)]);
/// ```
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct IntervalSet {
    contigs: BTreeMap<String, Vec<Interval>>,
}

impl IntervalSet {
    /// Creates an empty interval set.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            contigs: BTreeMap::new(),
        }
    }

    /// Builds a merged [`IntervalSet`] from an iterator of `(contig, Interval)` pairs.
    ///
    /// Empty intervals (`start >= end`) are ignored; overlapping or book-ended intervals on the
    /// same contig are merged. `(contig, start, end)` triples are collected the same way through
    /// [`FromIterator`].
    #[must_use]
    pub fn from_intervals<S, I>(iter: I) -> Self
    where
        S: Into<String>,
        I: IntoIterator<Item = (S, Interval)>,
    {
        let mut contigs: BTreeMap<String, Vec<Interval>> = BTreeMap::new();
        for (contig, iv) in iter {
            if !iv.is_empty() {
                contigs.entry(contig.into()).or_default().push(iv);
            }
        }
        for ivs in contigs.values_mut() {
            sort_and_merge(ivs, 0);
        }
        Self { contigs }
    }

    /// Builds a merged [`IntervalSet`] from 1-based inclusive [`Region`]s.
    ///
    /// Unbounded regions (`region.end() == None`) are mapped to `[start - 1, u64::MAX)`.
    #[must_use]
    pub fn from_regions<'a>(regions: impl IntoIterator<Item = &'a Region>) -> Self {
        Self::from_intervals(regions.into_iter().map(|r| {
            let (s, e) = r.to_zero_based();
            (r.name().to_owned(), Interval { start: s, end: e })
        }))
    }

    /// Inserts a half-open interval on `contig` (an [`Interval`] or a `start..end` range),
    /// merging it with the intervals it overlaps or touches, in O(log n) plus the cost of
    /// shifting the contig's interval list.
    ///
    /// Empty intervals (`start >= end`) are ignored. To build a large set from unsorted input,
    /// [`collect`](Iterator::collect) or [`from_intervals`](Self::from_intervals) sort once
    /// instead.
    ///
    /// ```
    /// use okazaki_core::intervals::{Interval, IntervalSet};
    ///
    /// let mut set = IntervalSet::new();
    /// set.insert("chr1", 100..200);
    /// set.insert("chr1", Interval::from(150..300));
    /// assert_eq!(set.intervals("chr1"), &[Interval::from(100..300)]);
    /// ```
    pub fn insert(&mut self, contig: impl Into<String>, interval: impl Into<Interval>) {
        let Interval { start, end } = interval.into();
        if start >= end {
            return;
        }
        let ivs = self.contigs.entry(contig.into()).or_default();
        let lo = ivs.partition_point(|iv| iv.end < start);
        let hi = ivs.partition_point(|iv| iv.start <= end);
        if lo == hi {
            ivs.insert(lo, Interval { start, end });
        } else {
            let merged = Interval {
                start: start.min(ivs[lo].start),
                end: end.max(ivs[hi - 1].end),
            };
            ivs[lo] = merged;
            ivs.drain(lo + 1..hi);
        }
    }

    /// Total number of merged intervals across all contigs.
    #[must_use]
    pub fn len(&self) -> usize {
        self.contigs.values().map(Vec::len).sum()
    }

    /// Returns `true` if the set contains no intervals.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.contigs.values().all(Vec::is_empty)
    }

    /// Total number of bases covered across all contigs, saturating at [`u64::MAX`].
    #[must_use]
    pub fn total_len(&self) -> u64 {
        self.contigs
            .values()
            .flat_map(|v| v.iter())
            .fold(0u64, |acc, iv| acc.saturating_add(iv.len()))
    }

    /// Iterator over contig names in sorted order.
    pub fn contigs(&self) -> impl Iterator<Item = &str> {
        self.contigs.keys().map(String::as_str)
    }

    /// Iterator over every `(contig, Interval)`, by contig name and then position.
    pub fn iter(&self) -> impl Iterator<Item = (&str, Interval)> {
        self.contigs
            .iter()
            .flat_map(|(c, ivs)| ivs.iter().map(move |&iv| (c.as_str(), iv)))
    }

    /// Sorted, merged intervals on `contig`, or an empty slice if `contig` is absent.
    #[must_use]
    pub fn intervals(&self, contig: &str) -> &[Interval] {
        self.contigs.get(contig).map_or(&[], Vec::as_slice)
    }

    /// Returns `true` if any interval on `contig` overlaps `[start, end)`.
    #[must_use]
    pub fn overlaps(&self, contig: &str, start: u64, end: u64) -> bool {
        !self.overlapping(contig, start, end).is_empty()
    }

    /// Returns `true` if the 0-based position `pos` on `contig` is covered.
    #[must_use]
    pub fn contains(&self, contig: &str, pos: u64) -> bool {
        pos < u64::MAX && self.overlaps(contig, pos, pos + 1)
    }

    /// The merged intervals on `contig` overlapping `[start, end)`, in O(log n).
    #[must_use]
    pub fn overlapping(&self, contig: &str, start: u64, end: u64) -> &[Interval] {
        if start >= end {
            return &[];
        }
        let ivs = self.intervals(contig);
        let lo = ivs.partition_point(|iv| iv.end <= start);
        let hi = lo + ivs[lo..].partition_point(|iv| iv.start < end);
        &ivs[lo..hi]
    }

    /// Number of bases in `[start, end)` covered by this set on `contig`.
    #[must_use]
    pub fn overlap_bases(&self, contig: &str, start: u64, end: u64) -> u64 {
        let query = Interval { start, end };
        self.overlapping(contig, start, end)
            .iter()
            .map(|iv| iv.overlap_len(query))
            .sum()
    }

    /// Returns the closest interval on `contig` to `[start, end)` and the gap in bases (`0` if
    /// overlapping or book-ended). An overlapping interval is returned ahead of a book-ended one;
    /// other ties prefer the upstream interval; see the [module conventions](self#conventions).
    #[must_use]
    pub fn closest(&self, contig: &str, start: u64, end: u64) -> Option<(Interval, u64)> {
        let ivs = self.contigs.get(contig)?;
        if ivs.is_empty() || start >= end {
            return None;
        }
        let query = Interval { start, end };
        let idx = ivs.partition_point(|iv| iv.end <= start);
        let mut best: Option<(Interval, u64)> = None;
        if let Some(&right) = ivs.get(idx) {
            if right.overlaps(query) {
                return Some((right, 0));
            }
            best = Some((right, right.distance(query)));
        }
        if idx > 0 {
            let left = ivs[idx - 1];
            let d = left.distance(query);
            best = match best {
                Some((_, bd)) if d <= bd => Some((left, d)),
                Some(b) => Some(b),
                None => Some((left, d)),
            };
        }
        best
    }

    /// Returns the union of `self` and `other` (all bases covered by either set).
    #[must_use]
    pub fn union(&self, other: &Self) -> Self {
        let mut contigs = self.contigs.clone();
        for (c, ivs) in &other.contigs {
            let dst = contigs.entry(c.clone()).or_default();
            dst.extend_from_slice(ivs);
            sort_and_merge(dst, 0);
        }
        Self { contigs }
    }

    /// Returns the set with intervals whose gap is at most `distance` bases joined, as
    /// `bedtools merge -d distance` (`0` leaves the set unchanged, since overlapping and
    /// book-ended intervals are already merged).
    ///
    /// # Examples
    ///
    /// ```
    /// use okazaki_core::IntervalSet;
    ///
    /// let set: IntervalSet = [("chr1", 0, 10), ("chr1", 15, 20), ("chr1", 40, 50)]
    ///     .into_iter()
    ///     .collect();
    /// let merged = set.merge_within(5);
    /// assert_eq!(merged.len(), 2);
    /// assert!(merged.contains("chr1", 12));
    /// ```
    #[must_use]
    pub fn merge_within(&self, distance: u64) -> Self {
        let mut contigs = self.contigs.clone();
        for ivs in contigs.values_mut() {
            sort_and_merge(ivs, distance);
        }
        Self { contigs }
    }

    /// Returns the intersection of `self` and `other` (bases covered by both sets).
    #[must_use]
    pub fn intersect(&self, other: &Self) -> Self {
        let mut contigs = BTreeMap::new();
        for (c, a) in &self.contigs {
            let Some(b) = other.contigs.get(c) else {
                continue;
            };
            let mut out = Vec::new();
            let (mut i, mut j) = (0usize, 0usize);
            while i < a.len() && j < b.len() {
                if let Some(iv) = a[i].intersect(b[j]) {
                    out.push(iv);
                }
                if a[i].end < b[j].end {
                    i += 1;
                } else {
                    j += 1;
                }
            }
            if !out.is_empty() {
                contigs.insert(c.clone(), out);
            }
        }
        Self { contigs }
    }

    /// Returns the difference `self \ other` (bases in `self` that are not in `other`).
    #[must_use]
    pub fn subtract(&self, other: &Self) -> Self {
        let mut contigs = BTreeMap::new();
        for (c, a) in &self.contigs {
            let Some(b) = other.contigs.get(c) else {
                if !a.is_empty() {
                    contigs.insert(c.clone(), a.clone());
                }
                continue;
            };
            let mut out = Vec::new();
            let mut j = 0usize;
            for &iv in a {
                let mut cur = iv.start;
                while j < b.len() && b[j].end <= cur {
                    j += 1;
                }
                let mut k = j;
                while k < b.len() && b[k].start < iv.end {
                    if b[k].start > cur {
                        out.push(Interval {
                            start: cur,
                            end: b[k].start,
                        });
                    }
                    cur = cur.max(b[k].end);
                    if cur >= iv.end {
                        break;
                    }
                    k += 1;
                }
                if cur < iv.end {
                    out.push(Interval {
                        start: cur,
                        end: iv.end,
                    });
                }
            }
            if !out.is_empty() {
                contigs.insert(c.clone(), out);
            }
        }
        Self { contigs }
    }

    /// Returns the complement of `self` within the supplied `(contig, length)` genome bounds.
    #[must_use]
    pub fn complement<S: AsRef<str>>(&self, contig_lengths: &[(S, u64)]) -> Self {
        let mut contigs = BTreeMap::new();
        for (name, len) in contig_lengths {
            let len = *len;
            if len == 0 {
                continue;
            }
            let mut out = Vec::new();
            let mut cur = 0u64;
            for &iv in self.intervals(name.as_ref()) {
                if iv.start >= len {
                    break;
                }
                if iv.start > cur {
                    out.push(Interval {
                        start: cur,
                        end: iv.start,
                    });
                }
                cur = cur.max(iv.end.min(len));
            }
            if cur < len {
                out.push(Interval {
                    start: cur,
                    end: len,
                });
            }
            if !out.is_empty() {
                contigs.insert(name.as_ref().to_owned(), out);
            }
        }
        Self { contigs }
    }

    /// Converts every interval into a 1-based inclusive [`Region`] for BAM/CRAM/VCF
    /// `query_regions`; an interval ending at `u64::MAX` becomes an unbounded region.
    ///
    /// # Errors
    ///
    /// Returns [`region::Error::Empty`](RegionError::Empty) for an interval on the contig `""`,
    /// which no region can name.
    pub fn to_regions(&self) -> Result<Vec<Region>, RegionError> {
        let mut out = Vec::with_capacity(self.len());
        for (contig, ivs) in &self.contigs {
            for &iv in ivs {
                let start = iv.start.saturating_add(1);
                let region = if iv.end == u64::MAX {
                    Region::new(contig.as_str(), start..)
                } else {
                    Region::new(contig.as_str(), start..=iv.end)
                };
                out.push(region?);
            }
        }
        Ok(out)
    }
}

impl<S: Into<String>> FromIterator<(S, Interval)> for IntervalSet {
    fn from_iter<I: IntoIterator<Item = (S, Interval)>>(iter: I) -> Self {
        Self::from_intervals(iter)
    }
}

impl<S: Into<String>> FromIterator<(S, u64, u64)> for IntervalSet {
    /// Collects `(contig, start, end)` triples, as read from BED, GFF (after converting to
    /// 0-based) or PAF records; reversed or empty intervals are ignored.
    fn from_iter<I: IntoIterator<Item = (S, u64, u64)>>(iter: I) -> Self {
        Self::from_intervals(
            iter.into_iter()
                .map(|(c, start, end)| (c, Interval { start, end })),
        )
    }
}

impl<S: Into<String>> Extend<(S, Interval)> for IntervalSet {
    fn extend<I: IntoIterator<Item = (S, Interval)>>(&mut self, iter: I) {
        let mut touched = Vec::new();
        for (contig, iv) in iter {
            if iv.is_empty() {
                continue;
            }
            let contig = contig.into();
            let ivs = self.contigs.entry(contig.clone()).or_default();
            ivs.push(iv);
            touched.push(contig);
        }
        touched.sort_unstable();
        touched.dedup();
        for c in touched {
            if let Some(ivs) = self.contigs.get_mut(&c) {
                sort_and_merge(ivs, 0);
            }
        }
    }
}

impl<S: Into<String>> Extend<(S, u64, u64)> for IntervalSet {
    fn extend<I: IntoIterator<Item = (S, u64, u64)>>(&mut self, iter: I) {
        self.extend(
            iter.into_iter()
                .map(|(c, start, end)| (c, Interval { start, end })),
        );
    }
}

/// Levels at or below which a subtree is scanned linearly, as in cgranges.
const LINEAR_SCAN_LEVEL: u32 = 3;

/// One contig of an [`IntervalMap`]: entries sorted by interval, with the cgranges implicit
/// interval tree in `max_ends` and the prefix argmax of the ends for `closest`.
#[derive(Debug, Clone, PartialEq, Eq)]
struct ContigMap<V> {
    intervals: Vec<Interval>,
    values: Vec<V>,
    /// Largest end in the implicit subtree rooted at each index.
    max_ends: Vec<u64>,
    /// Index of the largest end among `intervals[..=i]` (the last such index on ties).
    prefix_argmax: Vec<usize>,
    /// Level of the implicit tree root.
    root_level: u32,
}

impl<V> ContigMap<V> {
    fn from_entries(mut entries: Vec<(Interval, V)>) -> Self {
        entries.retain(|(iv, _)| !iv.is_empty());
        entries.sort_by_key(|(iv, _)| *iv);
        let (intervals, values) = entries.into_iter().unzip();
        let mut map = Self {
            intervals,
            values,
            max_ends: Vec::new(),
            prefix_argmax: Vec::new(),
            root_level: 0,
        };
        map.index();
        map
    }

    /// Builds the implicit tree (cgranges `cr_index1`) and the prefix argmax.
    fn index(&mut self) {
        let n = self.intervals.len();
        self.max_ends = self.intervals.iter().map(|iv| iv.end).collect();
        self.prefix_argmax.clear();
        let mut best = 0usize;
        for (i, iv) in self.intervals.iter().enumerate() {
            if iv.end >= self.intervals[best].end {
                best = i;
            }
            self.prefix_argmax.push(best);
        }
        self.root_level = 0;
        if n == 0 {
            return;
        }
        let mut last_i = (n - 1) & !1;
        let mut last = self.max_ends[last_i];
        let mut k = 1u32;
        while k < usize::BITS && (1usize << k) <= n {
            let x = 1usize << (k - 1);
            let mut i = (x << 1) - 1;
            while i < n {
                let el = self.max_ends[i - x];
                let er = if i + x < n {
                    self.max_ends[i + x]
                } else {
                    last
                };
                self.max_ends[i] = self.intervals[i].end.max(el).max(er);
                i += x << 2;
            }
            last_i = if (last_i >> k) & 1 == 1 {
                last_i - x
            } else {
                last_i + x
            };
            if last_i < n && self.max_ends[last_i] > last {
                last = self.max_ends[last_i];
            }
            k += 1;
        }
        self.root_level = k - 1;
    }

    fn insert(&mut self, iv: Interval, value: V) {
        let pos = self.intervals.partition_point(|x| *x <= iv);
        self.intervals.insert(pos, iv);
        self.values.insert(pos, value);
        self.index();
    }

    fn overlapping(&self, start: u64, end: u64) -> OverlapIndices<'_> {
        OverlapIndices::new(&self.intervals, &self.max_ends, self.root_level, start, end)
    }

    fn closest(&self, start: u64, end: u64) -> Option<(Interval, &V, u64)> {
        if start >= end || self.intervals.is_empty() {
            return None;
        }
        if let Some(i) = self.overlapping(start, end).next() {
            return Some((self.intervals[i], &self.values[i], 0));
        }
        let query = Interval { start, end };
        // With no overlap, every interval starting before `end` ends at or before `start`.
        let hi = self.intervals.partition_point(|iv| iv.start < end);
        let right = self.intervals.get(hi).map(|&iv| (hi, iv.distance(query)));
        let left = hi.checked_sub(1).map(|h| {
            let i = self.prefix_argmax[h];
            (i, self.intervals[i].distance(query))
        });
        let (i, d) = match (left, right) {
            (Some(l), Some(r)) => {
                if l.1 <= r.1 {
                    l
                } else {
                    r
                }
            },
            (Some(l), None) => l,
            (None, Some(r)) => r,
            (None, None) => return None,
        };
        Some((self.intervals[i], &self.values[i], d))
    }
}

/// Capacity of the traversal stack. Pushed items have strictly decreasing levels from the
/// bottom of the stack to the top, and a tree has at most `usize::BITS` levels (`root_level`
/// is below `usize::BITS`), so the stack never holds more items than that.
const STACK_LEN: usize = usize::BITS as usize;

/// A pending node of the top-down traversal: index, level, and whether its left subtree is done.
#[derive(Debug, Clone, Copy, Default)]
struct StackItem {
    x: usize,
    k: u32,
    left_done: bool,
}

/// Lazy cgranges overlap traversal yielding entry indices in sorted order.
#[derive(Debug, Clone)]
struct OverlapIndices<'a> {
    intervals: &'a [Interval],
    max_ends: &'a [u64],
    start: u64,
    end: u64,
    stack: [StackItem; STACK_LEN],
    top: usize,
    scan: Range<usize>,
    #[cfg(test)]
    visited: usize,
}

impl<'a> OverlapIndices<'a> {
    fn new(
        intervals: &'a [Interval],
        max_ends: &'a [u64],
        root: u32,
        start: u64,
        end: u64,
    ) -> Self {
        let mut it = Self {
            intervals,
            max_ends,
            start,
            end,
            stack: [StackItem::default(); STACK_LEN],
            top: 0,
            scan: 0..0,
            #[cfg(test)]
            visited: 0,
        };
        if start < end && !intervals.is_empty() {
            it.push(StackItem {
                x: (1usize << root) - 1,
                k: root,
                left_done: false,
            });
        }
        it
    }

    const fn empty() -> Self {
        Self {
            intervals: &[],
            max_ends: &[],
            start: 0,
            end: 0,
            stack: [StackItem {
                x: 0,
                k: 0,
                left_done: false,
            }; STACK_LEN],
            top: 0,
            scan: 0..0,
            #[cfg(test)]
            visited: 0,
        }
    }

    fn push(&mut self, item: StackItem) {
        self.stack[self.top] = item;
        self.top += 1;
    }
}

impl Iterator for OverlapIndices<'_> {
    type Item = usize;

    fn next(&mut self) -> Option<usize> {
        let n = self.intervals.len();
        loop {
            if self.scan.start < self.scan.end {
                let i = self.scan.start;
                #[cfg(test)]
                {
                    self.visited += 1;
                }
                if self.intervals[i].start >= self.end {
                    self.scan = 0..0;
                    continue;
                }
                self.scan.start += 1;
                if self.start < self.intervals[i].end {
                    return Some(i);
                }
                continue;
            }
            if self.top == 0 {
                return None;
            }
            self.top -= 1;
            let z = self.stack[self.top];
            #[cfg(test)]
            {
                self.visited += 1;
            }
            if z.k <= LINEAR_SCAN_LEVEL {
                let i0 = z.x >> z.k << z.k;
                let i1 = (i0 + (1usize << (z.k + 1)) - 1).min(n);
                self.scan = i0..i1;
            } else if !z.left_done {
                let y = z.x - (1usize << (z.k - 1));
                self.push(StackItem {
                    left_done: true,
                    ..z
                });
                if y >= n || self.max_ends[y] > self.start {
                    self.push(StackItem {
                        x: y,
                        k: z.k - 1,
                        left_done: false,
                    });
                }
            } else if z.x < n && self.intervals[z.x].start < self.end {
                // Unlike cgranges, the right child is pruned by its subtree's largest end too,
                // so subtrees that end before the query cost one visit.
                let y = z.x + (1usize << (z.k - 1));
                if y >= n || self.max_ends[y] > self.start {
                    self.push(StackItem {
                        x: y,
                        k: z.k - 1,
                        left_done: false,
                    });
                }
                if self.start < self.intervals[z.x].end {
                    return Some(z.x);
                }
            }
        }
    }
}

impl FusedIterator for OverlapIndices<'_> {}

/// Iterator over the entries of an [`IntervalMap`] overlapping a query, in sorted order; see
/// [`IntervalMap::overlapping`].
#[derive(Debug, Clone)]
pub struct Overlapping<'a, V> {
    indices: OverlapIndices<'a>,
    values: &'a [V],
}

impl<'a, V> Iterator for Overlapping<'a, V> {
    type Item = (Interval, &'a V);

    fn next(&mut self) -> Option<Self::Item> {
        let i = self.indices.next()?;
        Some((self.indices.intervals[i], &self.values[i]))
    }
}

impl<V> FusedIterator for Overlapping<'_, V> {}

/// A per-contig map from possibly overlapping 0-based half-open intervals `[start, end)` to
/// values `V`, stored as an implicit augmented interval tree (see the [module docs](self)).
///
/// # Examples
///
/// ```
/// use okazaki_core::intervals::{Interval, IntervalMap};
///
/// let map: IntervalMap<&str> = [
///     ("chr1", Interval::from(100..300), "geneA"),
///     ("chr1", Interval::from(200..400), "geneB"),
/// ]
/// .into_iter()
/// .collect();
/// let hits: Vec<&str> = map.overlapping("chr1", 250, 260).map(|(_, &v)| v).collect();
/// assert_eq!(hits, vec!["geneA", "geneB"]);
/// assert_eq!(map.find_at("chr1", 350).count(), 1);
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IntervalMap<V> {
    contigs: BTreeMap<String, ContigMap<V>>,
}

impl<V> Default for IntervalMap<V> {
    fn default() -> Self {
        Self::new()
    }
}

impl<V> IntervalMap<V> {
    /// Creates an empty interval map.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            contigs: BTreeMap::new(),
        }
    }

    /// Builds an [`IntervalMap`] from `(contig, Interval, V)` entries.
    ///
    /// Empty intervals (`start >= end`) are ignored.
    #[must_use]
    pub fn from_entries<S, I>(iter: I) -> Self
    where
        S: Into<String>,
        I: IntoIterator<Item = (S, Interval, V)>,
    {
        let mut grouped: BTreeMap<String, Vec<(Interval, V)>> = BTreeMap::new();
        for (contig, iv, value) in iter {
            if !iv.is_empty() {
                grouped.entry(contig.into()).or_default().push((iv, value));
            }
        }
        let contigs = grouped
            .into_iter()
            .map(|(c, entries)| (c, ContigMap::from_entries(entries)))
            .collect();
        Self { contigs }
    }

    /// Inserts an entry for a half-open interval on `contig` (an [`Interval`] or a `start..end`
    /// range), re-indexing its contig in O(n).
    ///
    /// Empty intervals are ignored. To build a large map, [`collect`](Iterator::collect) or
    /// [`from_entries`](Self::from_entries) index once instead.
    pub fn insert(&mut self, contig: impl Into<String>, interval: impl Into<Interval>, value: V) {
        let interval = interval.into();
        if interval.is_empty() {
            return;
        }
        self.contigs
            .entry(contig.into())
            .or_insert_with(|| ContigMap::from_entries(Vec::new()))
            .insert(interval, value);
    }

    /// Total number of entries across all contigs.
    #[must_use]
    pub fn len(&self) -> usize {
        self.contigs.values().map(|c| c.intervals.len()).sum()
    }

    /// Returns `true` if the map has no entries.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.contigs.values().all(|c| c.intervals.is_empty())
    }

    /// Iterator over contig names in sorted order.
    pub fn contigs(&self) -> impl Iterator<Item = &str> {
        self.contigs.keys().map(String::as_str)
    }

    /// Iterator over every `(contig, Interval, &V)`, by contig name and then interval.
    pub fn iter(&self) -> impl Iterator<Item = (&str, Interval, &V)> {
        self.contigs.iter().flat_map(|(c, cm)| {
            cm.intervals
                .iter()
                .zip(&cm.values)
                .map(move |(&iv, v)| (c.as_str(), iv, v))
        })
    }

    /// Returns `true` if any interval on `contig` overlaps `[start, end)`.
    #[must_use]
    pub fn overlaps(&self, contig: &str, start: u64, end: u64) -> bool {
        self.overlapping(contig, start, end).next().is_some()
    }

    /// Iterator over every `(Interval, &V)` on `contig` overlapping `[start, end)`, sorted by
    /// interval.
    pub fn overlapping(&self, contig: &str, start: u64, end: u64) -> Overlapping<'_, V> {
        match self.contigs.get(contig) {
            Some(c) => Overlapping {
                indices: c.overlapping(start, end),
                values: &c.values,
            },
            None => Overlapping {
                indices: OverlapIndices::empty(),
                values: &[],
            },
        }
    }

    /// Iterator over every `(Interval, &V)` on `contig` containing the 0-based position `pos`.
    pub fn find_at(&self, contig: &str, pos: u64) -> Overlapping<'_, V> {
        if pos == u64::MAX {
            return self.overlapping(contig, 0, 0);
        }
        self.overlapping(contig, pos, pos + 1)
    }

    /// Returns the closest entry on `contig` to `[start, end)` and the gap in bases (`0` if
    /// overlapping or book-ended), in O(log n). An overlapping entry is returned first; ties
    /// prefer the upstream entry. See the [module conventions](self#conventions).
    #[must_use]
    pub fn closest(&self, contig: &str, start: u64, end: u64) -> Option<(Interval, &V, u64)> {
        self.contigs.get(contig)?.closest(start, end)
    }

    /// Converts all interval spans (merged per contig) into an [`IntervalSet`].
    #[must_use]
    pub fn to_interval_set(&self) -> IntervalSet {
        IntervalSet::from_intervals(self.iter().map(|(c, iv, _)| (c, iv)))
    }
}

impl<S: Into<String>, V> FromIterator<(S, Interval, V)> for IntervalMap<V> {
    fn from_iter<I: IntoIterator<Item = (S, Interval, V)>>(iter: I) -> Self {
        Self::from_entries(iter)
    }
}

impl<S: Into<String>, V> Extend<(S, Interval, V)> for IntervalMap<V> {
    fn extend<I: IntoIterator<Item = (S, Interval, V)>>(&mut self, iter: I) {
        let mut grouped: BTreeMap<String, Vec<(Interval, V)>> = BTreeMap::new();
        for (contig, iv, value) in iter {
            if !iv.is_empty() {
                grouped.entry(contig.into()).or_default().push((iv, value));
            }
        }
        for (contig, mut entries) in grouped {
            if let Some(old) = self.contigs.remove(&contig) {
                entries.extend(old.intervals.into_iter().zip(old.values));
            }
            self.contigs
                .insert(contig, ContigMap::from_entries(entries));
        }
    }
}

#[cfg(feature = "serde")]
mod serde_impl {
    use serde::{Deserialize, Deserializer, Serialize, Serializer};

    use super::{Interval, IntervalMap, IntervalSet};

    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct IntervalRepr {
        start: u64,
        end: u64,
    }

    #[derive(Serialize)]
    struct SetRecordRef<'a> {
        contig: &'a str,
        start: u64,
        end: u64,
    }

    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct SetRecord {
        contig: String,
        start: u64,
        end: u64,
    }

    #[derive(Serialize)]
    struct MapRecordRef<'a, V> {
        contig: &'a str,
        start: u64,
        end: u64,
        value: &'a V,
    }

    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct MapRecord<V> {
        contig: String,
        start: u64,
        end: u64,
        value: V,
    }

    fn checked<E: serde::de::Error>(start: u64, end: u64) -> Result<Interval, E> {
        Interval::new(start, end)
            .ok_or_else(|| E::custom(format!("interval start {start} is after its end {end}")))
    }

    impl<'de> Deserialize<'de> for Interval {
        fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
            let r = IntervalRepr::deserialize(deserializer)?;
            checked(r.start, r.end)
        }
    }

    impl Serialize for IntervalSet {
        fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
            serializer.collect_seq(self.iter().map(|(contig, iv)| SetRecordRef {
                contig,
                start: iv.start,
                end: iv.end,
            }))
        }
    }

    impl<'de> Deserialize<'de> for IntervalSet {
        fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
            let records = Vec::<SetRecord>::deserialize(deserializer)?;
            let mut out = Vec::with_capacity(records.len());
            for r in records {
                out.push((r.contig, checked::<D::Error>(r.start, r.end)?));
            }
            Ok(Self::from_intervals(out))
        }
    }

    impl<V: Serialize> Serialize for IntervalMap<V> {
        fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
            serializer.collect_seq(self.iter().map(|(contig, iv, value)| MapRecordRef {
                contig,
                start: iv.start,
                end: iv.end,
                value,
            }))
        }
    }

    impl<'de, V: Deserialize<'de>> Deserialize<'de> for IntervalMap<V> {
        fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
            let records = Vec::<MapRecord<V>>::deserialize(deserializer)?;
            let mut out = Vec::with_capacity(records.len());
            for r in records {
                let iv = checked::<D::Error>(r.start, r.end)?;
                out.push((r.contig, iv, r.value));
            }
            Ok(Self::from_entries(out))
        }
    }

    #[cfg(test)]
    mod tests {
        use super::super::*;

        #[test]
        fn interval_rejects_reversed_bounds() {
            let iv: Interval = serde_json::from_str(r#"{"start":3,"end":7}"#).unwrap();
            assert_eq!(iv, Interval::from(3..7));
            assert_eq!(
                serde_json::to_string(&iv).unwrap(),
                r#"{"start":3,"end":7}"#
            );
            assert!(serde_json::from_str::<Interval>(r#"{"start":7,"end":3}"#).is_err());
        }

        #[test]
        fn interval_set_round_trips_and_rebuilds() {
            let set: IntervalSet = [("chr1", 10, 20), ("chr1", 15, 30), ("chr2", 0, 5)]
                .into_iter()
                .collect();
            let json = serde_json::to_string(&set).unwrap();
            assert_eq!(
                json,
                r#"[{"contig":"chr1","start":10,"end":30},{"contig":"chr2","start":0,"end":5}]"#
            );
            assert_eq!(serde_json::from_str::<IntervalSet>(&json).unwrap(), set);

            // Unsorted, overlapping input is merged instead of trusted.
            let crafted =
                r#"[{"contig":"c","start":50,"end":60},{"contig":"c","start":0,"end":55}]"#;
            let set: IntervalSet = serde_json::from_str(crafted).unwrap();
            assert_eq!(set.intervals("c"), &[Interval::from(0..60)]);
            assert!(set.overlaps("c", 52, 53));

            let reversed = r#"[{"contig":"c","start":9,"end":1}]"#;
            assert!(serde_json::from_str::<IntervalSet>(reversed).is_err());
            // A `contigs` map with internal fields is not a valid wire form.
            assert!(serde_json::from_str::<IntervalSet>(r#"{"contigs":{}}"#).is_err());
        }

        #[test]
        fn interval_map_ignores_crafted_internals() {
            let old = r#"{"contigs":{"chr1":{"intervals":[{"start":0,"end":10}],"max_ends":[],"values":[]}}}"#;
            assert!(serde_json::from_str::<IntervalMap<u32>>(old).is_err());

            let json = r#"[{"contig":"chr1","start":0,"end":10,"value":7},
                           {"contig":"chr1","start":5,"end":6,"value":8}]"#;
            let map: IntervalMap<u32> = serde_json::from_str(json).unwrap();
            assert!(map.overlaps("chr1", 1, 2));
            let back: IntervalMap<u32> =
                serde_json::from_str(&serde_json::to_string(&map).unwrap()).unwrap();
            assert_eq!(back, map);
            let bad = r#"[{"contig":"chr1","start":10,"end":0,"value":1}]"#;
            assert!(serde_json::from_str::<IntervalMap<u32>>(bad).is_err());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn iv(start: u64, end: u64) -> Interval {
        Interval::new(start, end).unwrap()
    }

    /// Deterministic xorshift generator for randomized checks.
    struct Rng(u64);

    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }

        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
    }

    #[test]
    fn interval_set_merge_and_queries() {
        let set = IntervalSet::from_intervals([
            ("chr1", iv(10, 20)),
            ("chr1", iv(15, 30)),
            ("chr1", iv(30, 40)), // book-ended intervals merge
            ("chr1", iv(100, 120)),
            ("chr2", iv(5, 15)),
        ]);
        assert_eq!(set.intervals("chr1"), &[iv(10, 40), iv(100, 120)]);
        assert_eq!(set.len(), 3);
        assert_eq!(set.total_len(), 60);
        assert!(set.overlaps("chr1", 0, 11));
        assert!(!set.overlaps("chr1", 0, 10));
        assert!(!set.overlaps("chr1", 40, 100));
        assert!(set.overlaps("chr1", 99, 101));
        assert!(set.contains("chr1", 39) && !set.contains("chr1", 40));
        assert!(!set.contains("chr1", u64::MAX));
        assert_eq!(set.overlap_bases("chr1", 25, 110), 15 + 10);
        assert_eq!(set.closest("chr1", 50, 60), Some((iv(10, 40), 10)));
        assert_eq!(set.closest("chr1", 85, 95), Some((iv(100, 120), 5)));
        assert_eq!(set.closest("chr1", 20, 25), Some((iv(10, 40), 0)));
        assert_eq!(set.closest("chr1", 20, 20), None);
        let all: Vec<_> = set.iter().collect();
        assert_eq!(
            all,
            vec![
                ("chr1", iv(10, 40)),
                ("chr1", iv(100, 120)),
                ("chr2", iv(5, 15))
            ]
        );
    }

    #[test]
    fn overlap_stack_holds_one_item_per_level() {
        assert_eq!(STACK_LEN, usize::BITS as usize);
        let map: IntervalMap<u32> = (0..5000u32)
            .map(|i| ("c", Interval::from(u64::from(i)..u64::from(i) + 7), i))
            .collect();
        let cm = &map.contigs["c"];
        let mut it = cm.overlapping(0, u64::MAX);
        let mut max_top = 0;
        let mut n = 0;
        while it.next().is_some() {
            max_top = max_top.max(it.top);
            n += 1;
        }
        assert_eq!(n, 5000);
        assert!(max_top <= cm.root_level as usize + 1);
    }

    #[test]
    fn closest_prefers_an_overlap_to_a_book_ended_interval() {
        // bedtools closest -d reports the overlap (0) ahead of the book-ended interval (1).
        let set: IntervalSet = [("c", 0, 10), ("c", 12, 30)].into_iter().collect();
        assert_eq!(set.closest("c", 10, 15), Some((iv(12, 30), 0)));
        let map: IntervalMap<u8> = [("c", iv(0, 10), 1), ("c", iv(12, 30), 2)]
            .into_iter()
            .collect();
        assert_eq!(map.closest("c", 10, 15), Some((iv(12, 30), &2, 0)));
    }

    #[test]
    fn interval_set_insert_matches_bulk_build() {
        let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
        for _ in 0..500 {
            let mut set = IntervalSet::new();
            let mut raw = Vec::new();
            for _ in 0..rng.below(30) {
                let s = rng.below(200);
                let e = s + rng.below(20);
                set.insert("c", s..e);
                raw.push(("c", s, e));
            }
            let bulk: IntervalSet = raw.iter().copied().collect();
            assert_eq!(set, bulk);
        }
    }

    #[test]
    fn interval_set_algebra() {
        let a = IntervalSet::from_intervals([("chr1", iv(10, 50)), ("chr1", iv(100, 200))]);
        let b = IntervalSet::from_intervals([("chr1", iv(30, 120)), ("chr2", iv(0, 10))]);

        let u = a.union(&b);
        assert_eq!(u.intervals("chr1"), &[iv(10, 200)]);
        assert_eq!(u.intervals("chr2"), &[iv(0, 10)]);

        let inter = a.intersect(&b);
        assert_eq!(inter.intervals("chr1"), &[iv(30, 50), iv(100, 120)]);
        assert!(inter.intervals("chr2").is_empty());

        let sub = a.subtract(&b);
        assert_eq!(sub.intervals("chr1"), &[iv(10, 30), iv(120, 200)]);

        let comp = a.complement(&[("chr1", 250), ("chr2", 50)]);
        assert_eq!(
            comp.intervals("chr1"),
            &[iv(0, 10), iv(50, 100), iv(200, 250)]
        );
        assert_eq!(comp.intervals("chr2"), &[iv(0, 50)]);
    }

    #[test]
    fn merge_within_follows_bedtools_distance() {
        // bedtools merge -d d joins records whose start <= previous end + d.
        let set: IntervalSet = [("c", 0, 10), ("c", 20, 30), ("c", 41, 50)]
            .into_iter()
            .collect();
        assert_eq!(set.merge_within(0), set);
        assert_eq!(
            set.merge_within(10).intervals("c"),
            &[iv(0, 30), iv(41, 50)]
        );
        assert_eq!(set.merge_within(11).intervals("c"), &[iv(0, 50)]);
        assert_eq!(set.merge_within(u64::MAX).len(), 1);
    }

    #[test]
    fn interval_set_region_round_trip() {
        let r1: Region = "chr1:10-20".parse().unwrap();
        let r2: Region = "chr1:15-30".parse().unwrap();
        let set = IntervalSet::from_regions([&r1, &r2]);
        assert_eq!(set.intervals("chr1"), &[iv(9, 30)]);
        let regs = set.to_regions().unwrap();
        assert_eq!(regs, vec!["chr1:10-30".parse::<Region>().unwrap()]);

        let mut unnamed = IntervalSet::new();
        unnamed.insert("", 0..10);
        assert_eq!(unnamed.to_regions(), Err(RegionError::Empty));
    }

    #[test]
    fn conversions_and_extend() {
        assert_eq!(Interval::from(3..9), iv(3, 9));
        assert!(Interval::from(Range { start: 9, end: 3 }).is_empty());
        let mut set: IntervalSet = [("c", iv(0, 5))].into_iter().collect();
        set.extend([("c", 5, 8), ("d", 1, 2)]);
        assert_eq!(set.intervals("c"), &[iv(0, 8)]);
        assert_eq!(set.len(), 2);

        let mut map: IntervalMap<u8> = [("c", iv(0, 5), 1)].into_iter().collect();
        map.extend([("c", iv(2, 3), 2), ("d", iv(0, 1), 3)]);
        map.insert("c", iv(1, 9), 4);
        map.insert("c", iv(4, 4), 5);
        map.insert("c", 20..22, 6);
        let all: Vec<_> = map.iter().map(|(c, i, &v)| (c, i, v)).collect();
        assert_eq!(
            all,
            vec![
                ("c", iv(0, 5), 1),
                ("c", iv(1, 9), 4),
                ("c", iv(2, 3), 2),
                ("c", iv(20, 22), 6),
                ("d", iv(0, 1), 3)
            ]
        );
    }

    #[test]
    fn interval_map_overlapping_and_closest() {
        let map = IntervalMap::from_entries([
            ("chr1", iv(10, 100), "outer"),
            ("chr1", iv(20, 30), "inner1"),
            ("chr1", iv(40, 50), "inner2"),
            ("chr1", iv(200, 250), "far"),
        ]);
        assert!(map.overlaps("chr1", 45, 46));
        assert!(!map.overlaps("chr1", 100, 200));
        assert!(!map.overlaps("chr2", 0, 10));
        let hits: Vec<&str> = map.overlapping("chr1", 42, 48).map(|(_, &v)| v).collect();
        assert_eq!(hits, vec!["outer", "inner2"]);
        let at: Vec<&str> = map.find_at("chr1", 25).map(|(_, &v)| v).collect();
        assert_eq!(at, vec!["outer", "inner1"]);
        let (near_iv, &near_v, dist) = map.closest("chr1", 120, 130).unwrap();
        assert_eq!((near_iv, near_v, dist), (iv(10, 100), "outer", 20));
        let (near_iv2, &near_v2, dist2) = map.closest("chr1", 180, 190).unwrap();
        assert_eq!((near_iv2, near_v2, dist2), (iv(200, 250), "far", 10));
        assert_eq!(map.closest("chr1", 45, 46).unwrap().2, 0);
    }

    /// Brute-force overlap, closest distance and the visit count of the tree traversal.
    #[test]
    #[cfg_attr(miri, ignore = "safe code, too slow under Miri")]
    fn interval_map_matches_brute_force() {
        let mut rng = Rng(0x2545_f491_4f6c_dd1d);
        for round in 0..300 {
            let n = rng.below(if round % 10 == 0 { 2000 } else { 70 });
            let entries: Vec<(Interval, u64)> = (0..n)
                .map(|i| {
                    let s = rng.below(1000);
                    let len = if rng.below(20) == 0 {
                        rng.below(1000)
                    } else {
                        rng.below(30)
                    };
                    (
                        Interval {
                            start: s,
                            end: s + len,
                        },
                        i,
                    )
                })
                .collect();
            let map: IntervalMap<u64> = entries.iter().map(|&(i, v)| ("c", i, v)).collect();
            let mut sorted: Vec<(Interval, u64)> = entries
                .iter()
                .copied()
                .filter(|(i, _)| !i.is_empty())
                .collect();
            sorted.sort_by_key(|&(i, _)| i);
            for _ in 0..40 {
                let s = rng.below(1100);
                let e = s + rng.below(40);
                let q = Interval { start: s, end: e };
                let want: Vec<(Interval, u64)> = sorted
                    .iter()
                    .copied()
                    .filter(|(i, _)| i.overlaps(q))
                    .collect();
                let got: Vec<(Interval, u64)> =
                    map.overlapping("c", s, e).map(|(i, &v)| (i, v)).collect();
                // Equal intervals may carry their values in either order.
                let key = |v: &Vec<(Interval, u64)>| {
                    let mut v = v.clone();
                    v.sort_unstable();
                    v
                };
                assert_eq!(key(&got), key(&want), "query {s}..{e}");
                assert!(got.windows(2).all(|w| w[0].0 <= w[1].0));
                assert_eq!(map.overlaps("c", s, e), !want.is_empty());
                let best = sorted.iter().map(|(i, _)| i.distance(q)).min();
                assert_eq!(
                    map.closest("c", s, e).map(|(_, _, d)| d),
                    if q.is_empty() { None } else { best }
                );
            }
        }
    }

    #[test]
    #[cfg_attr(miri, ignore = "safe code, too slow under Miri")]
    fn long_interval_does_not_make_queries_linear() {
        let n = 1_000_000u64;
        let mut entries = vec![("c", iv(0, 1_000_000_000), 0u64)];
        entries.extend((0..n).map(|i| ("c", iv(10 * i, 10 * i + 5), i + 1)));
        let map: IntervalMap<u64> = entries.into_iter().collect();
        let cm = &map.contigs["c"];
        let mut it = cm.overlapping(9_999_997, 9_999_998);
        let hits: Vec<usize> = it.by_ref().collect();
        assert_eq!(hits.len(), 1);
        // O(log n + k): about 2 visits per tree level plus a small subtree scan.
        assert!(it.visited < 100, "visited {}", it.visited);

        let mut it = cm.overlapping(2_000_000_000, 2_000_000_001);
        assert_eq!(it.by_ref().count(), 0);
        assert!(it.visited < 100, "visited {}", it.visited);

        let (near, _, d) = map.closest("c", 1_000_000_010, 1_000_000_020).unwrap();
        assert_eq!((near, d), (iv(0, 1_000_000_000), 10));
    }

    #[test]
    fn total_len_saturates_across_multiple_unbounded_regions() {
        let regions = [
            "chr1:1-".parse::<Region>().unwrap(),
            "chr2:1-".parse::<Region>().unwrap(),
        ];
        let set = IntervalSet::from_regions(&regions);
        assert_eq!(set.total_len(), u64::MAX);
    }
}
