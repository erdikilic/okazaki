//! Building a CSI index from records in file order.

use std::collections::BTreeMap;
use std::io;

use okazaki_bgzf::VirtualPosition;

use crate::binning::{
    bin_first_window, bin_level, check_parameters, level_first_bin, max_position, reg2bin,
};
use crate::chunk::push_chunk;
use crate::{Bin, Chunk, Index, Metadata, ReferenceIndex};

/// Accumulates the bins, windows and metadata of one reference sequence.
#[derive(Debug, Default, Clone)]
struct ReferenceBuilder {
    /// Chunks by bin; consecutive records of a bin share one chunk.
    bins: BTreeMap<u32, Vec<Chunk>>,
    /// Virtual position of the first record overlapping each `2^min_shift`-base window.
    windows: Vec<Option<VirtualPosition>>,
    metadata: Option<Metadata>,
}

/// Builds a CSI [`Index`] from records added in file order.
///
/// Each record is added with its reference ID, its 0-based half-open reference interval and
/// the [`Chunk`] of virtual positions it occupies. Consecutive records of the same bin share
/// one chunk, every reference with records gets a metadata pseudo-bin, and every bin's
/// `loffset` is the position of the first record overlapping the bin's first window (or of the
/// nearest earlier record). The indexer does not check the order of the records; the format
/// crates check that their input is coordinate-sorted.
///
/// With [`Indexer::set_max_depth`] the bin hierarchy is deepened as needed to cover the largest
/// record end; a bin keeps its genomic span and moves one level down.
#[derive(Debug, Clone)]
pub struct Indexer {
    min_shift: u8,
    depth: u8,
    max_depth: u8,
    references: Vec<ReferenceBuilder>,
    unplaced_unmapped_count: u64,
}

impl Indexer {
    /// Creates an indexer with bins of `2^min_shift` bases on the lowest of `depth` levels.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the parameters are outside the limits of
    /// [`binning::check_parameters`](crate::binning::check_parameters).
    pub fn new(min_shift: u8, depth: u8) -> io::Result<Self> {
        check_parameters(min_shift, depth)?;
        Ok(Self {
            min_shift,
            depth,
            max_depth: depth,
            references: Vec::new(),
            unplaced_unmapped_count: 0,
        })
    }

    /// Allows the hierarchy to grow up to `max_depth` levels when a record ends beyond the
    /// coordinate range of the current depth. By default the depth is fixed.
    #[must_use]
    pub fn set_max_depth(mut self, max_depth: u8) -> Self {
        self.max_depth = max_depth.max(self.depth);
        self
    }

    /// Returns the current depth of the hierarchy.
    pub fn depth(&self) -> u8 {
        self.depth
    }

    /// Adds a record of reference `reference_id` stored at `chunk`.
    ///
    /// `interval` is the 0-based half-open reference interval of the record (an empty interval
    /// counts as one base), or `None` for a record placed on the reference without a position,
    /// which is counted in the metadata but not binned. `mapped` selects the metadata count the
    /// record adds to.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the interval ends beyond the coordinate range
    /// of the largest allowed depth.
    pub fn add_record(
        &mut self,
        reference_id: usize,
        interval: Option<(u64, u64)>,
        mapped: bool,
        chunk: Chunk,
    ) -> io::Result<()> {
        let interval = interval.map(|(beg, end)| (beg, end.max(beg.saturating_add(1))));
        if let Some((beg, end)) = interval {
            while end > max_position(self.min_shift, self.depth) {
                if self.depth >= self.max_depth
                    || check_parameters(self.min_shift, self.depth + 1).is_err()
                {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "record [{beg}, {end}) on reference {reference_id} exceeds the CSI \
                             coordinate limit of {} for min_shift={}, depth={}",
                            max_position(self.min_shift, self.depth),
                            self.min_shift,
                            self.depth
                        ),
                    ));
                }
                self.deepen();
            }
        }
        if self.references.len() <= reference_id {
            self.references
                .resize_with(reference_id + 1, ReferenceBuilder::default);
        }
        let reference = &mut self.references[reference_id];
        let meta = reference.metadata.get_or_insert(Metadata {
            start: chunk.start,
            end: chunk.end,
            mapped_record_count: 0,
            unmapped_record_count: 0,
        });
        meta.end = chunk.end;
        if mapped {
            meta.mapped_record_count += 1;
        } else {
            meta.unmapped_record_count += 1;
        }
        let Some((beg, end)) = interval else {
            return Ok(());
        };
        let bin = reg2bin(beg, end, self.min_shift, self.depth);
        push_chunk(reference.bins.entry(bin).or_default(), chunk);
        // Window indices are below `max_position >> min_shift`, which the format crates keep
        // within their coordinate range.
        let first = (beg >> self.min_shift) as usize;
        let last = ((end - 1) >> self.min_shift) as usize;
        if reference.windows.len() <= last {
            reference.windows.resize(last + 1, None);
        }
        for w in &mut reference.windows[first..=last] {
            w.get_or_insert(chunk.start);
        }
        Ok(())
    }

    /// Replaces the position `from` by `to` where it ends a chunk or the records of a
    /// reference.
    ///
    /// A writer records the end of the last record as an offset inside the BGZF block being
    /// filled; once that block is written, the same place is also the start of the next block.
    /// Indexes built from a file, by htslib and by the format crates, use the start of the next
    /// block, which a writer passes here as `to` after flushing.
    pub fn replace_end(&mut self, from: VirtualPosition, to: VirtualPosition) {
        for reference in &mut self.references {
            if let Some(meta) = reference.metadata.as_mut()
                && meta.end == from
            {
                meta.end = to;
            }
            for chunk in reference.bins.values_mut().flatten() {
                if chunk.end == from {
                    chunk.end = to;
                }
            }
        }
    }

    /// Counts a record without a reference.
    pub fn add_unplaced_record(&mut self) {
        self.unplaced_unmapped_count += 1;
    }

    /// Adds one level to the hierarchy. A bin keeps its genomic span and moves one level down:
    /// its offset within the level is unchanged.
    fn deepen(&mut self) {
        for reference in &mut self.references {
            reference.bins = std::mem::take(&mut reference.bins)
                .into_iter()
                .map(|(bin, chunks)| {
                    let level = bin_level(bin);
                    let moved = level_first_bin(level + 1) + (bin - level_first_bin(level));
                    (moved, chunks)
                })
                .collect();
        }
        self.depth += 1;
    }

    /// Completes the index with at least `reference_count` references and empty auxiliary data.
    pub fn build(self, reference_count: usize) -> Index {
        let depth = self.depth;
        let mut references: Vec<ReferenceIndex> = self
            .references
            .into_iter()
            .map(|r| {
                let Some(metadata) = r.metadata else {
                    return ReferenceIndex::default();
                };
                let mut prev = metadata.start;
                let windows: Vec<VirtualPosition> = r
                    .windows
                    .iter()
                    .map(|w| {
                        prev = w.unwrap_or(prev);
                        prev
                    })
                    .collect();
                let bins = r
                    .bins
                    .into_iter()
                    .map(|(bin, chunks)| {
                        let loffset = usize::try_from(bin_first_window(bin, depth))
                            .ok()
                            .and_then(|w| windows.get(w).copied())
                            .unwrap_or(metadata.start);
                        (bin, Bin { loffset, chunks })
                    })
                    .collect();
                ReferenceIndex {
                    bins,
                    metadata: Some(metadata),
                }
            })
            .collect();
        if references.len() < reference_count {
            references.resize_with(reference_count, ReferenceIndex::default);
        }
        Index {
            min_shift: self.min_shift,
            depth,
            aux: Vec::new(),
            references,
            unplaced_unmapped_count: Some(self.unplaced_unmapped_count),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn vp(raw: u64) -> VirtualPosition {
        VirtualPosition::from_raw(raw)
    }

    #[test]
    fn deepening_keeps_the_span_of_every_bin() {
        let mut indexer = Indexer::new(14, 5).unwrap().set_max_depth(7);
        let intervals = [(0, 1), (16_384, 40_000), (1 << 20, 1 << 27), (0, 1 << 29)];
        for (i, &iv) in intervals.iter().enumerate() {
            let i = i as u64;
            indexer
                .add_record(0, Some(iv), true, Chunk::new(vp(i), vp(i + 1)))
                .unwrap();
        }
        indexer
            .add_record(
                0,
                Some((1 << 29, (1 << 29) + 1)),
                true,
                Chunk::new(vp(10), vp(11)),
            )
            .unwrap();
        assert_eq!(indexer.depth(), 6);
        let bins: Vec<u32> = indexer.references[0].bins.keys().copied().collect();
        let mut expected: Vec<u32> = intervals
            .iter()
            .chain([&(1 << 29, (1 << 29) + 1)])
            .map(|&(b, e)| reg2bin(b, e, 14, 6))
            .collect();
        expected.sort_unstable();
        expected.dedup();
        assert_eq!(bins, expected);
        let chunk = Chunk::new(vp(12), vp(13));
        assert!(
            indexer
                .add_record(0, Some((1 << 35, (1 << 35) + 1)), true, chunk)
                .is_err()
        );
        indexer
            .add_record(0, Some(((1 << 35) - 1, 1 << 35)), true, chunk)
            .unwrap();
        assert_eq!(indexer.depth(), 7);
    }

    #[test]
    fn fixed_depth_rejects_long_records() {
        let mut indexer = Indexer::new(14, 5).unwrap();
        let chunk = Chunk::new(vp(0), vp(1));
        let err = indexer
            .add_record(0, Some((1 << 29, (1 << 29) + 1)), true, chunk)
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(Indexer::new(14, 11).is_err());
    }

    #[test]
    fn builds_metadata_offsets_and_counts() {
        let mut indexer = Indexer::new(14, 5).unwrap();
        indexer
            .add_record(1, None, true, Chunk::new(vp(5), vp(10)))
            .unwrap();
        indexer
            .add_record(1, Some((100, 150)), true, Chunk::new(vp(10), vp(20)))
            .unwrap();
        indexer
            .add_record(1, Some((150, 150)), false, Chunk::new(vp(20), vp(30)))
            .unwrap();
        indexer
            .add_record(1, Some((40_000, 40_100)), true, Chunk::new(vp(30), vp(40)))
            .unwrap();
        indexer.add_unplaced_record();
        let index = indexer.build(3);
        assert_eq!(index.references.len(), 3);
        assert_eq!(index.references[0], ReferenceIndex::default());
        assert_eq!(index.unplaced_unmapped_count, Some(1));
        let r = &index.references[1];
        assert_eq!(
            r.metadata,
            Some(Metadata {
                start: vp(5),
                end: vp(40),
                mapped_record_count: 3,
                unmapped_record_count: 1,
            })
        );
        let first = &r.bins[&4681];
        assert_eq!(first.chunks, [Chunk::new(vp(10), vp(30))]);
        assert_eq!(first.loffset, vp(10));
        assert_eq!(r.bins[&4683].loffset, vp(30));
        assert_eq!(index.query_chunks(1, 0, 1), [Chunk::new(vp(10), vp(30))]);
        assert_eq!(
            index.query_chunks(1, 40_000, 40_001),
            [Chunk::new(vp(30), vp(40))]
        );
    }
}
