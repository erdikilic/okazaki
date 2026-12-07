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
    /// Disjoint inclusive `2^min_shift`-base window intervals mapped from start window to
    /// `(end_window, first_chunk_start)`.
    windows: BTreeMap<u64, (u64, VirtualPosition)>,
    metadata: Option<Metadata>,
}

impl ReferenceBuilder {
    fn record_windows(&mut self, first: u64, last: u64, pos: VirtualPosition) {
        let mut cursor = first;
        if let Some((_, &(end, _))) = self.windows.range(..=first).next_back()
            && end >= first
        {
            if end >= last {
                return;
            }
            cursor = end + 1;
        }
        if self.windows.range(cursor..=last).next().is_none() {
            self.windows.insert(cursor, (last, pos));
            return;
        }
        let mut gaps = Vec::new();
        let mut covered_to_end = false;
        for (&start, &(end, _)) in self.windows.range(cursor..=last) {
            if cursor < start {
                gaps.push((cursor, start - 1));
            }
            if end >= last {
                covered_to_end = true;
                break;
            }
            cursor = end + 1;
        }
        if !covered_to_end && cursor <= last {
            gaps.push((cursor, last));
        }
        for (start, end) in gaps {
            self.windows.insert(start, (end, pos));
        }
    }

    fn window_offset(
        windows: &BTreeMap<u64, (u64, VirtualPosition)>,
        window: u64,
        fallback: VirtualPosition,
    ) -> VirtualPosition {
        windows
            .range(..=window)
            .next_back()
            .map_or(fallback, |(_, &(_, pos))| pos)
    }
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
    /// Builders by reference ID, kept sparse so that a large ID costs nothing until `build`.
    references: BTreeMap<usize, ReferenceBuilder>,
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
            references: BTreeMap::new(),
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
    /// Returns [`io::ErrorKind::InvalidInput`] if `reference_id` exceeds the CSI reference count
    /// limit (`i32::MAX`), or [`io::ErrorKind::InvalidData`] if the interval ends beyond the
    /// coordinate range of the largest allowed depth. Neither error mutates the indexer.
    pub fn add_record(
        &mut self,
        reference_id: usize,
        interval: Option<(u64, u64)>,
        mapped: bool,
        chunk: Chunk,
    ) -> io::Result<()> {
        if reference_id >= i32::MAX as usize {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("reference ID {reference_id} exceeds the CSI limit"),
            ));
        }
        let interval = interval.map(|(beg, end)| (beg, end.max(beg.saturating_add(1))));
        let mut target_depth = self.depth;
        if let Some((beg, end)) = interval {
            while end > max_position(self.min_shift, target_depth) {
                let next_depth = target_depth.saturating_add(1);
                if target_depth >= self.max_depth
                    || check_parameters(self.min_shift, next_depth).is_err()
                {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "record [{beg}, {end}) on reference {reference_id} exceeds the CSI \
                             coordinate limit of {} for min_shift={}, depth={}",
                            max_position(self.min_shift, target_depth),
                            self.min_shift,
                            target_depth
                        ),
                    ));
                }
                target_depth = next_depth;
            }
        }
        while self.depth < target_depth {
            self.deepen();
        }
        let reference = self.references.entry(reference_id).or_default();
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
        let first = beg >> self.min_shift;
        let last = (end - 1) >> self.min_shift;
        reference.record_windows(first, last, chunk.start);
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
        for reference in self.references.values_mut() {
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
        for reference in self.references.values_mut() {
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
        let count = self
            .references
            .last_key_value()
            .map_or(0, |(&id, _)| id + 1)
            .max(reference_count);
        let mut references: Vec<ReferenceIndex> = Vec::with_capacity(count);
        for (id, r) in self.references {
            references.resize_with(id, ReferenceIndex::default);
            let ReferenceBuilder {
                bins,
                windows,
                metadata,
            } = r;
            let Some(metadata) = metadata else {
                references.push(ReferenceIndex::default());
                continue;
            };
            let bins = bins
                .into_iter()
                .map(|(bin, chunks)| {
                    let loffset = ReferenceBuilder::window_offset(
                        &windows,
                        bin_first_window(bin, depth),
                        metadata.start,
                    );
                    (bin, Bin { loffset, chunks })
                })
                .collect();
            references.push(ReferenceIndex {
                bins,
                metadata: Some(metadata),
            });
        }
        references.resize_with(count, ReferenceIndex::default);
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
        let bins: Vec<u32> = indexer.references[&0].bins.keys().copied().collect();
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
        assert_eq!(indexer.depth(), 6);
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
    fn large_reference_ids_are_stored_sparsely() {
        let mut indexer = Indexer::new(14, 5).unwrap();
        let chunk = Chunk {
            start: vp(0),
            end: vp(10),
        };
        indexer
            .add_record(2_000_000_000, Some((0, 10)), true, chunk)
            .unwrap();
        assert_eq!(indexer.references.len(), 1);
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

    #[test]
    fn sparse_high_coordinates_use_sparse_windows() {
        let mut indexer = Indexer::new(14, 10).unwrap();
        let high = (1u64 << 43) + 123;
        indexer
            .add_record(0, Some((10, 20)), true, Chunk::new(vp(10), vp(20)))
            .unwrap();
        indexer
            .add_record(0, Some((high, high + 50)), true, Chunk::new(vp(20), vp(30)))
            .unwrap();
        let index = indexer.build(1);
        assert_eq!(
            index.query_chunks(0, high, high + 1),
            [Chunk::new(vp(20), vp(30))]
        );
        let high_bin = reg2bin(high, high + 50, 14, 10);
        assert_eq!(index.references[0].bins[&high_bin].loffset, vp(20));

        let mut fine = Indexer::new(0, 10).unwrap();
        let span = 1u64 << 29;
        fine.add_record(0, Some((0, span)), true, Chunk::new(vp(5), vp(15)))
            .unwrap();
        fine.add_record(
            0,
            Some((span + 100, span + 101)),
            true,
            Chunk::new(vp(15), vp(25)),
        )
        .unwrap();
        let fine_index = fine.build(1);
        let bin = reg2bin(span + 100, span + 101, 0, 10);
        assert_eq!(fine_index.references[0].bins[&bin].loffset, vp(15));
        assert_eq!(
            fine_index.query_chunks(0, span + 100, span + 101),
            [Chunk::new(vp(15), vp(25))]
        );
    }

    #[test]
    fn sparse_windows_match_dense_linear_offsets() {
        let min_shift = 4u8;
        let depth = 5u8;
        let records = [
            (None, Chunk::new(vp(1), vp(2))),
            (Some((64, 128)), Chunk::new(vp(10), vp(20))),
            (Some((32, 160)), Chunk::new(vp(20), vp(30))),
            (Some((400, 410)), Chunk::new(vp(30), vp(40))),
            (Some((80, 90)), Chunk::new(vp(40), vp(50))),
            (Some((200, 600)), Chunk::new(vp(50), vp(60))),
        ];
        let mut indexer = Indexer::new(min_shift, depth).unwrap();
        let mut dense: Vec<Option<VirtualPosition>> = Vec::new();
        for &(iv, chunk) in &records {
            indexer.add_record(0, iv, true, chunk).unwrap();
            if let Some((beg, end)) = iv {
                let first = (beg >> min_shift) as usize;
                let last = ((end - 1) >> min_shift) as usize;
                if dense.len() <= last {
                    dense.resize(last + 1, None);
                }
                for w in &mut dense[first..=last] {
                    w.get_or_insert(chunk.start);
                }
            }
        }
        let mut prev = vp(1);
        let filled: Vec<VirtualPosition> = dense
            .iter()
            .map(|w| {
                prev = w.unwrap_or(prev);
                prev
            })
            .collect();
        let index = indexer.build(1);
        for (&bin, b) in &index.references[0].bins {
            let w = bin_first_window(bin, depth) as usize;
            let expected = filled.get(w).copied().unwrap_or(vp(1));
            assert_eq!(b.loffset, expected, "bin {bin}, window {w}");
        }
    }

    #[test]
    fn rejects_out_of_range_reference_id() {
        let mut indexer = Indexer::new(14, 5).unwrap().set_max_depth(7);
        let chunk = Chunk::new(vp(0), vp(10));
        for bad_ref in [i32::MAX as usize, usize::MAX] {
            let err = indexer
                .add_record(bad_ref, Some((1 << 29, (1 << 29) + 1)), true, chunk)
                .unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
        }
        assert_eq!(indexer.depth(), 5);
        assert!(indexer.references.is_empty());
    }

    #[test]
    fn rejected_out_of_range_record_does_not_mutate_indexer() {
        let mut indexer = Indexer::new(14, 5).unwrap().set_max_depth(7);
        indexer
            .add_record(0, Some((100, 200)), true, Chunk::new(vp(0), vp(10)))
            .unwrap();
        let bins_before = indexer.references[&0].bins.clone();
        let err = indexer
            .add_record(
                0,
                Some((1 << 35, (1 << 35) + 1)),
                true,
                Chunk::new(vp(10), vp(20)),
            )
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert_eq!(indexer.depth(), 5);
        assert_eq!(indexer.references[&0].bins, bins_before);
        assert_eq!(indexer.references[&0].metadata.unwrap().end, vp(10));
    }
}
