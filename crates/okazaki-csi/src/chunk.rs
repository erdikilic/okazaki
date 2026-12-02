//! BGZF virtual-position ranges.

use okazaki_bgzf::VirtualPosition;

/// A contiguous range `[start, end)` of BGZF virtual positions holding whole records.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Chunk {
    /// Virtual position of the first byte of the range (inclusive).
    pub start: VirtualPosition,
    /// Virtual position one past the last byte of the range (exclusive).
    pub end: VirtualPosition,
}

impl Chunk {
    /// Creates the chunk `[start, end)`.
    pub const fn new(start: VirtualPosition, end: VirtualPosition) -> Self {
        Self { start, end }
    }
}

/// Sorts `chunks` by start position and merges overlapping or adjacent ones.
pub fn merge_chunks(mut chunks: Vec<Chunk>) -> Vec<Chunk> {
    chunks.sort_unstable();
    let mut merged: Vec<Chunk> = Vec::with_capacity(chunks.len());
    for c in chunks {
        match merged.last_mut() {
            Some(last) if c.start <= last.end => last.end = last.end.max(c.end),
            _ => merged.push(c),
        }
    }
    merged
}

/// Appends `[start, end)` to `chunks`, extending the last chunk when it ends at `start`.
pub(crate) fn push_chunk(chunks: &mut Vec<Chunk>, chunk: Chunk) {
    match chunks.last_mut() {
        Some(last) if last.end == chunk.start => last.end = chunk.end,
        _ => chunks.push(chunk),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn merges_overlapping_and_adjacent_chunks() {
        let c = |s, e| Chunk::new(VirtualPosition::from_raw(s), VirtualPosition::from_raw(e));
        assert_eq!(
            merge_chunks(vec![c(5, 7), c(2, 5), c(3, 4), c(9, 10)]),
            [c(2, 7), c(9, 10)]
        );
        assert!(merge_chunks(Vec::new()).is_empty());
        let mut chunks = vec![c(1, 2)];
        push_chunk(&mut chunks, c(2, 3));
        push_chunk(&mut chunks, c(4, 5));
        assert_eq!(chunks, [c(1, 3), c(4, 5)]);
    }
}
