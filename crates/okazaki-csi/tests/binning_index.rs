//! Queries through the `BinningIndex` trait object, as the indexed readers use them.

use okazaki_bgzf::VirtualPosition;
use okazaki_csi::{BinningIndex, Chunk, Index, Indexer};

fn vp(raw: u64) -> VirtualPosition {
    VirtualPosition::from_raw(raw)
}

fn query(index: &dyn BinningIndex, reference_id: usize, start: u64, end: u64) -> Vec<Chunk> {
    index.query_chunks(reference_id, start, end)
}

#[test]
fn built_index_answers_through_the_trait() -> std::io::Result<()> {
    let mut indexer = Indexer::new(14, 5)?;
    let mut offset = 0;
    for (reference_id, start) in [(0, 10), (0, 1_000_000), (1, 5)] {
        let chunk = Chunk::new(vp(offset), vp(offset + 100));
        indexer.add_record(reference_id, Some((start, start + 50)), true, chunk)?;
        offset += 100;
    }
    indexer.add_unplaced_record();
    let index = indexer.build(2);

    let mut bytes = Vec::new();
    index.write(&mut bytes)?;
    let index: Box<dyn BinningIndex> = Box::new(Index::read(bytes.as_slice())?);
    assert_eq!(query(&*index, 0, 0, 20), [Chunk::new(vp(0), vp(100))]);
    assert_eq!(
        query(&*index, 0, 999_999, 1_000_001),
        [Chunk::new(vp(100), vp(200))]
    );
    assert_eq!(
        query(&*index, 1, 0, 1 << 29),
        [Chunk::new(vp(200), vp(300))]
    );
    assert!(query(&*index, 2, 0, 10).is_empty());
    assert_eq!(index.last_placed_record_end(), Some(vp(300)));
    assert_eq!(index.unplaced_unmapped_count(), Some(1));
    Ok(())
}
