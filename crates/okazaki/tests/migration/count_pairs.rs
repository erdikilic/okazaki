use std::sync::atomic::{AtomicU64, Ordering};

use okazaki::fastq::PairedReader;

fn count_pairs(r1: &std::path::Path, r2: &std::path::Path) -> std::io::Result<u64> {
    let pairs = AtomicU64::new(0);
    PairedReader::from_paths(r1, r2)?
        .check_names(true)
        .par_for_each_batch(|batch| {
            pairs.fetch_add(batch.len() as u64, Ordering::Relaxed);
            Ok(())
        })?;
    Ok(pairs.into_inner())
}
