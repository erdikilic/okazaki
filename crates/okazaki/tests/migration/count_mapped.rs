use std::num::NonZeroUsize;
use std::sync::atomic::{AtomicU64, Ordering};

use okazaki::bam::ReaderBuilder;

fn count_mapped(path: &std::path::Path) -> std::io::Result<u64> {
    let mut reader = ReaderBuilder::new()
        .set_worker_count(NonZeroUsize::new(8).unwrap())
        .build_from_path(path)?;
    reader.read_header()?;
    let mapped = AtomicU64::new(0);
    reader.into_par_for_each_zero_copy(|batch| {
        let mut local = 0u64;
        for rec in batch.iter() {
            if !rec.flags().is_unmapped() && rec.mapping_quality().is_some_and(|q| q >= 30) {
                local += 1;
            }
        }
        mapped.fetch_add(local, Ordering::Relaxed);
        Ok(())
    })?;
    Ok(mapped.into_inner())
}
