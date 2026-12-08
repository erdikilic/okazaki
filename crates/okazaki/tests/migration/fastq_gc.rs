use std::sync::atomic::{AtomicU64, Ordering};

use okazaki::fastq::ParallelReader;

fn fastq_gc(path: &std::path::Path) -> std::io::Result<(u64, u64)> {
    let bases = AtomicU64::new(0);
    let gc = AtomicU64::new(0);
    ParallelReader::from_path(path)?.par_for_each_batch(|batch| {
        let (mut lb, mut lg) = (0u64, 0u64);
        for rec in batch.iter() {
            lb += rec.len() as u64;
            lg += rec.gc_count() as u64;
        }
        bases.fetch_add(lb, Ordering::Relaxed);
        gc.fetch_add(lg, Ordering::Relaxed);
        Ok(())
    })?;
    Ok((bases.into_inner(), gc.into_inner()))
}
