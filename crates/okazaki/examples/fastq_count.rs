//! Counts the reads and bases of a FASTQ file in parallel.
//!
//! `cargo run --release --example fastq_count -- reads.fastq.gz [threads]`
//!
//! Without a thread count, the reader uses one thread per available CPU.

use std::error::Error;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use okazaki::fastq::{ParallelReader, ZeroCopyBatch};
use okazaki::rayon::ThreadPoolBuilder;

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let path = args
        .next()
        .ok_or("usage: fastq_count <reads.fastq[.gz|.bgz|.zst]> [threads]")?;
    let threads: Option<usize> = args.next().map(|t| t.parse()).transpose()?;

    let (reads, bases) = (AtomicU64::new(0), AtomicU64::new(0));
    let count = |batch: &ZeroCopyBatch| {
        for rec in batch.iter() {
            reads.fetch_add(1, Ordering::Relaxed);
            bases.fetch_add(rec.sequence().len() as u64, Ordering::Relaxed);
        }
        Ok(())
    };
    let reader = ParallelReader::from_path(&path)?;
    match threads {
        Some(n) => {
            let pool = Arc::new(ThreadPoolBuilder::new().num_threads(n).build()?);
            reader.par_for_each_batch_on_pool(&pool, count)?;
        },
        None => reader.par_for_each_batch(count)?,
    }

    println!(
        "{path}: {} reads, {} bases",
        reads.into_inner(),
        bases.into_inner()
    );
    Ok(())
}
