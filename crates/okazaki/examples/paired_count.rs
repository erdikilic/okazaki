//! Counts the read pairs and bases of paired-end FASTQ files (R1 and R2) in parallel, checking
//! that the read names of every pair agree.
//!
//! `cargo run --release --example paired_count -- reads_R1.fastq.gz reads_R2.fastq.gz [threads]`

use std::error::Error;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use okazaki::fastq::PairedReader;
use okazaki::rayon::ThreadPoolBuilder;

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let usage = "usage: paired_count <R1.fastq[.gz]> <R2.fastq[.gz]> [threads]";
    let r1 = args.next().ok_or(usage)?;
    let r2 = args.next().ok_or(usage)?;
    let threads = args.next().map_or(Ok(8), |t| t.parse())?;

    let pool = Arc::new(ThreadPoolBuilder::new().num_threads(threads).build()?);
    let (pairs, bases) = (AtomicU64::new(0), AtomicU64::new(0));
    PairedReader::from_paths(&r1, &r2)?.par_for_each_batch_on_pool(&pool, |batch| {
        let mut n = 0u64;
        for (a, b) in batch.iter() {
            n += (a.sequence().len() + b.sequence().len()) as u64;
        }
        pairs.fetch_add(batch.len() as u64, Ordering::Relaxed);
        bases.fetch_add(n, Ordering::Relaxed);
        Ok(())
    })?;

    println!("{} pairs, {} bases", pairs.into_inner(), bases.into_inner());
    Ok(())
}
