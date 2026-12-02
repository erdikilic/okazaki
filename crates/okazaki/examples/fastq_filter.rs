//! Keeps the reads of a FASTQ file that reach a minimum length, in input order, filtering
//! batches in parallel.
//!
//! `cargo run --release --example fastq_filter -- <input|-> <output> <min_length> [threads]`
//!
//! The input may be plain, BGZF, gzip or (with the `zstd` feature) Zstandard; `-` reads standard
//! input. The output is compressed as its extension says (`.gz`, `.bgz`, `.zst`), with BGZF and
//! gzip output compressed on the worker threads.

use std::error::Error;
use std::num::NonZeroUsize;
use std::sync::Arc;

use okazaki::fastq::{ParallelReader, WriterBuilder, append_fastq_ascii};
use okazaki::rayon::ThreadPoolBuilder;

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let usage = "usage: fastq_filter <input|-> <output> <min_length> [threads]";
    let input = args.next().ok_or(usage)?;
    let output = args.next().ok_or(usage)?;
    let min_length: usize = args.next().ok_or(usage)?.parse()?;
    let threads: usize = args.next().map_or(Ok(8), |t| t.parse())?;
    let threads = NonZeroUsize::new(threads).ok_or("threads must be at least 1")?;

    let reader = if input == "-" {
        ParallelReader::from_reader(std::io::stdin())?
    } else {
        ParallelReader::from_path(&input)?
    };
    let pool = Arc::new(
        ThreadPoolBuilder::new()
            .num_threads(threads.get())
            .build()?,
    );
    let mut writer = WriterBuilder::new()
        .set_worker_count(threads)
        .build_from_path(&output)?;
    reader.par_transform_on_pool(&pool, &mut writer, |batch, out| {
        for rec in batch.iter().filter(|r| r.sequence().len() >= min_length) {
            append_fastq_ascii(out, rec.head(), rec.sequence(), rec.quality_scores());
        }
        Ok(())
    })?;
    writer.finish()?;
    Ok(())
}
