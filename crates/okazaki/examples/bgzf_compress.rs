//! Compresses a file into BGZF on several threads, like `bgzip -@`.
//!
//! `cargo run --release --example bgzf_compress -- input output.gz [threads] [level]`

use std::error::Error;
use std::fs::File;
use std::io::{self, BufReader, BufWriter};
use std::num::NonZeroUsize;

use okazaki::bgzf::{CompressionLevel, WriterBuilder};

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let usage = "usage: bgzf_compress <input> <output.gz> [threads] [level]";
    let input = args.next().ok_or(usage)?;
    let output = args.next().ok_or(usage)?;
    let threads: usize = args.next().map_or(Ok(8), |t| t.parse())?;
    let threads = NonZeroUsize::new(threads).ok_or("threads must be at least 1")?;
    let level: u8 = args.next().map_or(Ok(6), |l| l.parse())?;
    let level = CompressionLevel::new(level).ok_or("compression level must be 0 to 12")?;

    let mut reader = BufReader::with_capacity(1 << 20, File::open(&input)?);
    let mut writer = WriterBuilder::new()
        .set_worker_count(threads)
        .set_compression_level(level)
        .build_from_writer(BufWriter::with_capacity(1 << 20, File::create(&output)?));
    io::copy(&mut reader, &mut writer)?;
    writer.finish()?;
    Ok(())
}
