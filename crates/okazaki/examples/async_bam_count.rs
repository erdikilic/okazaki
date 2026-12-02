//! Counts the records of a BAM file with the asynchronous reader on Tokio.
//!
//! `cargo run --release --features async --example async_bam_count -- in.bam`

use std::error::Error;

use okazaki::bam;
use okazaki::bam::r#async::Reader;

#[tokio::main(flavor = "current_thread")]
async fn main() -> Result<(), Box<dyn Error>> {
    let path = std::env::args()
        .nth(1)
        .ok_or("usage: async_bam_count <in.bam>")?;
    let mut reader = Reader::new(tokio::fs::File::open(&path).await?);
    let header = reader.read_header().await?;
    let mut record = bam::Record::default();
    let mut n = 0u64;
    while reader.read_record(&mut record).await? {
        n += 1;
    }
    println!("{n} records on {} references", header.references().len());
    Ok(())
}
