//! Prints the names and positions of the reads that overlap a region of a coordinate-sorted,
//! indexed BAM file.
//!
//! `cargo run --release --example bam_region -- in.bam in.bam.bai chr1:10,001-20,000`

use std::error::Error;

use okazaki::bam::IndexedReader;
use okazaki::core::Region;

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let usage = "usage: bam_region <in.bam> <in.bam.bai> <region>";
    let (bam, bai) = (args.next().ok_or(usage)?, args.next().ok_or(usage)?);
    let region = args.next().ok_or(usage)?;

    let mut reader = IndexedReader::from_paths(&bam, &bai)?;
    let header = reader.read_header()?;
    // Resolving against the header accepts reference names that contain `:`.
    let region = Region::parse_with(&region, |name| {
        header
            .references()
            .iter()
            .any(|r| r.name == name.as_bytes())
    })?;
    for record in reader.query(&region)? {
        let record = record?;
        let rec = record.as_ref();
        println!(
            "{}\t{}",
            String::from_utf8_lossy(rec.name().unwrap_or(b"*")),
            rec.alignment_start().unwrap_or(0)
        );
    }
    Ok(())
}
