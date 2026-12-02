//! Converts a VCF file (plain, BGZF or gzip) into BCF, building its CSI index while writing.
//!
//! `cargo run --release --features vcf --example vcf_to_bcf -- in.vcf.gz out.bcf`

use std::error::Error;

use okazaki::vcf::{Reader, Record, bcf};

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let usage = "usage: vcf_to_bcf <in.vcf[.gz]> <out.bcf>";
    let input = args.next().ok_or(usage)?;
    let output = args.next().ok_or(usage)?;

    let mut reader = Reader::from_path(&input)?;
    let header = reader.read_header()?;
    let mut writer = bcf::WriterBuilder::new()
        .set_index(true)
        .build_from_path(&output)?;
    writer.write_header(&header)?;
    let mut record = Record::default();
    while reader.read_record(&mut record)? {
        writer.write_record(&record)?;
    }
    let (_, index) = writer.finish_with_index()?;
    index.write_to_path(format!("{output}.csi"))?;
    Ok(())
}
