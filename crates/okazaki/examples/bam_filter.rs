//! Copies the reads of at least a minimum length from one BAM file to another, adding an `XL`
//! tag with each read's length, in the input order.
//!
//! `cargo run --release --example bam_filter -- in.bam out.bam [min_length] [threads]`

use std::error::Error;
use std::sync::Arc;

use okazaki::bam::{ReaderBuilder, RecordEditor};
use okazaki::bgzf::CompressionLevel;
use okazaki::rayon::ThreadPoolBuilder;
use okazaki::sam::{AuxValueBuf, Tag};

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let usage = "usage: bam_filter <in.bam> <out.bam> [min_length] [threads]";
    let input = args.next().ok_or(usage)?;
    let output = args.next().ok_or(usage)?;
    let min_length: usize = args.next().map_or(Ok(1_000), |n| n.parse())?;
    let threads = args.next().map_or(Ok(8), |t| t.parse())?;

    // BGZF decompression, the edits and the compression of the output share one pool: the
    // transform runs on the pool the reader was opened with.
    let pool = Arc::new(ThreadPoolBuilder::new().num_threads(threads).build()?);
    let mut reader = ReaderBuilder::new()
        .set_rayon_pool(pool)
        .build_from_path(&input)?;
    let header = reader.read_header()?;
    let out = std::fs::File::create(&output)?;
    reader.into_par_transform(&header, CompressionLevel::DEFAULT, out, |batch, framed| {
        for rec in batch.iter() {
            let len = rec.sequence_len();
            if len >= min_length {
                RecordEditor::new(rec)
                    .set_aux(Tag::new(b'X', b'L'), AuxValueBuf::Int32(len as i32))
                    .write_framed_into(framed)?;
            }
        }
        Ok(())
    })?;
    Ok(())
}
