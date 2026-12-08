//! FASTQ output files, plain or BGZF-compressed by file name, as `samtools fastq` writes them.

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::num::NonZeroUsize;
use std::path::Path;

use okazaki_bgzf::{AnyWriter, CompressionLevel, Writer as BgzfWriter, WriterBuilder};

use super::FILE_BUF;

/// Returns `true` if `path` names a compressed FASTQ file: it ends in `.gz`, `.bgz` or `.bgzf`,
/// the names `samtools fastq` compresses.
fn is_compressed_name(path: &Path) -> bool {
    let name = path
        .file_name()
        .map_or_else(String::new, |n| n.to_string_lossy().to_ascii_lowercase());
    name.ends_with(".gz") || name.ends_with(".bgz") || name.ends_with(".bgzf")
}

/// Creates a FASTQ output file at `path`: BGZF at `level` (on `worker_count` threads when set)
/// for a compressed name, plain text otherwise.
pub(crate) fn create(
    path: &Path,
    level: CompressionLevel,
    worker_count: Option<NonZeroUsize>,
) -> io::Result<AnyWriter<BufWriter<File>>> {
    let file = BufWriter::with_capacity(FILE_BUF, File::create(path)?);
    if !is_compressed_name(path) {
        return Ok(AnyWriter::Uncompressed(file));
    }
    Ok(match worker_count {
        Some(n) => AnyWriter::Multithreaded(
            WriterBuilder::new()
                .set_worker_count(n)
                .set_compression_level(level)
                .build_from_writer(file)?,
        ),
        None => AnyWriter::Single(BgzfWriter::with_level(file, level)),
    })
}

/// Finishes a file created by [`create`]: writes the BGZF end-of-file marker if compressed and
/// flushes the file.
pub(crate) fn finish(out: AnyWriter<BufWriter<File>>) -> io::Result<()> {
    out.finish()?.flush()
}
