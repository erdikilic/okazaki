//! FASTA, FASTQ and unaligned BAM reading and writing with format and compression detection,
//! paired and multi-file reading, and parallel processing.
//!
//! Every feature has three levels:
//!
//! - one-line shortcuts: [`open`], [`create`], [`open_paired`], [`open_interleaved`],
//!   [`open_multi`], [`create_paired`], [`par_map`], [`process_parallel`], [`stats`] and
//!   [`filter_by_names`];
//! - builders, [`ReaderBuilder`] and [`WriterBuilder`], for format, compression, threads, EOF
//!   checks, multi-line FASTQ, name checks and line width. Every shortcut is its builder with the
//!   defaults;
//! - fast paths: [`FastxReader::next_ref`], [`FastxReader::for_each_record`] and
//!   [`FastxReader::read_batch`] lend [`FastxRef`] views of the parser's buffers without copying;
//!   [`process_parallel`] runs a [`ParallelProcessor`] on worker threads, reading regular FASTQ
//!   files with `okazaki_fastq::ParallelReader`; [`par_map`] maps records on worker threads and
//!   yields the results in input order.
//!
//! The [`FastxIteratorExt`] adapters filter by length and mean quality, trim with a
//! [`TrimSpec`], group into chunks and subsample reads or read pairs (the same name hash as
//! `samtools view --subsample`); [`FastxRecord::extract_umi`] moves a UMI laid out by a
//! [`ReadStructure`] into the read name in `umi_tools`, fastp or SAM-tag style.
//!
//! Parsing and compression are those of `okazaki-fastq`, `okazaki-fasta` and `okazaki-bam`:
//! this module detects the input and dispatches to them.
//!
//! ```no_run
//! use okazaki::fastx;
//!
//! let mut out = fastx::create("long.fq.gz")?;
//! for rec in fastx::open("reads.fq.gz")? {
//!     let rec = rec?;
//!     if rec.len() >= 1000 && rec.mean_quality().unwrap_or(0.0) >= 10.0 {
//!         out.write_record(&rec)?;
//!     }
//! }
//! out.finish()?;
//! # Ok::<(), std::io::Error>(())
//! ```

mod adapters;
mod paired;
mod parallel;
mod reader;
mod record;
mod writer;

#[cfg(test)]
mod tests;

use std::io;
use std::path::Path;

pub use adapters::{
    Chunks, FastxItem, FastxIteratorExt, FilterLen, FilterQuality, Subsample, Subsampler, Trim,
    TrimSpec,
};
pub use okazaki_bgzf::CompressionLevel;
pub use okazaki_fastq::{Compression, EofBlockStatus};
pub use okazaki_seq::FastxStats;
pub use okazaki_seq::umi::{ReadStructure, UmiError, UmiExtractor, UmiStyle};
pub use paired::{InterleavedFastxReader, MultiFastxReader, PairedFastxReader};
pub use parallel::{ParMap, ParallelProcessor};
pub use reader::{FastxBatch, FastxBatchIter, FastxReader, FilterByNames, ReaderBuilder};
pub use record::{FastxRecord, FastxRef, normalize_read_id};
pub use writer::{FastxWriter, PairedFastxWriter, WriterBuilder};

/// Record format of FASTX input or output.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum FastxFormat {
    /// FASTA: `>` headers, sequences possibly wrapped over several lines, no qualities.
    Fasta,
    /// FASTQ: `@` headers with Phred+33 ASCII qualities.
    Fastq,
    /// BAM, usually unaligned (uBAM), read-only.
    ///
    /// Records are turned into reads as `samtools fastq` does by default: secondary and
    /// supplementary records are skipped, reverse-strand records are reverse-complemented with
    /// their qualities reversed, and `/1` or `/2` is appended to the name of a record with only
    /// `READ1` or only `READ2` set. A record without qualities has none (`qual()` is `None`),
    /// where `samtools fastq` writes a default quality.
    Bam,
}

/// Opens a FASTA, FASTQ or BAM file (`"-"` for standard input), detecting the format and the
/// compression (plain, gzip, BGZF, Zstandard), and returns a reader that is an [`Iterator`] of
/// owned records.
///
/// ```no_run
/// for rec in okazaki::fastx::open("reads.fq.gz")? {
///     let rec = rec?;
///     println!("{} {}", rec.id_str(), rec.len());
/// }
/// # Ok::<(), std::io::Error>(())
/// ```
///
/// # Errors
///
/// As for [`ReaderBuilder::build_from_path`].
pub fn open(path: impl AsRef<Path>) -> io::Result<FastxReader> {
    ReaderBuilder::new().build_from_path(path)
}

/// Creates a FASTA or FASTQ file (`"-"` for standard output), choosing the format and
/// compression from the file name; see [`WriterBuilder::build_from_path`].
///
/// # Errors
///
/// As for [`WriterBuilder::build_from_path`].
pub fn create(path: impl AsRef<Path>) -> io::Result<FastxWriter> {
    WriterBuilder::new().build_from_path(path)
}

/// Creates two files written in step (R1 and R2); see [`WriterBuilder::build_paired`].
///
/// # Errors
///
/// As for [`WriterBuilder::build_from_path`], for either file.
pub fn create_paired(r1: impl AsRef<Path>, r2: impl AsRef<Path>) -> io::Result<PairedFastxWriter> {
    WriterBuilder::new().build_paired(r1, r2)
}

/// Opens two files read in step (R1 and R2), checking record counts and mate names; see
/// [`ReaderBuilder::build_paired`].
///
/// # Errors
///
/// As for [`ReaderBuilder::build_from_path`], for either file.
pub fn open_paired(r1: impl AsRef<Path>, r2: impl AsRef<Path>) -> io::Result<PairedFastxReader> {
    ReaderBuilder::new().build_paired(r1, r2)
}

/// Opens a file whose records alternate between R1 and R2 (`"-"` for standard input); see
/// [`ReaderBuilder::build_interleaved`].
///
/// # Errors
///
/// As for [`ReaderBuilder::build_from_path`].
pub fn open_interleaved(path: impl AsRef<Path>) -> io::Result<InterleavedFastxReader> {
    ReaderBuilder::new().build_interleaved(path)
}

/// Opens files read in step (such as R1, R2, I1 and I2), checking record counts and read
/// names; see [`ReaderBuilder::build_multi`].
///
/// # Errors
///
/// As for [`ReaderBuilder::build_from_path`], for any file.
pub fn open_multi<P: AsRef<Path>>(
    paths: impl IntoIterator<Item = P>,
) -> io::Result<MultiFastxReader> {
    ReaderBuilder::new().build_multi(paths)
}

/// Runs `processor` over every record of `path` on `threads` worker threads (`0`: one per
/// available CPU); see [`ReaderBuilder::process_parallel`].
///
/// # Errors
///
/// As for [`ReaderBuilder::process_parallel`].
pub fn process_parallel<P: ParallelProcessor>(
    path: impl AsRef<Path>,
    threads: usize,
    processor: P,
) -> io::Result<P> {
    ReaderBuilder::new().process_parallel(path, threads, processor)
}

/// Maps every record of `path` with `f` on `threads` worker threads (`0`: one per available
/// CPU), yielding the results in input order; see [`FastxReader::par_map`].
///
/// # Errors
///
/// As for [`ReaderBuilder::build_from_path`].
pub fn par_map<T, F>(path: impl AsRef<Path>, threads: usize, f: F) -> io::Result<ParMap<T>>
where
    T: Send + 'static,
    F: Fn(FastxRecord) -> io::Result<T> + Send + Sync + 'static,
{
    ReaderBuilder::new().par_map(path, threads, f)
}

/// Computes summary statistics (count, bases, N50/L50, GC, Q20/Q30, histograms) of a FASTA,
/// FASTQ or BAM file on one thread per available CPU; see [`ReaderBuilder::stats`].
///
/// # Errors
///
/// As for [`ReaderBuilder::process_parallel`].
pub fn stats(path: impl AsRef<Path>) -> io::Result<FastxStats> {
    ReaderBuilder::new().stats(path, 0)
}

/// Opens `path` and keeps only the records whose identifier is in `ids`; see
/// [`FastxReader::filter_by_names`].
///
/// # Errors
///
/// As for [`ReaderBuilder::build_from_path`].
pub fn filter_by_names<S: AsRef<[u8]>>(
    path: impl AsRef<Path>,
    ids: impl IntoIterator<Item = S>,
) -> io::Result<FilterByNames> {
    Ok(open(path)?.filter_by_names(ids))
}
