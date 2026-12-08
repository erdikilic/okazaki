#![cfg_attr(docsrs, feature(doc_cfg))]
//! FASTQ reading and writing for plain, BGZF, gzip and Zstandard data. FASTA lives in the
//! `okazaki-fasta` crate.
//!
//! [`ParallelReader`] detects the compression of a file from its leading bytes and parses
//! records in parallel on a Rayon pool, borrowing them from the read or inflated buffers. Plain
//! gzip input is inflated in parallel with `okazaki_bgzf::parallel_gz`. FASTQ headers may carry
//! tab-delimited SAM auxiliary fields, parsed with the `okazaki-sam` aux parser. Qualities are
//! exposed as ASCII Phred+33; the [`simd`] kernels validate them and convert between Phred+33 and
//! raw Phred scores (`0..=93`).
//!
//! # Main types
//!
//! - [`ParallelReader`]: file or stream reader with compression detection.
//!   [`par_for_each_batch`](ParallelReader::par_for_each_batch) passes each [`ZeroCopyBatch`] to a
//!   callback in parallel; [`par_transform`](ParallelReader::par_transform) rewrites batches in
//!   parallel and writes the results in input order.
//! - [`Reader`]: streaming reader over any [`std::io::Read`], filling a [`Record`] or a
//!   [`RecordBatch`]; [`Reader::from_compressed`] and [`ReaderBuilder`] decode compressed streams
//!   such as `stdin`.
//! - [`PairedReader`]: paired-end R1/R2 files read in step, with [`PairedBatch`]es of mates
//!   processed in parallel, or pair by pair with [`Pairs`].
//! - [`MultiReader`]: `N`-way synchronized FASTQ files (such as `I1 + R1 + R2`), read sequentially
//!   with [`MultiRecords`] or in parallel with [`MultiBatch`].
//! - [`RecordRef`] / [`Record`]: borrowed and owned FASTQ records.
//! - [`Writer`] and [`WriterBuilder`]: FASTQ output, plain or compressed as BGZF (on one or several
//!   threads), gzip or Zstandard, with the formatting functions [`append_fastq_ascii`],
//!   [`append_fastq_phred`], and [`append_fastq_segment_phred`].
//! - [`ParseError`]: the position and kind of a malformed record, carried by the
//!   [`std::io::Error`]s of the readers.
//! - `async::Reader`, `async::Writer`, `async::WriterBuilder`: asynchronous FASTQ reading and
//!   writing on Tokio (feature `async`).
//!
//! # Threads
//!
//! - [`ParallelReader::par_for_each_batch`] and [`ParallelReader::par_transform`] decompress, parse
//!   and process on a pool with one thread per available CPU created for the call; their `_on_pool`
//!   forms take a shared `&Arc<ThreadPool>` instead. BGZF is inflated on the pool, and plain gzip
//!   files of at least 64 MiB are inflated in parallel on pools of two or more threads.
//! - [`PairedReader::par_for_each_batch`] and its `_on_pool` form read both files of a pair on
//!   their own threads and process the pairs on the pool.
//! - [`Reader`] parses on the calling thread; [`ReaderBuilder::set_worker_count`] moves
//!   decompression to other threads.
//! - [`WriterBuilder::set_worker_count`] compresses BGZF and gzip output on several threads.
//!
//! [`rayon`] is re-exported to build pools with the version this crate uses.
//!
//! # Examples
//!
//! ## Read and write
//!
//! ```
//! use std::io::Cursor;
//!
//! use okazaki_fastq::{Reader, Record, Writer};
//!
//! let input = b"@r1 sample=a\nACGT\n+\nII#I\n@r2\nGGC\n+\n!!5\n";
//! let mut reader = Reader::new(Cursor::new(&input[..]));
//! let mut writer = Writer::new(Vec::new());
//! let mut record = Record::default();
//! let mut phred = Vec::new();
//!
//! while reader.read_record(&mut record)? {
//!     let rec = record.as_ref();
//!     rec.decode_quality_scores_into(&mut phred)
//!         .expect("valid Phred+33 qualities");
//!     writer.write_record_phred(rec.id(), rec.sequence(), &phred)?;
//! }
//!
//! let out = writer.finish()?;
//! assert_eq!(out, b"@r1\nACGT\n+\nII#I\n@r2\nGGC\n+\n!!5\n");
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Read compressed input
//!
//! [`Reader::from_path`] and [`Reader::from_compressed`] detect plain, BGZF, gzip and Zstandard
//! input from its first bytes; the input need not be seekable, so `stdin` works too.
//!
//! ```
//! use okazaki_fastq::{Compression, CompressionLevel, Reader, RecordRef, WriterBuilder};
//!
//! let mut writer = WriterBuilder::new()
//!     .set_compression(Compression::Gzip)
//!     .set_compression_level(CompressionLevel::FAST)
//!     .build_from_writer(Vec::new())?;
//! writer.write_record(RecordRef::new(b"r1", b"ACGT", b"IIII"))?;
//! let gzip = writer.finish()?;
//!
//! let mut reader = Reader::from_compressed(std::io::Cursor::new(gzip))?;
//! assert_eq!(reader.compression(), Some(Compression::Gzip));
//! let record = reader.records().next().unwrap()?;
//! assert_eq!(record.as_ref().sequence(), b"ACGT");
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Count reads in parallel
//!
//! ```
//! use std::sync::atomic::{AtomicU64, Ordering};
//!
//! use okazaki_fastq::{CompressionLevel, ParallelReader, RecordRef, WriterBuilder};
//!
//! let path = std::env::temp_dir().join(format!("okazaki-fastq-doc-{}.fq.gz", std::process::id()));
//! // BGZF, which is valid gzip, from the `.gz` extension.
//! let mut writer = WriterBuilder::new()
//!     .set_compression_level(CompressionLevel::FAST)
//!     .build_from_path(&path)?;
//! for i in 0..1000 {
//!     writer.write_record(RecordRef::new(format!("r{i}").as_bytes(), b"ACGT", b"IIII"))?;
//! }
//! writer.finish()?;
//!
//! // Decompression, parsing and the callback run on a pool created for the call.
//! let (reads, bases) = (AtomicU64::new(0), AtomicU64::new(0));
//! ParallelReader::from_path(&path)?.par_for_each_batch(|batch| {
//!     for record in batch.iter() {
//!         bases.fetch_add(record.sequence().len() as u64, Ordering::Relaxed);
//!     }
//!     reads.fetch_add(batch.len() as u64, Ordering::Relaxed);
//!     Ok(())
//! })?;
//! assert_eq!(reads.into_inner(), 1000);
//! assert_eq!(bases.into_inner(), 4000);
//! # std::fs::remove_file(&path)?;
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Share one thread pool
//!
//! ```
//! use std::sync::Arc;
//! use std::sync::atomic::{AtomicU64, Ordering};
//!
//! use okazaki_fastq::{ParallelReader, rayon};
//!
//! let path =
//!     std::env::temp_dir().join(format!("okazaki-fastq-doc-{}-pool.fq", std::process::id()));
//! std::fs::write(&path, b"@r1\nACGT\n+\nIIII\n@r2\nGGCC\n+\nIIII\n")?;
//!
//! let pool = rayon::ThreadPoolBuilder::new()
//!     .num_threads(4)
//!     .build()
//!     .map_err(std::io::Error::other)?;
//! let pool = Arc::new(pool);
//!
//! let gc = AtomicU64::new(0);
//! ParallelReader::from_path(&path)?.par_for_each_batch_on_pool(&pool, |batch| {
//!     let n: usize = batch.iter().map(|record| record.gc_count()).sum();
//!     gc.fetch_add(n as u64, Ordering::Relaxed);
//!     Ok(())
//! })?;
//! assert_eq!(gc.into_inner(), 6);
//! # std::fs::remove_file(&path)?;
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Filter in parallel and write in input order
//!
//! [`ParallelReader::par_transform`] passes each batch to the callback in parallel and writes
//! the text it appends in input order. Here the output is BGZF compressed on several threads.
//!
//! ```
//! use std::num::NonZeroUsize;
//!
//! use okazaki_fastq::{Compression, ParallelReader, Reader, WriterBuilder, append_fastq_ascii};
//!
//! let dir = std::env::temp_dir();
//! let input = dir.join(format!(
//!     "okazaki-fastq-doc-{}-filter.fq",
//!     std::process::id()
//! ));
//! let output = dir.join(format!(
//!     "okazaki-fastq-doc-{}-filter.fq.bgz",
//!     std::process::id()
//! ));
//! let mut text = Vec::new();
//! for i in 0..1000 {
//!     let sequence: &[u8] = if i % 4 == 0 { b"NNNN" } else { b"ACGT" };
//!     append_fastq_ascii(&mut text, format!("r{i}").as_bytes(), sequence, b"IIII");
//! }
//! std::fs::write(&input, text)?;
//!
//! let mut writer = WriterBuilder::new()
//!     .set_compression(Compression::Bgzf)
//!     .set_worker_count(NonZeroUsize::new(4).unwrap())
//!     .build_from_path(&output)?;
//! ParallelReader::from_path(&input)?.par_transform(&mut writer, |batch, out| {
//!     for record in batch.iter() {
//!         if !record.sequence().contains(&b'N') {
//!             append_fastq_ascii(
//!                 out,
//!                 record.head(),
//!                 record.sequence(),
//!                 record.quality_scores(),
//!             );
//!         }
//!     }
//!     Ok(())
//! })?;
//! writer.finish()?;
//!
//! let ids: Vec<Vec<u8>> = Reader::from_path(&output)?
//!     .records()
//!     .map(|r| r.map(|record| record.as_ref().id().to_vec()))
//!     .collect::<std::io::Result<_>>()?;
//! assert_eq!(ids.len(), 750);
//! assert_eq!(ids[..3], [b"r1".to_vec(), b"r2".to_vec(), b"r3".to_vec()]);
//! # std::fs::remove_file(&input)?;
//! # std::fs::remove_file(&output)?;
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Read paired-end files
//!
//! ```
//! use std::sync::atomic::{AtomicU64, Ordering};
//!
//! use okazaki_fastq::{PairedReader, Record};
//!
//! let dir = std::env::temp_dir();
//! let r1 = dir.join(format!("okazaki-fastq-doc-{}_R1.fq", std::process::id()));
//! let r2 = dir.join(format!("okazaki-fastq-doc-{}_R2.fq", std::process::id()));
//! std::fs::write(&r1, b"@a/1\nACGT\n+\nIIII\n@b/1\nGG\n+\nII\n")?;
//! std::fs::write(&r2, b"@a/2\nTTTT\n+\nIIII\n@b/2\nCC\n+\nII\n")?;
//! let reader = PairedReader::from_paths(&r1, &r2)?;
//!
//! // In parallel, on a pool created for the call.
//! let pairs = AtomicU64::new(0);
//! reader.par_for_each_batch(|batch| {
//!     for (m1, m2) in batch.iter() {
//!         assert_eq!(m1.sequence().len(), m2.sequence().len());
//!     }
//!     pairs.fetch_add(batch.len() as u64, Ordering::Relaxed);
//!     Ok(())
//! })?;
//! assert_eq!(pairs.into_inner(), 2);
//!
//! // Pair by pair, on the calling thread.
//! let (mut m1, mut m2) = (Record::default(), Record::default());
//! let mut pairs = reader.pairs()?;
//! assert!(pairs.read_pair(&mut m1, &mut m2)?);
//! assert_eq!(
//!     (m1.as_ref().id(), m2.as_ref().id()),
//!     (&b"a/1"[..], &b"a/2"[..])
//! );
//! # std::fs::remove_file(&r1)?;
//! # std::fs::remove_file(&r2)?;
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Read and write asynchronously
//!
//! ```
//! # #[cfg(feature = "async")]
//! # #[tokio::main(flavor = "current_thread")]
//! # async fn main() -> std::io::Result<()> {
//! use okazaki_fastq::r#async::{Reader, WriterBuilder};
//! use okazaki_fastq::{Compression, CompressionLevel, Record, RecordRef};
//!
//! let mut writer = WriterBuilder::new()
//!     .set_compression(Compression::Bgzf)
//!     .set_compression_level(CompressionLevel::FAST)
//!     .build_from_writer(Vec::new())?;
//! writer
//!     .write_record(RecordRef::new(b"r1", b"ACGT", b"IIII"))
//!     .await?;
//! let bgzf = writer.finish().await?;
//!
//! let mut reader = Reader::from_compressed(std::io::Cursor::new(bgzf)).await?;
//! let mut record = Record::default();
//! assert!(reader.read_record(&mut record).await?);
//! assert_eq!(record.as_ref().sequence(), b"ACGT");
//! # Ok(())
//! # }
//! # #[cfg(not(feature = "async"))]
//! # fn main() {}
//! ```
//!
//! # Errors
//!
//! Every fallible function returns [`std::io::Error`]. Malformed FASTQ is reported with kind
//! [`InvalidData`](std::io::ErrorKind::InvalidData), or
//! [`UnexpectedEof`](std::io::ErrorKind::UnexpectedEof) for a truncated record, and carries a
//! [`ParseError`] naming the record, line and read; corrupt compressed data is reported with kind
//! `InvalidData` or `UnexpectedEof` by the decoder.
//!
//! Every reader has a faster mode for trusted input, `set_scan_quality_lines(false)`, which takes
//! each quality as the sequence-length bytes after the `+` line. It reads valid input into the
//! same records and accepts some malformed input; see [`Reader::set_scan_quality_lines`].
//!
//! # Feature flags
//!
//! - `libdeflate` (default): BGZF compression and decompression with the libdeflate C library
//!   (compression levels 0 to 12).
//! - `zlib-rs`: BGZF compression and decompression with the pure-Rust `zlib-rs` codec (levels 0 to
//!   9), used when `libdeflate` is disabled. With `default-features = false`, enable `libdeflate`
//!   or `zlib-rs`; without either the build fails with an error naming both.
//! - `async`: enables the `async` module, an asynchronous FASTQ reader and writer on Tokio for
//!   plain, BGZF, gzip and (with `zstd`) Zstandard input. Not supported on `wasm32`.
//! - `zstd`: reads and writes Zstandard-compressed FASTQ (`.fastq.zst`) through the `zstd` crate.
//!   Zstandard input is detected with or without this feature; without it, reading or writing it
//!   fails with [`std::io::ErrorKind::Unsupported`].
//!
//! The parallel gzip decoder (`okazaki_bgzf::parallel_gz`, feature `parallel-gz` of
//! `okazaki-bgzf`) is always enabled and runs on Rayon. Plain gzip is decoded in pure Rust
//! whichever BGZF codec is selected: in parallel by that decoder, and on one thread (small pools,
//! small files and streams) by `okazaki_bgzf::gz::Reader`, which uses the `sirocco` inflater.

#[cfg(feature = "async")]
pub mod r#async;
mod error;
mod multi;
mod paired;
mod parallel;
mod reader;
mod record;
mod scan;
pub mod simd;
mod writer;

pub use error::{ParseError, ParseErrorKind};
pub use multi::{MultiBatch, MultiReader, MultiRecords};
pub use okazaki_bgzf::{CompressionLevel, EofBlockStatus};
pub use paired::{PairedBatch, PairedReader, Pairs};
pub use parallel::{ParallelReader, ZeroCopyBatch};
pub use rayon;
pub use reader::{Compression, Reader, ReaderBuilder, RecordBatch, Records, detect_compression};
pub use record::{Record, RecordRef};
pub use writer::{
    Writer, WriterBuilder, append_fastq_ascii, append_fastq_phred, append_fastq_segment_phred,
};
