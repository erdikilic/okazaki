#![cfg_attr(docsrs, feature(doc_cfg))]
//! BAM v1 reading and writing with multithreaded BGZF compression and decompression, parallel
//! record processing on Rayon thread pools, BAI and CSI indexing, and region queries.
//!
//! Records are kept in their binary BAM encoding: [`RecordRef`] is a borrowed view over the
//! raw bytes of one record and [`Record`] owns them; fields are decoded when accessed.
//! Alignment positions are 1-based ([`RecordRef::alignment_start`],
//! [`RecordRef::mate_alignment_start`], [`RecordRef::alignment_end`]) and the `raw_*`
//! accessors return the stored 0-based values. Reference IDs are 0-based indexes into the
//! header's reference list, base qualities are raw Phred scores (no +33 offset), and sequences
//! are stored with the 4-bit BAM base encoding. Header, flag, CIGAR and auxiliary field types
//! come from `okazaki-sam`.
//!
//! # Main types
//!
//! - [`Reader`]: reads the BAM header and then records one at a time ([`Reader::read_record`],
//!   [`Reader::records`]), in [`RecordBatch`] arenas, or in parallel on a Rayon pool
//!   ([`Reader::par_for_each_batch`], [`Reader::into_par_for_each_zero_copy`] with
//!   [`ZeroCopyBatch`]es, and [`Reader::into_par_transform`], which writes the rewritten records in
//!   input order).
//! - [`Writer`] and [`write_header`]: write the BAM header and records, compressed on the calling
//!   thread or on several threads.
//! - [`ReaderBuilder`] and [`WriterBuilder`]: readers that inflate on several threads or on a
//!   shared Rayon pool, and writers with a compression level, compression threads or an index built
//!   while writing.
//! - [`RecordBuilder`]: encodes a record from individual fields, from a SAM record
//!   ([`RecordBuilder::from_sam_record`]) or from a record to change
//!   ([`RecordBuilder::from_record`]).
//! - [`RecordEditor`]: copies a record while replacing core fields (name, flags, position, CIGAR,
//!   mate fields, SEQ and QUAL, ...), slicing SEQ/QUAL, soft- or hard-clipping either end of the
//!   alignment ([`ClipMode`]), and editing auxiliary fields, without decoding unedited fields.
//! - [`RecordRef::to_sam_record`] decodes a record into an owned `okazaki_sam::Record`, and records
//!   implement `okazaki_sam::FormatSam`, so `okazaki_sam::Writer::write_alignment_record` writes
//!   them as SAM text.
//! - [`bai::Index`], [`csi::Index`] and [`IndexedReader`]: read, build and write `.bai` and `.csi`
//!   indexes, query records overlapping one [`Region`] ([`IndexedReader::query`]) or the union of
//!   several regions ([`IndexedReader::query_regions`], [`MultiQuery`]), and read the unplaced
//!   unmapped records. CSI indexes support references longer than `2^29` bases; the CSI type comes
//!   from `okazaki-csi`. [`WriterBuilder::set_index_format`] builds either index while writing.
//! - [`open`]: opens a BAM file and reads its header in one call.
//! - [`ubam`]: unaligned BAM workflows matching samtools: BAM to FASTQ ([`bam_to_fastq`], `samtools
//!   fastq`), FASTQ to uBAM ([`fastq_to_ubam`], `samtools import`), copying uBAM tags onto aligned
//!   records ([`copy_tags`]), and splitting by read group or tag ([`split_by_tag`], `samtools
//!   split`), each with a builder.
//! - [`RecordFilter`]: selection by flags and MAPQ as `samtools view -f/-F/-q`, used by
//!   [`IndexedReader::count`].
//! - [`md_nm`] and [`compute_md_nm`]: `MD`/`NM` auxiliary tag computation against a reference.
//! - [`pileup`], [`Pileup`], and [`per_base_depth`]: streaming coordinate-sorted pileup and
//!   difference-array per-base coverage calculation.
//! - [`base_mods`]: SAMtags `MM`/`ML` base modification decoding (re-exported from `okazaki-sam`).
//! - [`simd`]: 4-bit sequence packing, unpacking, slicing and GC counting.
//! - `async::Reader`, `async::Writer`, `async::IndexedReader`: asynchronous BAM reading, writing
//!   and region queries on Tokio (feature `async`).
//!
//! # Threads
//!
//! The constructor or builder chooses where BGZF blocks are inflated or compressed:
//!
//! - [`Reader::new`] and [`Reader::from_path`] inflate on the calling thread.
//! - A reader built by [`ReaderBuilder`] inflates on dedicated background threads
//!   ([`ReaderBuilder::set_worker_count`], one per available CPU by default), or on a shared
//!   [`rayon::ThreadPool`] ([`ReaderBuilder::set_rayon_pool`]); the `into_par_*` methods of such a
//!   reader then run on the same pool, so decompression and record processing share its threads.
//! - [`Reader::from_decompressed`] reads any decompressed stream, such as an
//!   `okazaki_bgzf::MultithreadedReader` configured with `okazaki_bgzf::ReaderBuilder`.
//! - [`Writer::new`] and [`Writer::from_path`] compress on the calling thread, as does a writer
//!   built by [`WriterBuilder`]; with [`WriterBuilder::set_worker_count`] it compresses on
//!   background threads. Call `finish` on the writer to write the BGZF end-of-file marker.
//!
//! The parallel methods have two forms: one taking a `&ThreadPool` (`*_on_pool`), and one
//! without, which uses the BGZF reader's pool when it has one and otherwise creates a pool with
//! one thread per available CPU for the call. [`rayon`] is re-exported to build pools with the
//! version this crate uses.
//!
//! # Examples
//!
//! ## Write and read a BAM file
//!
//! ```
//! use okazaki_bam::{Reader, Record, RecordBuilder, Writer};
//! use okazaki_sam::{CigarKind, CigarOp, Flags, Header};
//!
//! let path = std::env::temp_dir().join(format!("okazaki-bam-doc-{}-rw.bam", std::process::id()));
//!
//! let mut header = Header::new();
//! header.add_reference("chr1", 100_000)?;
//!
//! let mut writer = Writer::from_path(&path)?;
//! writer.write_header(&header)?;
//! for i in 0..100 {
//!     let record = RecordBuilder::new()
//!         .set_name(format!("read{i}"))
//!         .set_flags(Flags::empty())
//!         .set_reference_id(Some(0))
//!         .set_alignment_start(Some(1 + 100 * i))
//!         .set_mapping_quality(Some(60))
//!         .set_cigar(vec![CigarOp::new(CigarKind::Match, 4)])
//!         .set_sequence("ACGT")
//!         .set_quality_scores([30, 30, 30, 30])
//!         .build()?;
//!     writer.write_record(record.as_ref())?;
//! }
//! writer.finish()?;
//!
//! let mut reader = Reader::from_path(&path)?;
//! let header = reader.read_header()?;
//! assert_eq!(header.references()[0].name, b"chr1");
//!
//! let mut record = Record::default();
//! let mut n = 0;
//! while reader.read_record(&mut record)? {
//!     let r = record.as_ref();
//!     assert_eq!(r.alignment_start(), Some(1 + 100 * n));
//!     assert_eq!(r.sequence_to_vec(), b"ACGT");
//!     n += 1;
//! }
//! assert_eq!(n, 100);
//! # std::fs::remove_file(&path)?;
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Read on several threads
//!
//! A reader built by [`ReaderBuilder`] keeps the sequential record API and inflates on
//! background threads. [`Reader::into_par_for_each_zero_copy`] also processes the records in
//! parallel, borrowing them from the inflated buffers; batches arrive in no particular order.
//!
//! ```
//! # use okazaki_bam::{RecordBuilder, Writer};
//! # use okazaki_sam::{CigarKind, CigarOp, Flags, Header};
//! # let name = format!("okazaki-bam-doc-{}-mt.bam", std::process::id());
//! # let path = std::env::temp_dir().join(name);
//! # let mut header = Header::new();
//! # header.add_reference("chr1", 100_000)?;
//! # let mut writer = Writer::from_path(&path)?;
//! # writer.write_header(&header)?;
//! # for i in 0..1_000 {
//! #     let record = RecordBuilder::new()
//! #         .set_name(format!("read{i}"))
//! #         .set_flags(Flags::empty())
//! #         .set_reference_id(Some(0))
//! #         .set_alignment_start(Some(1 + 10 * i))
//! #         .set_mapping_quality(Some((i % 61) as u8))
//! #         .set_cigar(vec![CigarOp::new(CigarKind::Match, 4)])
//! #         .set_sequence("ACGT")
//! #         .build()?;
//! #     writer.write_record(record.as_ref())?;
//! # }
//! # writer.finish()?;
//! use std::num::NonZeroUsize;
//! use std::sync::atomic::{AtomicU64, Ordering};
//!
//! use okazaki_bam::{ReaderBuilder, Record};
//!
//! let builder = ReaderBuilder::new().set_worker_count(NonZeroUsize::new(4).unwrap());
//!
//! // Records in file order, inflated on 4 background threads.
//! let mut reader = builder.clone().build_from_path(&path)?;
//! reader.read_header()?;
//! let mut record = Record::default();
//! let mut n = 0;
//! while reader.read_record(&mut record)? {
//!     n += 1;
//! }
//! assert_eq!(n, 1_000);
//!
//! // Records processed in parallel, on a pool with one thread per CPU created for the call.
//! let mut reader = builder.build_from_path(&path)?;
//! reader.read_header()?;
//! let high_quality = AtomicU64::new(0);
//! reader.into_par_for_each_zero_copy(|batch| {
//!     for record in batch.iter() {
//!         if record.mapping_quality().is_some_and(|q| q >= 30) {
//!             high_quality.fetch_add(1, Ordering::Relaxed);
//!         }
//!     }
//!     Ok(())
//! })?;
//! assert_eq!(high_quality.into_inner(), 496);
//! # std::fs::remove_file(&path)?;
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Share one thread pool
//!
//! With [`ReaderBuilder::set_rayon_pool`], BGZF inflation and the parallel callbacks run on the
//! caller's pool; regular files read on the pool with positioned reads (no extra I/O thread),
//! while streaming inputs use one background I/O thread.
//! [`Reader::into_par_for_each_zero_copy_on_pool`] and the other `*_on_pool` methods take the
//! pool explicitly instead.
//!
//! ```
//! # use okazaki_bam::{RecordBuilder, Writer};
//! # use okazaki_sam::{CigarKind, CigarOp, Flags, Header};
//! # let name = format!("okazaki-bam-doc-{}-pool.bam", std::process::id());
//! # let path = std::env::temp_dir().join(name);
//! # let mut header = Header::new();
//! # header.add_reference("chr1", 100_000)?;
//! # let mut writer = Writer::from_path(&path)?;
//! # writer.write_header(&header)?;
//! # for i in 0..1_000 {
//! #     let record = RecordBuilder::new()
//! #         .set_name(format!("read{i}"))
//! #         .set_flags(Flags::empty())
//! #         .set_reference_id(Some(0))
//! #         .set_alignment_start(Some(1 + 10 * i))
//! #         .set_cigar(vec![CigarOp::new(CigarKind::Match, 4)])
//! #         .set_sequence("ACGT")
//! #         .build()?;
//! #     writer.write_record(record.as_ref())?;
//! # }
//! # writer.finish()?;
//! use std::sync::Arc;
//! use std::sync::atomic::{AtomicU64, Ordering};
//!
//! use okazaki_bam::ReaderBuilder;
//! use okazaki_bam::rayon::ThreadPoolBuilder;
//!
//! let pool = ThreadPoolBuilder::new()
//!     .num_threads(4)
//!     .build()
//!     .map_err(std::io::Error::other)?;
//! let pool = Arc::new(pool);
//!
//! let mut reader = ReaderBuilder::new()
//!     .set_rayon_pool(Arc::clone(&pool))
//!     .build_from_path(&path)?;
//! reader.read_header()?;
//! let bases = AtomicU64::new(0);
//! reader.into_par_for_each_zero_copy(|batch| {
//!     let n: usize = batch.iter().map(|record| record.sequence_len()).sum();
//!     bases.fetch_add(n as u64, Ordering::Relaxed);
//!     Ok(())
//! })?;
//! assert_eq!(bases.into_inner(), 4_000);
//! # std::fs::remove_file(&path)?;
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Filter in parallel and write in input order
//!
//! [`Reader::into_par_transform`] passes each batch to the callback in parallel, compresses the
//! output of every batch on the pool, and writes the batches in input order. The callback
//! appends each record to keep with [`RecordRef::write_framed_into`], or an edited copy with
//! [`RecordEditor::write_framed_into`].
//!
//! ```
//! # use okazaki_bam::{RecordBuilder, Writer};
//! # use okazaki_sam::{CigarKind, CigarOp, Flags, Header};
//! # let dir = std::env::temp_dir();
//! # let input = dir.join(format!("okazaki-bam-doc-{}-filter-in.bam", std::process::id()));
//! # let output = dir.join(format!("okazaki-bam-doc-{}-filter-out.bam", std::process::id()));
//! # let mut header = Header::new();
//! # header.add_reference("chr1", 100_000)?;
//! # let mut writer = Writer::from_path(&input)?;
//! # writer.write_header(&header)?;
//! # for i in 0..1_000 {
//! #     let record = RecordBuilder::new()
//! #         .set_name(format!("read{i}"))
//! #         .set_flags(Flags::empty())
//! #         .set_reference_id(Some(0))
//! #         .set_alignment_start(Some(1 + 10 * i))
//! #         .set_mapping_quality(Some((i % 61) as u8))
//! #         .set_cigar(vec![CigarOp::new(CigarKind::Match, 4)])
//! #         .set_sequence("ACGT")
//! #         .build()?;
//! #     writer.write_record(record.as_ref())?;
//! # }
//! # writer.finish()?;
//! use std::fs::File;
//! use std::num::NonZeroUsize;
//!
//! use okazaki_bam::{Reader, ReaderBuilder, Record};
//! use okazaki_bgzf::CompressionLevel;
//!
//! let mut reader = ReaderBuilder::new()
//!     .set_worker_count(NonZeroUsize::new(4).unwrap())
//!     .build_from_path(&input)?;
//! let header = reader.read_header()?;
//! reader.into_par_transform(
//!     &header,
//!     CompressionLevel::DEFAULT,
//!     File::create(&output)?,
//!     |batch, out| {
//!         for record in batch.iter() {
//!             if record.mapping_quality().is_some_and(|q| q >= 30) {
//!                 record.write_framed_into(out);
//!             }
//!         }
//!         Ok(())
//!     },
//! )?;
//!
//! let mut reader = Reader::from_path(&output)?;
//! reader.read_header()?;
//! let mut record = Record::default();
//! let (mut n, mut previous) = (0, 0);
//! while reader.read_record(&mut record)? {
//!     let start = record.as_ref().alignment_start().unwrap();
//!     assert!(start > previous);
//!     (n, previous) = (n + 1, start);
//! }
//! assert_eq!(n, 496);
//! # std::fs::remove_file(&input)?;
//! # std::fs::remove_file(&output)?;
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Write on several threads
//!
//! ```
//! use std::num::NonZeroUsize;
//!
//! use okazaki_bam::{Reader, RecordBuilder, WriterBuilder};
//! use okazaki_sam::{Flags, Header};
//!
//! let path = std::env::temp_dir().join(format!("okazaki-bam-doc-{}-mtw.bam", std::process::id()));
//! let mut header = Header::new();
//! header.add_reference("chr1", 100_000)?;
//!
//! // BGZF blocks compressed on 4 background threads, written in order.
//! let mut writer = WriterBuilder::new()
//!     .set_worker_count(NonZeroUsize::new(4).unwrap())
//!     .build_from_path(&path)?;
//! writer.write_header(&header)?;
//! for i in 0..1_000 {
//!     let record = RecordBuilder::new()
//!         .set_name(format!("read{i}"))
//!         .set_flags(Flags::UNMAPPED)
//!         .set_sequence("ACGTACGT")
//!         .build()?;
//!     writer.write_record(record.as_ref())?;
//! }
//! // Waits for the compression threads and writes the BGZF end-of-file marker.
//! writer.finish()?;
//!
//! let mut reader = Reader::from_path(&path)?;
//! reader.read_header()?;
//! assert_eq!(reader.records().count(), 1_000);
//! # std::fs::remove_file(&path)?;
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Index while writing and query a region
//!
//! [`IndexedReader::from_path`] opens a file with its `.bai` index on disk; here the index built
//! by the writer is used directly.
//!
//! ```
//! use std::io::Cursor;
//!
//! use okazaki_bam::{IndexFormat, IndexedReader, RecordBuilder, Region, WriterBuilder};
//! use okazaki_sam::{CigarKind, CigarOp, Flags, Header};
//!
//! let mut header = Header::new();
//! header.add_reference("chr1", 100_000)?;
//!
//! let mut writer = WriterBuilder::new()
//!     .set_index_format(IndexFormat::Bai)
//!     .build_from_writer(Vec::new())?;
//! writer.write_header(&header)?;
//! for i in 0..1_000 {
//!     let record = RecordBuilder::new()
//!         .set_name(format!("read{i}"))
//!         .set_flags(Flags::empty())
//!         .set_reference_id(Some(0))
//!         .set_alignment_start(Some(1 + 50 * i))
//!         .set_cigar(vec![CigarOp::new(CigarKind::Match, 10)])
//!         .set_sequence("ACGTACGTAC")
//!         .build()?;
//!     writer.write_record(record.as_ref())?;
//! }
//! let (bam, index) = writer.finish_with_index()?;
//!
//! let mut reader = IndexedReader::new(Cursor::new(bam), index);
//! reader.read_header()?;
//! let region: Region = "chr1:1,001-1,100".parse()?;
//! let mut starts = Vec::new();
//! for result in reader.query(&region)? {
//!     let record = result?;
//!     starts.push(record.as_ref().alignment_start().unwrap());
//! }
//! assert_eq!(starts, [1_001, 1_051]);
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Read asynchronously
//!
//! With the `async` feature, `async::Reader`, `async::Writer` and `async::IndexedReader` read and
//! write BAM on Tokio:
//!
//! ```
//! # #[cfg(feature = "async")]
//! # #[tokio::main(flavor = "current_thread")]
//! # async fn main() -> std::io::Result<()> {
//! use okazaki_bam::r#async::{Reader, Writer};
//! use okazaki_bam::{Record, RecordBuilder};
//! use okazaki_sam::{Flags, Header};
//!
//! let mut header = Header::new();
//! header.add_reference("chr1", 1_000)?;
//! let record = RecordBuilder::new()
//!     .set_name("read1")
//!     .set_flags(Flags::UNMAPPED)
//!     .set_sequence("ACGT")
//!     .build()?;
//!
//! let mut writer = Writer::new(Vec::new());
//! writer.write_header(&header).await?;
//! writer.write_record(record.as_ref()).await?;
//! let bam = writer.finish().await?;
//!
//! let mut reader = Reader::new(bam.as_slice());
//! reader.read_header().await?;
//! let mut record = Record::default();
//! assert!(reader.read_record(&mut record).await?);
//! assert_eq!(record.as_ref().name(), Some(&b"read1"[..]));
//! # Ok(())
//! # }
//! # #[cfg(not(feature = "async"))]
//! # fn main() {}
//! ```
//!
//! # Errors
//!
//! Fallible functions return [`std::io::Error`], and its kind tells the cause:
//! [`InvalidData`](std::io::ErrorKind::InvalidData) for malformed input,
//! [`InvalidInput`](std::io::ErrorKind::InvalidInput) for arguments or records that cannot be
//! written, [`UnexpectedEof`](std::io::ErrorKind::UnexpectedEof) for truncated input, and
//! the kind of the underlying reader or writer for I/O failures. Each function lists its kinds.
//!
//! # Feature flags
//!
//! - `libdeflate` (default): BGZF compression and decompression with the libdeflate C library
//!   (compression levels 0 to 12).
//! - `zlib-rs`: BGZF compression and decompression with the pure-Rust `zlib-rs` codec (levels 0 to
//!   9), used when `libdeflate` is disabled. With `default-features = false`, enable `libdeflate`
//!   or `zlib-rs`; without either the build fails with an error naming both.
//! - `serde`: derives `serde::Serialize` and `serde::Deserialize` on [`IdxStats`],
//!   [`ContigIdxStats`], [`FastqCounts`](ubam::FastqCounts), [`ImportCounts`](ubam::ImportCounts)
//!   and [`CopyTagsCounts`](ubam::CopyTagsCounts), and enables the `serde` features of
//!   `okazaki-core` and `okazaki-sam`.
//! - `async`: enables the `async` module, an asynchronous BAM reader, writer and indexed reader on
//!   Tokio. Not supported on `wasm32`.
//! - `fastq` (default): enables [`fastq_to_ubam`] and [`ubam::FastqToUbam`], which read FASTQ
//!   through `okazaki-fastq`; without it that crate is not built.
//! - `zstd`: lets [`fastq_to_ubam`] read Zstandard-compressed FASTQ; implies `fastq`.
//!
//! The multithreaded reader and writer and the parallel record processing always use Rayon and
//! the `rayon` feature of `okazaki-bgzf`.

#[cfg(feature = "async")]
pub mod r#async;
pub mod bai;
pub mod builder;
pub mod csi;
mod eof;
mod filter;
mod index;
mod indexed_reader;
pub mod md_nm;
mod open;
pub mod pileup;
pub mod reader;
pub mod record;
pub mod simd;
pub mod ubam;
pub mod writer;

pub use builder::{ClipMode, RecordBuilder, RecordEditor};
pub use filter::RecordFilter;
pub use indexed_reader::{ContigIdxStats, IdxStats, IndexedReader, MultiQuery, Query};
pub use md_nm::compute_md_nm;
pub use okazaki_core::Region;
pub use okazaki_csi::BinningIndex;
pub use okazaki_sam::base_mods;
pub use open::{AnyReader, open};
pub use pileup::{Pileup, PileupColumn, PileupConfig, PileupEntry, per_base_depth};
pub use rayon;
pub use reader::{
    BatchIter, Reader, ReaderBuilder, RecordBatch, Records, ZeroCopyBatch, read_header,
};
pub use record::{CigarOps, Record, RecordRef, SamLine, UNMAPPED_BIN, reg2bin};
#[cfg(feature = "fastq")]
pub use ubam::fastq_to_ubam;
pub use ubam::{bam_to_fastq, bam_to_fastq_paired, copy_tags, split_by_read_group, split_by_tag};
pub use writer::{Index, IndexFormat, Writer, WriterBuilder, write_header};
