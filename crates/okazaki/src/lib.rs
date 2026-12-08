#![forbid(unsafe_code)]
#![cfg_attr(docsrs, feature(doc_cfg))]
//! Reading and writing of sequencing data formats: BGZF and gzip, SAM, BAM, CRAM, VCF, BCF,
//! BED, GFF, PAF, FASTQ and FASTA, with their BAI, CSI, CRAI, tabix, FAI, `.dict` and GZI
//! indexes.
//!
//! `okazaki` re-exports the `okazaki` component crates under one name and adds a unified
//! format-agnostic [`alignment`] layer ([`AlignmentReader`] and [`AlignmentWriter`]) for SAM,
//! BAM, and CRAM. Each module is the corresponding crate, enabled by the feature of the same
//! name; a project that needs one format can depend on its crate directly. The crate itself
//! contains no `unsafe` code.
//!
//! # Crates and modules
//!
//! - [`core`] (`okazaki-core`, always enabled): [`core::Region`], the genomic region taken by every
//!   region query, [`core::intervals`] (`IntervalSet`, `IntervalMap`), and [`core::seq`], SIMD DNA
//!   sequence utilities (reverse complement, base counting, 2-bit packing).
//! - [`seq`] (`okazaki-seq`, feature `seq`, enabled by default): pure-Rust sequence helpers —
//!   accurate LUT Phred quality/expected-error math, k-mers (`k <= 64`) and minimizers (`k <= 32`),
//!   quality / poly-X / Mott trimming, UMI extraction, codon translation, homopolymer compression,
//!   and [`seq::FastxStats`].
//! - [`fastx`] (feature `fastx`, enabled by default): auto-detecting FASTA / FASTQ / uBAM
//!   [`FastxReader`] and [`FastxWriter`] (`fastx::open`, `fastx::create`), paired / interleaved /
//!   multi-file readers, ordered `par_map`, [`ParallelProcessor`], and `fastx::stats`.
//! - [`alignment`]: unified format-agnostic [`AlignmentReader`] (with format detection that looks
//!   inside gzip and BGZF compression, and extension fallback), an [`AlignmentIndexedReader`]
//!   across BAM (`.bai`/`.csi`) and CRAM (`.crai`), and [`AlignmentWriter`] across SAM, BAM, and
//!   CRAM.
//! - [`bgzf`] (`okazaki-bgzf`): single- and multithreaded BGZF readers and writers, virtual
//!   positions, `.gzi` block indexes with `Seek` support, gzip stream decoding, and parallel
//!   decompression of plain gzip.
//! - [`sam`] (`okazaki-sam`): SAM header, `.dict` sequence dictionaries, flags, CIGAR, auxiliary
//!   fields, `MM`/`ML` base modification decoding (`sam::base_mods`), streaming SAM text reader and
//!   writer, and Tokio asynchronous reading (`async`).
//! - [`bam`] (`okazaki-bam`): BAM reader and writer with multithreaded BGZF and parallel record
//!   processing, borrowed and owned record types, record builder and in-place editor, `MD`/`NM`
//!   computation, pileup and per-base depth, sequence and quality kernels, BAI and CSI indexing
//!   with single- and multi-region union queries, and Tokio asynchronous I/O (`async`).
//! - [`csi`] (`okazaki-csi`): the CSI index and the binning-index interface shared by the BAI, CSI
//!   and tabix indexes.
//! - `cram` (`okazaki-cram`, feature `cram`): single- and multithreaded CRAM 3.0 and 3.1 reader and
//!   writer with external, embedded, and `REF_CACHE` MD5 reference lookup, all CRAM 3.1 codecs
//!   (including arithmetic, name tokeniser, and fqzcomp encoding and decoding), `.crai` indexing
//!   with single- and multi-region union queries, and Tokio asynchronous reading (`async`).
//! - [`fastq`] (`okazaki-fastq`): single-line and multi-line FASTQ readers and writers for plain,
//!   BGZF, gzip and Zstandard data, with parallel parsing, decompression and compression,
//!   paired-end reading, ordered parallel transforms, and Tokio asynchronous I/O (`async`).
//! - [`fasta`] (`okazaki-fasta`): FASTA reader and writer, `.fai` and `.dict` indexes, shared
//!   reference access, region fetches from plain or BGZF-compressed FASTA, and Tokio asynchronous
//!   I/O (`async`).
//! - `vcf` (`okazaki-vcf`, feature `vcf`): VCF header and records, VCF reader and writer for plain
//!   and BGZF text (with `.tbi` building while writing), BCF 2.2 reader and writer with zero-copy
//!   binary record views (`bcf::RecordRef`), parallel VCF and BCF scanning, unified `.tbi`/`.csi`
//!   single- and multi-region union queries, generic tabix queries, BED/GFF/PAF parsers and writers
//!   (`vcf::bed`, `vcf::gff`, `vcf::paf`), and Tokio asynchronous VCF, BCF, and tabix readers
//!   (`async`).
//! - [`rayon`] (feature `rayon`): the Rayon version whose thread pools the parallel readers and
//!   writers accept.
//!
//! # Threads
//!
//! The simple constructors (`Reader::new`, `Reader::from_path`, `Writer::new`, `Writer::from_path`)
//! run on the calling thread; the `ReaderBuilder` and `WriterBuilder` of each crate configure
//! threads, compression and other options, and build with `build_from_path`, `build_from_reader`
//! or `build_from_writer`. The parallel APIs run on Rayon thread pools or on dedicated threads:
//!
//! - BAM: [`bam::ReaderBuilder`] decompresses on background threads or on a caller's pool
//!   ([`bam::ReaderBuilder::set_rayon_pool`]), and [`bam::WriterBuilder::set_worker_count`]
//!   compresses on background threads. [`bam::Reader::into_par_for_each_zero_copy`] processes
//!   records in parallel, and [`bam::Reader::into_par_transform`] rewrites them in parallel and
//!   writes them in input order.
//! - CRAM: `cram::MultithreadedReader` and `cram::MultithreadedWriter` decode and encode CRAM
//!   containers in parallel on a Rayon thread pool while preserving stream order.
//! - FASTQ: [`fastq::ParallelReader::par_for_each_batch`] and
//!   [`fastq::ParallelReader::par_transform`] decompress (including plain gzip) and parse in
//!   parallel; [`fastq::PairedReader`] does the same for paired files;
//!   [`fastq::WriterBuilder::set_worker_count`] compresses on several threads.
//! - VCF and BCF: `vcf::ParallelReader` and `vcf::bcf::ParallelReader` scan records in parallel
//!   batches on a Rayon thread pool, and the `set_worker_count` setting of `vcf::ReaderBuilder`,
//!   `vcf::WriterBuilder`, `vcf::bcf::ReaderBuilder` and `vcf::bcf::WriterBuilder` inflates or
//!   compresses BGZF on background threads.
//! - BGZF in general: [`bgzf::MultithreadedReader`] and [`bgzf::MultithreadedWriter`] implement
//!   `Read`/`BufRead` and `Write`, so the SAM and FASTA readers and writers can use them;
//!   [`bgzf::parallel_gz::Reader`] inflates a plain gzip file in parallel.
//!
//! Every builder or constructor that starts threads returns [`std::io::Result`]: a thread the OS
//! refuses to start is an error, not a panic. The reader or writer passed to it is then dropped
//! unread and unwritten, and a file created by `build_from_path` is left empty.
//!
//! Methods that take a pool come in two forms: `*_on_pool`, taking the caller's pool, and one
//! without, which uses the pool the reader was built on or creates a pool with one thread per
//! available CPU for the call. Every crate's front page shows its single-threaded,
//! multithreaded and, where available, indexed and asynchronous use.
//!
//! # Example
//!
//! Writing a BAM file on several threads, then keeping the reads with a mapping quality of at
//! least 30, in input order, with decompression, filtering and compression sharing one pool:
//!
//! ```
//! # #[cfg(feature = "bam")]
//! # fn main() -> std::io::Result<()> {
//! use std::fs::File;
//! use std::num::NonZeroUsize;
//! use std::sync::Arc;
//!
//! use okazaki::bam::{Reader, ReaderBuilder, RecordBuilder, WriterBuilder};
//! use okazaki::bgzf::CompressionLevel;
//! use okazaki::rayon::ThreadPoolBuilder;
//! use okazaki::sam::{CigarKind, CigarOp, Flags, Header};
//!
//! let dir = std::env::temp_dir();
//! let input = dir.join(format!("okazaki-doc-{}-in.bam", std::process::id()));
//! let output = dir.join(format!("okazaki-doc-{}-out.bam", std::process::id()));
//!
//! let mut header = Header::new();
//! header.add_reference("chr1", 1_000_000)?;
//! let mut writer = WriterBuilder::new()
//!     .set_worker_count(NonZeroUsize::new(4).unwrap())
//!     .build_from_path(&input)?;
//! writer.write_header(&header)?;
//! for i in 0..10_000 {
//!     let record = RecordBuilder::new()
//!         .set_name(format!("read{i}"))
//!         .set_flags(Flags::empty())
//!         .set_reference_id(Some(0))
//!         .set_alignment_start(Some(1 + 10 * i))
//!         .set_mapping_quality(Some((i % 60) as u8))
//!         .set_cigar(vec![CigarOp::new(CigarKind::Match, 4)])
//!         .set_sequence("ACGT")
//!         .set_quality_scores([30; 4])
//!         .build()?;
//!     writer.write_record(record.as_ref())?;
//! }
//! writer.finish()?;
//!
//! let pool = ThreadPoolBuilder::new()
//!     .num_threads(4)
//!     .build()
//!     .map_err(std::io::Error::other)?;
//! let mut reader = ReaderBuilder::new()
//!     .set_rayon_pool(Arc::new(pool))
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
//! assert_eq!(reader.records().count(), 4_990);
//! # std::fs::remove_file(&input)?;
//! # std::fs::remove_file(&output)?;
//! # Ok(())
//! # }
//! # #[cfg(not(feature = "bam"))]
//! # fn main() {}
//! ```
//!
//! # Programs
//!
//! The [`examples`](https://github.com/erdikilic/okazaki/tree/main/crates/okazaki/examples)
//! directory of the repository holds complete programs, run with
//! `cargo run --release --example <name> -- <arguments>`; their sources are shown in
//! [`_examples`]:
//!
//! - `bam_filter`: keeps the reads of a minimum length and tags them, in input order, on one thread
//!   pool.
//! - `bam_region`: prints the reads overlapping a region of an indexed BAM file.
//! - `async_bam_count`: counts BAM records with the asynchronous reader (feature `async`).
//! - `bgzf_compress`: compresses a file to BGZF on several threads.
//! - `fastq_count`: counts the reads and bases of a FASTQ file in parallel.
//! - `fastq_filter`: keeps the reads of a minimum length, in input order, with compressed output.
//! - `paired_count`: counts read pairs of paired-end FASTQ files in parallel.
//! - `vcf_to_bcf`: converts VCF to BCF, building a CSI index while writing (feature `vcf`).
//!
//! # Feature flags
//!
//! - `bgzf` (default): enables [`bgzf`].
//! - `sam` (default): enables [`sam`] and [`alignment`].
//! - `seq` (default): enables [`seq`] (`okazaki-seq`).
//! - `bam` (default): enables [`bam`]; implies `bgzf`, `csi`, `sam` and `rayon`.
//! - `csi`: enables [`csi`]; implies `bgzf`.
//! - `fastq` (default): enables [`fastq`]; implies `bgzf`, `sam` and `rayon`. `okazaki-fastq`
//!   always enables the parallel plain-gzip decoder of `okazaki-bgzf` (`parallel-gz`). With `bam`,
//!   it also enables `bam::fastq_to_ubam` and `bam::ubam::FastqToUbam`.
//! - `fasta` (default): enables [`fasta`]; implies `bgzf`.
//! - `fastx` (default): enables [`fastx`]; implies `fastq`, `fasta`, `seq`, `bam` (for uBAM input)
//!   and `rayon`.
//! - `vcf`: enables `vcf` (`okazaki-vcf`); implies `bgzf` and `csi`.
//! - `cram`: enables `cram` (`okazaki-cram`); implies `bam` and `fasta`.
//! - `rayon` (default): enables the parallel APIs of `sam` and `vcf`,
//!   [`bgzf::ReaderBuilder::set_rayon_pool`], and the [`rayon`] re-export. Without it, `sam` and
//!   `vcf` contain no thread pools. `bam`, `fastq`, `fastx` and `cram` (which implies `bam`) always
//!   use Rayon, so they imply it.
//! - `gz`: enables `okazaki-bgzf/gz`, gzip stream decoding from any reader (`bgzf::gz`).
//! - `parallel-gz` (default): enables `okazaki-bgzf/parallel-gz`, the parallel plain-gzip decoder
//!   (`bgzf::parallel_gz`) and gzip stream decoding (`bgzf::gz`).
//! - `libdeflate` (default): the libdeflate DEFLATE codec (C) for BGZF in every enabled crate, with
//!   compression levels 0 to 12. It takes precedence over `zlib-rs` when both are enabled.
//! - `zlib-rs`: the pure-Rust `zlib-rs` DEFLATE codec for BGZF in every enabled crate, with
//!   compression levels 0 to 9.
//! - `zstd`: reading and writing Zstandard-compressed FASTQ in `fastq` and `fastx`, and reading it
//!   in `bam::fastq_to_ubam`.
//! - `serde`: enables `serde::Serialize` and `serde::Deserialize` on [`core::Region`], the interval
//!   sets and maps, base counts, `seq::FastxStats`, SAM flags, CIGAR operations, tags and header
//!   records, BAM index statistics, and VCF genotypes and genotype matrices.
//! - `ndarray`: enables `ndarray::ArrayView2` views of `vcf::GenotypeMatrix`.
//! - `async`: enables the asynchronous Tokio modules of the enabled crates (`bgzf::r#async`,
//!   `sam::r#async`, `bam::r#async`, `cram::r#async`, `fastq::r#async`, `fasta::r#async`,
//!   `vcf::r#async`).
//!
//! Every feature that enables BGZF (`bgzf` and the formats that imply it) needs exactly one codec:
//! the default `libdeflate`, or `zlib-rs`. The features of this crate never select a codec on
//! their own: with `default-features = false`, add `libdeflate` or `zlib-rs`, or the build fails
//! with an error naming both. `zlib-rs` without `libdeflate` builds without C code.
//!
//! # WebAssembly
//!
//! Without `libdeflate`, `zstd` and `async`, the crate builds for `wasm32-unknown-unknown`, for
//! example with `default-features = false, features = ["sam", "vcf", "seq", "serde",
//! "zlib-rs"]`; that feature set does not depend on Rayon. On that target:
//!
//! - the single-threaded readers and writers work over any `Read` or `Write`, such as `&[u8]` and
//!   `Vec<u8>`; the target has no file system, so opening a path returns an error;
//! - the target cannot start threads, so multithreaded builders, constructors and parallel APIs
//!   return an error;
//! - `async` is not supported: Tokio's file system support does not build for `wasm32`.
//!
//! # Not covered
//!
//! `okazaki` does not provide:
//!
//! - sorting, merging, or `flagstat`-style statistics;
//! - CRAM 2.x and 4.0, or the deprecated `GOLOMB` and `GOLOMB_RICE` encodings;
//! - remote I/O (HTTP, FTP or cloud storage); input comes from local files or any `Read`;
//! - full semantic validation of records against the format specifications;
//! - `no_std` builds.

#[cfg(doc)]
pub mod _examples;
#[cfg(any(feature = "sam", feature = "bam", feature = "cram"))]
pub mod alignment;
#[cfg(any(feature = "sam", feature = "bam", feature = "cram"))]
pub use alignment::{
    AlignmentFormat, AlignmentReader, AlignmentReaderBuilder, AlignmentRecords, AlignmentWriter,
    TryIntoRegion,
};
#[cfg(any(feature = "bam", feature = "cram"))]
pub use alignment::{
    AlignmentIndexedReader, AlignmentIndexedReaderBuilder, AlignmentMultiQuery, AlignmentQuery,
};
#[cfg(feature = "fastx")]
pub mod fastx;
#[cfg(feature = "fastx")]
pub use fastx::{FastxFormat, FastxReader, FastxRecord, FastxRef, FastxWriter, ParallelProcessor};
#[cfg(feature = "bam")]
pub use okazaki_bam as bam;
#[cfg(feature = "bgzf")]
pub use okazaki_bgzf as bgzf;
pub use okazaki_core as core;
#[cfg(feature = "cram")]
pub use okazaki_cram as cram;
#[cfg(feature = "csi")]
pub use okazaki_csi as csi;
#[cfg(feature = "fasta")]
pub use okazaki_fasta as fasta;
#[cfg(feature = "fastq")]
pub use okazaki_fastq as fastq;
#[cfg(feature = "sam")]
pub use okazaki_sam as sam;
#[cfg(feature = "seq")]
pub use okazaki_seq as seq;
#[cfg(feature = "vcf")]
pub use okazaki_vcf as vcf;
#[cfg(feature = "rayon")]
pub use rayon;

/// Compiles the Rust examples of `docs/migration.md` as doctests.
#[cfg(all(doctest, feature = "bam", feature = "fastx"))]
#[doc = include_str!("../../../docs/migration.md")]
pub struct MigrationGuide;
