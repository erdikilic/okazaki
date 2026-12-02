#![forbid(unsafe_code)]
#![cfg_attr(docsrs, feature(doc_cfg))]
//! Reading and writing of sequencing data formats: BGZF and gzip, SAM, BAM, CRAM, VCF, BCF,
//! FASTQ and FASTA, with their BAI, CSI, CRAI, tabix, FAI and GZI indexes.
//!
//! `okazaki` re-exports the `okazaki` component crates under one name. Each module is the
//! corresponding crate, enabled by the feature of the same name; a project that needs one
//! format can depend on its crate directly. The crate itself contains no `unsafe` code.
//!
//! # Crates
//!
//! - [`core`] (`okazaki-core`, always enabled): [`core::Region`], the genomic region taken by every
//!   region query.
//! - [`bgzf`] (`okazaki-bgzf`): single- and multithreaded BGZF readers and writers, virtual
//!   positions, `.gzi` block indexes, gzip stream decoding, and parallel decompression of plain
//!   gzip.
//! - [`sam`] (`okazaki-sam`): SAM header, flags, CIGAR, auxiliary fields, and a SAM text reader and
//!   writer.
//! - [`bam`] (`okazaki-bam`): BAM reader and writer with multithreaded BGZF and parallel record
//!   processing, borrowed and owned record types, record builder and in-place editor, sequence and
//!   quality kernels, and BAI and CSI indexing with region queries.
//! - [`csi`] (`okazaki-csi`): the CSI index and the binning-index interface shared by the BAI, CSI
//!   and tabix indexes.
//! - [`cram`] (`okazaki-cram`): CRAM 3.0 and 3.1 reader with reference-based sequence
//!   reconstruction, all CRAM 3.1 codecs, and `.crai` region queries; CRAM 3.0 and 3.1 writer with
//!   `.crai` indexing.
//! - [`fastq`] (`okazaki-fastq`): FASTQ readers and writers for plain, BGZF, gzip and Zstandard
//!   data, with parallel parsing, decompression and compression, paired-end reading, and ordered
//!   parallel transforms.
//! - [`fasta`] (`okazaki-fasta`): FASTA reader and writer, `.fai` indexes, and region fetches from
//!   plain or BGZF-compressed FASTA.
//! - [`vcf`] (`okazaki-vcf`): VCF header and records, VCF reader and writer for plain and BGZF
//!   text, BCF reader and writer, tabix and CSI index building, and region queries on VCF and BCF.
//! - [`rayon`]: the Rayon version whose thread pools the parallel readers and writers accept.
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
//! - FASTQ: [`fastq::ParallelReader::par_for_each_batch`] and
//!   [`fastq::ParallelReader::par_transform`] decompress (including plain gzip) and parse in
//!   parallel; [`fastq::PairedReader`] does the same for paired files;
//!   [`fastq::WriterBuilder::set_worker_count`] compresses on several threads.
//! - VCF and BCF: the `set_worker_count` setting of [`vcf::ReaderBuilder`], [`vcf::WriterBuilder`],
//!   [`vcf::bcf::ReaderBuilder`] and [`vcf::bcf::WriterBuilder`] inflates or compresses BGZF on
//!   background threads.
//! - BGZF in general: [`bgzf::MultithreadedReader`] and [`bgzf::MultithreadedWriter`] implement
//!   `Read`/`BufRead` and `Write`, so the SAM and FASTA readers and writers can use them;
//!   [`bgzf::parallel_gz::Reader`] inflates a plain gzip file in parallel.
//! - CRAM reading and writing, and record parsing in SAM, VCF, BCF and FASTA, run on the calling
//!   thread.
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
//! - `sam` (default): enables [`sam`].
//! - `bam` (default): enables [`bam`]; implies `bgzf`, `csi` and `sam`.
//! - `csi`: enables [`csi`]; implies `bgzf`.
//! - `fastq` (default): enables [`fastq`]; implies `bgzf` and `sam`. `okazaki-fastq` always enables
//!   the parallel plain-gzip decoder of `okazaki-bgzf` (`parallel-gz`).
//! - `fasta` (default): enables [`fasta`]; implies `bgzf`.
//! - `vcf`: enables [`vcf`]; implies `bgzf` and `csi`.
//! - `cram`: enables [`cram`]; implies `bam` and `fasta`.
//! - `gz`: enables `okazaki-bgzf/gz`, gzip stream decoding from any reader (`bgzf::gz`).
//! - `parallel-gz` (default): enables `okazaki-bgzf/parallel-gz`, the parallel plain-gzip decoder
//!   (`bgzf::parallel_gz`) and gzip stream decoding (`bgzf::gz`).
//! - `libdeflate` (default): the libdeflate DEFLATE codec (C) for BGZF in `okazaki-bgzf`,
//!   `okazaki-fastq` and `okazaki-fasta`. It takes precedence over `zlib-rs` when both are enabled.
//! - `zlib-rs`: the pure-Rust `zlib-rs` DEFLATE codec, used for BGZF when `libdeflate` is disabled.
//!   Without `libdeflate`, the `bgzf` and `fasta` features need `zlib-rs` (`fastq` and
//!   `parallel-gz` bring it in themselves); `--no-default-features --features fastq,fasta,zlib-rs`
//!   builds without C code. The `bam`, `csi`, `vcf` and `cram` crates use libdeflate in every
//!   build.
//! - `zstd`: enables `okazaki-fastq/zstd`, reading and writing Zstandard-compressed FASTQ.
//! - `async`: enables the asynchronous Tokio readers and writers of the enabled crates
//!   (`bgzf::r#async`, `bam::r#async`, `fastq::r#async`, `fasta::r#async`, `vcf::r#async`).
//!
//! # Not covered in 0.1.0
//!
//! okazaki 0.1.0 does not provide:
//!
//! - pileup or per-base depth computation;
//! - a reader that detects SAM, BAM or CRAM input and reads any of them through one type;
//! - sorting, merging, or `flagstat`-style statistics;
//! - computation of `MD` and `NM` for BAM records (the CRAM reader computes them when it
//!   reconstructs records) or decoding of base modifications (`MM`/`ML`);
//! - multithreaded CRAM reading or writing;
//! - CRAM encoding with the fqzcomp, name tokeniser and arithmetic codecs (all three are decoded);
//!   CRAM 2.x and 4.0; the `GOLOMB` and `GOLOMB_RICE` encodings;
//! - region queries on VCF text with a CSI index (VCF text is queried through tabix, BCF through
//!   CSI), or building a tabix index while writing VCF text (`vcf::tabix::Index` indexes a written
//!   file);
//! - queries over a union of several regions in one call;
//! - tabix region queries on files other than VCF (tabix indexes of BED, GFF and other
//!   tab-delimited files can be built and written);
//! - asynchronous SAM, CRAM, BCF or tabix-indexed VCF reading;
//! - remote I/O (HTTP, FTP or cloud storage); input comes from local files or any `Read`;
//! - multi-line or interleaved FASTQ;
//! - `.dict` sequence dictionaries;
//! - a `Seek` implementation over BGZF data through a `.gzi` index (`bgzf::gzi::Index` maps
//!   uncompressed offsets to virtual positions);
//! - full semantic validation of records against the format specifications;
//! - `serde` support, or `no_std` builds.

#[cfg(doc)]
pub mod _examples;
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
#[cfg(feature = "vcf")]
pub use okazaki_vcf as vcf;
pub use rayon;
