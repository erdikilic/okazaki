#![cfg_attr(docsrs, feature(doc_cfg))]
//! VCF and BCF reading and writing, tabix and CSI index building, and region queries.
//!
//! A [`Record`] holds one VCF data line and gives lazy access to its columns: text fields are
//! slices of the line, and numbers and typed INFO/FORMAT [`Value`]s are parsed on request,
//! using the definitions of the [`Header`]. The BCF reader decodes binary records into the same
//! [`Record`] type, so code written against VCF records reads BCF unchanged.
//!
//! # Main types
//!
//! - [`Header`], [`HeaderRecord`], [`InfoDef`], [`FormatDef`], [`FilterDef`], [`Contig`]:
//!   meta-information lines, typed definitions and sample names.
//! - [`Reader`]: VCF text reader for plain, BGZF (`.vcf.gz`) and gzip input.
//! - [`Writer`]: VCF text writer, plain or into a BGZF writer.
//! - [`ReaderBuilder`], [`WriterBuilder`], [`Compression`]: VCF readers and writers with a set
//!   compression, BGZF compression level and BGZF threads.
//! - [`Record`], [`Info`], [`Samples`], [`Sample`]: lazy views of a data line; [`Genotype`] for
//!   typed `GT` values.
//! - [`RecordBuilder`]: formats a new record from typed values, or a modified copy of a record.
//! - [`Value`], [`Array`]: typed INFO and FORMAT values.
//! - [`bcf::Reader`], [`bcf::Writer`], [`bcf::RecordRef`]: BCF 2.2 reader, zero-copy binary record
//!   view, and writer, BGZF-compressed or uncompressed; [`bcf::ReaderBuilder`] and
//!   [`bcf::WriterBuilder`] configure them, and the writer builder builds a CSI index while
//!   writing.
//! - [`bcf::IndexedReader`]: single- and multi-region queries on BGZF-compressed BCF with a CSI
//!   index.
//! - [`IndexedReader`]: unified single- and multi-region queries on BGZF-compressed VCF text with
//!   either a `.tbi` or `.csi` index.
//! - [`tabix`]: `.tbi` indexes: building (for VCF, BED, GFF and other tab-delimited files),
//!   reading, writing, VCF queries ([`tabix::IndexedReader`]), and generic tab-delimited queries
//!   ([`tabix::GenericIndexedReader`]).
//! - [`csi`]: building CSI indexes of BGZF-compressed VCF and BCF; the index type comes from
//!   `okazaki-csi`.
//! - [`bed`], [`gff`], [`paf`]: lightweight zero-copy parsers and writers for BED, GFF3/GTF, and
//!   minimap2 PAF files.
//! - [`Region`]: the 1-based inclusive region taken by the queries, from `okazaki-core`.
//!
//! With the `rayon` feature (enabled by default), [`ParallelReader`] and [`bcf::ParallelReader`]
//! decompress and parse VCF and BCF records in parallel batches on a Rayon thread pool.
//!
//! # Threads
//!
//! Parsing and formatting run on the calling thread. BGZF compression and decompression run on
//! the calling thread with [`Reader::from_path`], [`bcf::Reader::from_path`] and the `new`
//! constructors, and on background threads with the `set_worker_count` setting of
//! [`ReaderBuilder`], [`WriterBuilder`], [`bcf::ReaderBuilder`] and [`bcf::WriterBuilder`].
//! [`Reader::new`] also takes any [`std::io::BufRead`] and [`Writer::new`] any
//! [`std::io::Write`], such as BGZF readers and writers configured directly;
//! [`bcf::Reader::from_decompressed`] and [`bcf::Writer::from_uncompressed`] do the same for
//! BCF.
//!
//! # The BGZF end-of-file marker block
//!
//! A BGZF file normally ends with an empty block, the end-of-file marker. As in htslib, a
//! `.vcf.gz` or `.bcf` that ends right after a complete block without it is read by default:
//!
//! - The sequential readers ([`Reader`], [`bcf::Reader`], [`VariantReader`] from [`open`], the
//!   async readers) read it to its end, and their `eof_block_missing` method then returns `true`.
//!   htslib reads such a file with the warning "EOF marker is absent".
//! - The parallel readers report it through the [`EofBlockStatus`] of their `eof_block_status`
//!   method, taken before the pass that consumes them.
//! - The indexed readers compare the last 28 bytes of the file with the marker once, as htslib's
//!   `bgzf_check_EOF` does when bcftools opens a file, and report it through `eof_block_missing`.
//!
//! The records read are complete, but the file may have been cut short at a block boundary.
//! `set_require_eof_block(true)` on the builders and readers makes such a file an
//! [`std::io::ErrorKind::UnexpectedEof`] error, returned after the records before the end.
//! Input cut inside a block is an error in either mode. The builders take and return the builder
//! (`set_require_eof_block(self, bool) -> Self`); the readers are set in place
//! (`set_require_eof_block(&mut self, bool)`), and the parallel readers return `&mut Self` for
//! chaining, as their `set_batch_bytes` does.
//!
//! # Examples
//!
//! ## Read and write VCF text
//!
//! ```
//! use okazaki_vcf::{Reader, Record, Value, Writer};
//!
//! let vcf = concat!(
//!     "##fileformat=VCFv4.3\n",
//!     "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n",
//!     "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
//!     "##contig=<ID=chr1,length=1000>\n",
//!     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n",
//!     "chr1\t100\trs7\tA\tG\t29.5\tPASS\tDP=14\tGT\t0|1\t1/1\n",
//! );
//!
//! let mut reader = Reader::new(vcf.as_bytes());
//! let header = reader.read_header()?;
//! assert_eq!(header.samples(), ["s1", "s2"]);
//!
//! let mut record = Record::default();
//! assert!(reader.read_record(&mut record)?);
//! assert_eq!(record.chromosome(), "chr1");
//! assert_eq!(record.position()?, 100);
//! assert_eq!(record.quality_score()?, Some(29.5));
//! assert_eq!(record.info_value(&header, "DP")?, Some(Value::Integer(14)));
//! let s2 = record.samples().get(1).unwrap();
//! assert_eq!(s2.get("GT"), Some("1/1"));
//!
//! let mut writer = Writer::new(Vec::new());
//! writer.write_header(&header)?;
//! writer.write_record(&record)?;
//! assert_eq!(writer.into_inner(), vcf.as_bytes());
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Compress on several threads, index and query
//!
//! ```
//! use std::num::NonZeroUsize;
//!
//! use okazaki_vcf::tabix::{self, Config};
//! use okazaki_vcf::{Header, ReaderBuilder, Record, Region, WriterBuilder};
//!
//! let path = std::env::temp_dir().join(format!("okazaki-vcf-doc-{}.vcf.gz", std::process::id()));
//! let tbi = path.with_extension("gz.tbi");
//! let threads = NonZeroUsize::new(4).unwrap();
//!
//! let header = Header::parse(
//!     b"##fileformat=VCFv4.3\n##contig=<ID=chr1>\n\
//!       #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
//! )?;
//! // BGZF from the `.gz` extension, compressed on background threads.
//! let mut writer = WriterBuilder::new()
//!     .set_worker_count(threads)
//!     .build_from_path(&path)?;
//! writer.write_header(&header)?;
//! for position in (1..=10_000).step_by(10) {
//!     writer.write_record(&Record::parse(&format!(
//!         "chr1\t{position}\t.\tA\tC\t.\tPASS\t."
//!     ))?)?;
//! }
//! // Writes the remaining blocks and the BGZF end-of-file marker.
//! writer.finish()?;
//!
//! // Reads the whole file, inflating on background threads.
//! let mut reader = ReaderBuilder::new()
//!     .set_worker_count(threads)
//!     .build_from_path(&path)?;
//! reader.read_header()?;
//! assert_eq!(reader.records().count(), 1_000);
//!
//! // Indexes the file and reads only the records of a region.
//! tabix::Index::build_from_path(&path, &Config::VCF)?.write_to_path(&tbi)?;
//! let mut reader = tabix::IndexedReader::from_path(&path)?;
//! let region: Region = "chr1:5,001-5,050".parse()?;
//! let positions = reader
//!     .query(&region)?
//!     .map(|record| record?.position())
//!     .collect::<std::io::Result<Vec<_>>>()?;
//! assert_eq!(positions, [5_001, 5_011, 5_021, 5_031, 5_041]);
//! # std::fs::remove_file(&path)?;
//! # std::fs::remove_file(&tbi)?;
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Write BCF with an index and query it
//!
//! ```
//! use std::io::Cursor;
//!
//! use okazaki_vcf::{Header, Record, Region, bcf};
//!
//! let header = Header::parse(
//!     b"##fileformat=VCFv4.3\n##contig=<ID=chr1>\n##contig=<ID=chr2>\n\
//!       #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
//! )?;
//! let mut writer = bcf::WriterBuilder::new()
//!     .set_index(true)
//!     .build_from_writer(Vec::new())?;
//! writer.write_header(&header)?;
//! for line in ["chr1\t100\t.\tA\tG\t.\t.\t.", "chr2\t50\t.\tC\tT\t.\t.\t."] {
//!     writer.write_record(&Record::parse(line)?)?;
//! }
//! let (bcf, index) = writer.finish_with_index()?;
//!
//! let mut reader = bcf::IndexedReader::new(Cursor::new(bcf), index)?;
//! reader.read_header()?;
//! let region: Region = "chr2".parse()?;
//! let records = reader
//!     .query(&region)?
//!     .collect::<std::io::Result<Vec<_>>>()?;
//! assert_eq!(records.len(), 1);
//! assert_eq!(records[0].chromosome(), "chr2");
//! assert_eq!(records[0].position()?, 50);
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Read and write asynchronously
//!
//! ```
//! # #[cfg(feature = "async")]
//! # #[tokio::main(flavor = "current_thread")]
//! # async fn main() -> std::io::Result<()> {
//! use okazaki_vcf::Record;
//! use okazaki_vcf::r#async::{Reader, Writer};
//!
//! let text = b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
//!              chr1\t5\t.\tA\tG\t.\tPASS\t.\n";
//! let mut reader = Reader::new(&text[..]);
//! let header = reader.read_header().await?;
//! let mut record = Record::default();
//! assert!(reader.read_record(&mut record).await?);
//!
//! let mut writer = Writer::new(Vec::new());
//! writer.write_header(&header).await?;
//! writer.write_record(&record).await?;
//! assert_eq!(writer.finish().await?, text);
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
//! - `rayon` (default): enables [`ParallelReader`], [`RecordBatch`], [`bcf::ParallelReader`], and
//!   [`bcf::BcfBatch`] for parallel VCF and BCF scanning.
//! - `ndarray`: zero-copy `ndarray::ArrayView2` views of a [`GenotypeMatrix`]; `ndarray` 0.17 is
//!   re-exported as `okazaki_vcf::ndarray`.
//! - `serde`: `Serialize` and `Deserialize` of [`header::Number`], [`header::Type`], genotypes,
//!   [`AlleleCounts`], [`GenotypeMatrix`], [`MatrixField`], and [`VariantFormat`] (with
//!   [`AlleleCounts`] and [`GenotypeMatrix`] validated on deserialization), plus `Serialize` on
//!   [`FormatMatrix`].
//! - `async`: enables the `async` module, providing asynchronous Tokio readers and writers for VCF
//!   text (plain, BGZF, and gzip), BCF 2.2, and tabix-indexed VCF region queries. Not supported on
//!   `wasm32`.

#[cfg(feature = "async")]
pub mod r#async;
#[cfg(feature = "rayon")]
mod batch_error;
pub mod bcf;
pub mod bed;
pub mod cohort;
mod compression;
pub mod csi;
mod field;
mod front_door;
mod genotype;
pub mod gff;
pub mod header;
mod indexed_reader;
mod indexing;
pub mod paf;
mod reader;
pub mod record;
pub mod tabix;
mod value;
mod writer;

pub use cohort::{AlleleCounts, GenotypeMatrix, GenotypeMatrixBuilder, MISSING_DEPTH, MatrixField};
pub use compression::Compression;
pub use field::{FieldValue, FormatMatrix, InfoType};
pub use front_door::{
    VariantFormat, VariantIndexedReader, VariantQuery, VariantReader, VariantReaderBuilder, open,
};
pub use genotype::{Allele, Genotype, GenotypeClass, Phasing};
pub use header::{
    Contig, FilterDef, FormatDef, Header, HeaderRecord, HeaderValue, InfoDef, Number, Type,
};
pub use indexed_reader::{IndexedReader, VcfIndex};
/// The `ndarray` crate (0.17) whose `ArrayView2` the [`GenotypeMatrix`] views return; its
/// version is part of the `ndarray` feature, so a later `ndarray` minor version is a breaking
/// change of `okazaki-vcf`.
#[cfg(feature = "ndarray")]
#[cfg_attr(docsrs, doc(cfg(feature = "ndarray")))]
pub use ndarray;
/// Report of a missing BGZF end-of-file marker block that outlives the reader, returned by the
/// `eof_block_status` methods.
pub use okazaki_bgzf::EofBlockStatus;
pub use okazaki_core::{Region, TryIntoRegion};
#[cfg(feature = "rayon")]
pub use reader::{ParallelReader, RecordBatch};
pub use reader::{Reader, ReaderBuilder, Records};
pub use record::{Info, Record, RecordBuilder, Sample, Samples};
pub use tabix::{MultiQuery, Query};
pub use value::{Array, Value};
pub use writer::{Writer, WriterBuilder};
