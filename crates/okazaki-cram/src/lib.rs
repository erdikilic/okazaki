#![cfg_attr(docsrs, feature(doc_cfg))]
//! CRAM 3.0 and 3.1 reading and writing.
//!
//! [`Reader`] reads the SAM header and decodes records container by container. Records are
//! fully reconstructed into [`Record`]: read bases are rebuilt from the reference and the read
//! features, the CIGAR is derived from the features, mates stored in the same slice are linked
//! and their template lengths computed, the read group is restored as an `RG` field, and `MD`
//! and `NM` fields omitted by the writer are computed from the reference, as in htslib. A
//! [`Record`] converts to a `okazaki_sam::Record` or a `okazaki_bam::Record`.
//!
//! Reference bases come from a [`ReferenceSource`], normally a `.fai`-indexed FASTA file
//! opened with `okazaki_fasta::IndexedReader` and set with [`ReaderBuilder::set_reference`] or
//! [`WriterBuilder::set_reference`]. Slices with an embedded reference,
//! and slices written without a reference (`RR` false), decode without one. When a slice
//! records the MD5 of its reference segment, the supplied reference is checked against it.
//!
//! Supported block codecs: raw, gzip, bzip2, lzma (xz), rANS 4x8, rANS Nx16 (all flags), the
//! adaptive arithmetic coder, fqzcomp and the name tokeniser; see [`codecs`]. Supported
//! encodings: `EXTERNAL`, `HUFFMAN`, `BYTE_ARRAY_LEN`, `BYTE_ARRAY_STOP`, `BETA`, `SUBEXP` and
//! `GAMMA`. The deprecated `GOLOMB` and `GOLOMB_RICE` encodings are rejected with
//! [`std::io::ErrorKind::Unsupported`] when a record uses them. [`IndexedReader`] queries a
//! [`Region`] (1-based, inclusive) or the unplaced unmapped records through a `.crai` index
//! ([`crai::Index`]), decoding one slice at a time.
//!
//! [`Writer`] writes CRAM 3.0 or 3.1 files from [`Record`]s, BAM records or SAM records, with
//! bases stored against an external reference, against a reference embedded in each slice, or
//! verbatim; see [`writer`] for the layout, the codecs and the normalisations CRAM applies. It
//! builds the CRAI index of the file as it writes; [`crai::Index::build`] indexes existing files.
//!
//! Where the format leaves values open, decoding follows htslib: unmapped reads get mapping
//! quality 0, bases without a stored quality score get 30 when the read stores scores for other
//! bases, and reads stored without names are named `<prefix>:<n>` (see
//! [`Reader::set_name_prefix`]).
//!
//! # Threads
//!
//! [`Reader`] and [`Writer`] run on the calling thread and are [`Send`] when their inner reader or
//! writer is. With the `rayon` feature (enabled by default), `MultithreadedReader` and
//! `MultithreadedWriter` decode and encode CRAM containers in parallel across a Rayon thread
//! pool while preserving strict stream order.
//!
//! # Examples
//!
//! ## Write and read with a reference
//!
//! ```
//! use std::io::Cursor;
//!
//! use okazaki_cram::{ReaderBuilder, Record, WriterBuilder};
//! use okazaki_fasta::{IndexedReader, fai};
//! use okazaki_sam::{CigarKind, CigarOp, Flags, Header};
//!
//! // A reference with one sequence, normally `IndexedReader::from_path("ref.fa")`.
//! let fasta = b">chr1\nACGTACGTAAACCCGGGTTTACGTACGT\n".to_vec();
//! let reference = || -> std::io::Result<_> {
//!     let index = fai::Index::build(fasta.as_slice())?;
//!     Ok(IndexedReader::new(Cursor::new(fasta.clone()), index))
//! };
//!
//! let mut header = Header::new();
//! header.add_reference("chr1", 28)?;
//! let record = Record {
//!     name: b"r1".to_vec(),
//!     flags: Flags::empty(),
//!     reference_id: Some(0),
//!     alignment_start: Some(9),
//!     mapping_quality: Some(60),
//!     cigar: vec![CigarOp::new(CigarKind::Match, 8)],
//!     sequence: b"AAACCAGG".to_vec(),
//!     quality_scores: vec![30; 8],
//!     ..Record::default()
//! };
//!
//! // Bases are stored as differences from the reference.
//! let mut writer = WriterBuilder::new()
//!     .set_reference(reference()?)
//!     .build_from_writer(Vec::new())?;
//! writer.write_header(&header)?;
//! writer.write_record(&record)?;
//! let cram = writer.finish()?;
//!
//! let mut reader = ReaderBuilder::new()
//!     .set_reference(reference()?)
//!     .build_from_reader(cram.as_slice());
//! let header = reader.read_header()?;
//! let mut decoded = Record::default();
//! assert!(reader.read_record(&mut decoded)?);
//! assert_eq!(decoded.sequence, b"AAACCAGG");
//!
//! // MD and NM are computed from the reference when they were not stored.
//! let sam = decoded.to_sam_record(&header)?;
//! let mut line = Vec::new();
//! sam.format_into(&mut line);
//! assert_eq!(
//!     line,
//!     b"r1\t0\tchr1\t9\t60\t8M\t*\t0\t0\tAAACCAGG\t????????\tMD:Z:5C2\tNM:i:1\n"
//! );
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Query a region through the index
//!
//! The writer builds the `.crai` index of the file; [`IndexedReader::from_path`] opens a file
//! with its index on disk.
//!
//! ```
//! use std::io::Cursor;
//!
//! use okazaki_cram::{IndexedReader, Record, Writer};
//! use okazaki_sam::{CigarKind, CigarOp, Flags, Header};
//!
//! let mut header = Header::new();
//! header.add_reference("chr1", 10_000)?;
//! let mut writer = Writer::new(Vec::new());
//! writer.write_header(&header)?;
//! for (name, start) in [("a", 100), ("b", 5_000)] {
//!     writer.write_record(&Record {
//!         name: name.as_bytes().to_vec(),
//!         flags: Flags::empty(),
//!         reference_id: Some(0),
//!         alignment_start: Some(start),
//!         mapping_quality: Some(60),
//!         cigar: vec![CigarOp::new(CigarKind::Match, 4)],
//!         sequence: b"ACGT".to_vec(),
//!         ..Record::default()
//!     })?;
//! }
//! let (cram, index) = writer.finish_with_index()?;
//!
//! let mut reader = IndexedReader::new(Cursor::new(cram), index);
//! reader.read_header()?;
//! let names = reader
//!     .query(&"chr1:4,001-6,000".parse()?)?
//!     .map(|result| result.map(|record| record.name))
//!     .collect::<std::io::Result<Vec<_>>>()?;
//! assert_eq!(names, [b"b".to_vec()]);
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! # Errors
//!
//! Fallible functions return [`std::io::Error`], and its kind tells the cause:
//! [`InvalidData`](std::io::ErrorKind::InvalidData) for malformed input,
//! [`InvalidInput`](std::io::ErrorKind::InvalidInput) for arguments or records that cannot be
//! written, [`UnexpectedEof`](std::io::ErrorKind::UnexpectedEof) for truncated input,
//! [`NotFound`](std::io::ErrorKind::NotFound) for a reference sequence missing from the
//! reference source, [`Unsupported`](std::io::ErrorKind::Unsupported) for features this crate
//! does not decode, and the kind of the underlying reader or writer for I/O failures. Each
//! function lists its kinds.
//!
//! # Feature flags
//!
//! - `libdeflate` (default): uses libdeflate for the gzip blocks of CRAM and as the BGZF codec of
//!   the `okazaki-bam` and `okazaki-fasta` dependencies (compression levels 0 to 12). Without it,
//!   CRAM gzip blocks use `flate2` and `zlib-rs`.
//! - `zlib-rs`: the pure-Rust BGZF codec of `okazaki-bam` and `okazaki-fasta` (levels 0 to 9), used
//!   when `libdeflate` is disabled. With `default-features = false`, enable `libdeflate` or
//!   `zlib-rs`; without either the build fails with an error naming both.
//! - `rayon` (default): enables `MultithreadedReader` and `MultithreadedWriter` backed by `rayon`
//!   and `crossbeam-channel`.
//! - `async`: enables the `async` module, an asynchronous CRAM reader on Tokio. Not supported on
//!   `wasm32`.

#[cfg(feature = "async")]
pub mod r#async;
pub mod codecs;
mod compression_header;
mod container;
pub mod crai;
mod indexed_reader;
#[cfg(feature = "rayon")]
mod mt_reader;
#[cfg(feature = "rayon")]
mod mt_writer;
mod num;
pub mod reader;
pub mod record;
pub mod reference;
mod slice;
pub mod writer;

pub use container::FileDefinition;
pub use indexed_reader::{IndexedReader, MultiQuery, Query};
#[cfg(feature = "rayon")]
pub use mt_reader::{MultithreadedReader, MultithreadedRecords};
#[cfg(feature = "rayon")]
pub use mt_writer::MultithreadedWriter;
pub use okazaki_core::Region;
pub use reader::{Reader, ReaderBuilder, Records};
pub use record::Record;
pub use reference::{
    MemoryReference, MutexReference, RefCacheReference, ReferenceSource, SyncReferenceSource,
};
pub use writer::{ReferenceMode, Version, Writer, WriterBuilder};
