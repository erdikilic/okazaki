#![cfg_attr(docsrs, feature(doc_cfg))]
//! SAM/BAM data types shared by the `okazaki` crates, and a streaming SAM v1 text reader and
//! writer. Positions in SAM text records are 1-based; quality scores in owned records are raw
//! Phred values (the `+33` offset is applied only in text form). Borrowed types such as
//! [`RecordRef`] and [`AuxValue`] decode fields in place from the input bytes.
//!
//! The header, flag, CIGAR and auxiliary field types are shared with `okazaki-bam` and
//! `okazaki-cram`, whose records convert to and from [`Record`].
//!
//! # Main types
//!
//! - [`Header`], [`HeaderRecord`], [`ReferenceSequence`], [`SortOrder`]: header lines, kept in sync
//!   with the reference dictionary, and typed access to sort order, read groups and programs.
//! - [`Flags`]: FLAG bitfield.
//! - [`CigarOp`], [`CigarKind`]: CIGAR operations with BAM encoding.
//! - [`Tag`], [`AuxValue`], [`AuxIter`], [`AuxValueBuf`]: borrowed and owned auxiliary fields.
//! - [`base_mods`]: SAMtags `MM`/`ML` (and legacy `Mm`/`Ml`) base modification decoding.
//! - [`RecordRef`], [`Record`]: borrowed and owned alignment records.
//! - [`Reader`], [`Writer`]: streaming SAM text I/O. [`Writer::write_alignment_record`] writes any
//!   record type implementing [`FormatSam`], such as BAM and CRAM records.
//!
//! # Threads
//!
//! [`Reader`] and [`Writer`] parse and format on the calling thread. [`Reader::new`] takes any
//! [`std::io::BufRead`], so BGZF-compressed SAM can be read through
//! `okazaki_bgzf::MultithreadedReader`, which inflates on background threads, and written
//! through `okazaki_bgzf::MultithreadedWriter`. With the `rayon` feature (on by default),
//! [`Reader::par_for_each_chunk_on_pool`] splits the input at line boundaries into [`LineChunk`]s
//! that are parsed in parallel on a Rayon pool. For parallel BAM processing, see the readers of
//! `okazaki-bam`.
//!
//! # Examples
//!
//! ## Read and write SAM text
//!
//! ```
//! use std::io::Cursor;
//!
//! use okazaki_sam::{Reader, Record, Tag, Writer};
//!
//! let sam = b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n\
//!             r1\t0\tchr1\t100\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0\n";
//!
//! let mut reader = Reader::new(Cursor::new(&sam[..]));
//! let header = reader.read_header()?;
//! assert_eq!(header.references()[0].name, b"chr1");
//!
//! let mut record = Record::new();
//! assert!(reader.read_record(&mut record)?);
//! assert_eq!(record.alignment_start, Some(100)); // 1-based
//! assert_eq!(record.quality_scores, [40; 4]); // `I` is Phred 40
//! assert_eq!(record.aux[0].0, Tag::EDIT_DISTANCE);
//!
//! let mut writer = Writer::new(Vec::new());
//! writer.write_header(&header)?;
//! writer.write_record(&record)?;
//! assert_eq!(writer.into_inner()?, sam);
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Edit a header
//!
//! ```
//! use okazaki_sam::{Header, SortOrder};
//!
//! let mut header = Header::parse_sam_text(b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n")?;
//! header.set_sort_order(SortOrder::Coordinate);
//! header.add_read_group("rg1", [(*b"SM", b"sample1".to_vec())])?;
//! header.push_program(b"okazaki", Some(b"okazaki"), None, None)?;
//!
//! assert_eq!(header.sort_order(), Some(SortOrder::Coordinate));
//! assert_eq!(header.reference_id(b"chr1"), Some(0));
//! assert_eq!(
//!     header.to_sam_text(),
//!     b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:rg1\tSM:sample1\n\
//!       @PG\tID:okazaki\tPN:okazaki\n"
//! );
//! # Ok::<(), std::io::Error>(())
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
//! - `rayon` (default): enables chunk-parallel reading with `Reader::par_for_each_chunk` and
//!   `Reader::par_for_each_chunk_on_pool`, and the `LineChunk` and `LineChunkRecords` types.
//! - `serde`: derives `serde::Serialize` and `serde::Deserialize` on [`Flags`], CIGAR kinds and
//!   operations, tags and array subtypes, and the header's reference sequences, records and sort
//!   order.
//! - `async`: enables the `async` module, an asynchronous SAM text reader on Tokio. Not supported
//!   on `wasm32`.

#[cfg(feature = "async")]
pub mod r#async;
#[path = "aux_data/mod.rs"]
pub mod aux;
pub mod base_mods;
pub mod cigar;
pub mod flags;
pub mod header;
pub mod io;
#[cfg(feature = "rayon")]
mod parallel;
pub mod record;

pub use aux::{
    ArraySubtype, AsTag, AuxArray, AuxArrayBuf, AuxField, AuxIter, AuxValue, AuxValueBuf,
    FromAuxValue, HexBytes, IntoAuxValue, Tag, TagPredicate, TagPredicateBuilder, ZString,
    format_aux_buf_text, format_aux_text, parse_aux_text_field, parse_aux_text_fields,
};
pub use cigar::{CigarKind, CigarOp};
pub use flags::Flags;
pub use header::{AddedProgram, Header, HeaderRecord, ReferenceSequence, SortOrder};
pub use io::{FormatSam, Reader, Records, Writer};
#[cfg(feature = "rayon")]
pub use parallel::{LineChunk, LineChunkRecords};
pub use record::{AuxTextIter, Record, RecordRef, parse_cigar_into};
