#![cfg_attr(docsrs, feature(doc_cfg))]
//! FASTA reading and writing, `.fai` indexes, and `samtools faidx`-style region fetches.
//!
//! Sequences are returned as stored, with line terminators removed and case preserved. Region
//! queries take a 1-based inclusive [`Region`] and read only the lines that hold the region,
//! from plain FASTA or from BGZF-compressed FASTA with a `.gzi` block index.
//!
//! # Main types
//!
//! - [`Reader`]: streaming reader for multi-line FASTA into a [`Record`]; [`Reader::from_path`] and
//!   [`ReaderBuilder`] detect plain, BGZF and gzip input.
//! - [`Record`] / [`RecordRef`]: owned and borrowed records.
//! - [`Writer`], [`WriterBuilder`] and [`append_record`]: FASTA output with configurable line
//!   wrapping.
//! - [`fai::Index`] and [`IndexedReader`]: `.fai` indexes and region queries ([`Region`], 1-based
//!   and inclusive) on plain or BGZF-compressed FASTA. [`IndexedReader`] is also the reference
//!   source of the `okazaki-cram` reader and writer.
//! - [`dict::Dictionary`] and [`dict::SequenceRecord`]: `.dict` sequence dictionaries with MD5
//!   checksum computation and SAM-header serialization.
//! - [`SharedReference`]: `Send + Sync` cached reference reader for concurrent multi-threaded
//!   region fetches over plain or BGZF-compressed FASTA.
//! - `async::Reader`, `async::Writer` and `async::WriterBuilder`: asynchronous FASTA reading and
//!   writing on Tokio (feature `async`).
//!
//! # Threads
//!
//! The readers and writers run on the calling thread. [`Reader::new`] takes any
//! [`std::io::BufRead`], so a BGZF-compressed FASTA file can be inflated on background threads
//! through `okazaki_bgzf::MultithreadedReader`.
//!
//! # Examples
//!
//! ## Read and write
//!
//! ```
//! use std::io::Cursor;
//!
//! use okazaki_fasta::{Reader, Record, WriterBuilder};
//!
//! let input = b">chr1 first\nACGT\nAC\n>chr2\nGGCC\n";
//! let mut reader = Reader::new(Cursor::new(&input[..]));
//! let mut writer = WriterBuilder::new()
//!     .set_line_width(Some(3))
//!     .build_from_writer(Vec::new());
//! let mut record = Record::default();
//!
//! while reader.read_record(&mut record)? {
//!     writer.write_record(record.as_ref())?;
//! }
//!
//! assert_eq!(
//!     writer.into_inner(),
//!     b">chr1 first\nACG\nTAC\n>chr2\nGGC\nC\n"
//! );
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Index a file and query regions
//!
//! ```
//! use okazaki_fasta::{IndexedReader, RecordRef, Region, Writer, fai};
//!
//! let path = std::env::temp_dir().join(format!("okazaki-fasta-doc-{}.fa", std::process::id()));
//! let mut writer = Writer::from_path(&path)?;
//! writer.write_record(RecordRef::new(b"chr1", &b"ACGT".repeat(100)))?;
//! writer.write_record(RecordRef::new(b"chr2", b"GGGGCCCC"))?;
//! writer.finish()?;
//!
//! // Write `<path>.fai`, as `samtools faidx` does.
//! let fai_path = path.with_extension("fa.fai");
//! fai::Index::build_from_path(&path)?.write_to_path(&fai_path)?;
//!
//! // Reads `<path>.fai`, or builds the index in memory when it is missing.
//! let mut reader = IndexedReader::from_path(&path)?;
//! assert_eq!(reader.query(&"chr1:61-64".parse()?)?, b"ACGT");
//! assert_eq!(reader.query(&Region::new("chr2", 4..=5)?)?, b"GC");
//! assert_eq!(reader.query(&Region::whole("chr2")?)?, b"GGGGCCCC");
//! # std::fs::remove_file(&path)?;
//! # std::fs::remove_file(&fai_path)?;
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! ## Read and write asynchronously
//!
//! ```
//! # #[cfg(feature = "async")]
//! # #[tokio::main(flavor = "current_thread")]
//! # async fn main() -> std::io::Result<()> {
//! use okazaki_fasta::r#async::{Reader, WriterBuilder};
//! use okazaki_fasta::{Record, RecordRef};
//!
//! let mut writer = WriterBuilder::new()
//!     .set_line_width(Some(4))
//!     .build_from_writer(Vec::new());
//! writer
//!     .write_record(RecordRef::new(b"chr1", b"ACGTACG"))
//!     .await?;
//! let text = writer.finish().await?;
//!
//! let mut reader = Reader::new(text.as_slice());
//! let mut record = Record::default();
//! assert!(reader.read_record(&mut record).await?);
//! assert_eq!(record.sequence, b"ACGTACG");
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
//! [`InvalidInput`](std::io::ErrorKind::InvalidInput) for invalid arguments,
//! [`NotFound`](std::io::ErrorKind::NotFound) for a sequence missing from the index,
//! [`UnexpectedEof`](std::io::ErrorKind::UnexpectedEof) for truncated input, and the kind of the
//! underlying reader or writer for I/O failures. Each function lists its kinds.
//!
//! # Feature flags
//!
//! - `libdeflate` (default): BGZF compression and decompression with the libdeflate C library
//!   (compression levels 0 to 12).
//! - `zlib-rs`: BGZF compression and decompression with the pure-Rust `zlib-rs` codec (levels 0 to
//!   9), used when `libdeflate` is disabled. With `default-features = false`, enable `libdeflate`
//!   or `zlib-rs`; without either the build fails with an error naming both.
//! - `async`: enables the `async` module, asynchronous FASTA reading and writing on Tokio. Not
//!   supported on `wasm32`.

#[cfg(feature = "async")]
pub mod r#async;
pub mod dict;
pub mod fai;
mod indexed_reader;
mod reader;
mod record;
mod reference;
mod writer;

pub use indexed_reader::IndexedReader;
pub use okazaki_core::Region;
pub use reader::{Reader, ReaderBuilder, Records};
pub use record::{Record, RecordRef};
pub use reference::SharedReference;
pub use writer::{Writer, WriterBuilder, append_record};

/// Probes the leading buffered bytes of `reader` for BGZF and plain-gzip headers, retrying
/// `io::ErrorKind::Interrupted` (`EINTR`).
pub(crate) fn probe_gzip_magic<R: std::io::BufRead>(
    reader: &mut R,
) -> std::io::Result<(bool, bool)> {
    loop {
        match reader.fill_buf() {
            Ok(head) => return Ok((okazaki_bgzf::is_bgzf(head), head.starts_with(&[0x1f, 0x8b]))),
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {},
            Err(e) => return Err(e),
        }
    }
}
