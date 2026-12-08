#![cfg_attr(docsrs, feature(doc_cfg))]
//! Coordinate-sorted index (CSI, CSIv1) reading, writing and building, and the binning-index
//! interface shared by the CSI, BAI and tabix indexes of the `okazaki` crates.
//!
//! A binning index maps a genomic interval to the BGZF [`Chunk`]s of a coordinate-sorted file
//! that can hold records overlapping it. CSI generalizes the BAI and tabix scheme: the smallest
//! bin covers `2^min_shift` bases and the hierarchy has `depth` levels below the root, so an
//! index addresses coordinates below `2^(min_shift + 3 * depth)`. The defaults,
//! `min_shift = 14` and `depth = 5`, reproduce the BAI bins; larger depths index references
//! longer than `2^29` bases. In place of a linear index, every bin stores the virtual position
//! of the first record overlapping the bin's first `2^min_shift`-base window (`loffset`).
//!
//! # Main types
//!
//! - [`Index`]: a CSI index; [`Index::read`], [`Index::write`] and [`Index::query_chunks`].
//! - [`Indexer`]: builds an [`Index`] from records in file order.
//! - [`BinningIndex`]: the query interface implemented by [`Index`], `okazaki_bam::bai::Index` and
//!   `okazaki_vcf::tabix::Index`, used by the indexed readers.
//! - [`Chunk`], [`Metadata`]: virtual-position ranges and per-reference record counts.
//! - [`binning`]: bin arithmetic.
//!
//! Coordinates in this crate are 0-based and intervals half-open; the indexed readers of the
//! format crates take 1-based [`Region`](https://docs.rs/okazaki-core)s and convert them.
//!
//! The format crates build their indexes from files (`okazaki_bam::csi::build_from_bgzf`,
//! `okazaki_vcf::csi::build_from_vcf` and `okazaki_vcf::csi::build_from_bcf`) or while writing
//! (`okazaki_bam::WriterBuilder::set_index_format` and `okazaki_bam::Writer::finish_with_index`,
//! `okazaki_vcf::bcf::WriterBuilder::set_index` and `okazaki_vcf::bcf::Writer::finish_with_index`).
//!
//! # Examples
//!
//! Building, writing, reading and querying an index:
//!
//! ```
//! use okazaki_bgzf::VirtualPosition;
//! use okazaki_csi::{BinningIndex, Chunk, Index, Indexer};
//!
//! // Two records on reference 0, one starting beyond 2^29.
//! let mut indexer = Indexer::new(14, 5)?.set_max_depth(7);
//! let vp = VirtualPosition::from_raw;
//! indexer.add_record(0, Some((100, 200)), true, Chunk::new(vp(0), vp(50)))?;
//! indexer.add_record(
//!     0,
//!     Some((700_000_000, 700_000_100)),
//!     true,
//!     Chunk::new(vp(50), vp(90)),
//! )?;
//! let index = indexer.build(1);
//! assert_eq!(index.depth, 6);
//!
//! let mut csi = Vec::new();
//! index.write(&mut csi)?;
//! let index = Index::read(csi.as_slice())?;
//! assert_eq!(
//!     index.query_chunks(0, 699_999_999, 700_000_001),
//!     [Chunk::new(vp(50), vp(90))]
//! );
//! assert_eq!(index.last_placed_record_end(), Some(vp(90)));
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
//! - `libdeflate` (default): BGZF compression and decompression with the libdeflate C library
//!   (compression levels 0 to 12).
//! - `zlib-rs`: BGZF compression and decompression with the pure-Rust `zlib-rs` codec (levels 0 to
//!   9), used when `libdeflate` is disabled. With `default-features = false`, enable `libdeflate`
//!   or `zlib-rs`; without either the build fails with an error naming both.
//!
//! Index reading and querying need neither codec; the features select the codec of the
//! `okazaki-bgzf` dependency, which every okazaki crate that reads BGZF shares.

pub mod binning;
mod chunk;
mod index;
mod indexer;

pub use chunk::{Chunk, merge_chunks};
pub use index::{Bin, Index, Metadata, ReferenceIndex};
pub use indexer::Indexer;
use okazaki_bgzf::VirtualPosition;

/// A binning index: maps a genomic interval to the BGZF chunks that can hold records
/// overlapping it.
///
/// Implemented by the CSI [`Index`], the BAI index of `okazaki-bam` and the tabix index of
/// `okazaki-vcf`. The BAM indexed readers are generic over it.
pub trait BinningIndex {
    /// Returns sorted, merged BGZF chunks that contain every record overlapping the 0-based
    /// half-open interval `[start, end)` on reference `reference_id`.
    ///
    /// Returns no chunks if `reference_id` is not in the index or `start >= end`. The chunks
    /// may also hold records outside the interval, which readers filter out.
    fn query_chunks(&self, reference_id: usize, start: u64, end: u64) -> Vec<Chunk>;

    /// Returns the virtual position just past the last record placed on a reference, where the
    /// unplaced unmapped records of a coordinate-sorted file start; `None` if the index holds
    /// no placed records.
    fn last_placed_record_end(&self) -> Option<VirtualPosition>;

    /// Returns the number of records without a reference, if the index stores it.
    fn unplaced_unmapped_count(&self) -> Option<u64>;

    /// Returns the pseudo-bin [`Metadata`] (mapped and unmapped record counts and virtual-offset
    /// bounds) for `reference_id`, if stored by the index.
    fn reference_metadata(&self, _reference_id: usize) -> Option<Metadata> {
        None
    }
}

impl<I: BinningIndex + ?Sized> BinningIndex for &I {
    fn query_chunks(&self, reference_id: usize, start: u64, end: u64) -> Vec<Chunk> {
        (**self).query_chunks(reference_id, start, end)
    }

    fn last_placed_record_end(&self) -> Option<VirtualPosition> {
        (**self).last_placed_record_end()
    }

    fn unplaced_unmapped_count(&self) -> Option<u64> {
        (**self).unplaced_unmapped_count()
    }

    fn reference_metadata(&self, reference_id: usize) -> Option<Metadata> {
        (**self).reference_metadata(reference_id)
    }
}

impl<I: BinningIndex + ?Sized> BinningIndex for Box<I> {
    fn query_chunks(&self, reference_id: usize, start: u64, end: u64) -> Vec<Chunk> {
        (**self).query_chunks(reference_id, start, end)
    }

    fn last_placed_record_end(&self) -> Option<VirtualPosition> {
        (**self).last_placed_record_end()
    }

    fn unplaced_unmapped_count(&self) -> Option<u64> {
        (**self).unplaced_unmapped_count()
    }

    fn reference_metadata(&self, reference_id: usize) -> Option<Metadata> {
        (**self).reference_metadata(reference_id)
    }
}
