//! CSI indexes (coordinate-sorted index, CSIv1) of BAM files: construction from a sorted BAM
//! stream. [`IndexedReader`](crate::IndexedReader) queries BAM files through them.
//!
//! The index type and its reading, writing and chunk queries come from `okazaki-csi` and are
//! re-exported here. CSI generalizes the BAI binning scheme; larger depths index references
//! longer than `2^29` bases.
//!
//! # Example
//!
//! ```
//! use std::io::Cursor;
//!
//! use okazaki_bam::{IndexedReader, RecordBuilder, Region, Writer, csi};
//! use okazaki_bgzf::Reader as BgzfReader;
//! use okazaki_sam::{CigarKind, CigarOp, Flags, Header};
//!
//! let mut header = Header::new();
//! header.add_reference("chr1", 1 << 30)?;
//!
//! let mut writer = Writer::new(Vec::new());
//! writer.write_header(&header)?;
//! for (name, pos) in [("a", 100), ("b", 700_000_000)] {
//!     let record = RecordBuilder::new()
//!         .set_name(name)
//!         .set_flags(Flags::empty())
//!         .set_reference_id(Some(0))
//!         .set_alignment_start(Some(pos + 1))
//!         .set_cigar(vec![CigarOp::new(CigarKind::Match, 4)])
//!         .set_sequence("ACGT")
//!         .build()?;
//!     writer.write_record(record.as_ref())?;
//! }
//! let bam = writer.finish()?;
//!
//! // The 1 Gbp reference needs one level more than the default depth.
//! let index = csi::build_from_bgzf(BgzfReader::new(Cursor::new(&bam)))?;
//! assert_eq!((index.min_shift, index.depth), (14, 6));
//!
//! let mut bytes = Vec::new();
//! index.write(&mut bytes)?;
//! let index = csi::Index::read(bytes.as_slice())?;
//!
//! let mut reader = IndexedReader::new(Cursor::new(&bam), index);
//! reader.read_header()?;
//! let region = Region::new("chr1", 700_000_000..=700_000_001)?;
//! let names: Vec<Vec<u8>> = reader
//!     .query(&region)?
//!     .map(|r| r.map(|rec| rec.as_ref().raw_name().to_vec()))
//!     .collect::<std::io::Result<_>>()?;
//! assert_eq!(names, [b"b".to_vec()]);
//! # Ok::<(), std::io::Error>(())
//! ```

use std::io::{self, Read};

use okazaki_bgzf::Reader as BgzfReader;
use okazaki_csi::binning::depth_for_length;
pub use okazaki_csi::binning::{DEFAULT_DEPTH, DEFAULT_MIN_SHIFT, MAX_DEPTH, MAX_TOTAL_SHIFT};
pub use okazaki_csi::{Bin, Index, Metadata, ReferenceIndex, binning};
use okazaki_csi::{Chunk, Indexer};

use crate::index::{IndexedRecord, walk_sorted_records};
use crate::reader::read_header;

/// Builds a CSI index from a coordinate-sorted BGZF BAM stream with the default `min_shift` of
/// 14.
///
/// The depth is the default of 5, raised as htslib does when the longest reference in the
/// header plus 256 bases does not fit (see [`binning::depth_for_length`]). Otherwise behaves
/// like [`build_from_bgzf_with`].
///
/// # Errors
///
/// As for [`build_from_bgzf_with`].
pub fn build_from_bgzf<R: Read>(mut reader: BgzfReader<R>) -> io::Result<Index> {
    let header = read_header(&mut reader)?;
    let depth = default_depth(&header);
    build_records(
        &mut reader,
        header.references().len(),
        DEFAULT_MIN_SHIFT,
        depth,
    )
}

/// Returns the depth htslib uses for a BAM CSI index of `header`: at least the default of 5,
/// and enough to cover the longest reference plus 256 bases.
pub(crate) fn default_depth(header: &okazaki_sam::Header) -> u8 {
    let longest = header
        .references()
        .iter()
        .map(|r| u64::from(r.length))
        .max()
        .unwrap_or(0);
    DEFAULT_DEPTH.max(depth_for_length(DEFAULT_MIN_SHIFT, longest + 256))
}

/// Builds a CSI index with the given `min_shift` and `depth` from a coordinate-sorted BGZF BAM
/// stream.
///
/// The reader must be positioned at the start of the BAM file; the header is read and
/// discarded. The reference span of a record is taken from its CIGAR (at least 1), or is 1 for
/// records with the unmapped flag. Chunks of consecutive records in the same bin are merged,
/// every reference with records gets a metadata pseudo-bin, and
/// [`Index::unplaced_unmapped_count`] is always `Some`. Each bin's `loffset` is the virtual
/// offset of the first record overlapping the bin's first `2^min_shift`-base window, or of the
/// nearest earlier record when no record overlaps that window.
///
/// # Errors
///
/// Fails with [`io::ErrorKind::InvalidInput`] if `min_shift` and `depth` are outside the
/// supported limits. Fails with [`io::ErrorKind::InvalidData`] if the records are not
/// coordinate-sorted (placed records ordered by `(ref_id, pos)`, followed only by records
/// without a reference), if a record's `ref_id` is not in the header, if a record or its CIGAR
/// is malformed, or if any record extends beyond
/// [`binning::max_position`]`(min_shift, depth)`. Fails with [`io::ErrorKind::UnexpectedEof`] if
/// the stream ends inside a record, and returns any I/O or BGZF decoding error from `reader`.
pub fn build_from_bgzf_with<R: Read>(
    mut reader: BgzfReader<R>,
    min_shift: u8,
    depth: u8,
) -> io::Result<Index> {
    binning::check_parameters(min_shift, depth)?;
    let header = read_header(&mut reader)?;
    build_records(&mut reader, header.references().len(), min_shift, depth)
}

fn build_records<R: Read>(
    reader: &mut BgzfReader<R>,
    n_ref: usize,
    min_shift: u8,
    depth: u8,
) -> io::Result<Index> {
    let mut indexer = Indexer::new(min_shift, depth)?;
    let unplaced = walk_sorted_records(reader, n_ref, "CSI", |rec| add_record(&mut indexer, &rec))?;
    let mut index = indexer.build(n_ref);
    index.unplaced_unmapped_count = Some(unplaced);
    Ok(index)
}

/// Adds a placed BAM record to a CSI indexer.
pub(crate) fn add_record(indexer: &mut Indexer, rec: &IndexedRecord) -> io::Result<()> {
    let interval = (rec.beg >= 0).then(|| {
        let beg = rec.beg as u64;
        (beg, beg + rec.span as u64)
    });
    indexer.add_record(
        rec.ref_id,
        interval,
        !rec.unmapped,
        Chunk::new(rec.start, rec.end),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bai::reg2bins as bai_reg2bins;
    use crate::record::reg2bin as bai_reg2bin;

    #[test]
    fn default_parameters_match_bai_binning() {
        for (beg, end) in [
            (0u32, 1u32),
            (16_383, 16_385),
            (100_000, 300_000),
            (0, 1 << 29),
            ((1 << 29) - 1, 1 << 29),
            (5_000_000, 5_000_000),
        ] {
            assert_eq!(
                binning::reg2bin(u64::from(beg), u64::from(end), 14, 5),
                u32::from(bai_reg2bin(beg as i32, end as i32)),
                "[{beg}, {end})"
            );
            assert_eq!(
                binning::reg2bins(u64::from(beg), u64::from(end), 14, 5),
                bai_reg2bins(beg as i32, end as i32),
                "[{beg}, {end})"
            );
        }
    }
}
