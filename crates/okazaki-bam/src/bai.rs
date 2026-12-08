//! BAI index (SAMv1 sections 5.2 and 5.3): parsing, serialization, and construction from a
//! sorted BAM stream. [`IndexedReader`](crate::IndexedReader) queries BAM files through it.
//!
//! All coordinates in this module are 0-based, and regions are half-open `[start, end)`.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;

use okazaki_bgzf::{Reader as BgzfReader, VirtualPosition};
use okazaki_csi::merge_chunks;
pub use okazaki_csi::{BinningIndex, Chunk, Metadata};

use crate::index::{IndexedRecord, push_chunk, walk_sorted_records};
use crate::reader::{MAX_PREALLOC_ITEMS, read_header};
use crate::record::reg2bin;

const BAI_MAGIC: &[u8; 4] = b"BAI\x01";

/// Metadata pseudo-bin ID defined by SAMv1 section 5.2.1.
pub const METADATA_BIN: u32 = 37450;

/// Exclusive upper bound on coordinates addressable by the BAI binning scheme (`2^29`).
pub const BAI_MAX_POS: u32 = 1 << 29;

/// BAI index for a single reference sequence.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ReferenceIndex {
    /// Map from BAI bin ID (`0..=37449`) to virtual-offset chunks.
    pub bins: BTreeMap<u32, Vec<Chunk>>,
    /// 16 kbp linear index (`ioffsets[pos >> 14]` = first virtual offset overlapping window).
    pub linear_index: Vec<VirtualPosition>,
    /// Optional pseudo-bin `37450` metadata.
    pub metadata: Option<Metadata>,
}

/// Parsed BAM Index (`.bam.bai`).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Index {
    /// Per-reference indexes, in header reference order.
    pub references: Vec<ReferenceIndex>,
    /// Trailing `n_no_coor` count of records without a reference, if present in the index.
    pub unplaced_unmapped_count: Option<u64>,
}

/// Computes all BAI bin IDs overlapping the 0-based half-open interval `[beg, end)` (SAMv1 §5.3).
///
/// Negative `beg` is clamped to `0` and `end` is clamped to [`BAI_MAX_POS`]; returns an empty
/// vector when the clamped interval is empty (`beg >= end`). Bins are listed level by level,
/// starting with bin `0`.
pub fn reg2bins(beg: i32, end: i32) -> Vec<u32> {
    let mut bins = Vec::with_capacity(64);
    let beg = beg.max(0);
    let end = end.min(BAI_MAX_POS as i32);
    if beg >= end {
        return bins;
    }
    let beg = beg as u32;
    let end = (end - 1) as u32;
    bins.push(0);
    for k in (1 + (beg >> 26))..=(1 + (end >> 26)) {
        bins.push(k);
    }
    for k in (9 + (beg >> 23))..=(9 + (end >> 23)) {
        bins.push(k);
    }
    for k in (73 + (beg >> 20))..=(73 + (end >> 20)) {
        bins.push(k);
    }
    for k in (585 + (beg >> 17))..=(585 + (end >> 17)) {
        bins.push(k);
    }
    for k in (4681 + (beg >> 14))..=(4681 + (end >> 14)) {
        bins.push(k);
    }
    bins
}

fn read_u32_le<R: Read>(r: &mut R) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

fn read_u64_le<R: Read>(r: &mut R) -> io::Result<u64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(u64::from_le_bytes(b))
}

impl Index {
    /// Reads a `.bai` index from a file path.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened or read, or under the conditions listed
    /// for [`Index::read`].
    pub fn read_from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let mut f = BufReader::new(File::open(path)?);
        Self::read(&mut f)
    }

    /// Reads a `.bai` index from any `Read` stream.
    ///
    /// A pseudo-bin [`METADATA_BIN`] with exactly two chunks is stored in
    /// [`ReferenceIndex::metadata`] rather than in [`ReferenceIndex::bins`]. The trailing
    /// `n_no_coor` count is optional; when the stream ends before it,
    /// [`Index::unplaced_unmapped_count`] is `None`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the magic number is not `BAI\x01`, and
    /// [`io::ErrorKind::UnexpectedEof`] if the stream ends inside the index body.
    pub fn read<R: Read>(mut reader: R) -> io::Result<Self> {
        Self::read_inner(&mut reader)
    }

    fn read_inner<R: Read>(reader: &mut R) -> io::Result<Self> {
        let mut magic = [0u8; 4];
        reader.read_exact(&mut magic)?;
        if &magic != BAI_MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BAI magic number (expected BAI\\x01)",
            ));
        }

        let n_ref = read_u32_le(reader)? as usize;
        let mut references = Vec::with_capacity(n_ref.min(MAX_PREALLOC_ITEMS));

        for _ in 0..n_ref {
            let n_bin = read_u32_le(reader)? as usize;
            let mut ref_idx = ReferenceIndex::default();

            for _ in 0..n_bin {
                let bin = read_u32_le(reader)?;
                let n_chunk = read_u32_le(reader)? as usize;
                let mut chunks = Vec::with_capacity(n_chunk.min(MAX_PREALLOC_ITEMS));
                for _ in 0..n_chunk {
                    let start = VirtualPosition::from_raw(read_u64_le(reader)?);
                    let end = VirtualPosition::from_raw(read_u64_le(reader)?);
                    chunks.push(Chunk::new(start, end));
                }
                if bin == METADATA_BIN && chunks.len() == 2 {
                    ref_idx.metadata = Some(Metadata {
                        start: chunks[0].start,
                        end: chunks[0].end,
                        mapped_record_count: chunks[1].start.as_raw(),
                        unmapped_record_count: chunks[1].end.as_raw(),
                    });
                } else {
                    ref_idx.bins.insert(bin, chunks);
                }
            }

            let n_intv = read_u32_le(reader)? as usize;
            let mut linear_index = Vec::with_capacity(n_intv.min(MAX_PREALLOC_ITEMS));
            for _ in 0..n_intv {
                linear_index.push(VirtualPosition::from_raw(read_u64_le(reader)?));
            }
            ref_idx.linear_index = linear_index;
            references.push(ref_idx);
        }

        // Optional trailing 8-byte `n_no_coor`: clean EOF yields `None`; 1..7 bytes is truncated.
        let mut tail = [0u8; 8];
        let mut read = 0usize;
        while read < tail.len() {
            match reader.read(&mut tail[read..]) {
                Ok(0) => break,
                Ok(n) => read += n,
                Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {},
                Err(e) => return Err(e),
            }
        }
        let unplaced_unmapped_count = match read {
            0 => None,
            8 => Some(u64::from_le_bytes(tail)),
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated BAI trailing n_no_coor count",
                ));
            },
        };

        Ok(Self {
            references,
            unplaced_unmapped_count,
        })
    }

    /// Writes the index to a `.bai` file at `path` (see [`Index::write`]).
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be created, and the errors listed for
    /// [`Index::write`].
    pub fn write_to_path(&self, path: impl AsRef<Path>) -> io::Result<()> {
        let mut writer = BufWriter::new(File::create(path)?);
        self.write(&mut writer)?;
        writer.flush()
    }

    /// Writes this `.bai` index in the SAMv1 §5.2 binary format.
    ///
    /// Bins are written in ascending bin ID order, followed by the metadata pseudo-bin when
    /// [`ReferenceIndex::metadata`] is set. The `n_no_coor` count is written only when
    /// [`Index::unplaced_unmapped_count`] is `Some`.
    ///
    /// # Errors
    ///
    /// Returns any error reported by `writer`.
    pub fn write<W: Write>(&self, mut writer: W) -> io::Result<()> {
        let writer = &mut writer;
        writer.write_all(BAI_MAGIC)?;
        writer.write_all(&(self.references.len() as u32).to_le_bytes())?;

        for r in &self.references {
            let n_bin = r.bins.len() + usize::from(r.metadata.is_some());
            writer.write_all(&(n_bin as u32).to_le_bytes())?;
            for (&bin, chunks) in &r.bins {
                writer.write_all(&bin.to_le_bytes())?;
                writer.write_all(&(chunks.len() as u32).to_le_bytes())?;
                for c in chunks {
                    writer.write_all(&c.start.as_raw().to_le_bytes())?;
                    writer.write_all(&c.end.as_raw().to_le_bytes())?;
                }
            }
            if let Some(m) = r.metadata {
                writer.write_all(&METADATA_BIN.to_le_bytes())?;
                writer.write_all(&2u32.to_le_bytes())?;
                writer.write_all(&m.start.as_raw().to_le_bytes())?;
                writer.write_all(&m.end.as_raw().to_le_bytes())?;
                writer.write_all(&m.mapped_record_count.to_le_bytes())?;
                writer.write_all(&m.unmapped_record_count.to_le_bytes())?;
            }
            writer.write_all(&(r.linear_index.len() as u32).to_le_bytes())?;
            for &vpos in &r.linear_index {
                writer.write_all(&vpos.as_raw().to_le_bytes())?;
            }
        }

        if let Some(n) = self.unplaced_unmapped_count {
            writer.write_all(&n.to_le_bytes())?;
        }
        Ok(())
    }

    /// Builds a BAI index from a coordinate-sorted BGZF BAM stream.
    ///
    /// The reader must be positioned at the start of the BAM file; the header is read and
    /// discarded. The reference span of a record is taken from its CIGAR (at least 1), or is 1
    /// for records with the unmapped flag. Chunks of consecutive records in the same bin are
    /// merged, and [`Index::unplaced_unmapped_count`] is always `Some`.
    ///
    /// # Errors
    ///
    /// Fails with [`io::ErrorKind::InvalidData`] if the records are not coordinate-sorted
    /// (placed records ordered by `(ref_id, pos)`, followed only by records without a
    /// reference), if a record's `ref_id` is not in the header, if a record or its CIGAR is
    /// malformed, or if any record extends beyond [`BAI_MAX_POS`], which requires a CSI index.
    /// Fails with [`io::ErrorKind::UnexpectedEof`] if the stream ends inside a record, and
    /// returns any I/O or BGZF decoding error from `reader`.
    pub fn build_from_bgzf<R: Read>(mut reader: BgzfReader<R>) -> io::Result<Self> {
        let header = read_header(&mut reader)?;
        let n_ref = header.references().len();
        let mut builder = Builder::new(n_ref);
        let unplaced_unmapped =
            walk_sorted_records(&mut reader, n_ref, "BAI", |rec| builder.add(&rec))?;
        Ok(builder.finish(unplaced_unmapped))
    }

    /// Returns merged BGZF virtual-offset chunks overlapping 0-based half-open `[start, end)` on
    /// `ref_id`.
    ///
    /// Chunks ending at or before the linear-index offset for `start` are skipped. The result
    /// is sorted by start position, and overlapping or adjacent chunks are merged. Returns an
    /// empty vector if `ref_id` is not in the index or `start >= end`. Chunks may contain records
    /// outside the region; [`IndexedReader::query`](crate::IndexedReader::query) filters them.
    pub fn query_chunks(&self, ref_id: usize, start: u64, end: u64) -> Vec<Chunk> {
        let Some(ref_idx) = self.references.get(ref_id) else {
            return Vec::new();
        };
        // Records indexed by BAI never extend past `BAI_MAX_POS`, so clamping loses nothing
        // and keeps both bounds within `i32`.
        let end = end.min(u64::from(BAI_MAX_POS));
        if start >= end {
            return Vec::new();
        }
        let (start, end) = (start as u32, end as u32);

        // Minimum virtual offset from 16 kbp linear index.
        let min_offset = {
            let win = (start as usize) >> 14;
            ref_idx
                .linear_index
                .get(win)
                .copied()
                .filter(|&v| v != VirtualPosition::MIN)
                .unwrap_or_else(|| {
                    ref_idx
                        .linear_index
                        .iter()
                        .take(win)
                        .rev()
                        .copied()
                        .find(|&v| v != VirtualPosition::MIN)
                        .unwrap_or(VirtualPosition::MIN)
                })
        };

        let mut chunks = Vec::new();
        for bin in reg2bins(start as i32, end as i32) {
            if let Some(list) = ref_idx.bins.get(&bin) {
                for &c in list {
                    if c.end > min_offset {
                        chunks.push(c);
                    }
                }
            }
        }

        merge_chunks(chunks)
    }

    /// Returns the virtual position just past the last record placed on a reference (see
    /// [`BinningIndex::last_placed_record_end`]).
    pub fn last_placed_record_end(&self) -> Option<VirtualPosition> {
        self.references
            .iter()
            .flat_map(|r| {
                let chunk_ends = r.bins.values().flat_map(|c| c.iter().map(|c| c.end));
                r.metadata.map(|m| m.end).into_iter().chain(chunk_ends)
            })
            .max()
    }
}

impl BinningIndex for Index {
    fn query_chunks(&self, reference_id: usize, start: u64, end: u64) -> Vec<Chunk> {
        Self::query_chunks(self, reference_id, start, end)
    }

    fn last_placed_record_end(&self) -> Option<VirtualPosition> {
        Self::last_placed_record_end(self)
    }

    fn unplaced_unmapped_count(&self) -> Option<u64> {
        self.unplaced_unmapped_count
    }

    fn reference_metadata(&self, reference_id: usize) -> Option<Metadata> {
        self.references.get(reference_id).and_then(|r| r.metadata)
    }
}

/// Builds a BAI index from placed records in file order.
#[derive(Debug)]
pub(crate) struct Builder {
    references: Vec<ReferenceIndex>,
}

impl Builder {
    pub(crate) fn new(n_ref: usize) -> Self {
        Self {
            references: vec![ReferenceIndex::default(); n_ref],
        }
    }

    /// Adds a placed record.
    ///
    /// # Errors
    ///
    /// Fails with [`io::ErrorKind::InvalidData`] if the record extends beyond [`BAI_MAX_POS`].
    pub(crate) fn add(&mut self, rec: &IndexedRecord) -> io::Result<()> {
        let ref_idx = &mut self.references[rec.ref_id];

        let meta = ref_idx.metadata.get_or_insert(Metadata {
            start: rec.start,
            end: rec.end,
            mapped_record_count: 0,
            unmapped_record_count: 0,
        });
        meta.end = rec.end;
        if rec.unmapped {
            meta.unmapped_record_count += 1;
        } else {
            meta.mapped_record_count += 1;
        }

        if rec.beg < 0 {
            return Ok(());
        }
        let beg = rec.beg;
        let end = u64::from(beg as u32).saturating_add(rec.span as u64);
        if end > u64::from(BAI_MAX_POS) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "alignment [{beg}, {end}) on reference {} exceeds the BAI coordinate limit \
                     of {BAI_MAX_POS}; use a CSI index instead",
                    rec.ref_id
                ),
            ));
        }
        // Both bounds are below `BAI_MAX_POS`, so they fit in `i32`.
        let end = end as i32;
        let bin = u32::from(reg2bin(beg, end));
        push_chunk(ref_idx.bins.entry(bin).or_default(), rec.start, rec.end);

        // 16 kbp linear index: the first record overlapping each window.
        let first_win = (beg as usize) >> 14;
        let last_win = ((end - 1).max(beg) as usize) >> 14;
        if ref_idx.linear_index.len() <= last_win {
            ref_idx
                .linear_index
                .resize(last_win + 1, VirtualPosition::MIN);
        }
        for slot in &mut ref_idx.linear_index[first_win..=last_win] {
            if *slot == VirtualPosition::MIN {
                *slot = rec.start;
            }
        }
        Ok(())
    }

    /// Replaces the end position `from` by `to`; see `okazaki_csi::Indexer::replace_end`.
    pub(crate) fn replace_end(&mut self, from: VirtualPosition, to: VirtualPosition) {
        for reference in &mut self.references {
            if let Some(meta) = reference.metadata.as_mut()
                && meta.end == from
            {
                meta.end = to;
            }
            for chunk in reference.bins.values_mut().flatten() {
                if chunk.end == from {
                    chunk.end = to;
                }
            }
        }
    }

    /// Completes the index with the count of records without a reference.
    pub(crate) fn finish(self, unplaced_unmapped: u64) -> Index {
        Index {
            references: self.references,
            unplaced_unmapped_count: Some(unplaced_unmapped),
        }
    }
}
