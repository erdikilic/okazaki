//! The CSI index: parsing, serialization and chunk queries.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Cursor, Read, Write};
use std::path::Path;

use okazaki_bgzf::{Reader as BgzfReader, VirtualPosition, Writer as BgzfWriter};

use crate::binning::{
    DEFAULT_DEPTH, DEFAULT_MIN_SHIFT, bin_count, check_parameters, for_each_level_range,
    level_first_bin, max_position, metadata_bin,
};
use crate::{BinningIndex, Chunk, merge_chunks};

const CSI_MAGIC: &[u8; 4] = b"CSI\x01";

/// Upper bound on elements reserved up front from a count read from the index.
const MAX_PREALLOC_ITEMS: usize = 4096;

/// Contents of the metadata pseudo-bin of a reference sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Metadata {
    /// Virtual position of the first record placed on the reference.
    pub start: VirtualPosition,
    /// Virtual position just past the last record placed on the reference.
    pub end: VirtualPosition,
    /// Number of records on the reference without the unmapped flag; for VCF and BCF, the
    /// number of records.
    pub mapped_record_count: u64,
    /// Number of records on the reference with the unmapped flag (placed unmapped reads); 0 for
    /// VCF and BCF.
    pub unmapped_record_count: u64,
}

/// A CSI bin: its chunks and the offset used to skip chunks before a query start.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Bin {
    /// Virtual position of the first record overlapping the bin's first `2^min_shift`-base
    /// window, or of the nearest earlier record (`loffset`); chunks ending at or before it hold
    /// no record at or after that window.
    pub loffset: VirtualPosition,
    /// Chunks of the records placed in this bin.
    pub chunks: Vec<Chunk>,
}

/// CSI index of one reference sequence.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ReferenceIndex {
    /// Bins by bin ID. The metadata pseudo-bin is stored in [`ReferenceIndex::metadata`].
    pub bins: BTreeMap<u32, Bin>,
    /// Contents of the metadata pseudo-bin, if present.
    pub metadata: Option<Metadata>,
}

/// A parsed or built CSI index (`.csi`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Index {
    /// Size of the smallest bin, as a power of two.
    pub min_shift: u8,
    /// Number of bin levels below the root.
    pub depth: u8,
    /// Format-specific auxiliary data: empty for BAM and BCF, the tabix layout and sequence
    /// names for tab-delimited files such as VCF.
    pub aux: Vec<u8>,
    /// Per-reference indexes, by reference ID.
    pub references: Vec<ReferenceIndex>,
    /// Number of records without a reference, if present in the index.
    pub unplaced_unmapped_count: Option<u64>,
}

impl Default for Index {
    fn default() -> Self {
        Self {
            min_shift: DEFAULT_MIN_SHIFT,
            depth: DEFAULT_DEPTH,
            aux: Vec::new(),
            references: Vec::new(),
            unplaced_unmapped_count: None,
        }
    }
}

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

fn read_array<const N: usize, R: Read>(r: &mut R) -> io::Result<[u8; N]> {
    let mut b = [0u8; N];
    r.read_exact(&mut b)?;
    Ok(b)
}

fn read_u64<R: Read>(r: &mut R) -> io::Result<u64> {
    read_array::<8, _>(r).map(u64::from_le_bytes)
}

fn read_vpos<R: Read>(r: &mut R) -> io::Result<VirtualPosition> {
    read_u64(r).map(VirtualPosition::from_raw)
}

fn read_optional_u64<R: Read>(r: &mut R) -> io::Result<Option<u64>> {
    let mut buf = [0u8; 8];
    let mut filled = 0;
    while filled < buf.len() {
        match r.read(&mut buf[filled..]) {
            Ok(0) if filled == 0 => return Ok(None),
            Ok(0) => {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated CSI unplaced record count",
                ));
            },
            Ok(n) => filled += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {},
            Err(e) => return Err(e),
        }
    }
    Ok(Some(u64::from_le_bytes(buf)))
}

/// Reads a signed 32-bit count or parameter and rejects negative values.
fn read_count<R: Read>(r: &mut R, what: &str) -> io::Result<usize> {
    let n = i32::from_le_bytes(read_array::<4, _>(r)?);
    usize::try_from(n).map_err(|_| invalid(format!("negative CSI {what}: {n}")))
}

fn count_bytes(n: usize, what: &str) -> io::Result<[u8; 4]> {
    i32::try_from(n)
        .map(i32::to_le_bytes)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, format!("too many CSI {what}")))
}

impl ReferenceIndex {
    /// Returns the smallest `loffset` that is safe for a query starting at `start`: the offset of
    /// the closest existing bin whose first window is at or before the window of `start`.
    ///
    /// Bins are searched leftwards on the lowest level from the bin of `start`, then on each
    /// coarser level from the parent, as htslib does.
    fn min_offset(&self, start: u64, min_shift: u8, depth: u8) -> VirtualPosition {
        let mut bin = level_first_bin(depth) + (start >> min_shift) as u32;
        while bin > 0 {
            if let Some(b) = self.bins.get(&bin) {
                return b.loffset;
            }
            let parent = (bin - 1) >> 3;
            if bin > (parent << 3) + 1 {
                bin -= 1;
            } else {
                bin = parent;
            }
        }
        self.bins
            .get(&0)
            .map_or(VirtualPosition::MIN, |b| b.loffset)
    }
}

impl Index {
    /// Reads a `.csi` index from a file path.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened, and the errors listed for
    /// [`Index::read`].
    pub fn read_from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        Self::read(BufReader::new(File::open(path)?))
    }

    /// Reads a `.csi` index from `reader`.
    ///
    /// The stream is normally BGZF-compressed; an uncompressed stream that starts with the
    /// `CSI\x01` magic number is also accepted. A metadata pseudo-bin with exactly two chunks is
    /// stored in [`ReferenceIndex::metadata`] rather than in [`ReferenceIndex::bins`]. The
    /// trailing count of unplaced records is optional; when the stream ends before it,
    /// [`Index::unplaced_unmapped_count`] is `None`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the magic number is not `CSI\x01`, a count is
    /// negative, `min_shift` and `depth` are outside the supported limits (see
    /// [`binning::check_parameters`](crate::binning::check_parameters)), a bin ID is duplicated
    /// or out of range, or a metadata pseudo-bin does not have exactly two chunks;
    /// [`io::ErrorKind::UnexpectedEof`] if the stream ends inside the index body or inside a
    /// partial trailing unplaced-record count; and any BGZF decoding error.
    pub fn read<R: Read>(mut reader: R) -> io::Result<Self> {
        let magic = read_array::<4, _>(&mut reader)?;
        if &magic == CSI_MAGIC {
            return Self::parse_body(&mut reader);
        }
        let mut bgzf = BgzfReader::new(Cursor::new(magic).chain(reader));
        if &read_array::<4, _>(&mut bgzf)? != CSI_MAGIC {
            return Err(invalid("invalid CSI magic number (expected CSI\\x01)"));
        }
        Self::parse_body(&mut bgzf)
    }

    fn parse_body<R: Read>(reader: &mut R) -> io::Result<Self> {
        let min_shift = read_count(reader, "min_shift")?;
        let depth = read_count(reader, "depth")?;
        let (Ok(min_shift), Ok(depth)) = (u8::try_from(min_shift), u8::try_from(depth)) else {
            return Err(invalid(format!(
                "unsupported CSI parameters min_shift={min_shift}, depth={depth}"
            )));
        };
        check_parameters(min_shift, depth).map_err(|e| invalid(e.to_string()))?;
        let max_bins = bin_count(depth);
        let meta_bin = metadata_bin(depth);

        let l_aux = read_count(reader, "auxiliary data length")?;
        let mut aux = Vec::new();
        if reader.take(l_aux as u64).read_to_end(&mut aux)? < l_aux {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated CSI auxiliary data",
            ));
        }

        let n_ref = read_count(reader, "reference count")?;
        let mut references = Vec::with_capacity(n_ref.min(MAX_PREALLOC_ITEMS));
        for _ in 0..n_ref {
            let n_bin = read_count(reader, "bin count")?;
            let mut reference = ReferenceIndex::default();
            for _ in 0..n_bin {
                let bin = u32::from_le_bytes(read_array::<4, _>(reader)?);
                let loffset = read_vpos(reader)?;
                let n_chunk = read_count(reader, "chunk count")?;
                let mut chunks = Vec::with_capacity(n_chunk.min(MAX_PREALLOC_ITEMS));
                for _ in 0..n_chunk {
                    chunks.push(Chunk::new(read_vpos(reader)?, read_vpos(reader)?));
                }
                if bin == meta_bin {
                    if chunks.len() != 2 {
                        return Err(invalid(format!(
                            "CSI metadata bin {bin} has {} chunks (expected 2)",
                            chunks.len()
                        )));
                    }
                    if reference.metadata.is_some() {
                        return Err(invalid(format!("duplicate CSI metadata bin {bin}")));
                    }
                    reference.metadata = Some(Metadata {
                        start: chunks[0].start,
                        end: chunks[0].end,
                        mapped_record_count: chunks[1].start.as_raw(),
                        unmapped_record_count: chunks[1].end.as_raw(),
                    });
                } else {
                    if bin >= max_bins {
                        return Err(invalid(format!(
                            "CSI bin ID {bin} is out of range for depth {depth}"
                        )));
                    }
                    if reference
                        .bins
                        .insert(bin, Bin { loffset, chunks })
                        .is_some()
                    {
                        return Err(invalid(format!("duplicate CSI bin ID {bin}")));
                    }
                }
            }
            references.push(reference);
        }

        let unplaced_unmapped_count = read_optional_u64(reader)?;

        Ok(Self {
            min_shift,
            depth,
            aux,
            references,
            unplaced_unmapped_count,
        })
    }

    /// Writes the index to a `.csi` file at `path` (see [`Index::write`]).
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

    /// Writes this index as a BGZF-compressed `.csi` stream, including the BGZF end-of-file
    /// marker.
    ///
    /// Bins are written in ascending bin ID order, followed by the metadata pseudo-bin (with an
    /// `loffset` of 0) when [`ReferenceIndex::metadata`] is set. The count of unplaced records
    /// is written only when [`Index::unplaced_unmapped_count`] is `Some`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `min_shift` and `depth` are outside the
    /// supported limits, a reference contains the metadata pseudo-bin or an out-of-range bin ID
    /// in [`ReferenceIndex::bins`], or a count does not fit in a signed 32-bit integer, and any
    /// error reported by `writer`.
    pub fn write<W: Write>(&self, writer: W) -> io::Result<()> {
        check_parameters(self.min_shift, self.depth)?;
        let max_bins = bin_count(self.depth);
        let meta_bin = metadata_bin(self.depth);
        for r in &self.references {
            if r.bins.contains_key(&meta_bin) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "CSI reference contains metadata bin {meta_bin} in bins; \
                         use ReferenceIndex::metadata instead"
                    ),
                ));
            }
            if let Some(&bin) = r.bins.keys().next_back()
                && bin >= max_bins
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("CSI bin ID {bin} is out of range for depth {}", self.depth),
                ));
            }
        }
        let mut w = BgzfWriter::new(BufWriter::new(writer));
        w.write_all(CSI_MAGIC)?;
        w.write_all(&i32::from(self.min_shift).to_le_bytes())?;
        w.write_all(&i32::from(self.depth).to_le_bytes())?;
        w.write_all(&count_bytes(self.aux.len(), "auxiliary bytes")?)?;
        w.write_all(&self.aux)?;
        w.write_all(&count_bytes(self.references.len(), "references")?)?;

        for r in &self.references {
            let n_bin = r.bins.len() + usize::from(r.metadata.is_some());
            w.write_all(&count_bytes(n_bin, "bins")?)?;
            for (&bin, b) in &r.bins {
                w.write_all(&bin.to_le_bytes())?;
                w.write_all(&b.loffset.as_raw().to_le_bytes())?;
                w.write_all(&count_bytes(b.chunks.len(), "chunks")?)?;
                for c in &b.chunks {
                    w.write_all(&c.start.as_raw().to_le_bytes())?;
                    w.write_all(&c.end.as_raw().to_le_bytes())?;
                }
            }
            if let Some(m) = r.metadata {
                w.write_all(&meta_bin.to_le_bytes())?;
                w.write_all(&0u64.to_le_bytes())?;
                w.write_all(&2i32.to_le_bytes())?;
                for v in [
                    m.start.as_raw(),
                    m.end.as_raw(),
                    m.mapped_record_count,
                    m.unmapped_record_count,
                ] {
                    w.write_all(&v.to_le_bytes())?;
                }
            }
        }
        if let Some(n) = self.unplaced_unmapped_count {
            w.write_all(&n.to_le_bytes())?;
        }
        w.finish()?.flush()
    }

    /// Returns the exclusive upper bound on coordinates addressable by this index (see
    /// [`binning::max_position`](crate::binning::max_position)), or 0 if `min_shift` and
    /// `depth` are outside the supported limits.
    pub fn max_position(&self) -> u64 {
        if check_parameters(self.min_shift, self.depth).is_err() {
            return 0;
        }
        max_position(self.min_shift, self.depth)
    }

    /// Returns merged BGZF chunks that may hold records overlapping the 0-based half-open
    /// interval `[start, end)` on `reference_id`.
    ///
    /// Chunks ending at or before the `loffset` of the closest indexed bin at or before `start`
    /// are skipped. The result is sorted by start position, and overlapping or adjacent chunks
    /// are merged. Returns no chunks if `reference_id` is not in the index, if `start >= end`,
    /// or if `min_shift` and `depth` are outside the supported limits.
    pub fn query_chunks(&self, reference_id: usize, start: u64, end: u64) -> Vec<Chunk> {
        let Some(reference) = self.references.get(reference_id) else {
            return Vec::new();
        };
        let end = end.min(self.max_position());
        if start >= end {
            return Vec::new();
        }
        let min_offset = reference.min_offset(start, self.min_shift, self.depth);
        let mut chunks = Vec::new();
        for_each_level_range(start, end, self.min_shift, self.depth, |first, last| {
            for b in reference.bins.range(first..=last).map(|(_, b)| b) {
                chunks.extend(b.chunks.iter().filter(|c| c.end > min_offset));
            }
        });
        merge_chunks(chunks)
    }

    /// Returns the virtual position just past the last record placed on a reference (see
    /// [`BinningIndex::last_placed_record_end`]).
    pub fn last_placed_record_end(&self) -> Option<VirtualPosition> {
        self.references
            .iter()
            .flat_map(|r| {
                let chunk_ends = r.bins.values().flat_map(|b| b.chunks.iter().map(|c| c.end));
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

#[cfg(test)]
mod tests {
    use super::*;

    fn vp(raw: u64) -> VirtualPosition {
        VirtualPosition::from_raw(raw)
    }

    fn sample() -> Index {
        let mut reference = ReferenceIndex::default();
        reference.bins.insert(
            4681,
            Bin {
                loffset: vp(10),
                chunks: vec![Chunk::new(vp(10), vp(20))],
            },
        );
        reference.bins.insert(
            4682,
            Bin {
                loffset: vp(20),
                chunks: vec![Chunk::new(vp(20), vp(30))],
            },
        );
        reference.metadata = Some(Metadata {
            start: vp(10),
            end: vp(30),
            mapped_record_count: 2,
            unmapped_record_count: 1,
        });
        Index {
            aux: b"aux".to_vec(),
            references: vec![reference, ReferenceIndex::default()],
            unplaced_unmapped_count: Some(4),
            ..Index::default()
        }
    }

    #[test]
    fn round_trips_through_bgzf_and_plain_bytes() {
        let index = sample();
        let mut bytes = Vec::new();
        index.write(&mut bytes).unwrap();
        assert!(okazaki_bgzf::is_bgzf(&bytes));
        assert_eq!(Index::read(bytes.as_slice()).unwrap(), index);

        let mut plain = Vec::new();
        BgzfReader::new(bytes.as_slice())
            .read_to_end(&mut plain)
            .unwrap();
        assert_eq!(Index::read(plain.as_slice()).unwrap(), index);
        plain.truncate(plain.len() - 8);
        assert_eq!(
            Index::read(plain.as_slice())
                .unwrap()
                .unplaced_unmapped_count,
            None
        );
        plain[0] = b'X';
        assert!(Index::read(plain.as_slice()).is_err());
    }

    #[test]
    fn queries_skip_chunks_before_the_linear_offset() {
        let index = sample();
        assert_eq!(index.query_chunks(0, 0, 1), [Chunk::new(vp(10), vp(20))]);
        assert_eq!(
            index.query_chunks(0, 16_384, 16_385),
            [Chunk::new(vp(20), vp(30))]
        );
        assert_eq!(
            index.query_chunks(0, 0, 1 << 20),
            [Chunk::new(vp(10), vp(30))]
        );
        assert!(index.query_chunks(1, 0, 10).is_empty());
        assert!(index.query_chunks(2, 0, 10).is_empty());
        assert!(index.query_chunks(0, 10, 10).is_empty());
        assert_eq!(index.last_placed_record_end(), Some(vp(30)));
        assert_eq!(Index::default().last_placed_record_end(), None);
    }

    #[test]
    fn rejects_unsupported_parameters() {
        let index = Index {
            depth: 11,
            ..Index::default()
        };
        assert_eq!(
            index.write(Vec::new()).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );
        assert!(index.query_chunks(0, 0, 1).is_empty());
        assert_eq!(index.max_position(), 0);
    }

    type RawBin<'a> = (u32, u64, &'a [(u64, u64)]);

    fn raw_single_ref(bins: &[RawBin<'_>], tail: &[u8]) -> Vec<u8> {
        let mut out = Vec::new();
        out.extend_from_slice(CSI_MAGIC);
        out.extend_from_slice(&i32::from(DEFAULT_MIN_SHIFT).to_le_bytes());
        out.extend_from_slice(&i32::from(DEFAULT_DEPTH).to_le_bytes());
        out.extend_from_slice(&0i32.to_le_bytes());
        out.extend_from_slice(&1i32.to_le_bytes());
        out.extend_from_slice(&(bins.len() as i32).to_le_bytes());
        for &(bin, loffset, chunks) in bins {
            out.extend_from_slice(&bin.to_le_bytes());
            out.extend_from_slice(&loffset.to_le_bytes());
            out.extend_from_slice(&(chunks.len() as i32).to_le_bytes());
            for &(start, end) in chunks {
                out.extend_from_slice(&start.to_le_bytes());
                out.extend_from_slice(&end.to_le_bytes());
            }
        }
        out.extend_from_slice(tail);
        out
    }

    struct InterruptingReader<'a> {
        data: &'a [u8],
        pos: usize,
        interrupt_next: bool,
    }

    impl Read for InterruptingReader<'_> {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            self.interrupt_next = !self.interrupt_next;
            if self.interrupt_next {
                return Err(io::Error::from(io::ErrorKind::Interrupted));
            }
            if self.pos >= self.data.len() || buf.is_empty() {
                return Ok(0);
            }
            buf[0] = self.data[self.pos];
            self.pos += 1;
            Ok(1)
        }
    }

    #[test]
    fn rejects_partial_trailing_unplaced_count() {
        for partial_len in 1..8 {
            let raw = raw_single_ref(&[], &vec![0u8; partial_len]);
            let err = Index::read(raw.as_slice()).unwrap_err();
            assert_eq!(
                err.kind(),
                io::ErrorKind::UnexpectedEof,
                "len={partial_len}"
            );
        }

        let no_tail = raw_single_ref(&[], &[]);
        let reader = InterruptingReader {
            data: &no_tail,
            pos: 0,
            interrupt_next: false,
        };
        assert_eq!(Index::read(reader).unwrap().unplaced_unmapped_count, None);

        let with_tail = raw_single_ref(&[], &42u64.to_le_bytes());
        let reader = InterruptingReader {
            data: &with_tail,
            pos: 0,
            interrupt_next: false,
        };
        assert_eq!(
            Index::read(reader).unwrap().unplaced_unmapped_count,
            Some(42)
        );
    }

    #[test]
    fn rejects_duplicate_malformed_and_out_of_range_bins() {
        let meta_bin = metadata_bin(DEFAULT_DEPTH);

        let dup_regular = raw_single_ref(&[(4681, 0, &[(1, 2)]), (4681, 0, &[(3, 4)])], &[]);
        assert_eq!(
            Index::read(dup_regular.as_slice()).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );

        let dup_meta = raw_single_ref(
            &[
                (meta_bin, 0, &[(1, 2), (3, 4)]),
                (meta_bin, 0, &[(5, 6), (7, 8)]),
            ],
            &[],
        );
        assert_eq!(
            Index::read(dup_meta.as_slice()).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );

        for bad_chunks in [&[][..], &[(1, 2)][..], &[(1, 2), (3, 4), (5, 6)][..]] {
            let raw = raw_single_ref(&[(meta_bin, 0, bad_chunks)], &[]);
            assert_eq!(
                Index::read(raw.as_slice()).unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );
        }

        for bad_bin in [bin_count(DEFAULT_DEPTH), meta_bin + 1, u32::MAX] {
            let raw = raw_single_ref(&[(bad_bin, 0, &[(1, 2)])], &[]);
            assert_eq!(
                Index::read(raw.as_slice()).unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );
        }
    }

    #[test]
    fn write_rejects_metadata_and_out_of_range_bins() {
        let meta_bin = metadata_bin(DEFAULT_DEPTH);

        let mut with_meta_in_bins = sample();
        with_meta_in_bins.references[0]
            .bins
            .insert(meta_bin, Bin::default());
        assert_eq!(
            with_meta_in_bins.write(Vec::new()).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );

        let mut without_metadata_field = sample();
        without_metadata_field.references[0].metadata = None;
        without_metadata_field.references[0]
            .bins
            .insert(meta_bin, Bin::default());
        assert_eq!(
            without_metadata_field.write(Vec::new()).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );

        let mut out_of_range = sample();
        out_of_range.references[0]
            .bins
            .insert(bin_count(DEFAULT_DEPTH), Bin::default());
        assert_eq!(
            out_of_range.write(Vec::new()).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );
    }
}
