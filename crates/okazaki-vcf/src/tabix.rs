//! Tabix (`.tbi`) indexes: building, reading, writing, and region queries on BGZF-compressed
//! VCF.
//!
//! [`Index`] is a tabix index: a BGZF-compressed binning index with the same bins and 16 KiB
//! linear index as BAI. [`Index::build`] indexes a BGZF-compressed, sorted tab-delimited file
//! (VCF, BED, GFF or another layout described by a [`Config`]), and [`Index::write`] writes
//! the `.tbi` file. [`IndexedReader`] uses an index to read only the BGZF blocks that can hold
//! records overlapping a region, and returns the records that overlap it.
//!
//! A VCF record covers the 1-based interval from POS to the largest of `POS + len(REF) - 1`,
//! INFO `END` (when at or after POS), `POS + |SVLEN| - 1` for a symbolic `<DEL>`, `<DUP>`,
//! `<CNV>` or `<INV>` ALT allele, and `POS + LEN - 1` for the FORMAT `LEN` of a `<*>` or
//! `<NON_REF>` reference block, as htslib 1.24 computes it when it builds an index. Positions
//! are limited to below 2^29, the range of the tabix binning scheme; larger coordinates need a
//! CSI index.
//!
//! ```
//! use std::io::{Cursor, Write};
//!
//! use okazaki_vcf::tabix::{Config, Index, IndexedReader};
//!
//! let vcf = concat!(
//!     "##fileformat=VCFv4.3\n",
//!     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
//!     "chr1\t100\t.\tA\tG\t.\t.\t.\n",
//!     "chr1\t20000\t.\tC\tT\t.\t.\t.\n",
//!     "chr2\t50\t.\tG\tA\t.\t.\t.\n",
//! );
//! let mut bgzf = okazaki_bgzf::Writer::new(Vec::new());
//! bgzf.write_all(vcf.as_bytes())?;
//! let data = bgzf.finish()?;
//!
//! let index = Index::build(okazaki_bgzf::Reader::new(data.as_slice()), &Config::VCF)?;
//! assert_eq!(index.names, ["chr1", "chr2"]);
//! let mut tbi = Vec::new();
//! index.write(&mut tbi)?;
//!
//! let index = Index::read(tbi.as_slice())?;
//! let mut reader = IndexedReader::new(Cursor::new(data), index)?;
//! let hits: Vec<u64> = reader
//!     .query("chr1:10,000-30,000")?
//!     .map(|r| r?.position())
//!     .collect::<std::io::Result<_>>()?;
//! assert_eq!(hits, [20_000]);
//! # Ok::<(), std::io::Error>(())
//! ```

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, Write};
use std::path::{Path, PathBuf};

use okazaki_bgzf::VirtualPosition;
use okazaki_core::{Region, TryIntoRegion};
use okazaki_csi::binning::reg2bins;
use okazaki_csi::merge_chunks;
pub use okazaki_csi::{BinningIndex, Chunk};

use crate::compression::EofBlockCheck;
use crate::header::Header;
use crate::indexing::{
    FORMAT_SAM, FORMAT_VCF, ReferenceBuilder, ZERO_BASED, column, interval_overlaps, line_interval,
    merge_intervals, vcf_end, walk_lines,
};
use crate::reader::Reader as VcfReader;
use crate::record::Record;

/// Bin number of the metadata pseudo-bin, which holds no record chunks.
const METADATA_BIN: u32 = 37_450;

/// Positions are limited to the range of the six-level binning scheme.
pub(crate) const MAX_POSITION: u64 = 1 << 29;

/// Width of one linear index window (`2^14` bases).
pub(crate) const LINEAR_SHIFT: u8 = 14;

/// Number of bin levels below the root.
pub(crate) const DEPTH: u8 = 5;

/// Upper bound on elements reserved up front from a count read from the index.
const MAX_PREALLOC_ITEMS: usize = 4096;

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// One bin of a reference sequence index.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Bin {
    /// Bin number.
    pub bin: u32,
    /// Chunks of records in this bin.
    pub chunks: Vec<Chunk>,
}

/// Index of one reference sequence.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ReferenceIndex {
    /// Bins, including the metadata pseudo-bin when present.
    pub bins: Vec<Bin>,
    /// Smallest virtual position of a record overlapping each 16 KiB window.
    pub intervals: Vec<VirtualPosition>,
}

/// The layout of a tab-delimited file: which columns hold the sequence name and the interval,
/// and which lines are headers. Stored in the tabix index.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Config {
    /// File format: 0 generic, 1 SAM, 2 VCF; bit 16 (`0x10000`) set for 0-based, half-open
    /// coordinates.
    pub format: i32,
    /// 1-based column of the sequence name.
    pub col_seq: i32,
    /// 1-based column of the start position.
    pub col_beg: i32,
    /// 1-based column of the end position, or 0 for none.
    pub col_end: i32,
    /// Leading character of header lines.
    pub meta: u8,
    /// Number of leading lines to skip.
    pub skip: i32,
}

impl Config {
    /// BED: sequence, 0-based start and exclusive end in columns 1 to 3.
    pub const BED: Self = Self {
        format: ZERO_BASED,
        col_seq: 1,
        col_beg: 2,
        col_end: 3,
        meta: b'#',
        skip: 0,
    };
    /// GFF and GTF: sequence in column 1, 1-based inclusive start and end in columns 4 and 5.
    pub const GFF: Self = Self {
        format: 0,
        col_seq: 1,
        col_beg: 4,
        col_end: 5,
        meta: b'#',
        skip: 0,
    };
    /// VCF: sequence in column 1, POS in column 2, the end derived from REF, INFO `END`, INFO
    /// `SVLEN` and FORMAT `LEN` (see the module documentation).
    pub const VCF: Self = Self {
        format: FORMAT_VCF,
        col_seq: 1,
        col_beg: 2,
        col_end: 0,
        meta: b'#',
        skip: 0,
    };
}

/// A tabix (`.tbi`) index: the column layout of the indexed file, its sequence names, and a
/// binning and linear index per sequence.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Index {
    /// File format: 0 generic, 1 SAM, 2 VCF; bit 16 set for 0-based, half-open coordinates.
    pub format: i32,
    /// 1-based column of the sequence name.
    pub col_seq: i32,
    /// 1-based column of the start position.
    pub col_beg: i32,
    /// 1-based column of the end position, or 0.
    pub col_end: i32,
    /// Leading character of header lines.
    pub meta: u8,
    /// Number of leading lines to skip.
    pub skip: i32,
    /// Reference sequence names.
    pub names: Vec<String>,
    /// Per-reference indexes, in the order of `names`.
    pub references: Vec<ReferenceIndex>,
    /// Number of records without coordinates, if recorded.
    pub unplaced_unmapped_count: Option<u64>,
}

fn read_bytes<const N: usize, R: Read>(r: &mut R) -> io::Result<[u8; N]> {
    let mut b = [0u8; N];
    r.read_exact(&mut b)?;
    Ok(b)
}

fn read_i32<R: Read>(r: &mut R) -> io::Result<i32> {
    read_bytes::<4, _>(r).map(i32::from_le_bytes)
}

fn read_u64<R: Read>(r: &mut R) -> io::Result<u64> {
    read_bytes::<8, _>(r).map(u64::from_le_bytes)
}

/// Reads an optional trailing little-endian `u64`, returning `Ok(None)` at clean EOF and
/// [`io::ErrorKind::UnexpectedEof`] if fewer than 8 bytes remain.
fn read_optional_u64<R: Read>(r: &mut R) -> io::Result<Option<u64>> {
    let mut buf = [0u8; 8];
    let mut n = 0;
    while n < buf.len() {
        match r.read(&mut buf[n..]) {
            Ok(0) if n == 0 => return Ok(None),
            Ok(0) => {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated trailing unplaced record count",
                ));
            },
            Ok(k) => n += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {},
            Err(e) => return Err(e),
        }
    }
    Ok(Some(u64::from_le_bytes(buf)))
}

fn read_count<R: Read>(r: &mut R, what: &str) -> io::Result<usize> {
    usize::try_from(read_i32(r)?).map_err(|_| invalid(format!("negative tabix {what} count")))
}

impl Index {
    /// Reads a BGZF-compressed `.tbi` file.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened, and the errors listed for
    /// [`Index::read`].
    pub fn read_from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        Self::read(BufReader::new(File::open(path)?))
    }

    /// Reads a BGZF-compressed `.tbi` index from `reader`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the magic number is not `TBI\1`, a count is
    /// negative, or a name is not UTF-8, and [`io::ErrorKind::UnexpectedEof`] if the data ends
    /// early.
    pub fn read<R: Read>(reader: R) -> io::Result<Self> {
        Self::read_decompressed(&mut okazaki_bgzf::Reader::new(reader))
    }

    /// Parses the decompressed bytes of the index.
    fn read_decompressed<R: Read>(reader: &mut R) -> io::Result<Self> {
        if read_bytes::<4, _>(reader)? != *b"TBI\x01" {
            return Err(invalid("invalid tabix magic number (expected TBI\\1)"));
        }
        let n_ref = read_count(reader, "reference")?;
        let (config, names) = read_layout(reader)?;
        if names.len() != n_ref {
            return Err(invalid(format!(
                "tabix index has {} names for {n_ref} references",
                names.len()
            )));
        }

        let mut references = Vec::with_capacity(n_ref.min(MAX_PREALLOC_ITEMS));
        for _ in 0..n_ref {
            let n_bin = read_count(reader, "bin")?;
            let mut bins = Vec::with_capacity(n_bin.min(MAX_PREALLOC_ITEMS));
            for _ in 0..n_bin {
                let bin = u32::from_le_bytes(read_bytes::<4, _>(reader)?);
                let n_chunk = read_count(reader, "chunk")?;
                let mut chunks = Vec::with_capacity(n_chunk.min(MAX_PREALLOC_ITEMS));
                for _ in 0..n_chunk {
                    chunks.push(Chunk::new(
                        VirtualPosition::from(read_u64(reader)?),
                        VirtualPosition::from(read_u64(reader)?),
                    ));
                }
                bins.push(Bin { bin, chunks });
            }
            let n_intv = read_count(reader, "interval")?;
            let mut intervals = Vec::with_capacity(n_intv.min(MAX_PREALLOC_ITEMS));
            for _ in 0..n_intv {
                intervals.push(VirtualPosition::from(read_u64(reader)?));
            }
            references.push(ReferenceIndex { bins, intervals });
        }

        let unplaced_unmapped_count = read_optional_u64(reader)?;

        Ok(Self {
            format: config.format,
            col_seq: config.col_seq,
            col_beg: config.col_beg,
            col_end: config.col_end,
            meta: config.meta,
            skip: config.skip,
            names,
            references,
            unplaced_unmapped_count,
        })
    }

    /// Builds an index of a BGZF-compressed tab-delimited file laid out as `config` describes,
    /// reading it from the start.
    ///
    /// Header lines (the first `config.skip` lines and lines starting with `config.meta`) and
    /// empty lines are skipped. Each data line is placed in the smallest bin that contains its
    /// interval (see [`Config`] and the module documentation for VCF); consecutive lines of a
    /// bin share one chunk. Every sequence gets the metadata pseudo-bin that htslib writes (the
    /// virtual positions of its first and last line, and its number of lines), and the linear
    /// index holds, for each 16 KiB window, the position of the first line overlapping it.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the lines are not sorted (the lines of a
    /// sequence must be contiguous and ordered by start), a line lacks a needed column or has a
    /// position that is not an integer, a sequence name is not UTF-8, or an interval ends beyond
    /// 2^29. Returns [`io::ErrorKind::Unsupported`] for the SAM format, and any error from the
    /// reader.
    pub fn build<R: Read>(
        mut reader: okazaki_bgzf::Reader<R>,
        config: &Config,
    ) -> io::Result<Self> {
        if config.format & 0xffff == FORMAT_SAM {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "tabix indexes of SAM files are not supported; index BAM with BAI or CSI",
            ));
        }
        let mut refs: Vec<ReferenceBuilder> = Vec::new();
        let names = walk_lines(&mut reader, config, |rec| {
            if rec.end > MAX_POSITION {
                return Err(invalid(format!(
                    "interval ending at {} exceeds the tabix limit of 2^29; use a CSI index",
                    rec.end
                )));
            }
            if rec.tid == refs.len() {
                refs.push(ReferenceBuilder::default());
            }
            refs[rec.tid].push(rec.beg, rec.end, rec.start, rec.stop, LINEAR_SHIFT, DEPTH);
            Ok(())
        })?;
        Ok(Self::from_builders(config, names, refs))
    }

    /// Finalizes a tabix [`Index`] from accumulated per-reference builders.
    pub(crate) fn from_builders(
        config: &Config,
        names: Vec<String>,
        refs: Vec<ReferenceBuilder>,
    ) -> Self {
        let references = refs
            .into_iter()
            .map(|r| {
                let intervals = r.linear_index();
                let mut bins: Vec<Bin> = r
                    .bins
                    .into_iter()
                    .map(|(bin, chunks)| Bin { bin, chunks })
                    .collect();
                bins.push(Bin {
                    bin: METADATA_BIN,
                    chunks: vec![
                        Chunk::new(r.start, r.end),
                        Chunk::new(VirtualPosition::from(r.count), VirtualPosition::from(0)),
                    ],
                });
                ReferenceIndex { bins, intervals }
            })
            .collect();
        Self {
            format: config.format,
            col_seq: config.col_seq,
            col_beg: config.col_beg,
            col_end: config.col_end,
            meta: config.meta,
            skip: config.skip,
            names,
            references,
            unplaced_unmapped_count: Some(0),
        }
    }

    /// Builds an index of the BGZF-compressed file at `path` (see [`Index::build`]).
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened, and the errors listed for
    /// [`Index::build`].
    pub fn build_from_path(path: impl AsRef<Path>, config: &Config) -> io::Result<Self> {
        let file = BufReader::new(File::open(path)?);
        Self::build(okazaki_bgzf::Reader::new(file), config)
    }

    /// The layout of the indexed file.
    pub fn config(&self) -> Config {
        Config {
            format: self.format,
            col_seq: self.col_seq,
            col_beg: self.col_beg,
            col_end: self.col_end,
            meta: self.meta,
            skip: self.skip,
        }
    }

    /// Writes the index as a BGZF-compressed `.tbi` stream, including the BGZF end-of-file
    /// marker. The trailing count of unplaced records is written when
    /// [`Index::unplaced_unmapped_count`] is `Some`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if a name contains a NUL byte, the number of names
    /// differs from the number of references, or a count does not fit in a signed 32-bit
    /// integer, and any error from `writer`.
    pub fn write<W: Write>(&self, mut writer: W) -> io::Result<()> {
        let writer = &mut writer;
        let too_many = |what: &str| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("too many tabix {what}"),
            )
        };
        let count = |n: usize, what: &str| {
            i32::try_from(n)
                .map(i32::to_le_bytes)
                .map_err(|_| too_many(what))
        };
        if self.names.len() != self.references.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "tabix index has a different number of names and references",
            ));
        }
        let mut layout = Vec::new();
        write_layout(&self.config(), &self.names, &mut layout)?;

        let mut w = okazaki_bgzf::Writer::new(BufWriter::new(writer));
        w.write_all(b"TBI\x01")?;
        w.write_all(&count(self.references.len(), "references")?)?;
        w.write_all(&layout)?;
        for r in &self.references {
            w.write_all(&count(r.bins.len(), "bins")?)?;
            for b in &r.bins {
                w.write_all(&b.bin.to_le_bytes())?;
                w.write_all(&count(b.chunks.len(), "chunks")?)?;
                for c in &b.chunks {
                    w.write_all(&u64::from(c.start).to_le_bytes())?;
                    w.write_all(&u64::from(c.end).to_le_bytes())?;
                }
            }
            w.write_all(&count(r.intervals.len(), "intervals")?)?;
            for v in &r.intervals {
                w.write_all(&u64::from(*v).to_le_bytes())?;
            }
        }
        if let Some(n) = self.unplaced_unmapped_count {
            w.write_all(&n.to_le_bytes())?;
        }
        w.finish()?.flush()
    }

    /// Writes the index to a `.tbi` file at `path` (see [`Index::write`]).
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be created, and the errors listed for
    /// [`Index::write`].
    pub fn write_to_path(&self, path: impl AsRef<Path>) -> io::Result<()> {
        self.write(File::create(path)?)
    }

    /// Returns the index of reference sequence `name`.
    pub fn reference_id(&self, name: &str) -> Option<usize> {
        self.names.iter().position(|n| n == name)
    }

    /// Returns the merged chunks that may hold records of reference `ref_id` overlapping the
    /// 0-based half-open interval `[start, end)`, in file order.
    pub fn query_chunks(&self, ref_id: usize, start: u64, end: u64) -> Vec<Chunk> {
        let Some(reference) = self.references.get(ref_id) else {
            return Vec::new();
        };
        let end = end.min(MAX_POSITION);
        if start >= end {
            return Vec::new();
        }
        let bins = reg2bins(start, end, LINEAR_SHIFT, DEPTH);
        let window = (start >> LINEAR_SHIFT) as usize;
        let min_offset = reference
            .intervals
            .get(window)
            .or_else(|| reference.intervals.last())
            .copied()
            .unwrap_or(VirtualPosition::MIN);

        let chunks: Vec<Chunk> = reference
            .bins
            .iter()
            .filter(|b| b.bin != METADATA_BIN && bins.contains(&b.bin))
            .flat_map(|b| b.chunks.iter().copied())
            .filter(|c| c.end > min_offset)
            .collect();
        merge_chunks(chunks)
    }

    /// Returns the virtual position just past the last indexed record (see
    /// [`BinningIndex::last_placed_record_end`]).
    pub fn last_placed_record_end(&self) -> Option<VirtualPosition> {
        self.references
            .iter()
            .flat_map(|r| r.bins.iter())
            .flat_map(|b| {
                let chunks = if b.bin == METADATA_BIN {
                    &b.chunks[..b.chunks.len().min(1)]
                } else {
                    &b.chunks[..]
                };
                chunks.iter().map(|c| c.end)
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
}

/// Reads the layout block of a tabix header (also the auxiliary data of a CSI index of a
/// tab-delimited file): format, columns, meta character, skip count and sequence names.
pub(crate) fn read_layout<R: Read>(reader: &mut R) -> io::Result<(Config, Vec<String>)> {
    let format = read_i32(reader)?;
    let col_seq = read_i32(reader)?;
    let col_beg = read_i32(reader)?;
    let col_end = read_i32(reader)?;
    let meta = read_i32(reader)? as u8;
    let skip = read_i32(reader)?;
    let l_nm = read_count(reader, "name length")?;
    let mut raw_names = Vec::new();
    let read = reader.take(l_nm as u64).read_to_end(&mut raw_names)?;
    if read < l_nm {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "truncated tabix names",
        ));
    }
    let names = raw_names
        .split(|&b| b == 0)
        .filter(|n| !n.is_empty())
        .map(|n| String::from_utf8(n.to_vec()).map_err(|_| invalid("tabix name is not UTF-8")))
        .collect::<io::Result<Vec<_>>>()?;
    let config = Config {
        format,
        col_seq,
        col_beg,
        col_end,
        meta,
        skip,
    };
    Ok((config, names))
}

/// Appends the layout block read by [`read_layout`] to `out`.
pub(crate) fn write_layout(config: &Config, names: &[String], out: &mut Vec<u8>) -> io::Result<()> {
    let mut raw_names = Vec::new();
    for name in names {
        if name.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "tabix sequence name is empty",
            ));
        }
        if name.as_bytes().contains(&0) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "tabix sequence name contains a NUL byte",
            ));
        }
        raw_names.extend_from_slice(name.as_bytes());
        raw_names.push(0);
    }
    let l_nm = i32::try_from(raw_names.len())
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "too many tabix name bytes"))?;
    for v in [
        config.format,
        config.col_seq,
        config.col_beg,
        config.col_end,
        i32::from(config.meta),
        config.skip,
        l_nm,
    ] {
        out.extend_from_slice(&v.to_le_bytes());
    }
    out.extend_from_slice(&raw_names);
    Ok(())
}

/// Reads BGZF-compressed VCF records overlapping a region, using a tabix index.
///
/// Queries seek through the index, so reading the header with
/// [`read_header`](Self::read_header) is optional.
#[derive(Debug)]
pub struct IndexedReader<R> {
    reader: VcfReader<okazaki_bgzf::Reader<R>>,
    index: Index,
    eof: EofBlockCheck,
}

impl IndexedReader<BufReader<File>> {
    /// Opens a BGZF-compressed VCF file and its index at `<path>.tbi`.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`IndexedReader::from_paths`].
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        let mut tbi = PathBuf::from(path).into_os_string();
        tbi.push(".tbi");
        Self::from_paths(path, tbi)
    }

    /// Opens a BGZF-compressed VCF file and the tabix index at `tbi_path`.
    ///
    /// # Errors
    ///
    /// Returns an error if a file cannot be opened, and the errors listed for
    /// [`Index::read`] and [`IndexedReader::new`].
    pub fn from_paths(path: impl AsRef<Path>, tbi_path: impl AsRef<Path>) -> io::Result<Self> {
        let index = Index::read_from_path(tbi_path)?;
        let file = BufReader::new(File::open(path)?);
        let mut reader = Self::new(file, index)?;
        reader.eof.check(reader.reader.get_mut().get_mut())?;
        Ok(reader)
    }
}

impl<R> IndexedReader<R> {
    /// Creates an indexed reader over BGZF-compressed VCF input `inner` and its tabix index.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::Unsupported`] if the index is not for VCF.
    pub fn new(inner: R, index: Index) -> io::Result<Self> {
        if index.format & 0xffff != FORMAT_VCF {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                format!("tabix index format {} is not VCF", index.format),
            ));
        }
        Ok(Self {
            reader: VcfReader::new(okazaki_bgzf::Reader::new(inner)),
            index,
            eof: EofBlockCheck::default(),
        })
    }

    /// The tabix index.
    pub fn index(&self) -> &Index {
        &self.index
    }

    /// Returns `true` if the file does not end with the BGZF end-of-file marker block.
    ///
    /// The file is checked once, when a path constructor opens it, or else by the first
    /// [`read_header`](Self::read_header) or query, by comparing its last 28 bytes with the marker as htslib's
    /// `bgzf_check_EOF` does; this is `false` before that. Such a file is read by default, as
    /// bcftools reads it with the warning "No BGZF EOF marker; file may be truncated";
    /// [`set_require_eof_block(true)`](Self::set_require_eof_block) makes it an error.
    pub fn eof_block_missing(&self) -> bool {
        self.eof.missing()
    }

    /// Sets whether the file must end with the BGZF end-of-file marker block (default `false`).
    /// With `true`, [`read_header`](Self::read_header) and the queries fail with
    /// [`io::ErrorKind::UnexpectedEof`] for a file without it.
    pub fn set_require_eof_block(&mut self, require: bool) {
        self.eof.set_require(require);
    }
}

impl<R: Read + Seek> IndexedReader<R> {
    /// Seeks to the start of the file and reads the VCF header.
    ///
    /// # Errors
    ///
    /// Returns an error if seeking fails, and the errors listed for
    /// [`crate::Reader::read_header`].
    pub fn read_header(&mut self) -> io::Result<Header> {
        self.eof.check(self.reader.get_mut().get_mut())?;
        self.reader
            .get_mut()
            .seek_to_virtual_position(VirtualPosition::MIN)?;
        self.reader.read_header()
    }

    /// Returns the records that overlap `region`, in file order.
    ///
    /// A sequence missing from the index yields no records: tabix indexes list only the
    /// sequences that have records. Records are read lazily as the iterator advances.
    ///
    /// `region` is a [`Region`] or a region string such as `"chr1:100-200"`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `region` is a string that is not a valid region,
    /// or the end-of-file check error of [`set_require_eof_block`](Self::set_require_eof_block); the iterator yields an error if
    /// seeking or reading fails, or a record is malformed.
    pub fn query(&mut self, region: impl TryIntoRegion) -> io::Result<Query<'_, R>> {
        let region = &region.try_into_region()?;
        self.eof.check(self.reader.get_mut().get_mut())?;
        let (start, end) = region.to_zero_based();
        let chunks = match self.index.reference_id(region.name()) {
            Some(id) => self.index.query_chunks(id, start, end),
            None => Vec::new(),
        };
        Ok(Query {
            reader: &mut self.reader,
            chromosome: region.name().to_owned(),
            meta: self.index.meta,
            start,
            end,
            chunks,
            next_chunk: 0,
            chunk_end: None,
            done: false,
        })
    }

    /// Returns the VCF records overlapping any region in `regions`, in file order and without
    /// duplicates.
    ///
    /// Candidate BGZF chunks from all regions are merged into a single monotonically ordered
    /// disjoint chunk list, so each record is read at most once even when a long variant spans
    /// multiple queried regions or regions overlap. Sequences absent from the tabix index yield
    /// no records.
    ///
    /// # Errors
    ///
    /// The query setup itself does not fail; the iterator yields an error if seeking or reading
    /// fails, or a record is malformed.
    pub fn query_regions(&mut self, regions: &[Region]) -> io::Result<MultiQuery<'_, R>> {
        self.eof.check(self.reader.get_mut().get_mut())?;
        let mut ref_ids: HashMap<String, usize> = HashMap::new();
        let mut raw_intervals = Vec::with_capacity(regions.len());
        let mut raw_chunks = Vec::new();
        for region in regions {
            let Some(id) = self.index.reference_id(region.name()) else {
                continue;
            };
            ref_ids.entry(region.name().to_owned()).or_insert(id);
            let (start, end) = region.to_zero_based();
            raw_intervals.push((id, start, end));
            raw_chunks.extend(self.index.query_chunks(id, start, end));
        }
        let intervals = merge_intervals(raw_intervals);
        let chunks = merge_chunks(raw_chunks);
        Ok(MultiQuery {
            reader: &mut self.reader,
            ref_ids,
            meta: self.index.meta,
            intervals,
            chunks,
            next_chunk: 0,
            chunk_end: None,
            done: false,
        })
    }
}

/// Iterator over the records overlapping a region, returned by [`IndexedReader::query`].
#[derive(Debug)]
pub struct Query<'a, R> {
    reader: &'a mut VcfReader<okazaki_bgzf::Reader<R>>,
    chromosome: String,
    meta: u8,
    /// 0-based start of the region.
    start: u64,
    /// 0-based exclusive end of the region.
    end: u64,
    chunks: Vec<Chunk>,
    next_chunk: usize,
    /// End of the chunk being read, or `None` before the next chunk is entered.
    chunk_end: Option<VirtualPosition>,
    done: bool,
}

impl<'a, R> Query<'a, R> {
    pub(crate) fn new(
        reader: &'a mut VcfReader<okazaki_bgzf::Reader<R>>,
        chromosome: String,
        meta: u8,
        start: u64,
        end: u64,
        chunks: Vec<Chunk>,
    ) -> Self {
        Self {
            reader,
            chromosome,
            meta,
            start,
            end,
            chunks,
            next_chunk: 0,
            chunk_end: None,
            done: false,
        }
    }
}

impl<R: Read + Seek> Query<'_, R> {
    /// Returns the next data record inside the current chunk, moving to the next chunk as needed.
    /// Blank lines and comment/header lines starting with `meta` are skipped without indexing.
    fn next_line(&mut self, record: &mut Record) -> io::Result<bool> {
        loop {
            let end = match self.chunk_end {
                Some(end) => end,
                None => {
                    let Some(chunk) = self.chunks.get(self.next_chunk).copied() else {
                        return Ok(false);
                    };
                    self.next_chunk += 1;
                    self.reader
                        .get_mut()
                        .seek_to_virtual_position(chunk.start)?;
                    self.chunk_end = Some(chunk.end);
                    chunk.end
                },
            };
            if self.reader.get_ref().virtual_position() >= end {
                self.chunk_end = None;
                continue;
            }
            let buf = record.buf_mut();
            if self.reader.get_mut().read_line(buf)? == 0 {
                self.chunk_end = None;
                continue;
            }
            let len = buf.trim_end_matches(['\n', '\r']).len();
            buf.truncate(len);
            if buf.is_empty() || buf.as_bytes()[0] == self.meta {
                continue;
            }
            record.index()?;
            return Ok(true);
        }
    }

    /// Returns the 0-based half-open interval covered by `record`, computed from its line as for
    /// index construction: `beg = POS.saturating_sub(1)` and `end` as htslib's tabix computes
    /// it from REF, INFO `END`, INFO `SVLEN` and FORMAT `LEN`.
    fn interval(record: &Record) -> io::Result<(u64, u64)> {
        let pos = record.position()?;
        let beg = i64::try_from(pos.saturating_sub(1))
            .map_err(|_| invalid(format!("VCF record at POS {pos} is beyond 2^63")))?;
        let end = vcf_end(record.as_str().as_bytes(), beg)
            .ok_or_else(|| invalid(format!("VCF record at POS {pos} has no REF column")))?;
        Ok((beg as u64, end as u64))
    }

    fn advance(&mut self) -> io::Result<Option<Record>> {
        let mut record = Record::default();
        while self.next_line(&mut record)? {
            if record.chromosome() != self.chromosome {
                continue;
            }
            let (beg, end) = Self::interval(&record)?;
            if beg >= self.end {
                return Ok(None);
            }
            if end > self.start {
                return Ok(Some(record));
            }
        }
        Ok(None)
    }
}

impl<R: Read + Seek> Iterator for Query<'_, R> {
    type Item = io::Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        match self.advance() {
            Ok(Some(record)) => Some(Ok(record)),
            Ok(None) => {
                self.done = true;
                None
            },
            Err(e) => {
                self.done = true;
                Some(Err(e))
            },
        }
    }
}

/// Computes the 0-based half-open interval covered by a VCF [`Record`].
pub(crate) fn vcf_record_interval(record: &Record) -> io::Result<(u64, u64)> {
    Query::<io::Empty>::interval(record)
}

/// Iterator over the union of VCF records overlapping multiple regions, returned by
/// [`IndexedReader::query_regions`].
#[derive(Debug)]
pub struct MultiQuery<'a, R> {
    reader: &'a mut VcfReader<okazaki_bgzf::Reader<R>>,
    ref_ids: HashMap<String, usize>,
    meta: u8,
    intervals: Vec<(usize, u64, u64)>,
    chunks: Vec<Chunk>,
    next_chunk: usize,
    chunk_end: Option<VirtualPosition>,
    done: bool,
}

impl<'a, R> MultiQuery<'a, R> {
    pub(crate) fn new(
        reader: &'a mut VcfReader<okazaki_bgzf::Reader<R>>,
        ref_ids: HashMap<String, usize>,
        meta: u8,
        intervals: Vec<(usize, u64, u64)>,
        chunks: Vec<Chunk>,
    ) -> Self {
        Self {
            reader,
            ref_ids,
            meta,
            intervals,
            chunks,
            next_chunk: 0,
            chunk_end: None,
            done: false,
        }
    }
}

impl<R: Read + Seek> MultiQuery<'_, R> {
    fn next_line(&mut self, record: &mut Record) -> io::Result<bool> {
        loop {
            let end = match self.chunk_end {
                Some(end) => end,
                None => {
                    let Some(chunk) = self.chunks.get(self.next_chunk).copied() else {
                        return Ok(false);
                    };
                    self.next_chunk += 1;
                    if chunk.start >= chunk.end {
                        continue;
                    }
                    self.reader
                        .get_mut()
                        .seek_to_virtual_position(chunk.start)?;
                    self.chunk_end = Some(chunk.end);
                    chunk.end
                },
            };
            if self.reader.get_ref().virtual_position() >= end {
                self.chunk_end = None;
                continue;
            }
            let buf = record.buf_mut();
            if self.reader.get_mut().read_line(buf)? == 0 {
                self.chunk_end = None;
                continue;
            }
            let len = buf.trim_end_matches(['\n', '\r']).len();
            buf.truncate(len);
            if buf.is_empty() || (self.meta != 0 && buf.as_bytes()[0] == self.meta) {
                continue;
            }
            record.index()?;
            return Ok(true);
        }
    }

    fn advance(&mut self) -> io::Result<Option<Record>> {
        if self.intervals.is_empty() {
            return Ok(None);
        }
        let mut record = Record::default();
        while self.next_line(&mut record)? {
            let Some(&ref_id) = self.ref_ids.get(record.chromosome()) else {
                continue;
            };
            let (beg, end) = vcf_record_interval(&record)?;
            if interval_overlaps(&self.intervals, ref_id, beg, end) {
                return Ok(Some(record));
            }
        }
        Ok(None)
    }
}

impl<R: Read + Seek> Iterator for MultiQuery<'_, R> {
    type Item = io::Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        match self.advance() {
            Ok(Some(record)) => Some(Ok(record)),
            Ok(None) => {
                self.done = true;
                None
            },
            Err(e) => {
                self.done = true;
                Some(Err(e))
            },
        }
    }
}

/// Reads lines overlapping genomic regions from any tabix-indexed BGZF file (BED, GFF3, GTF,
/// VCF, or generic tab-delimited text).
///
/// Coordinate conventions (`0`-based half-open when `format & 0x10000 != 0`, `1`-based inclusive
/// otherwise, and point intervals when `col_end == 0`), column indices, header prefix (`meta`),
/// and leading skip count (`skip`) are taken from the `.tbi` [`Index`].
#[derive(Debug)]
pub struct GenericIndexedReader<R> {
    reader: okazaki_bgzf::Reader<R>,
    index: Index,
    eof: EofBlockCheck,
}

impl GenericIndexedReader<BufReader<File>> {
    /// Opens a BGZF-compressed tab-delimited file and its tabix index at `<path>.tbi`.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`GenericIndexedReader::from_paths`].
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        let mut tbi = PathBuf::from(path).into_os_string();
        tbi.push(".tbi");
        Self::from_paths(path, tbi)
    }

    /// Opens a BGZF-compressed tab-delimited file and the tabix index at `tbi_path`.
    ///
    /// # Errors
    ///
    /// Returns an error if either file cannot be opened, and the errors listed for
    /// [`Index::read`] and [`GenericIndexedReader::new`].
    pub fn from_paths(path: impl AsRef<Path>, tbi_path: impl AsRef<Path>) -> io::Result<Self> {
        let index = Index::read_from_path(tbi_path)?;
        let file = BufReader::new(File::open(path)?);
        let mut reader = Self::new(file, index)?;
        reader.eof.check(reader.reader.get_mut())?;
        Ok(reader)
    }
}

impl<R> GenericIndexedReader<R> {
    /// Creates a generic tabix-indexed reader over BGZF input `inner` and its tabix [`Index`].
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::Unsupported`] if the index is for SAM format, and
    /// [`io::ErrorKind::InvalidData`] if `col_seq` or `col_beg` is not positive.
    pub fn new(inner: R, index: Index) -> io::Result<Self> {
        if index.format & 0xffff == FORMAT_SAM {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "generic tabix queries on SAM files are not supported",
            ));
        }
        if index.col_seq <= 0 || index.col_beg <= 0 {
            return Err(invalid(format!(
                "invalid tabix column configuration: col_seq={}, col_beg={}",
                index.col_seq, index.col_beg
            )));
        }
        Ok(Self {
            reader: okazaki_bgzf::Reader::new(inner),
            index,
            eof: EofBlockCheck::default(),
        })
    }

    /// Returns the tabix [`Index`].
    pub fn index(&self) -> &Index {
        &self.index
    }

    /// Returns `true` if the file does not end with the BGZF end-of-file marker block.
    ///
    /// The file is checked once, when a path constructor opens it, or else by the first
    /// [`header_lines`](Self::header_lines) or query, by comparing its last 28 bytes with the marker as htslib's
    /// `bgzf_check_EOF` does; this is `false` before that. Such a file is read by default, as
    /// bcftools reads it with the warning "No BGZF EOF marker; file may be truncated";
    /// [`set_require_eof_block(true)`](Self::set_require_eof_block) makes it an error.
    pub fn eof_block_missing(&self) -> bool {
        self.eof.missing()
    }

    /// Sets whether the file must end with the BGZF end-of-file marker block (default `false`).
    /// With `true`, [`header_lines`](Self::header_lines) and the queries fail with
    /// [`io::ErrorKind::UnexpectedEof`] for a file without it.
    pub fn set_require_eof_block(&mut self, require: bool) {
        self.eof.set_require(require);
    }

    /// Returns a shared reference to the underlying BGZF reader.
    pub fn get_ref(&self) -> &okazaki_bgzf::Reader<R> {
        &self.reader
    }

    /// Returns a mutable reference to the underlying BGZF reader.
    pub fn get_mut(&mut self) -> &mut okazaki_bgzf::Reader<R> {
        &mut self.reader
    }

    /// Consumes the reader and returns the underlying BGZF reader.
    pub fn into_inner(self) -> okazaki_bgzf::Reader<R> {
        self.reader
    }
}

impl<R: Read + Seek> GenericIndexedReader<R> {
    /// Seeks to the start of the BGZF stream and returns all leading header lines (the first
    /// `index.skip` lines plus any subsequent leading lines starting with `index.meta`), stripped
    /// of trailing line terminators.
    ///
    /// # Errors
    ///
    /// Returns any error from seeking or reading the BGZF stream.
    pub fn header_lines(&mut self) -> io::Result<Vec<String>> {
        self.eof.check(self.reader.get_mut())?;
        self.reader.seek_to_virtual_position(VirtualPosition::MIN)?;
        let skip = usize::try_from(self.index.skip.max(0)).unwrap_or(0);
        let meta = self.index.meta;
        let mut headers = Vec::new();
        let mut line = String::new();
        let mut line_no = 0usize;
        loop {
            line.clear();
            if self.reader.read_line(&mut line)? == 0 {
                break;
            }
            line_no += 1;
            let trimmed = line.trim_end_matches(['\n', '\r']).len();
            line.truncate(trimmed);
            if line_no <= skip {
                headers.push(line.clone());
                continue;
            }
            if meta != 0 && line.as_bytes().first() == Some(&meta) {
                headers.push(line.clone());
                continue;
            }
            break;
        }
        Ok(headers)
    }

    /// Returns an iterator over data lines overlapping `region`, in file order.
    ///
    /// Sequences missing from the tabix index yield no lines. Use
    /// [`GenericQuery::read_line`] to reuse a single [`String`] buffer across lines.
    ///
    /// `region` is a [`Region`] or a region string such as `"chr1:100-200"`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `region` is a string that is not a valid region,
    /// or the end-of-file check error of [`set_require_eof_block`](Self::set_require_eof_block); the iterator yields errors if
    /// seeking, reading, or parsing a line's coordinates fails.
    pub fn query(&mut self, region: impl TryIntoRegion) -> io::Result<GenericQuery<'_, R>> {
        let region = &region.try_into_region()?;
        self.eof.check(self.reader.get_mut())?;
        let (start, end) = region.to_zero_based();
        let chunks = match self.index.reference_id(region.name()) {
            Some(id) => self.index.query_chunks(id, start, end),
            None => Vec::new(),
        };
        Ok(GenericQuery {
            reader: &mut self.reader,
            config: self.index.config(),
            sequence: region.name().to_owned(),
            start,
            end,
            chunks,
            next_chunk: 0,
            chunk_end: None,
            done: false,
        })
    }

    /// Returns an iterator over data lines overlapping any region in `regions`, in file order and
    /// without duplicates.
    ///
    /// Overlapping, adjacent, duplicate, or out-of-order regions are merged into monotonically
    /// ordered BGZF chunks, ensuring each line is yielded at most once even when a feature spans
    /// multiple queried regions.
    ///
    /// # Errors
    ///
    /// Query setup does not fail; the iterator yields errors if seeking, reading, or parsing a
    /// line's coordinates fails.
    pub fn query_regions(&mut self, regions: &[Region]) -> io::Result<GenericMultiQuery<'_, R>> {
        self.eof.check(self.reader.get_mut())?;
        let mut ref_ids: HashMap<String, usize> = HashMap::new();
        let mut raw_intervals = Vec::with_capacity(regions.len());
        let mut raw_chunks = Vec::new();
        for region in regions {
            let Some(id) = self.index.reference_id(region.name()) else {
                continue;
            };
            ref_ids.entry(region.name().to_owned()).or_insert(id);
            let (start, end) = region.to_zero_based();
            raw_intervals.push((id, start, end));
            raw_chunks.extend(self.index.query_chunks(id, start, end));
        }
        let intervals = merge_intervals(raw_intervals);
        let chunks = merge_chunks(raw_chunks);
        Ok(GenericMultiQuery {
            reader: &mut self.reader,
            config: self.index.config(),
            ref_ids,
            intervals,
            chunks,
            next_chunk: 0,
            chunk_end: None,
            done: false,
        })
    }
}

/// Iterator over raw data lines overlapping a single region, returned by
/// [`GenericIndexedReader::query`].
#[derive(Debug)]
pub struct GenericQuery<'a, R> {
    reader: &'a mut okazaki_bgzf::Reader<R>,
    config: Config,
    sequence: String,
    start: u64,
    end: u64,
    chunks: Vec<Chunk>,
    next_chunk: usize,
    chunk_end: Option<VirtualPosition>,
    done: bool,
}

impl<R: Read + Seek> GenericQuery<'_, R> {
    fn next_data_line(&mut self, buf: &mut String) -> io::Result<bool> {
        loop {
            let end = match self.chunk_end {
                Some(end) => end,
                None => {
                    let Some(chunk) = self.chunks.get(self.next_chunk).copied() else {
                        return Ok(false);
                    };
                    self.next_chunk += 1;
                    if chunk.start >= chunk.end {
                        continue;
                    }
                    self.reader.seek_to_virtual_position(chunk.start)?;
                    self.chunk_end = Some(chunk.end);
                    chunk.end
                },
            };
            if self.reader.virtual_position() >= end {
                self.chunk_end = None;
                continue;
            }
            buf.clear();
            if self.reader.read_line(buf)? == 0 {
                self.chunk_end = None;
                continue;
            }
            let len = buf.trim_end_matches(['\n', '\r']).len();
            buf.truncate(len);
            if buf.is_empty() || (self.config.meta != 0 && buf.as_bytes()[0] == self.config.meta) {
                continue;
            }
            return Ok(true);
        }
    }

    /// Reads the next matching data line into `buf` (stripped of line breaks), returning
    /// `Ok(true)` if a matching line was read or `Ok(false)` when the query is exhausted.
    ///
    /// # Errors
    ///
    /// Returns any I/O error from seeking or reading, or [`io::ErrorKind::InvalidData`] if a line
    /// lacks the configured sequence or coordinate columns.
    pub fn read_line(&mut self, buf: &mut String) -> io::Result<bool> {
        if self.done {
            return Ok(false);
        }
        while self.next_data_line(buf)? {
            let bytes = buf.as_bytes();
            let seq = column(bytes, self.config.col_seq).ok_or_else(|| {
                invalid(format!(
                    "missing tabix sequence column {}",
                    self.config.col_seq
                ))
            })?;
            if seq != self.sequence.as_bytes() {
                continue;
            }
            let (beg, end) = line_interval(bytes, &self.config).map_err(invalid)?;
            if beg >= self.end {
                self.done = true;
                buf.clear();
                return Ok(false);
            }
            if end > self.start {
                return Ok(true);
            }
        }
        self.done = true;
        buf.clear();
        Ok(false)
    }
}

impl<R: Read + Seek> Iterator for GenericQuery<'_, R> {
    type Item = io::Result<String>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let mut line = String::new();
        match self.read_line(&mut line) {
            Ok(true) => Some(Ok(line)),
            Ok(false) => None,
            Err(e) => {
                self.done = true;
                Some(Err(e))
            },
        }
    }
}

/// Iterator over raw data lines overlapping the union of multiple regions, returned by
/// [`GenericIndexedReader::query_regions`].
#[derive(Debug)]
pub struct GenericMultiQuery<'a, R> {
    reader: &'a mut okazaki_bgzf::Reader<R>,
    config: Config,
    ref_ids: HashMap<String, usize>,
    intervals: Vec<(usize, u64, u64)>,
    chunks: Vec<Chunk>,
    next_chunk: usize,
    chunk_end: Option<VirtualPosition>,
    done: bool,
}

impl<R: Read + Seek> GenericMultiQuery<'_, R> {
    fn next_data_line(&mut self, buf: &mut String) -> io::Result<bool> {
        loop {
            let end = match self.chunk_end {
                Some(end) => end,
                None => {
                    let Some(chunk) = self.chunks.get(self.next_chunk).copied() else {
                        return Ok(false);
                    };
                    self.next_chunk += 1;
                    if chunk.start >= chunk.end {
                        continue;
                    }
                    self.reader.seek_to_virtual_position(chunk.start)?;
                    self.chunk_end = Some(chunk.end);
                    chunk.end
                },
            };
            if self.reader.virtual_position() >= end {
                self.chunk_end = None;
                continue;
            }
            buf.clear();
            if self.reader.read_line(buf)? == 0 {
                self.chunk_end = None;
                continue;
            }
            let len = buf.trim_end_matches(['\n', '\r']).len();
            buf.truncate(len);
            if buf.is_empty() || (self.config.meta != 0 && buf.as_bytes()[0] == self.config.meta) {
                continue;
            }
            return Ok(true);
        }
    }

    /// Reads the next matching data line into `buf` (stripped of line breaks), returning
    /// `Ok(true)` if a matching line was read or `Ok(false)` when exhausted.
    ///
    /// # Errors
    ///
    /// Returns any I/O error from seeking or reading, or [`io::ErrorKind::InvalidData`] if a line
    /// lacks the configured sequence or coordinate columns.
    pub fn read_line(&mut self, buf: &mut String) -> io::Result<bool> {
        if self.done || self.intervals.is_empty() {
            self.done = true;
            return Ok(false);
        }
        while self.next_data_line(buf)? {
            let bytes = buf.as_bytes();
            let seq_bytes = column(bytes, self.config.col_seq).ok_or_else(|| {
                invalid(format!(
                    "missing tabix sequence column {}",
                    self.config.col_seq
                ))
            })?;
            let seq = std::str::from_utf8(seq_bytes)
                .map_err(|_| invalid("sequence name is not UTF-8"))?;
            let Some(&ref_id) = self.ref_ids.get(seq) else {
                continue;
            };
            let (beg, end) = line_interval(bytes, &self.config).map_err(invalid)?;
            if interval_overlaps(&self.intervals, ref_id, beg, end) {
                return Ok(true);
            }
        }
        self.done = true;
        buf.clear();
        Ok(false)
    }
}

impl<R: Read + Seek> Iterator for GenericMultiQuery<'_, R> {
    type Item = io::Result<String>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let mut line = String::new();
        match self.read_line(&mut line) {
            Ok(true) => Some(Ok(line)),
            Ok(false) => None,
            Err(e) => {
                self.done = true;
                Some(Err(e))
            },
        }
    }
}
