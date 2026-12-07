//! CSI (`.csi`) indexes of BGZF-compressed VCF and BCF: building.
//!
//! The index type and its reading, writing and chunk queries come from `okazaki-csi` and are
//! re-exported here. CSI generalizes the tabix and BAI binning scheme: the smallest bin covers
//! `2^min_shift` bases and the hierarchy has `depth` levels below the root.
//!
//! [`build_from_vcf`] and [`build_from_bcf`] index sorted files with `min_shift = 14`. The depth
//! starts at 5, the tabix and BAI value, and grows as needed to cover the largest record end, up to
//! 7 (coordinates below 2^35). A VCF index stores the tabix layout and the sequence names in its
//! auxiliary data, as htslib does; a BCF index has no auxiliary data, and its reference IDs are the
//! indices of the header's contig dictionary; [`layout`] decodes the auxiliary data.
//! [`bcf::IndexedReader`] queries BCF files with a CSI index.
//!
//! On disk a `.csi` file is BGZF-compressed. Coordinates in this module are 0-based, and
//! intervals half-open.
//!
//! ```
//! use okazaki_vcf::{Header, Record, bcf, csi};
//!
//! let text = concat!(
//!     "##fileformat=VCFv4.3\n",
//!     "##contig=<ID=chr1>\n",
//!     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
//! );
//! let header = Header::parse(text.as_bytes())?;
//! let mut writer = bcf::Writer::new(Vec::new());
//! writer.write_header(&header)?;
//! for pos in [100, 1_000_000_000] {
//!     writer.write_record(&Record::parse(&format!("chr1\t{pos}\t.\tA\tC\t.\t.\t."))?)?;
//! }
//! let data = writer.finish()?;
//!
//! // A position beyond 2^29 needs a sixth level.
//! let index = csi::build_from_bcf(okazaki_bgzf::Reader::new(data.as_slice()))?;
//! assert_eq!((index.min_shift, index.depth), (14, 6));
//! assert_eq!(index.references[0].metadata.unwrap().mapped_record_count, 2);
//!
//! let mut raw = Vec::new();
//! index.write(&mut raw)?;
//! assert_eq!(csi::Index::read(raw.as_slice())?, index);
//! # Ok::<(), std::io::Error>(())
//! ```

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufReader, Cursor, Read, Seek, SeekFrom};
use std::path::Path;

pub use okazaki_csi::{Bin, Index, Metadata, ReferenceIndex, binning};
use okazaki_csi::{Chunk, Indexer};

use crate::bcf;
use crate::indexing::{SortCheck, walk_lines};
use crate::tabix::{Config, read_layout, write_layout};

/// Size of the smallest bin built by this module, as a power of two (16 KiB).
pub const MIN_SHIFT: u8 = 14;

/// Initial number of bin levels below the root for built indexes.
pub const DEFAULT_DEPTH: u8 = 5;

/// Largest depth of built indexes; with [`MIN_SHIFT`] it addresses coordinates below 2^35.
pub const MAX_BUILD_DEPTH: u8 = 7;

/// Maximum number of empty reference slots permitted in a CSI index built from a sparse BCF
/// contig dictionary.
const MAX_CSI_SPARSE_SLOTS: usize = 1 << 16;

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// Computes the CSI reference count (`max_rid + 1`) for a BCF contig dictionary, rejecting
/// excessively sparse `IDX` gaps that would allocate a huge dense reference table.
pub(crate) fn reference_count(contigs: &BTreeMap<usize, String>) -> io::Result<usize> {
    let Some(&max_rid) = contigs.keys().next_back() else {
        return Ok(0);
    };
    let n_ref = max_rid
        .checked_add(1)
        .filter(|&n| i32::try_from(n).is_ok())
        .ok_or_else(|| invalid("BCF contig IDX exceeds CSI reference limit"))?;
    if n_ref - contigs.len() > MAX_CSI_SPARSE_SLOTS {
        return Err(invalid(format!(
            "BCF contig dictionary has too many sparse IDX gaps for a CSI index ({n_ref} slots \
             for {} contigs)",
            contigs.len()
        )));
    }
    Ok(n_ref)
}

/// Returns an indexer for VCF and BCF: `min_shift` 14, depth 5 growing up to
/// [`MAX_BUILD_DEPTH`].
pub(crate) fn indexer() -> Indexer {
    Indexer::new(MIN_SHIFT, DEFAULT_DEPTH)
        .expect("the default CSI parameters are valid")
        .set_max_depth(MAX_BUILD_DEPTH)
}

/// Adds a record covering `[beg, end)` to `indexer`, reporting the 2^35 limit as htslib does.
fn add(indexer: &mut Indexer, tid: usize, beg: u64, end: u64, chunk: Chunk) -> io::Result<()> {
    indexer
        .add_record(tid, Some((beg, end)), true, chunk)
        .map_err(|_| {
            invalid(format!(
                "record ending at {end} exceeds the CSI coordinate limit of 2^35"
            ))
        })
}

/// Builds an index of BGZF-compressed, sorted VCF, reading it from the start.
///
/// Records are placed as in a tabix index: a record covers the interval htslib's tabix computes
/// from REF, INFO `END`, INFO `SVLEN` and FORMAT `LEN` (see [`crate::tabix`]). The auxiliary data
/// holds the tabix layout of VCF ([`Config::VCF`]) and the sequence names in order of first
/// appearance; see [`layout`].
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] if the records are not sorted (the records of a
/// sequence must be contiguous and ordered by POS), a line lacks the CHROM, POS or REF column or
/// has a POS that is not an integer, a name is not UTF-8, or a record ends at or beyond 2^35.
/// Returns any error from the reader.
pub fn build_from_vcf<R: Read>(mut reader: okazaki_bgzf::Reader<R>) -> io::Result<Index> {
    let mut indexer = indexer();
    let names = walk_lines(&mut reader, &Config::VCF, |rec| {
        add(
            &mut indexer,
            rec.tid,
            rec.beg,
            rec.end,
            Chunk::new(rec.start, rec.stop),
        )
    })?;
    let mut aux = Vec::new();
    write_layout(&Config::VCF, &names, &mut aux)?;
    let mut index = indexer.build(names.len());
    index.aux = aux;
    Ok(index)
}

/// Builds an index of BGZF-compressed, sorted BCF, reading it from the start.
///
/// A record covers `POS..POS + rlen` (one base when `rlen` is not positive); POS 0 is treated
/// as POS 1. The index has one reference per entry of the header's contig dictionary.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] if the records are not sorted (the records of a contig
/// must be contiguous and ordered by POS), a record refers to a contig missing from the
/// dictionary or is shorter than its fixed fields, or a record ends at or beyond 2^35. Returns
/// [`io::ErrorKind::UnexpectedEof`] if the data ends inside a record, and the errors listed for
/// [`bcf::Reader::read_header`].
pub fn build_from_bcf<R: Read>(mut reader: okazaki_bgzf::Reader<R>) -> io::Result<Index> {
    let header = bcf::Reader::from_decompressed(&mut reader).read_header()?;
    let contigs = header.contig_dictionary()?;
    let n_refs = reference_count(&contigs)?;
    let mut indexer = indexer();
    let mut sort = SortCheck::default();
    let mut fixed = [0u8; 24];
    let mut record_no = 0u64;
    loop {
        let start = reader.virtual_position();
        let mut lengths = [0u8; 8];
        match read_full(&mut reader, &mut lengths)? {
            0 => break,
            8 => {},
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated BCF record lengths",
                ));
            },
        }
        record_no += 1;
        let l_shared = u64::from(u32::from_le_bytes(lengths[..4].try_into().unwrap()));
        let l_indiv = u64::from(u32::from_le_bytes(lengths[4..].try_into().unwrap()));
        if l_shared < fixed.len() as u64 {
            return Err(invalid(format!(
                "BCF record {record_no} is shorter than its fixed fields"
            )));
        }
        reader.read_exact(&mut fixed)?;
        let rest = l_shared - fixed.len() as u64 + l_indiv;
        if io::copy(&mut (&mut reader).take(rest), &mut io::sink())? < rest {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "unexpected EOF inside BCF record",
            ));
        }
        let stop = reader.virtual_position();

        let field = |i: usize| i32::from_le_bytes(fixed[4 * i..4 * i + 4].try_into().unwrap());
        let (chrom, pos, rlen) = (field(0), field(1), field(2));
        let tid = usize::try_from(chrom)
            .ok()
            .filter(|t| contigs.contains_key(t))
            .ok_or_else(|| {
                invalid(format!(
                    "BCF record {record_no} refers to contig {chrom}, which is not in the header"
                ))
            })?;
        if pos < -1 {
            return Err(invalid(format!(
                "BCF record {record_no} has invalid position {pos}"
            )));
        }
        let (beg, end) = bcf::site_interval(pos, rlen);
        let name = contigs[&tid].as_str();
        sort.check(tid, beg, |last| match last {
            Some(last) => format!(
                "BCF record {record_no} at {name}:{} follows {name}:{}",
                beg + 1,
                last + 1
            ),
            None => format!("BCF record {record_no} at {name}:{}", beg + 1),
        })?;
        add(&mut indexer, tid, beg, end, Chunk::new(start, stop))?;
    }
    Ok(indexer.build(n_refs))
}

/// Reader adapter that records every byte read from `inner`, used when sniffing a non-seekable
/// input stream.
struct RecordingReader<R> {
    inner: R,
    recorded: Vec<u8>,
}

impl<R: Read> Read for RecordingReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.recorded.extend_from_slice(&buf[..n]);
        Ok(n)
    }
}

/// Builds an index of the BGZF-compressed VCF or BCF file at `path`, detecting BCF from its
/// magic number (see [`build_from_vcf`] and [`build_from_bcf`]).
///
/// # Errors
///
/// Returns an error if the file cannot be opened or read, and the errors of the builder.
pub fn build_from_path(path: impl AsRef<Path>) -> io::Result<Index> {
    let mut file = File::open(path)?;
    let mut magic = [0u8; 3];
    if file.seek(SeekFrom::Start(0)).is_ok() {
        let n = read_full(
            &mut okazaki_bgzf::Reader::new(BufReader::new(&mut file)),
            &mut magic,
        )?;
        file.seek(SeekFrom::Start(0))?;
        let reader = okazaki_bgzf::Reader::new(BufReader::new(file));
        if magic[..n] == *b"BCF" {
            build_from_bcf(reader)
        } else {
            build_from_vcf(reader)
        }
    } else {
        let mut rec = RecordingReader {
            inner: BufReader::new(file),
            recorded: Vec::new(),
        };
        let n = read_full(&mut okazaki_bgzf::Reader::new(&mut rec), &mut magic)?;
        let reader = okazaki_bgzf::Reader::new(Cursor::new(rec.recorded).chain(rec.inner));
        if magic[..n] == *b"BCF" {
            build_from_bcf(reader)
        } else {
            build_from_vcf(reader)
        }
    }
}

/// Returns the tabix layout and sequence names stored in the auxiliary data of an index of a
/// tab-delimited file such as VCF, or `None` when the auxiliary data is empty (as for BCF).
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidData`] or [`io::ErrorKind::UnexpectedEof`] if the auxiliary
/// data is not a tabix layout block.
pub fn layout(index: &Index) -> io::Result<Option<(Config, Vec<String>)>> {
    if index.aux.is_empty() {
        return Ok(None);
    }
    read_layout(&mut index.aux.as_slice()).map(Some)
}

/// Reads until `buf` is full or the input ends; returns the number of bytes read.
fn read_full<R: Read>(reader: &mut R, buf: &mut [u8]) -> io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match reader.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {},
            Err(e) => return Err(e),
        }
    }
    Ok(n)
}
