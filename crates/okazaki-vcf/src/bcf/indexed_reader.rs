//! Region queries on BGZF-compressed BCF with a CSI index.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufReader, Read, Seek};
use std::path::{Path, PathBuf};

use okazaki_bgzf::VirtualPosition;
use okazaki_core::{Region, TryIntoRegion};
use okazaki_csi::{Chunk, merge_chunks};

use super::Reader;
use crate::compression::EofBlockCheck;
use crate::csi;
use crate::header::Header;
use crate::indexing::{interval_overlaps, merge_intervals};
use crate::record::Record;

/// Reads BGZF-compressed BCF records overlapping a region, using a CSI index.
///
/// A record covers the 0-based interval `pos..pos + rlen` stored in BCF (one base when `rlen`
/// is not positive); [`super::Writer`] computes `rlen` as htslib does, from REF, INFO `END`,
/// INFO `SVLEN` and FORMAT `LEN`. Only records that overlap the region are decoded.
///
/// ```
/// use std::io::Cursor;
///
/// use okazaki_vcf::{Header, Record, bcf, csi};
///
/// let text = concat!(
///     "##fileformat=VCFv4.3\n",
///     "##contig=<ID=chr1>\n",
///     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
/// );
/// let mut writer = bcf::Writer::new(Vec::new());
/// writer.write_header(&Header::parse(text.as_bytes())?)?;
/// for pos in [100, 5_000, 90_000] {
///     writer.write_record(&Record::parse(&format!(
///         "chr1\t{pos}\t.\tACGT\tA\t.\t.\t."
///     ))?)?;
/// }
/// let data = writer.finish()?;
/// let index = csi::build_from_bcf(okazaki_bgzf::Reader::new(data.as_slice()))?;
///
/// let mut reader = bcf::IndexedReader::new(Cursor::new(data), index)?;
/// reader.read_header()?;
/// let hits: Vec<u64> = reader
///     .query("chr1:5,003-90,000")?
///     .map(|r| r?.position())
///     .collect::<std::io::Result<_>>()?;
/// assert_eq!(hits, [5_000, 90_000]);
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug)]
pub struct IndexedReader<R> {
    reader: Reader<okazaki_bgzf::Reader<R>>,
    /// BCF contig index by contig name, set by [`IndexedReader::read_header`].
    contigs: Option<HashMap<String, usize>>,
    index: csi::Index,
    eof: EofBlockCheck,
}

impl IndexedReader<BufReader<File>> {
    /// Opens a BGZF-compressed BCF file and its index at `<path>.csi`.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`IndexedReader::from_paths`].
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        let mut csi = PathBuf::from(path).into_os_string();
        csi.push(".csi");
        Self::from_paths(path, csi)
    }

    /// Opens a BGZF-compressed BCF file and the CSI index at `csi_path`.
    ///
    /// # Errors
    ///
    /// Returns an error if a file cannot be opened, and the errors listed for
    /// [`csi::Index::read`] and [`IndexedReader::new`].
    pub fn from_paths(path: impl AsRef<Path>, csi_path: impl AsRef<Path>) -> io::Result<Self> {
        let index = csi::Index::read_from_path(csi_path)?;
        let file = BufReader::new(File::open(path)?);
        let mut reader = Self::new(file, index)?;
        reader.eof.check(reader.reader.inner.get_mut())?;
        Ok(reader)
    }
}

impl<R> IndexedReader<R> {
    /// Creates an indexed reader over BGZF-compressed BCF input `inner` and its CSI index.
    ///
    /// Call [`read_header`](Self::read_header) before querying: contig names are resolved
    /// through the header.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::Unsupported`] if the index has auxiliary data (an index of a
    /// tab-delimited file such as VCF rather than of BCF).
    pub fn new(inner: R, index: csi::Index) -> io::Result<Self> {
        if !index.aux.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "CSI index has tabix auxiliary data and does not index BCF",
            ));
        }
        Ok(Self {
            reader: Reader::from_decompressed(okazaki_bgzf::Reader::new(inner)),
            contigs: None,
            index,
            eof: EofBlockCheck::default(),
        })
    }

    /// The CSI index.
    pub fn index(&self) -> &csi::Index {
        &self.index
    }

    /// Returns `true` if the file does not end with the BGZF end-of-file marker block.
    ///
    /// The file is checked once, when a path constructor opens it, or else by
    /// [`read_header`](Self::read_header), by comparing its last 28 bytes with the marker as
    /// htslib's `bgzf_check_EOF` does; this is `false` before that. Such a file is read by
    /// default, as bcftools reads it with the warning "No BGZF EOF marker; file may be
    /// truncated"; [`set_require_eof_block(true)`](Self::set_require_eof_block) makes it an
    /// error.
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
    /// Seeks to the start of the file and reads the BCF header.
    ///
    /// # Errors
    ///
    /// Returns an error if seeking fails, and the errors listed for [`Reader::read_header`].
    pub fn read_header(&mut self) -> io::Result<Header> {
        self.eof.check(self.reader.inner.get_mut())?;
        self.reader
            .inner
            .seek_to_virtual_position(VirtualPosition::MIN)?;
        let header = self.reader.read_header()?;
        self.contigs = Some(
            header
                .contig_dictionary()?
                .into_iter()
                .map(|(tid, name)| (name, tid))
                .collect(),
        );
        Ok(header)
    }

    /// Returns the records that overlap `region`, in file order. Records are read lazily as
    /// the iterator advances.
    ///
    /// `region` is a [`Region`] or a region string such as `"chr1:100-200"`.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `region` is a string that is not a valid
    /// region, [`read_header`](Self::read_header) has not been called, or the region names a
    /// contig missing from the header. The iterator yields an error if seeking or reading fails,
    /// or a record is malformed.
    pub fn query(&mut self, region: impl TryIntoRegion) -> io::Result<Query<'_, R>> {
        let region = &region.try_into_region()?;
        self.eof.check(self.reader.inner.get_mut())?;
        let contigs = self.contigs.as_ref().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "the BCF header has not been read (call IndexedReader::read_header first)",
            )
        })?;
        let tid = *contigs.get(region.name()).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("contig {} is not in the BCF header", region.name()),
            )
        })?;
        let (start, end) = region.to_zero_based();
        let chunks = self.index.query_chunks(tid, start, end);
        Ok(Query {
            reader: &mut self.reader,
            tid,
            start,
            end,
            chunks,
            next_chunk: 0,
            chunk_end: None,
            done: false,
        })
    }

    /// Returns the BCF records overlapping any region in `regions`, in file order and without
    /// duplicates.
    ///
    /// Candidate BGZF chunks from all regions are sorted and merged into a monotonically ordered
    /// disjoint list so each record is read at most once even when a long variant spans multiple
    /// queried regions or regions overlap.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if [`read_header`](Self::read_header) has not been
    /// called or any region names a contig missing from the BCF header. The iterator yields errors
    /// if seeking, reading, or decoding fails.
    pub fn query_regions(&mut self, regions: &[Region]) -> io::Result<MultiQuery<'_, R>> {
        self.eof.check(self.reader.inner.get_mut())?;
        let contigs = self.contigs.as_ref().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "the BCF header has not been read (call IndexedReader::read_header first)",
            )
        })?;
        let mut raw_intervals = Vec::with_capacity(regions.len());
        let mut raw_chunks = Vec::new();
        for region in regions {
            let tid = *contigs.get(region.name()).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("contig {} is not in the BCF header", region.name()),
                )
            })?;
            let (start, end) = region.to_zero_based();
            raw_intervals.push((tid, start, end));
            raw_chunks.extend(self.index.query_chunks(tid, start, end));
        }
        let intervals = merge_intervals(raw_intervals);
        let chunks = merge_chunks(raw_chunks);
        Ok(MultiQuery {
            reader: &mut self.reader,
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
    reader: &'a mut Reader<okazaki_bgzf::Reader<R>>,
    tid: usize,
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

impl<R: Read + Seek> Query<'_, R> {
    /// Reads the next raw record inside the current chunk, moving to the next chunk as needed.
    fn next_raw(&mut self) -> io::Result<bool> {
        loop {
            let end = match self.chunk_end {
                Some(end) => end,
                None => {
                    let Some(chunk) = self.chunks.get(self.next_chunk).copied() else {
                        return Ok(false);
                    };
                    self.next_chunk += 1;
                    self.reader.inner.seek_to_virtual_position(chunk.start)?;
                    self.chunk_end = Some(chunk.end);
                    chunk.end
                },
            };
            if self.reader.inner.virtual_position() < end && self.reader.read_raw()? {
                return Ok(true);
            }
            self.chunk_end = None;
        }
    }

    fn advance(&mut self) -> io::Result<Option<Record>> {
        while self.next_raw()? {
            let (chrom, pos, rlen) = self.reader.raw_site()?;
            if usize::try_from(chrom).ok() != Some(self.tid) {
                continue;
            }
            if pos < -1 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid BCF position {pos}"),
                ));
            }
            let (beg, end) = crate::bcf::site_interval(pos, rlen);
            if beg >= self.end {
                return Ok(None);
            }
            if end > self.start {
                let mut record = Record::default();
                self.reader.decode_raw(&mut record, None)?;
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

/// Iterator over the union of BCF records overlapping multiple regions, returned by
/// [`IndexedReader::query_regions`].
#[derive(Debug)]
pub struct MultiQuery<'a, R> {
    reader: &'a mut Reader<okazaki_bgzf::Reader<R>>,
    intervals: Vec<(usize, u64, u64)>,
    chunks: Vec<Chunk>,
    next_chunk: usize,
    chunk_end: Option<VirtualPosition>,
    done: bool,
}

impl<R: Read + Seek> MultiQuery<'_, R> {
    fn next_raw(&mut self) -> io::Result<bool> {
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
                    self.reader.inner.seek_to_virtual_position(chunk.start)?;
                    self.chunk_end = Some(chunk.end);
                    chunk.end
                },
            };
            if self.reader.inner.virtual_position() < end && self.reader.read_raw()? {
                return Ok(true);
            }
            self.chunk_end = None;
        }
    }

    fn advance(&mut self) -> io::Result<Option<Record>> {
        if self.intervals.is_empty() {
            return Ok(None);
        }
        while self.next_raw()? {
            let (chrom, pos, rlen) = self.reader.raw_site()?;
            let Ok(tid) = usize::try_from(chrom) else {
                continue;
            };
            if pos < -1 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid BCF position {pos}"),
                ));
            }
            let (beg, end) = crate::bcf::site_interval(pos, rlen);
            if interval_overlaps(&self.intervals, tid, beg, end) {
                let mut record = Record::default();
                self.reader.decode_raw(&mut record, None)?;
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
