//! Region queries on BGZF-compressed BAM through a BAI or CSI index.

use std::fs::File;
use std::io::{self, BufReader, Read, Seek};
use std::path::{Path, PathBuf};

use okazaki_bgzf::{Reader as BgzfReader, VirtualPosition};
use okazaki_core::Region;
use okazaki_csi::{BinningIndex, Chunk};
use okazaki_sam::Header;

use crate::index::{ReferenceIds, record_overlaps, resolve_region};
use crate::reader::{Reader, Records, append_exact};
use crate::record::Record;
use crate::{bai, csi};

/// A BAM reader with random access through a `.bai` index or, with `I = `[`csi::Index`], a
/// `.csi` index.
///
/// Call [`read_header`](Self::read_header) once: it positions the reader at the first record
/// for sequential reading ([`read_record`](Self::read_record), [`records`](Self::records)) and
/// keeps the reference names that [`query`](Self::query) resolves regions against.
///
/// # Example
///
/// ```
/// use std::io::Cursor;
///
/// use okazaki_bam::{IndexedReader, RecordBuilder, Region, Writer, bai};
/// use okazaki_bgzf::Reader as BgzfReader;
/// use okazaki_sam::{CigarKind, CigarOp, Flags, Header};
///
/// let mut header = Header::new();
/// header.add_reference("chr1", 100_000)?;
/// let mut writer = Writer::new(Vec::new());
/// writer.write_header(&header)?;
/// for (name, start) in [("a", 100), ("b", 50_000)] {
///     let record = RecordBuilder::new()
///         .set_name(name)
///         .set_flags(Flags::empty())
///         .set_reference_id(Some(0))
///         .set_alignment_start(Some(start))
///         .set_cigar(vec![CigarOp::new(CigarKind::Match, 4)])
///         .set_sequence("ACGT")
///         .build()?;
///     writer.write_record(record.as_ref())?;
/// }
/// let unmapped = RecordBuilder::new()
///     .set_name("u")
///     .set_flags(Flags::UNMAPPED)
///     .build()?;
/// writer.write_record(unmapped.as_ref())?;
/// let bam = writer.finish()?;
/// let index = bai::Index::build_from_bgzf(BgzfReader::new(Cursor::new(&bam)))?;
///
/// let mut reader = IndexedReader::new(Cursor::new(&bam), index);
/// reader.read_header()?;
/// let region: Region = "chr1:49,000-60,000".parse()?;
/// let names: Vec<Vec<u8>> = reader
///     .query(&region)?
///     .map(|r| r.map(|rec| rec.as_ref().raw_name().to_vec()))
///     .collect::<std::io::Result<_>>()?;
/// assert_eq!(names, [b"b".to_vec()]);
/// assert_eq!(reader.query_unmapped()?.count(), 1);
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug)]
pub struct IndexedReader<R, I = bai::Index> {
    inner: Reader<BgzfReader<R>>,
    index: I,
    reference_ids: Option<ReferenceIds>,
}

/// Returns `path` with `ext` appended (`sample.bam` -> `sample.bam.bai`).
pub(crate) fn with_appended_extension(path: &Path, ext: &str) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(ext);
    PathBuf::from(s)
}

impl IndexedReader<BufReader<File>> {
    /// Opens a BAM file and its `.bai` index at `<path>.bai`.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`IndexedReader::from_paths`].
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        Self::from_paths(path, with_appended_extension(path, ".bai"))
    }

    /// Opens a BAM file and the `.bai` index at `bai_path`.
    ///
    /// The BAM file is read through a 1 MiB [`BufReader`].
    ///
    /// # Errors
    ///
    /// Returns an error if either file cannot be opened or if the index cannot be parsed (see
    /// [`bai::Index::read`]).
    pub fn from_paths(path: impl AsRef<Path>, bai_path: impl AsRef<Path>) -> io::Result<Self> {
        let f = BufReader::with_capacity(1 << 20, File::open(path)?);
        let index = bai::Index::read_from_path(bai_path)?;
        Ok(Self::new(f, index))
    }
}

impl IndexedReader<BufReader<File>, csi::Index> {
    /// Opens a BAM file and its `.csi` index at `<path>.csi`.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`IndexedReader::from_paths_csi`].
    pub fn from_path_csi(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        Self::from_paths_csi(path, with_appended_extension(path, ".csi"))
    }

    /// Opens a BAM file and the `.csi` index at `csi_path`.
    ///
    /// The BAM file is read through a 1 MiB [`BufReader`].
    ///
    /// # Errors
    ///
    /// Returns an error if either file cannot be opened or if the index cannot be parsed (see
    /// [`csi::Index::read`]).
    pub fn from_paths_csi(path: impl AsRef<Path>, csi_path: impl AsRef<Path>) -> io::Result<Self> {
        let f = BufReader::with_capacity(1 << 20, File::open(path)?);
        let index = csi::Index::read_from_path(csi_path)?;
        Ok(Self::new(f, index))
    }
}

impl<R, I> IndexedReader<R, I> {
    /// Creates an indexed reader over BGZF-compressed BAM input `inner` and a parsed index.
    ///
    /// The index is not checked against the file.
    pub fn new(inner: R, index: I) -> Self {
        Self {
            inner: Reader::from_decompressed(BgzfReader::new(inner)),
            index,
            reference_ids: None,
        }
    }

    /// Returns a shared reference to the underlying BGZF reader.
    pub fn get_ref(&self) -> &BgzfReader<R> {
        self.inner.get_ref()
    }

    /// Returns a mutable reference to the underlying BGZF reader.
    pub fn get_mut(&mut self) -> &mut BgzfReader<R> {
        self.inner.get_mut()
    }

    /// Consumes the indexed reader and returns the underlying BGZF reader.
    pub fn into_inner(self) -> BgzfReader<R> {
        self.inner.into_inner()
    }

    /// Returns the index used for queries.
    pub fn index(&self) -> &I {
        &self.index
    }
}

impl<R: Read + Seek, I: BinningIndex> IndexedReader<R, I> {
    /// Seeks to the start of the file, reads the BAM header, and keeps its reference names for
    /// [`query`](Self::query). The reader is then positioned at the first record.
    ///
    /// # Errors
    ///
    /// Returns an error if seeking fails, and the errors listed for
    /// [`read_header`](fn@crate::read_header).
    pub fn read_header(&mut self) -> io::Result<Header> {
        self.inner
            .get_mut()
            .seek_to_virtual_position(VirtualPosition::MIN)?;
        let header = self.inner.read_header()?;
        self.reference_ids = Some(ReferenceIds::new(&header));
        Ok(header)
    }

    /// Reads the next record from the current position into `dst`; see
    /// [`Reader::read_record`]. After [`read_header`](Self::read_header) this reads the file
    /// sequentially from the first record.
    ///
    /// # Errors
    ///
    /// As for [`Reader::read_record`].
    pub fn read_record(&mut self, dst: &mut Record) -> io::Result<bool> {
        self.inner.read_record(dst)
    }

    /// Returns an iterator over the records from the current position; see
    /// [`Reader::records`].
    pub fn records(&mut self) -> Records<'_, BgzfReader<R>> {
        self.inner.records()
    }

    /// Returns the records overlapping `region`, in file order.
    ///
    /// A record overlaps when it is placed on the region's reference and the bases from its
    /// position to its end (position plus CIGAR reference span, at least one base; one base
    /// for records with the unmapped flag) meet the region. Records are read lazily as the
    /// iterator advances, and only from the BGZF chunks the index lists for the region.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if [`read_header`](Self::read_header) has not
    /// been called or the region names a sequence missing from the header. The iterator yields
    /// the errors listed for [`Query`].
    pub fn query(&mut self, region: &Region) -> io::Result<Query<'_, R>> {
        let (reference_id, start, end) = resolve_region(self.reference_ids.as_ref(), region)?;
        let chunks = self.index.query_chunks(reference_id, start, end);
        Ok(Query::new(
            self.inner.get_mut(),
            Target::Region {
                reference_id,
                start,
                end,
            },
            chunks,
        ))
    }

    /// Returns the unplaced unmapped records (records without a reference), which follow all
    /// placed records in a coordinate-sorted file.
    ///
    /// Reading starts at the end of the last placed record recorded in the index, or at the
    /// first record when the index holds no placed records.
    ///
    /// # Errors
    ///
    /// Returns an error if seeking fails, or if reading the header to find the first record
    /// fails. The iterator yields the errors listed for [`Query`].
    pub fn query_unmapped(&mut self) -> io::Result<Query<'_, R>> {
        let start = match self.index.last_placed_record_end() {
            Some(position) => position,
            None => {
                self.read_header()?;
                self.inner.get_ref().virtual_position()
            },
        };
        Ok(Query::new(
            self.inner.get_mut(),
            Target::Unmapped,
            vec![Chunk::new(start, VirtualPosition::MAX)],
        ))
    }
}

/// What a [`Query`] selects.
#[derive(Debug, Clone, Copy)]
enum Target {
    /// Records overlapping 0-based half-open `[start, end)` on `reference_id`.
    Region {
        reference_id: usize,
        start: u64,
        end: u64,
    },
    /// Records without a reference, read to the end of the file.
    Unmapped,
}

/// Iterator over the records of a query, returned by [`IndexedReader::query`] and
/// [`IndexedReader::query_unmapped`].
///
/// Yields owned [`Record`]s in file order. Yields `Err` if seeking, reading or validating a
/// record fails, including [`io::ErrorKind::UnexpectedEof`] when the stream ends inside an
/// indexed chunk; no further items are yielded after an error.
#[derive(Debug)]
pub struct Query<'a, R> {
    reader: &'a mut BgzfReader<R>,
    target: Target,
    chunks: Vec<Chunk>,
    chunk_idx: usize,
    need_seek: bool,
}

impl<'a, R> Query<'a, R> {
    fn new(reader: &'a mut BgzfReader<R>, target: Target, chunks: Vec<Chunk>) -> Self {
        Self {
            reader,
            target,
            chunks,
            chunk_idx: 0,
            need_seek: true,
        }
    }
}

impl<R: Read + Seek> Query<'_, R> {
    /// Reads the next record of the current chunk, or `None` at the end of the query.
    fn advance(&mut self) -> io::Result<Option<Record>> {
        loop {
            let Some(&chunk) = self.chunks.get(self.chunk_idx) else {
                return Ok(None);
            };
            if self.need_seek {
                self.reader.seek_to_virtual_position(chunk.start)?;
                self.need_seek = false;
            }
            if self.reader.virtual_position() >= chunk.end {
                self.chunk_idx += 1;
                self.need_seek = true;
                continue;
            }

            let mut len_buf = [0u8; 4];
            let mut got = 0;
            while got < 4 {
                match self.reader.read(&mut len_buf[got..]) {
                    Ok(0) if got == 0 && matches!(self.target, Target::Unmapped) => {
                        return Ok(None);
                    },
                    // The current virtual position lies before `chunk.end`, so the index
                    // promises another record here; end of stream means truncated input.
                    Ok(0) => {
                        return Err(io::Error::new(
                            io::ErrorKind::UnexpectedEof,
                            "BAM stream ended inside an indexed chunk",
                        ));
                    },
                    Ok(k) => got += k,
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => {},
                    Err(e) => return Err(e),
                }
            }
            let block_size = u32::from_le_bytes(len_buf) as usize;
            let mut buf = Vec::new();
            append_exact(self.reader, &mut buf, block_size)?;
            let rec = Record::from_bytes(buf)?;

            match self.target {
                Target::Unmapped => {
                    if rec.as_ref().reference_id().is_none() {
                        return Ok(Some(rec));
                    }
                },
                Target::Region {
                    reference_id,
                    start,
                    end,
                } => {
                    let r = rec.as_ref();
                    // Coordinate-sorted input: the chunk holds nothing more of the region once
                    // a record lies on another reference or starts at or past the region end.
                    if r.reference_id() != Some(reference_id)
                        || r.zero_based_start().is_some_and(|p| u64::from(p) >= end)
                    {
                        self.chunk_idx += 1;
                        self.need_seek = true;
                        continue;
                    }
                    if record_overlaps(r, reference_id, start, end)? {
                        return Ok(Some(rec));
                    }
                },
            }
        }
    }
}

impl<R: Read + Seek> Iterator for Query<'_, R> {
    type Item = io::Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        match self.advance() {
            Ok(Some(rec)) => Some(Ok(rec)),
            Ok(None) => {
                self.chunk_idx = self.chunks.len();
                None
            },
            Err(e) => {
                self.chunk_idx = self.chunks.len();
                Some(Err(e))
            },
        }
    }
}
