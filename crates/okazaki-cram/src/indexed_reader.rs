//! Region queries on CRAM files through a CRAI index.

use std::collections::{HashSet, VecDeque};
use std::fs::File;
use std::io::{self, BufReader, Read, Seek};
use std::path::{Path, PathBuf};

use okazaki_core::Region;
use okazaki_sam::Header;

use crate::crai;
use crate::reader::{Reader, Records};
use crate::record::Record;
use crate::reference::ReferenceSource;

/// A CRAM reader with random access through a `.crai` index.
///
/// Call [`read_header`](Self::read_header) once: it positions the reader at the first container
/// for sequential reading ([`read_record`](Self::read_record), [`records`](Self::records)) and
/// keeps the header that [`query`](Self::query) resolves regions against. Reference bases come
/// from the [`ReferenceSource`] set with [`set_reference`](Self::set_reference), as for
/// [`Reader`].
///
/// # Example
///
/// ```
/// use std::io::Cursor;
///
/// use okazaki_cram::{IndexedReader, Record, Writer};
/// use okazaki_sam::{CigarKind, CigarOp, Flags, Header};
///
/// let mut header = Header::new();
/// header.add_reference("chr1", 10_000)?;
/// let mut writer = Writer::new(Vec::new());
/// writer.write_header(&header)?;
/// for (name, start) in [("a", 100), ("b", 5_000)] {
///     writer.write_record(&Record {
///         name: name.as_bytes().to_vec(),
///         flags: Flags::empty(),
///         reference_id: Some(0),
///         alignment_start: Some(start),
///         mapping_quality: Some(60),
///         cigar: vec![CigarOp::new(CigarKind::Match, 4)],
///         sequence: b"ACGT".to_vec(),
///         ..Record::default()
///     })?;
/// }
/// let (cram, index) = writer.finish_with_index()?;
///
/// let mut reader = IndexedReader::new(Cursor::new(cram), index);
/// reader.read_header()?;
/// let names: Vec<Vec<u8>> = reader
///     .query(&"chr1:4,000-6,000".parse()?)?
///     .map(|r| r.map(|record| record.name))
///     .collect::<std::io::Result<_>>()?;
/// assert_eq!(names, [b"b".to_vec()]);
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug)]
pub struct IndexedReader<R> {
    inner: Reader<R>,
    index: crai::Index,
}

/// Returns `path` with `.crai` appended (`sample.cram` -> `sample.cram.crai`).
fn crai_path(path: &Path) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(".crai");
    PathBuf::from(s)
}

impl IndexedReader<BufReader<File>> {
    /// Opens a CRAM file and its index at `<path>.crai`.
    ///
    /// # Errors
    ///
    /// Returns the errors listed for [`IndexedReader::from_paths`].
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        Self::from_paths(path, crai_path(path))
    }

    /// Opens a CRAM file and the CRAI index at `crai_path`. Generated read names are prefixed
    /// with the file name, as by [`Reader::from_path`].
    ///
    /// # Errors
    ///
    /// Returns an error if a file cannot be opened, and the errors listed for
    /// [`crai::Index::read`].
    pub fn from_paths(path: impl AsRef<Path>, crai_path: impl AsRef<Path>) -> io::Result<Self> {
        let index = crai::Index::read_from_path(crai_path)?;
        Ok(Self {
            inner: Reader::from_path(path)?,
            index,
        })
    }
}

impl<R> IndexedReader<R> {
    /// Creates an indexed reader over CRAM input `inner` and its CRAI index.
    ///
    /// The index is not checked against the file.
    pub fn new(inner: R, index: crai::Index) -> Self {
        Self {
            inner: Reader::new(inner),
            index,
        }
    }

    /// Sets the source of reference bases; see [`Reader::set_reference`].
    pub fn set_reference(&mut self, source: impl ReferenceSource + 'static) {
        self.inner.set_reference(source);
    }

    /// Returns the sequential reader, for its settings.
    pub fn get_ref(&self) -> &Reader<R> {
        &self.inner
    }

    /// Returns the sequential reader mutably, for its settings such as
    /// [`Reader::set_name_prefix`].
    pub fn get_mut(&mut self) -> &mut Reader<R> {
        &mut self.inner
    }

    /// Returns the CRAI index.
    pub fn index(&self) -> &crai::Index {
        &self.index
    }
}

impl<R: Read + Seek> IndexedReader<R> {
    /// Seeks to the start of the file and reads the file definition and the SAM header; see
    /// [`Reader::read_header`].
    ///
    /// # Errors
    ///
    /// Returns an error if seeking fails, and the errors listed for [`Reader::read_header`].
    pub fn read_header(&mut self) -> io::Result<Header> {
        self.inner.rewind()?;
        self.inner.read_header()
    }

    /// Reads the next record from the current position; see [`Reader::read_record`].
    ///
    /// # Errors
    ///
    /// As for [`Reader::read_record`].
    pub fn read_record(&mut self, record: &mut Record) -> io::Result<bool> {
        self.inner.read_record(record)
    }

    /// Returns an iterator over the records from the current position; see
    /// [`Reader::records`].
    pub fn records(&mut self) -> Records<'_, R> {
        self.inner.records()
    }

    /// Returns the records overlapping `region`, in file order.
    ///
    /// A record overlaps when it is placed on the region's reference and its alignment
    /// (from its start to its CIGAR end, or its start alone without a CIGAR span) meets the
    /// region. Slices listed by the index are decoded one at a time as the iterator advances;
    /// sequential reading resumes after the last container read.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if [`read_header`](Self::read_header) has not
    /// been called or the region names a sequence missing from the header. The iterator yields
    /// the errors listed for [`Reader::read_record`] and any seek error.
    pub fn query(&mut self, region: &Region) -> io::Result<Query<'_, R>> {
        let reference_id = self
            .inner
            .require_header()?
            .references()
            .iter()
            .position(|r| r.name == region.name().as_bytes())
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "reference sequence {} is not in the CRAM header",
                        region.name()
                    ),
                )
            })?;
        let start = u32::try_from(region.start()).unwrap_or(u32::MAX);
        let end = region
            .end()
            .map_or(u32::MAX, |e| u32::try_from(e).unwrap_or(u32::MAX));
        let entries = dedup(self.index.query(reference_id, start, end));
        Ok(Query::new(
            &mut self.inner,
            entries,
            Target::Region {
                reference_id,
                start,
                end,
            },
        ))
    }

    /// Returns the unplaced unmapped records (no reference and no position), decoding only the
    /// slices the index lists for them.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if [`read_header`](Self::read_header) has not
    /// been called. The iterator yields the errors listed for [`IndexedReader::query`].
    pub fn query_unmapped(&mut self) -> io::Result<Query<'_, R>> {
        self.inner.require_header()?;
        let entries = dedup(self.index.query_unmapped());
        Ok(Query::new(&mut self.inner, entries, Target::Unmapped))
    }
}

/// Keeps the first index line of each slice; slices holding several references have one line
/// per reference.
fn dedup<'i>(entries: impl Iterator<Item = &'i crai::Record>) -> Vec<crai::Record> {
    let mut seen = HashSet::new();
    let mut out = Vec::new();
    for entry in entries {
        if seen.insert((entry.container_offset, entry.slice_offset)) {
            out.push(*entry);
        }
    }
    out
}

/// What a [`Query`] selects.
#[derive(Debug, Clone, Copy)]
enum Target {
    /// Records overlapping 1-based inclusive `start..=end` on `reference_id`.
    Region {
        reference_id: usize,
        start: u32,
        end: u32,
    },
    /// Records without a reference and a position.
    Unmapped,
}

impl Target {
    fn matches(self, record: &Record) -> bool {
        match self {
            Self::Region {
                reference_id,
                start,
                end,
            } => {
                if record.reference_id != Some(reference_id) {
                    return false;
                }
                let Some(rstart) = record.alignment_start else {
                    return false;
                };
                let rend = record.alignment_end().unwrap_or(rstart);
                rstart <= end && rend >= start
            },
            Self::Unmapped => record.reference_id.is_none() && record.alignment_start.is_none(),
        }
    }
}

/// Iterator over the records of a query, returned by [`IndexedReader::query`] and
/// [`IndexedReader::query_unmapped`].
///
/// Yields owned [`Record`]s in file order, decoding one indexed slice at a time. No further
/// items are yielded after an error.
#[derive(Debug)]
pub struct Query<'a, R> {
    reader: &'a mut Reader<R>,
    entries: Vec<crai::Record>,
    next_entry: usize,
    target: Target,
    buffer: VecDeque<Record>,
    decoded: Vec<Record>,
}

impl<'a, R> Query<'a, R> {
    fn new(reader: &'a mut Reader<R>, entries: Vec<crai::Record>, target: Target) -> Self {
        Self {
            reader,
            entries,
            next_entry: 0,
            target,
            buffer: VecDeque::new(),
            decoded: Vec::new(),
        }
    }
}

impl<R: Read + Seek> Iterator for Query<'_, R> {
    type Item = io::Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if let Some(record) = self.buffer.pop_front() {
                return Some(Ok(record));
            }
            let entry = *self.entries.get(self.next_entry)?;
            self.next_entry += 1;
            self.decoded.clear();
            if let Err(e) = self.reader.decode_indexed_slice(&entry, &mut self.decoded) {
                self.next_entry = self.entries.len();
                return Some(Err(e));
            }
            let target = self.target;
            self.buffer
                .extend(self.decoded.drain(..).filter(|r| target.matches(r)));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dedup_preserves_order_and_drops_duplicate_slices() {
        let entry = |c: u64, s: u64, r: i32| {
            let mut rec = crai::Index::read(format!("{r}\t1\t10\t{c}\t{s}\t50\n").as_bytes())
                .unwrap()
                .records()[0];
            rec.reference_id = r;
            rec
        };
        let list = [
            entry(100, 10, 0),
            entry(200, 20, 0),
            entry(100, 10, 1),
            entry(300, 30, 0),
            entry(200, 20, 2),
        ];
        let out = dedup(list.iter());
        let keys: Vec<(u64, u64, i32)> = out
            .iter()
            .map(|r| (r.container_offset, r.slice_offset, r.reference_id))
            .collect();
        assert_eq!(keys, [(100, 10, 0), (200, 20, 0), (300, 30, 0)]);
    }
}
