//! Random access to FASTA sequences through a `.fai` index, as with `samtools faidx`.

use std::fs::File;
use std::io::{self, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

use okazaki_bgzf::{BGZF_MAX_ISIZE, Reader as BgzfReader, gzi};
use okazaki_core::Region;

use crate::{fai, probe_gzip_magic};

fn invalid_data(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

fn invalid_input(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, msg.into())
}

/// Returns the path with `ext` appended to its file name (`ref.fa` -> `ref.fa.fai`).
fn with_added_extension(path: &Path, ext: &str) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(".");
    s.push(ext);
    PathBuf::from(s)
}

/// BGZF end-of-file marker check for indexed BGZF FASTA sources ([`IndexedReader`] and
/// [`SharedReference`](crate::SharedReference)).
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct EofBlockCheck {
    /// Whether a missing marker is an error.
    pub(crate) require: bool,
    /// Whether the marker is missing, or `None` before the end of the source has been read.
    missing: Option<bool>,
}

impl EofBlockCheck {
    /// Returns `true` once the end of the source has been read and the marker is missing.
    pub(crate) fn missing(&self) -> bool {
        self.missing == Some(true)
    }

    /// Reads the end of `inner` on the first call, restoring its position, and then returns
    /// [`ensure`](Self::ensure).
    pub(crate) fn check<R: Read + Seek>(&mut self, inner: &mut R) -> io::Result<()> {
        if self.missing.is_none() {
            let pos = inner.stream_position()?;
            let len = inner.seek(SeekFrom::End(0))?;
            let mut tail = [0u8; okazaki_bgzf::EOF_BLOCK.len()];
            let tail_len = len.min(tail.len() as u64);
            inner.seek(SeekFrom::Start(len - tail_len))?;
            let tail = &mut tail[..tail_len as usize];
            inner.read_exact(tail)?;
            inner.seek(SeekFrom::Start(pos))?;
            self.missing = Some(len != 0 && tail != okazaki_bgzf::EOF_BLOCK);
        }
        self.ensure()
    }

    /// Returns [`io::ErrorKind::UnexpectedEof`] if the marker is required and known to be
    /// missing.
    pub(crate) fn ensure(&self) -> io::Result<()> {
        if self.require && self.missing() {
            Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "BGZF file ends without the end-of-file marker block; the file is probably \
                 truncated",
            ))
        } else {
            Ok(())
        }
    }
}

/// Seekable byte source behind an [`IndexedReader`].
#[derive(Debug)]
enum Source<R> {
    Plain(R),
    Bgzf {
        reader: Box<BgzfReader<R>>,
        gzi: gzi::Index,
        eof: EofBlockCheck,
    },
}

/// Random-access FASTA reader backed by a [`fai::Index`].
///
/// Reads any region of a sequence with one seek, from plain FASTA or from BGZF-compressed FASTA
/// together with a [`gzi::Index`]. Plain gzip (non-BGZF) FASTA cannot be accessed randomly and
/// is rejected.
///
/// # Example
///
/// ```
/// use std::io::Cursor;
///
/// use okazaki_fasta::{IndexedReader, Region, fai};
///
/// let fasta = b">chr1 first\nACGTA\nCGTAC\nGT\n>chr2\nTTTT\n";
/// let index = fai::Index::build(&fasta[..])?;
///
/// let mut reader = IndexedReader::new(Cursor::new(&fasta[..]), index);
/// assert_eq!(reader.query(&"chr1:4-8".parse()?)?, b"TACGT");
/// assert_eq!(reader.query(&"chr1:11".parse()?)?, b"GT");
/// assert_eq!(reader.query(&Region::whole("chr2")?)?, b"TTTT");
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug)]
pub struct IndexedReader<R> {
    source: Source<R>,
    index: fai::Index,
    raw: Vec<u8>,
    /// Upper bound on the uncompressed length of the source, found on the first fetch.
    data_len: Option<u64>,
}

impl IndexedReader<BufReader<File>> {
    /// Opens a FASTA file for random access, as `samtools faidx` does.
    ///
    /// The index is read from `<path>.fai` when that file exists and is otherwise built in
    /// memory by scanning the file. BGZF-compressed input additionally uses `<path>.gzi`, which
    /// is likewise built in memory when missing. No index files are written.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] for plain gzip input, and any error from opening,
    /// reading or parsing the FASTA file and its indexes.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        let mut file = BufReader::with_capacity(256 * 1024, File::open(path)?);
        let (bgzf, gzip) = probe_gzip_magic(&mut file)?;
        if !bgzf && gzip {
            return Err(invalid_data(
                "gzip-compressed FASTA must be BGZF-compressed (bgzip) for random access",
            ));
        }
        let fai_path = with_added_extension(path, "fai");
        let index = if fai_path.exists() {
            fai::Index::read_from_path(&fai_path)?
        } else {
            fai::Index::build_from_path(path)?
        };
        file.seek(SeekFrom::Start(0))?;
        if bgzf {
            let gzi_path = with_added_extension(path, "gzi");
            let gzi = if gzi_path.exists() {
                gzi::Index::read_from_path(&gzi_path)?
            } else {
                gzi::Index::build(BufReader::with_capacity(1 << 20, File::open(path)?))?
            };
            let mut reader = Self::new_bgzf(file, index, gzi);
            reader.check_eof()?;
            Ok(reader)
        } else {
            Ok(Self::new(file, index))
        }
    }
}

impl<R: Read + Seek> IndexedReader<R> {
    /// Creates a reader over uncompressed FASTA.
    pub fn new(inner: R, index: fai::Index) -> Self {
        Self {
            source: Source::Plain(inner),
            index,
            raw: Vec::new(),
            data_len: None,
        }
    }

    /// Creates a reader over BGZF-compressed FASTA; `gzi` locates uncompressed offsets.
    ///
    /// The end of the file is checked for the BGZF end-of-file marker block before the first
    /// fetch.
    pub fn new_bgzf(inner: R, index: fai::Index, gzi: gzi::Index) -> Self {
        Self {
            source: Source::Bgzf {
                reader: Box::new(BgzfReader::new(inner)),
                gzi,
                eof: EofBlockCheck::default(),
            },
            index,
            raw: Vec::new(),
            data_len: None,
        }
    }

    /// Returns `true` if the source is BGZF, its end has been checked, and it does not end with
    /// the BGZF end-of-file marker block. Always `false` for plain FASTA and before the first
    /// check on a reader created with [`new_bgzf`](Self::new_bgzf).
    ///
    /// Queries still read the file by default, as htslib does with a warning; call
    /// [`set_require_eof_block(true)`](Self::set_require_eof_block) to make a missing marker an
    /// [`io::ErrorKind::UnexpectedEof`] error instead.
    #[must_use]
    pub fn eof_block_missing(&self) -> bool {
        match &self.source {
            Source::Plain(_) => false,
            Source::Bgzf { eof, .. } => eof.missing(),
        }
    }

    /// Sets whether a BGZF source must end with the BGZF end-of-file marker block (default
    /// `false`). Has no effect on plain FASTA.
    ///
    /// With `true`, [`fetch_into`](Self::fetch_into) and [`query`](Self::query) return
    /// [`io::ErrorKind::UnexpectedEof`] for a BGZF file without the marker.
    pub fn set_require_eof_block(&mut self, require: bool) {
        if let Source::Bgzf { reader, eof, .. } = &mut self.source {
            eof.require = require;
            reader.set_require_eof_block(require);
        }
    }

    fn check_eof(&mut self) -> io::Result<()> {
        if let Source::Bgzf { reader, eof, .. } = &mut self.source {
            eof.check(reader.get_mut())?;
        }
        Ok(())
    }

    /// Returns the FASTA index.
    pub fn index(&self) -> &fai::Index {
        &self.index
    }

    /// Returns an upper bound on the uncompressed length of the source: the exact length of
    /// plain FASTA, and for BGZF the start of the last block listed in the `.gzi` plus the
    /// largest uncompressed block size.
    fn data_len(&mut self) -> io::Result<u64> {
        if let Some(len) = self.data_len {
            return Ok(len);
        }
        let len = match &mut self.source {
            Source::Plain(r) => r.seek(SeekFrom::End(0))?,
            Source::Bgzf { gzi, .. } => gzi
                .entries
                .last()
                .map_or(0, |e| e.uncompressed)
                .saturating_add(BGZF_MAX_ISIZE as u64),
        };
        self.data_len = Some(len);
        Ok(len)
    }

    /// Appends bases `[start, end)` (0-based, half-open) of sequence `name` to `dst`: the
    /// low-level form of [`query_into`](Self::query_into), for callers that hold sequence names
    /// as bytes and 0-based bounds, such as CRAM reference lookups.
    ///
    /// `end` is clamped to the sequence length and `start` to `end`, so ranges past the end
    /// yield fewer or no bases, as with `samtools faidx`. Bases are returned exactly as stored
    /// (case preserved, line terminators removed).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::NotFound`] if `name` is not in the index,
    /// [`io::ErrorKind::UnexpectedEof`] if the file is shorter than the index describes (checked
    /// before any buffer is sized from the index) or, with
    /// [`set_require_eof_block(true)`](Self::set_require_eof_block), if a BGZF file lacks the
    /// end-of-file marker block, [`io::ErrorKind::InvalidData`] if the index offsets overflow,
    /// [`io::ErrorKind::InvalidInput`] if the range spans more bytes than fit in `usize`, and any
    /// seek, read or BGZF error.
    pub fn fetch_into(
        &mut self,
        name: &[u8],
        start: u64,
        end: u64,
        dst: &mut Vec<u8>,
    ) -> io::Result<()> {
        self.check_eof()?;
        let data_len = self.data_len()?;
        let record = self.index.get(name).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                format!(
                    "sequence not found in FASTA index: {}",
                    String::from_utf8_lossy(name)
                ),
            )
        })?;
        let end = end.min(record.length);
        let start = start.min(end);
        if start == end {
            return Ok(());
        }
        let overflow = || invalid_data("FASTA index offsets overflow");
        let first = record.base_offset(start).ok_or_else(overflow)?;
        // The byte just past the last base; it lies on the last base's line.
        let last = record
            .base_offset(end - 1)
            .and_then(|o| o.checked_add(1))
            .ok_or_else(overflow)?;
        if last > data_len {
            return Err(shorter_than_index());
        }
        let len = usize::try_from(last - first)
            .map_err(|_| invalid_input("FASTA region too large for this platform"))?;
        let line_bases = record.line_bases;
        let skip = (record.line_width - record.line_bases) as usize;
        let mut col = start % line_bases;

        self.raw.clear();
        match &mut self.source {
            Source::Plain(r) => {
                r.seek(SeekFrom::Start(first))?;
                read_exact_into(r, &mut self.raw, len)?;
            },
            Source::Bgzf { reader, gzi, .. } => {
                reader.seek_to_virtual_position(gzi.query(first)?)?;
                read_exact_into(reader, &mut self.raw, len)?;
            },
        }

        let mut remaining = end - start;
        let mut raw = self.raw.as_slice();
        dst.reserve(remaining as usize);
        while remaining > 0 {
            let take = (line_bases - col).min(remaining) as usize;
            dst.extend_from_slice(&raw[..take]);
            remaining -= take as u64;
            raw = &raw[take..];
            if remaining > 0 {
                raw = &raw[skip..];
            }
            col = 0;
        }
        Ok(())
    }

    /// Returns the bases of `region`, exactly as stored (case preserved, line terminators
    /// removed).
    ///
    /// An end past the sequence is clamped to its length, and a start past it yields no bases,
    /// as with `samtools faidx`.
    ///
    /// # Errors
    ///
    /// As for [`IndexedReader::query_into`].
    pub fn query(&mut self, region: &Region) -> io::Result<Vec<u8>> {
        let mut out = Vec::new();
        self.query_into(region, &mut out)?;
        Ok(out)
    }

    /// Appends the bases of `region` to `dst`; see [`IndexedReader::query`].
    ///
    /// # Errors
    ///
    /// As for [`IndexedReader::fetch_into`], with the region converted to 0-based bounds.
    pub fn query_into(&mut self, region: &Region, dst: &mut Vec<u8>) -> io::Result<()> {
        let (start, end) = region.to_zero_based();
        self.fetch_into(region.name().as_bytes(), start, end, dst)
    }
}

fn shorter_than_index() -> io::Error {
    io::Error::new(
        io::ErrorKind::UnexpectedEof,
        "FASTA file is shorter than its index describes",
    )
}

fn read_exact_into<R: Read>(reader: &mut R, dst: &mut Vec<u8>, len: usize) -> io::Result<()> {
    let start = dst.len();
    dst.resize(start + len, 0);
    if let Err(e) = reader.read_exact(&mut dst[start..start + len]) {
        dst.truncate(start);
        if e.kind() == io::ErrorKind::UnexpectedEof {
            return Err(shorter_than_index());
        }
        return Err(e);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;

    use super::*;

    fn fetch<R: Read + Seek>(
        r: &mut IndexedReader<R>,
        name: &[u8],
        start: u64,
        end: u64,
    ) -> io::Result<Vec<u8>> {
        let mut out = Vec::new();
        r.fetch_into(name, start, end, &mut out)?;
        Ok(out)
    }

    fn query<R: Read + Seek>(r: &mut IndexedReader<R>, region: &str) -> io::Result<Vec<u8>> {
        let names: Vec<String> = r
            .index()
            .records()
            .iter()
            .map(|rec| String::from_utf8(rec.name.clone()).unwrap())
            .collect();
        let region = Region::parse_with(region, |n| names.iter().any(|m| m == n))?;
        r.query(&region)
    }

    const FASTA: &[u8] =
        b">s1 desc\nACGTACGTAC\nGTACGTACGT\nACG\n>s2\r\nAAAA\r\nCC\r\n\n>s3\tx\nT\n";

    #[test]
    fn build_matches_samtools_layout() {
        let index = fai::Index::build(FASTA).unwrap();
        let mut text = Vec::new();
        index.write(&mut text).unwrap();
        assert_eq!(
            String::from_utf8(text).unwrap(),
            "s1\t23\t9\t10\t11\ns2\t6\t40\t4\t6\ns3\t1\t57\t1\t2\n"
        );
        let reparsed =
            fai::Index::read(&b"s1\t23\t9\t10\t11\r\n\ns2\t6\t40\t4\t6\ns3\t1\t57\t1\t2"[..])
                .unwrap();
        assert_eq!(reparsed, index);
    }

    #[test]
    fn fetch_ranges_across_lines() {
        let index = fai::Index::build(FASTA).unwrap();
        let mut r = IndexedReader::new(Cursor::new(FASTA), index);
        let s1 = b"ACGTACGTACGTACGTACGTACG";
        for start in 0..=23u64 {
            for end in start..=25u64 {
                let want = &s1[start.min(23) as usize..end.min(23) as usize];
                assert_eq!(
                    fetch(&mut r, b"s1", start, end).unwrap(),
                    want,
                    "[{start}, {end})"
                );
            }
        }
        assert_eq!(fetch(&mut r, b"s2", 0, 100).unwrap(), b"AAAACC");
        assert_eq!(fetch(&mut r, b"s2", 3, 5).unwrap(), b"AC");
        assert_eq!(fetch(&mut r, b"s3", 0, 1).unwrap(), b"T");
        assert_eq!(
            fetch(&mut r, b"nope", 0, 1).unwrap_err().kind(),
            io::ErrorKind::NotFound
        );
    }

    #[test]
    fn region_strings() {
        let fasta = b">chr1:2 a\nACGT\n>chr1\nGGCCTTAA\n";
        let index = fai::Index::build(&fasta[..]).unwrap();
        let mut r = IndexedReader::new(Cursor::new(&fasta[..]), index);
        assert_eq!(query(&mut r, "{chr1:2}").unwrap(), b"ACGT");
        assert_eq!(
            query(&mut r, "chr1:2").unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );
        assert_eq!(query(&mut r, "chr1:2-").unwrap(), b"GCCTTAA");
        assert_eq!(query(&mut r, "chr1:2-3").unwrap(), b"GC");
        assert_eq!(query(&mut r, "chr1:1,0-20").unwrap(), b"");
        assert_eq!(query(&mut r, "chr1:8-100").unwrap(), b"A");
        assert_eq!(query(&mut r, "chr1:9-100").unwrap(), b"");
        assert_eq!(query(&mut r, "chr1").unwrap(), b"GGCCTTAA");
        assert_eq!(query(&mut r, "chr1:2:2-3").unwrap(), b"CG");
        for bad in ["chr1:0-3", "chr1:5-3", "chr1:x", "chr1:-", "chr1:1-2-3"] {
            assert_eq!(
                query(&mut r, bad).unwrap_err().kind(),
                io::ErrorKind::InvalidInput,
                "{bad}"
            );
        }
        assert_eq!(
            query(&mut r, "chr2:1-3").unwrap_err().kind(),
            io::ErrorKind::NotFound
        );
    }

    #[test]
    fn build_rejects_irregular_layout() {
        for bad in [
            &b">a\nACGT\nAC\nACGT\n"[..],
            b">a\nACGT\nACGTA\n",
            b">a\nACGT\n\nACGT\n",
            b">a\nACGT\r\nACGT\nAC\n",
            b"ACGT\n>a\nAC\n",
            b" \n>a\nAC\n",
            b">a\nAC GT\nACGT\n",
            b">a\nACGT\nAC  \nACGT\n",
            b">a\nACGT \nACGTA\n",
            b">a\nAC\n>b\n",
            b">a\nAC\n>b",
            b">a\n\n",
            b"\n\n",
            b"",
        ] {
            let err = fai::Index::build(bad).unwrap_err();
            assert_eq!(
                err.kind(),
                io::ErrorKind::InvalidData,
                "{}",
                String::from_utf8_lossy(bad)
            );
        }
    }

    #[test]
    fn empty_sequences_and_missing_final_newline() {
        let fasta = b"\n>e\n>f\nACG\nT";
        let index = fai::Index::build(&fasta[..]).unwrap();
        assert_eq!(index.records().len(), 1);
        assert!(index.get(b"e").is_none());
        let f = index.get(b"f").unwrap();
        assert_eq!((f.length, f.line_bases, f.line_width), (4, 3, 4));
        let mut r = IndexedReader::new(Cursor::new(&fasta[..]), index);
        assert_eq!(query(&mut r, "f").unwrap(), b"ACGT");

        let fasta = b">a\nACGT\nACGT";
        let index = fai::Index::build(&fasta[..]).unwrap();
        let a = index.get(b"a").unwrap();
        assert_eq!((a.length, a.line_bases, a.line_width), (8, 4, 5));
        let mut r = IndexedReader::new(Cursor::new(&fasta[..]), index);
        assert_eq!(query(&mut r, "a:3-8").unwrap(), b"GTACGT");
    }

    #[test]
    fn rejects_malformed_fai_and_truncated_fasta() {
        for bad in [
            &b"a\t1\t2\t3\n"[..],
            b"a\t1\t2\t3\t4\t5\n",
            b"a\tx\t2\t3\t4\n",
            b"a\t1\t2\t3\t2\n",
            b"a\t1\t2\t0\t0\n",
            b"a\t1\t2\t3\t4\na\t1\t2\t3\t4\n",
        ] {
            assert_eq!(
                fai::Index::read(bad).unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );
        }
        let index = fai::Index::read(&b"a\t100\t3\t10\t11\n"[..]).unwrap();
        let mut r = IndexedReader::new(Cursor::new(&b">a\nACGT\n"[..]), index);
        assert_eq!(
            fetch(&mut r, b"a", 0, 50).unwrap_err().kind(),
            io::ErrorKind::UnexpectedEof
        );
    }

    #[test]
    fn bgzf_indexed_reader_reports_and_enforces_missing_eof_block() {
        use std::io::Write;

        let fasta = b">chr1\nACGTACGT\n";
        let fai = fai::Index::build(&fasta[..]).unwrap();
        let mut writer = okazaki_bgzf::Writer::new(Vec::new());
        writer.write_all(fasta).unwrap();
        let full = writer.finish().unwrap();
        let truncated = full[..full.len() - okazaki_bgzf::EOF_BLOCK.len()].to_vec();
        let gzi = gzi::Index::build(Cursor::new(&truncated)).unwrap();

        let mut reader = IndexedReader::new_bgzf(Cursor::new(&truncated), fai.clone(), gzi);
        assert!(!reader.eof_block_missing());
        assert_eq!(query(&mut reader, "chr1:2-5").unwrap(), b"CGTA");
        assert!(reader.eof_block_missing());

        reader.set_require_eof_block(true);
        assert_eq!(
            query(&mut reader, "chr1:1-4").unwrap_err().kind(),
            io::ErrorKind::UnexpectedEof
        );

        let full_gzi = gzi::Index::build(Cursor::new(&full)).unwrap();
        let mut full_reader = IndexedReader::new_bgzf(Cursor::new(&full), fai, full_gzi);
        full_reader.set_require_eof_block(true);
        assert_eq!(query(&mut full_reader, "chr1:1-4").unwrap(), b"ACGT");
        assert!(!full_reader.eof_block_missing());
    }
}
