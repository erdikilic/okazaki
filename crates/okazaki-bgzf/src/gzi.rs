//! GZI index (`.gzi`, written by `bgzip -i` and `samtools faidx`): the compressed and
//! uncompressed start offsets of the blocks of a BGZF file, used to seek to an uncompressed byte
//! offset.
//!
//! The file is a little-endian `u64` entry count followed by that many
//! `(compressed_offset, uncompressed_offset)` pairs of `u64`. The first block, at `(0, 0)`, is
//! implicit and not stored.
//!
//! # Example
//!
//! ```
//! use std::io::{Cursor, Read, Write};
//!
//! use okazaki_bgzf::{Reader, Writer, gzi};
//!
//! let data: Vec<u8> = (0..200_000u32).map(|i| (i % 251) as u8).collect();
//! let mut writer = Writer::new(Vec::new());
//! writer.write_all(&data)?;
//! let bgzf = writer.finish()?;
//!
//! let gzi = gzi::Index::build(bgzf.as_slice())?;
//! let mut reader = Reader::new(Cursor::new(&bgzf));
//! reader.seek_to_virtual_position(gzi.query(150_000)?)?;
//! let mut buf = [0u8; 4];
//! reader.read_exact(&mut buf)?;
//! assert_eq!(buf, data[150_000..150_004]);
//! # Ok::<(), std::io::Error>(())
//! ```

use std::fmt;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use crate::format::{BGZF_MAX_BLOCK_SIZE, parse_trailer};
use crate::mt_reader::framer::{Frame, frame_block, truncated_block};
use crate::virtual_position::VirtualPosition;
use crate::{EofBlockStatus, Reader};

/// Upper bound on entries reserved up front from the count field of an untrusted file.
const MAX_PREALLOC_ENTRIES: usize = 1 << 16;

/// Start offsets of one BGZF block.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct Entry {
    /// Offset of the block in the compressed file.
    pub compressed: u64,
    /// Offset of the block's first byte in the uncompressed stream.
    pub uncompressed: u64,
}

/// A GZI index: the compressed and uncompressed start offsets of the blocks of a BGZF file,
/// used to find the [`VirtualPosition`] of an uncompressed offset ([`Index::query`]).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Index {
    /// Block start offsets after the first block, in file order (non-decreasing in both
    /// offsets).
    pub entries: Vec<Entry>,
}

impl Index {
    /// Reads a `.gzi` index from a file path.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened, or under the conditions listed for
    /// [`Index::read`].
    pub fn read_from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        Self::read(&mut BufReader::new(File::open(path)?))
    }

    /// Reads a `.gzi` index from any `Read` stream.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::UnexpectedEof`] if the stream ends before the announced number
    /// of entries, and [`io::ErrorKind::InvalidData`] if the offsets decrease.
    pub fn read<R: Read>(mut reader: R) -> io::Result<Self> {
        Self::read_inner(&mut reader)
    }

    fn read_inner<R: Read>(reader: &mut R) -> io::Result<Self> {
        let mut buf = [0u8; 8];
        reader.read_exact(&mut buf)?;
        let n = u64::from_le_bytes(buf);
        let mut entries =
            Vec::with_capacity(usize::try_from(n).map_or(0, |n| n.min(MAX_PREALLOC_ENTRIES)));
        let mut chunk = [0u8; 256 * 16];
        let mut remaining = n;
        while remaining > 0 {
            let batch = usize::try_from(remaining).map_or(256, |r| r.min(256));
            let bytes = &mut chunk[..batch * 16];
            reader.read_exact(bytes)?;
            for pair in bytes.as_chunks::<16>().0 {
                let compressed = u64::from_le_bytes(pair[0..8].try_into().unwrap());
                let uncompressed = u64::from_le_bytes(pair[8..16].try_into().unwrap());
                let entry = Entry {
                    compressed,
                    uncompressed,
                };
                if entries.last().is_some_and(|last: &Entry| {
                    last.compressed > compressed || last.uncompressed > uncompressed
                }) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "GZI offsets are not in ascending order",
                    ));
                }
                entries.push(entry);
            }
            remaining -= batch as u64;
        }
        Ok(Self { entries })
    }

    /// Writes the index to a `.gzi` file at `path` (see [`Index::write`]).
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

    /// Writes this index in the `.gzi` binary format.
    ///
    /// # Errors
    ///
    /// Returns any error reported by `writer`.
    pub fn write<W: Write>(&self, mut writer: W) -> io::Result<()> {
        let writer = &mut writer;
        writer.write_all(&(self.entries.len() as u64).to_le_bytes())?;
        for e in &self.entries {
            writer.write_all(&e.compressed.to_le_bytes())?;
            writer.write_all(&e.uncompressed.to_le_bytes())?;
        }
        Ok(())
    }

    /// Builds an index by scanning the block headers and trailers of a BGZF stream.
    ///
    /// Blocks are not inflated. Every block that holds data gets an entry, except the first:
    /// empty blocks, such as the end-of-file marker, are skipped, as `bgzip -i` and
    /// `bgzip -r` do, so that the index matches theirs.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if a block header or trailer is malformed,
    /// [`io::ErrorKind::UnexpectedEof`] if the stream ends inside a block, and any I/O error
    /// from `reader`.
    pub fn build<R: Read>(mut reader: R) -> io::Result<Self> {
        const CHUNK: usize = 256 * 1024;
        let mut buf = vec![0u8; CHUNK.max(BGZF_MAX_BLOCK_SIZE)];
        let mut entries = Vec::new();
        let mut compressed = 0u64;
        let mut uncompressed = 0u64;
        let mut filled = 0usize;
        let mut pos = 0usize;
        let mut eof = false;
        let mut seen_data = false;

        loop {
            while let Frame::Complete { len, .. } = frame_block(&buf[pos..filled])? {
                let (_, isize) = parse_trailer(&buf[pos..pos + len])?;
                if isize > 0 {
                    if seen_data {
                        entries.push(Entry {
                            compressed,
                            uncompressed,
                        });
                    }
                    seen_data = true;
                }
                compressed += len as u64;
                uncompressed += isize as u64;
                pos += len;
            }
            let unread = filled - pos;
            if eof {
                if unread > 0 {
                    return Err(truncated_block());
                }
                return Ok(Self { entries });
            }
            if pos > 0 {
                buf.copy_within(pos..filled, 0);
                filled = unread;
                pos = 0;
            }
            match reader.read(&mut buf[filled..]) {
                Ok(0) => eof = true,
                Ok(n) => filled += n,
                Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {},
                Err(e) => return Err(e),
            }
        }
    }

    /// Returns the virtual position of uncompressed offset `offset`: the block holding it and the
    /// offset within that block.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the closest block start at or before `offset`
    /// is 64 KiB or more before it, which a valid index for a stream containing `offset` never
    /// produces.
    pub fn query(&self, offset: u64) -> io::Result<VirtualPosition> {
        let i = self.entries.partition_point(|e| e.uncompressed <= offset);
        let (compressed, uncompressed) = match i.checked_sub(1) {
            Some(j) => (self.entries[j].compressed, self.entries[j].uncompressed),
            None => (0, 0),
        };
        u16::try_from(offset - uncompressed)
            .ok()
            .and_then(|within| VirtualPosition::new(compressed, within))
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("GZI index has no block containing uncompressed offset {offset}"),
                )
            })
    }
}

/// Appends `.gzi` to a file path (`data.bgz` -> `data.bgz.gzi`).
fn gzi_sidecar_path(path: &Path) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(".gzi");
    PathBuf::from(s)
}

fn add_signed_offset(base: u64, delta: i64) -> io::Result<u64> {
    base.checked_add_signed(delta).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "invalid seek to a negative or overflowing position",
        )
    })
}

/// A seekable BGZF reader implementing [`Read`], [`BufRead`], and [`Seek`] over uncompressed byte
/// offsets using a [`gzi::Index`](Index).
///
/// Seeks within the currently inflated BGZF block adjust the in-memory cursor without seeking or
/// re-inflating the underlying stream. Seeks outside the buffered block jump directly to the
/// target block via [`Index::query`]. Seeking to or past [`uncompressed_len`](Self::uncompressed_len)
/// succeeds (subsequent reads return `Ok(0)`), and seeking to a negative position fails with
/// [`io::ErrorKind::InvalidInput`].
///
/// # Example
///
/// ```
/// use std::io::{Cursor, Read, Seek, SeekFrom, Write};
///
/// use okazaki_bgzf::{Writer, gzi};
///
/// let data: Vec<u8> = (0..100_000u32).map(|i| (i % 251) as u8).collect();
/// let mut writer = Writer::new(Vec::new());
/// writer.write_all(&data)?;
/// let bgzf = writer.finish()?;
///
/// let index = gzi::Index::build(bgzf.as_slice())?;
/// let mut reader = gzi::IndexedReader::new(Cursor::new(bgzf), index)?;
/// assert_eq!(reader.uncompressed_len(), data.len() as u64);
///
/// reader.seek(SeekFrom::End(-8))?;
/// let mut tail = [0u8; 8];
/// reader.read_exact(&mut tail)?;
/// assert_eq!(tail, data[data.len() - 8..]);
/// # Ok::<(), std::io::Error>(())
/// ```
pub struct IndexedReader<R> {
    reader: Reader<R>,
    index: Index,
    /// Current logical uncompressed offset (may be `>= uncompressed_len`).
    pos: u64,
    /// Uncompressed offset that `self.reader` is currently positioned at (`<= uncompressed_len`).
    /// Valid only when `reader_synced` is `true`.
    reader_pos: u64,
    /// Whether `self.reader` is positioned at `self.reader_pos` (cleared before a seek and
    /// restored only once the seek succeeds).
    reader_synced: bool,
    /// Whether the trailing EOF block check has already been delegated to `self.reader` at
    /// sequential EOF (or bypassed by seeking to/past EOF).
    eof_checked: bool,
    /// Total uncompressed byte length of the BGZF stream.
    uncompressed_len: u64,
    /// Virtual position corresponding to end of uncompressed data.
    eof_vpos: VirtualPosition,
}

impl<R> fmt::Debug for IndexedReader<R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("IndexedReader")
            .field("pos", &self.pos)
            .field("uncompressed_len", &self.uncompressed_len)
            .field("entries", &self.index.entries.len())
            .finish_non_exhaustive()
    }
}

impl IndexedReader<File> {
    /// Opens a BGZF file and loads its companion `<path>.gzi` index.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::NotFound`] if either `path` or `<path>.gzi` does not exist,
    /// and any error from reading the index or inspecting the final BGZF block trailer.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        let gzi_path = gzi_sidecar_path(path);
        let index = Index::read_from_path(&gzi_path)?;
        Self::from_path_with_index(path, index)
    }

    /// Opens a BGZF file using an already loaded or built [`Index`].
    ///
    /// # Errors
    ///
    /// Returns any error from opening `path` or inspecting the final BGZF block trailer.
    pub fn from_path_with_index(path: impl AsRef<Path>, index: Index) -> io::Result<Self> {
        let file = File::open(path)?;
        Self::new(file, index)
    }
}

impl<R: Read + Seek> IndexedReader<R> {
    /// Creates a seekable BGZF reader over `inner` using `index`.
    ///
    /// Determines [`uncompressed_len`](Self::uncompressed_len) by inspecting the trailer of the
    /// last indexed block (or block 0 when `index.entries` is empty) without inflating any block,
    /// then seeks `inner` back to offset 0.
    ///
    /// # Errors
    ///
    /// Returns any seek, read, or BGZF framing error encountered while inspecting the final block.
    pub fn new(inner: R, index: Index) -> io::Result<Self> {
        let mut reader = Reader::new(inner);
        let (last_cpos, last_upos) = index
            .entries
            .last()
            .map_or((0, 0), |e| (e.compressed, e.uncompressed));
        let (uncompressed_len, eof_cpos) = match reader.inspect_block_at(last_cpos)? {
            Some((block_size, isize)) => {
                let total = last_upos.checked_add(isize as u64).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "BGZF length overflow")
                })?;
                let eof_cpos = if isize == 0 {
                    last_cpos
                } else {
                    last_cpos + block_size as u64
                };
                (total, eof_cpos)
            },
            None => (last_upos, last_cpos),
        };
        let eof_vpos = VirtualPosition::new(eof_cpos, 0).unwrap_or(VirtualPosition::MAX);
        Ok(Self {
            reader,
            index,
            pos: 0,
            reader_pos: 0,
            reader_synced: true,
            eof_checked: false,
            uncompressed_len,
            eof_vpos,
        })
    }
}

impl<R> IndexedReader<R> {
    /// Returns the `.gzi` index backing this reader.
    #[inline]
    pub fn index(&self) -> &Index {
        &self.index
    }

    /// Returns the total uncompressed byte length of the BGZF stream.
    #[inline]
    pub fn uncompressed_len(&self) -> u64 {
        self.uncompressed_len
    }

    /// Returns the current BGZF virtual position.
    ///
    /// When positioned at or past [`uncompressed_len`](Self::uncompressed_len), returns the
    /// end-of-stream virtual position.
    #[inline]
    pub fn virtual_position(&self) -> VirtualPosition {
        if self.pos < self.uncompressed_len {
            self.reader.virtual_position()
        } else {
            self.eof_vpos
        }
    }

    /// Enables or disables CRC-32 checksum verification per block (enabled by default).
    pub fn set_verify_crc(&mut self, verify: bool) {
        self.reader.set_verify_crc(verify);
    }

    /// Sets whether the input must end with an empty block (default `false`); see
    /// [`Reader::set_require_eof_block`](crate::Reader::set_require_eof_block).
    pub fn set_require_eof_block(&mut self, require: bool) {
        self.reader.set_require_eof_block(require);
    }

    /// Returns `true` if sequential reading has reached the end of the input and the input ended
    /// right after a block holding data, without the end-of-file marker block; see
    /// [`Reader::eof_block_missing`](crate::Reader::eof_block_missing).
    pub fn eof_block_missing(&self) -> bool {
        self.reader.eof_block_missing()
    }

    /// Returns a handle that reports what [`eof_block_missing`](Self::eof_block_missing) does,
    /// and stays valid after this reader is moved or consumed.
    pub fn eof_block_status(&self) -> EofBlockStatus {
        self.reader.eof_block_status()
    }

    /// Returns a shared reference to the underlying stream.
    #[inline]
    pub fn get_ref(&self) -> &R {
        self.reader.get_ref()
    }

    /// Consumes the reader and returns the underlying stream.
    #[inline]
    pub fn into_inner(self) -> R {
        self.reader.into_inner()
    }
}

impl<R: Read> Read for IndexedReader<R> {
    #[inline]
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.pos >= self.uncompressed_len {
            if self.pos == self.uncompressed_len
                && self.reader_synced
                && self.reader_pos == self.uncompressed_len
                && !self.eof_checked
            {
                self.reader.fill_buf()?;
                self.eof_checked = true;
            }
            return Ok(0);
        }
        let n = self.reader.read(buf)?;
        self.pos += n as u64;
        self.reader_pos += n as u64;
        Ok(n)
    }
}

impl<R: Read> BufRead for IndexedReader<R> {
    #[inline]
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.pos >= self.uncompressed_len {
            if self.pos == self.uncompressed_len
                && self.reader_synced
                && self.reader_pos == self.uncompressed_len
                && !self.eof_checked
            {
                self.reader.fill_buf()?;
                self.eof_checked = true;
            }
            return Ok(&[]);
        }
        self.reader.fill_buf()
    }

    #[inline]
    fn consume(&mut self, amt: usize) {
        if self.pos >= self.uncompressed_len {
            return;
        }
        let step = amt.min(self.reader.available());
        self.reader.consume(step);
        self.pos += step as u64;
        self.reader_pos += step as u64;
    }
}

impl<R: Read + Seek> Seek for IndexedReader<R> {
    fn seek(&mut self, style: SeekFrom) -> io::Result<u64> {
        let target = match style {
            SeekFrom::Start(pos) => pos,
            SeekFrom::Current(delta) => add_signed_offset(self.pos, delta)?,
            SeekFrom::End(delta) => add_signed_offset(self.uncompressed_len, delta)?,
        };

        if target >= self.uncompressed_len {
            self.pos = target;
            self.eof_checked = true;
            return Ok(target);
        }

        if self.reader_synced
            && !self.reader.is_failed()
            && target == self.pos
            && self.pos == self.reader_pos
        {
            self.eof_checked = false;
            return Ok(target);
        }

        if self.reader_synced
            && let Some((data_pos, data_len)) = self.reader.buffered_window()
        {
            let block_start = self.reader_pos - data_pos as u64;
            let block_end = block_start + data_len as u64;
            if target >= block_start && target < block_end {
                self.reader.set_data_pos((target - block_start) as usize);
                self.pos = target;
                self.reader_pos = target;
                self.eof_checked = false;
                return Ok(target);
            }
        }

        let vp = self.index.query(target)?;
        self.reader_synced = false;
        self.reader.seek_to_virtual_position(vp)?;
        self.pos = target;
        self.reader_pos = target;
        self.reader_synced = true;
        self.eof_checked = false;
        Ok(target)
    }

    #[inline]
    fn stream_position(&mut self) -> io::Result<u64> {
        Ok(self.pos)
    }
}

#[cfg(test)]
mod tests {
    use std::io::{BufRead, Cursor, Read, Seek, SeekFrom, Write};

    use super::*;
    use crate::{Reader, Writer};

    fn compress(data: &[u8]) -> Vec<u8> {
        let mut w = Writer::new(Vec::new());
        w.write_all(data).unwrap();
        w.finish().unwrap()
    }

    /// `bgzip -r` on two concatenated files skips the EOF block between them and indexes the
    /// first data block after it (htslib `bgzf_read_block` reads past empty blocks).
    #[test]
    fn build_skips_interior_empty_blocks() {
        let data: Vec<u8> = (0..300_000u32).map(|i| (i * 7 % 256) as u8).collect();
        let one = compress(&data);
        let two = [one.clone(), one.clone()].concat();
        let gzi = Index::build(two.as_slice()).unwrap();
        assert_eq!(gzi.entries.len(), 9);
        assert_eq!(
            gzi.entries[4],
            Entry {
                compressed: one.len() as u64,
                uncompressed: data.len() as u64,
            }
        );
        assert!(
            gzi.entries
                .windows(2)
                .all(|w| w[0].uncompressed < w[1].uncompressed)
        );
        let mut reader = Reader::new(Cursor::new(&two));
        for offset in [299_999u64, 300_000, 300_001, 599_999] {
            reader
                .seek_to_virtual_position(gzi.query(offset).unwrap())
                .unwrap();
            let mut b = [0u8; 1];
            reader.read_exact(&mut b).unwrap();
            assert_eq!(b[0], data[(offset % 300_000) as usize], "offset {offset}");
        }
    }

    #[test]
    fn build_round_trip_and_seek() {
        let data: Vec<u8> = (0..300_000u32).map(|i| (i * 7 % 256) as u8).collect();
        let bgzf = compress(&data);
        let gzi = Index::build(bgzf.as_slice()).unwrap();
        // Five data blocks of at most 0xff00 bytes: entries for all but the first, and none for
        // the EOF block, as `bgzip -i` writes.
        assert_eq!(gzi.entries.len(), 4);
        assert_eq!(gzi.entries[0].uncompressed, 0xff00);
        assert_eq!(gzi.entries.last().unwrap().uncompressed, 4 * 0xff00);

        let mut bytes = Vec::new();
        gzi.write(&mut bytes).unwrap();
        assert_eq!(bytes.len(), 8 + 16 * gzi.entries.len());
        assert_eq!(Index::read(&mut bytes.as_slice()).unwrap(), gzi);

        let mut reader = Reader::new(Cursor::new(&bgzf));
        for offset in [0u64, 1, 0xfeff, 0xff00, 0xff01, 200_000, 299_999] {
            reader
                .seek_to_virtual_position(gzi.query(offset).unwrap())
                .unwrap();
            let mut b = [0u8; 1];
            reader.read_exact(&mut b).unwrap();
            assert_eq!(b[0], data[offset as usize], "offset {offset}");
        }
    }

    #[test]
    fn empty_stream_and_single_block() {
        assert!(Index::build(&[][..]).unwrap().entries.is_empty());
        // One data block and the EOF block: no entries, as `bgzip -i` writes.
        let gzi = Index::build(compress(b"ACGT").as_slice()).unwrap();
        assert!(gzi.entries.is_empty());
        assert_eq!(gzi.query(3).unwrap(), VirtualPosition::new(0, 3).unwrap());
    }

    #[test]
    fn rejects_malformed_input() {
        let err = Index::read(&mut &[1u8, 0, 0, 0, 0, 0, 0, 0, 5][..]).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);

        let mut bytes = 2u64.to_le_bytes().to_vec();
        for v in [100u64, 10, 50, 5] {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        let err = Index::read(&mut bytes.as_slice()).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);

        let err = Index::build(&b"not bgzf data at all"[..]).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);

        assert_eq!(
            Index::default().query(1 << 20).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
    }

    /// Counting seek wrapper to verify within-block seeks avoid underlying stream seeks.
    struct CountingCursor {
        inner: Cursor<Vec<u8>>,
        seeks: usize,
    }

    impl CountingCursor {
        fn new(data: Vec<u8>) -> Self {
            Self {
                inner: Cursor::new(data),
                seeks: 0,
            }
        }
    }

    impl Read for CountingCursor {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            self.inner.read(buf)
        }
    }

    impl Seek for CountingCursor {
        fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
            self.seeks += 1;
            self.inner.seek(pos)
        }
    }

    #[test]
    fn indexed_reader_random_within_block_and_cross_block_seeks() {
        let data: Vec<u8> = (0..250_000u32)
            .map(|i| ((i * 31 + 7) % 256) as u8)
            .collect();
        let bgzf = compress(&data);
        let index = Index::build(bgzf.as_slice()).unwrap();
        let mut reader = IndexedReader::new(CountingCursor::new(bgzf), index).unwrap();
        assert_eq!(reader.uncompressed_len(), data.len() as u64);

        // Read a small slice in block 0 so block 0 is buffered.
        let mut buf = [0u8; 32];
        reader.read_exact(&mut buf).unwrap();
        assert_eq!(&buf, &data[0..32]);

        let seeks_before = reader.get_ref().seeks;
        // Forward and backward seeks within block 0 must not seek the underlying stream.
        assert_eq!(reader.seek(SeekFrom::Start(10_000)).unwrap(), 10_000);
        reader.read_exact(&mut buf).unwrap();
        assert_eq!(&buf, &data[10_000..10_032]);

        assert_eq!(reader.seek(SeekFrom::Current(-10_016)).unwrap(), 16);
        reader.read_exact(&mut buf).unwrap();
        assert_eq!(&buf, &data[16..48]);
        assert_eq!(reader.get_ref().seeks, seeks_before);

        // Cross-block seeks across Start, Current, and End.
        let offsets = [
            0usize, 65_279, 65_280, 65_281, 130_560, 200_000, 249_968, 1_000,
        ];
        for &off in &offsets {
            assert_eq!(
                reader.seek(SeekFrom::Start(off as u64)).unwrap(),
                off as u64
            );
            assert_eq!(reader.stream_position().unwrap(), off as u64);
            let mut slice = [0u8; 32];
            reader.read_exact(&mut slice).unwrap();
            assert_eq!(&slice, &data[off..off + 32]);
        }

        // SeekFrom::End tests.
        assert_eq!(
            reader.seek(SeekFrom::End(-32)).unwrap(),
            (data.len() - 32) as u64
        );
        reader.read_exact(&mut buf).unwrap();
        assert_eq!(&buf, &data[data.len() - 32..]);

        // SeekFrom::Current relative jumps across blocks.
        assert_eq!(reader.seek(SeekFrom::Start(100_000)).unwrap(), 100_000);
        assert_eq!(reader.seek(SeekFrom::Current(-50_000)).unwrap(), 50_000);
        reader.read_exact(&mut buf).unwrap();
        assert_eq!(&buf, &data[50_000..50_032]);
        assert_eq!(reader.seek(SeekFrom::Current(100_000)).unwrap(), 150_032);
        reader.read_exact(&mut buf).unwrap();
        assert_eq!(&buf, &data[150_032..150_064]);
    }

    #[test]
    fn indexed_reader_eof_past_eof_and_negative_seeks() {
        let data = b"hello world\nsecond line\nthird line\n";
        let bgzf = compress(data);
        let index = Index::build(bgzf.as_slice()).unwrap();
        let mut reader = IndexedReader::new(Cursor::new(bgzf), index).unwrap();
        let len = data.len() as u64;
        assert_eq!(reader.uncompressed_len(), len);

        // Seek to exact EOF.
        assert_eq!(reader.seek(SeekFrom::End(0)).unwrap(), len);
        let mut buf = [0u8; 8];
        assert_eq!(reader.read(&mut buf).unwrap(), 0);
        assert!(reader.fill_buf().unwrap().is_empty());

        // Seek past EOF.
        assert_eq!(reader.seek(SeekFrom::Start(len + 100)).unwrap(), len + 100);
        assert_eq!(reader.read(&mut buf).unwrap(), 0);
        assert_eq!(reader.seek(SeekFrom::End(50)).unwrap(), len + 50);
        assert_eq!(reader.read(&mut buf).unwrap(), 0);

        // Seek back from past EOF into valid data.
        assert_eq!(reader.seek(SeekFrom::Current(-62)).unwrap(), len - 12);
        let mut tail = Vec::new();
        reader.read_to_end(&mut tail).unwrap();
        assert_eq!(tail, &data[data.len() - 12..]);

        // Negative seeks fail with InvalidInput without mutating position.
        reader.seek(SeekFrom::Start(5)).unwrap();
        assert_eq!(
            reader.seek(SeekFrom::Current(-6)).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );
        assert_eq!(
            reader
                .seek(SeekFrom::End(-(len as i64) - 1))
                .unwrap_err()
                .kind(),
            io::ErrorKind::InvalidInput
        );
        assert_eq!(reader.stream_position().unwrap(), 5);
    }

    #[test]
    fn indexed_reader_empty_bgzf_and_bufread_lines() {
        // Empty BGZF (EOF block only).
        let empty_bgzf = compress(b"");
        let empty_idx = Index::build(empty_bgzf.as_slice()).unwrap();
        let mut empty_reader = IndexedReader::new(Cursor::new(empty_bgzf), empty_idx).unwrap();
        assert_eq!(empty_reader.uncompressed_len(), 0);
        let mut out = Vec::new();
        assert_eq!(empty_reader.read_to_end(&mut out).unwrap(), 0);
        assert_eq!(empty_reader.seek(SeekFrom::Start(0)).unwrap(), 0);
        assert_eq!(empty_reader.seek(SeekFrom::End(0)).unwrap(), 0);
        assert_eq!(
            empty_reader.seek(SeekFrom::End(-1)).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );

        // Truly 0-byte stream.
        let mut zero_reader =
            IndexedReader::new(Cursor::new(Vec::<u8>::new()), Index::default()).unwrap();
        assert_eq!(zero_reader.uncompressed_len(), 0);
        assert_eq!(zero_reader.read(&mut [0u8; 4]).unwrap(), 0);

        // BufRead::lines after seeking into the middle of a multi-block file.
        let mut text = String::new();
        for i in 0..5000 {
            text.push_str(&format!("line-{i:04}-abcdefghijklmnopqrstuvwxyz\n"));
        }
        let line_len = "line-0000-abcdefghijklmnopqrstuvwxyz\n".len() as u64;
        let bgzf = compress(text.as_bytes());
        let index = Index::build(bgzf.as_slice()).unwrap();
        let mut reader = IndexedReader::new(Cursor::new(bgzf), index).unwrap();

        let start_line = 2500u64;
        reader.seek(SeekFrom::Start(start_line * line_len)).unwrap();
        let lines: Vec<String> = reader.lines().take(5).collect::<io::Result<_>>().unwrap();
        assert_eq!(
            lines,
            vec![
                "line-2500-abcdefghijklmnopqrstuvwxyz",
                "line-2501-abcdefghijklmnopqrstuvwxyz",
                "line-2502-abcdefghijklmnopqrstuvwxyz",
                "line-2503-abcdefghijklmnopqrstuvwxyz",
                "line-2504-abcdefghijklmnopqrstuvwxyz",
            ]
        );
    }

    #[test]
    fn indexed_reader_from_path_and_missing_gzi() {
        let dir = std::env::temp_dir();
        let pid = std::process::id();
        let bgz_path = dir.join(format!("okazaki-bgzf-gzi-test-{pid}.bgz"));
        let gzi_path = gzi_sidecar_path(&bgz_path);

        let payload = b"0123456789abcdef".repeat(5000);
        let bgzf = compress(&payload);
        std::fs::write(&bgz_path, &bgzf).unwrap();
        let _ = std::fs::remove_file(&gzi_path);

        // Missing `.gzi` returns NotFound.
        assert_eq!(
            IndexedReader::from_path(&bgz_path).unwrap_err().kind(),
            io::ErrorKind::NotFound
        );

        let index = Index::build(bgzf.as_slice()).unwrap();
        index.write_to_path(&gzi_path).unwrap();

        let mut reader = IndexedReader::from_path(&bgz_path).unwrap();
        assert_eq!(reader.uncompressed_len(), payload.len() as u64);
        assert_eq!(reader.index(), &index);
        reader.seek(SeekFrom::Start(70_000)).unwrap();
        let mut buf = [0u8; 16];
        reader.read_exact(&mut buf).unwrap();
        assert_eq!(&buf, &payload[70_000..70_016]);
        let _file = reader.into_inner();

        let _ = std::fs::remove_file(&bgz_path);
        let _ = std::fs::remove_file(&gzi_path);
    }

    #[test]
    fn indexed_reader_recovers_after_read_and_seek_errors() {
        struct FaultyCursor {
            inner: Cursor<Vec<u8>>,
            fail_next_read: bool,
            fail_next_seek: bool,
        }

        impl Read for FaultyCursor {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                if self.fail_next_read {
                    self.fail_next_read = false;
                    return Err(io::Error::other("injected read error"));
                }
                self.inner.read(buf)
            }
        }

        impl Seek for FaultyCursor {
            fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
                if self.fail_next_seek {
                    self.fail_next_seek = false;
                    return Err(io::Error::other("injected seek error"));
                }
                self.inner.seek(pos)
            }
        }

        let payload: Vec<u8> = (0..150_000u32).map(|i| (i % 251) as u8).collect();
        let bgzf = compress(&payload);
        let index = Index::build(bgzf.as_slice()).unwrap();

        let cursor = FaultyCursor {
            inner: Cursor::new(bgzf),
            fail_next_read: false,
            fail_next_seek: false,
        };
        let mut reader = IndexedReader::new(cursor, index).unwrap();

        // Inject a read failure at offset 0 so the inner reader enters the failed state.
        reader.reader.get_mut().fail_next_read = true;
        let mut buf = [0u8; 8];
        assert!(reader.read_exact(&mut buf).is_err());

        // Seeking back to the same offset (0) must reset the failed state rather than
        // short-circuiting.
        assert_eq!(reader.seek(SeekFrom::Start(0)).unwrap(), 0);
        reader.read_exact(&mut buf).unwrap();
        assert_eq!(&buf, &payload[0..8]);

        // Inject a seek failure when moving to another block; the inner cursor moves/fails.
        reader.reader.get_mut().fail_next_seek = true;
        assert!(reader.seek(SeekFrom::Start(80_000)).is_err());

        // Recovery seek back to current logical pos (8) must resynchronize the underlying reader.
        assert_eq!(reader.seek(SeekFrom::Start(8)).unwrap(), 8);
        reader.read_exact(&mut buf).unwrap();
        assert_eq!(&buf, &payload[8..16]);

        // Subsequent seek to the second block also works.
        assert_eq!(reader.seek(SeekFrom::Start(80_000)).unwrap(), 80_000);
        reader.read_exact(&mut buf).unwrap();
        assert_eq!(&buf, &payload[80_000..80_008]);
    }

    #[test]
    fn indexed_reader_reports_or_rejects_a_missing_eof_block() {
        let payload: Vec<u8> = (0..100_000u32).map(|i| (i % 199) as u8).collect();
        let bgzf = compress(&payload);
        assert!(bgzf.ends_with(&crate::EOF_BLOCK));
        let no_eof = bgzf[..bgzf.len() - crate::EOF_BLOCK.len()].to_vec();
        let index = Index::build(no_eof.as_slice()).unwrap();

        // require_eof_block(true) fails with UnexpectedEof at sequential EOF.
        let mut reader = IndexedReader::new(Cursor::new(no_eof.clone()), index.clone()).unwrap();
        reader.set_require_eof_block(true);
        let mut out = Vec::new();
        let err = reader.read_to_end(&mut out).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
        assert!(!reader.eof_block_missing());

        // Seeking past EOF still returns clean EOF (0 bytes).
        let mut reader = IndexedReader::new(Cursor::new(no_eof.clone()), index.clone()).unwrap();
        let past = reader.uncompressed_len() + 10;
        assert_eq!(reader.seek(SeekFrom::Start(past)).unwrap(), past);
        let mut buf = [0u8; 4];
        assert_eq!(reader.read(&mut buf).unwrap(), 0);

        // By default, sequential reading succeeds and reports the missing marker.
        let mut reader = IndexedReader::new(Cursor::new(no_eof), index.clone()).unwrap();
        let mut out = Vec::new();
        reader.read_to_end(&mut out).unwrap();
        assert_eq!(out, payload);
        assert!(reader.eof_block_missing());

        let mut reader = IndexedReader::new(Cursor::new(bgzf), index).unwrap();
        let mut out = Vec::new();
        reader.read_to_end(&mut out).unwrap();
        assert_eq!(out, payload);
        assert!(!reader.eof_block_missing());
    }
}
