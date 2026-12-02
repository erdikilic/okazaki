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

use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;

use crate::format::{BGZF_MAX_BLOCK_SIZE, parse_trailer};
use crate::reader::read_frame_into_slice;
use crate::virtual_position::VirtualPosition;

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
        for _ in 0..n {
            reader.read_exact(&mut buf)?;
            let compressed = u64::from_le_bytes(buf);
            reader.read_exact(&mut buf)?;
            let uncompressed = u64::from_le_bytes(buf);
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
    /// Blocks are not inflated. Every block after the first gets an entry, including empty
    /// blocks such as the end-of-file marker, as `bgzip -i` does.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if a block header or trailer is malformed,
    /// [`io::ErrorKind::UnexpectedEof`] if the stream ends inside a block, and any I/O error
    /// from `reader`.
    pub fn build<R: Read>(mut reader: R) -> io::Result<Self> {
        let mut frame = vec![0u8; BGZF_MAX_BLOCK_SIZE];
        let mut entries = Vec::new();
        let mut compressed = 0u64;
        let mut uncompressed = 0u64;
        while let Some((block_size, _)) = read_frame_into_slice(&mut reader, &mut frame)? {
            if compressed > 0 {
                entries.push(Entry {
                    compressed,
                    uncompressed,
                });
            }
            let (_, isize) = parse_trailer(&frame[..block_size])?;
            compressed += block_size as u64;
            uncompressed += isize as u64;
        }
        Ok(Self { entries })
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

#[cfg(test)]
mod tests {
    use std::io::{Cursor, Read, Write};

    use super::*;
    use crate::{Reader, Writer};

    fn compress(data: &[u8]) -> Vec<u8> {
        let mut w = Writer::new(Vec::new());
        w.write_all(data).unwrap();
        w.finish().unwrap()
    }

    #[test]
    fn build_round_trip_and_seek() {
        let data: Vec<u8> = (0..300_000u32).map(|i| (i * 7 % 256) as u8).collect();
        let bgzf = compress(&data);
        let gzi = Index::build(bgzf.as_slice()).unwrap();
        // Five data blocks of at most 0xff00 bytes, plus the EOF block.
        assert_eq!(gzi.entries.len(), 5);
        assert_eq!(gzi.entries[0].uncompressed, 0xff00);
        assert_eq!(gzi.entries.last().unwrap().uncompressed, data.len() as u64);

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
        let gzi = Index::build(compress(b"ACGT").as_slice()).unwrap();
        assert_eq!(
            gzi.entries,
            [Entry {
                compressed: gzi.entries[0].compressed,
                uncompressed: 4
            }]
        );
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
}
