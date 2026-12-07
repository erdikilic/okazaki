//! File definition, containers and blocks (CRAM 3.x).
//!
//! A CRAM file starts with a 26-byte [`FileDefinition`], followed by a header container holding
//! the SAM header, data containers and a final empty end-of-file container. Every container has
//! a [`ContainerHeader`] and a payload of [`Block`]s: in data containers the first block is the
//! compression header and the remaining blocks form slices, located by the header's landmarks.
//! Container headers and blocks end with a CRC32 that is verified on reading.

use std::io::{self, Read};

use crate::codecs::{self, CompressionMethod};
use crate::num::{
    CrcReader, eof, invalid_data, read_itf8, read_itf8_usize, read_u8, read_u32_le, split_off,
};

/// The 26-byte file definition at the start of every CRAM file.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct FileDefinition {
    /// Major format version.
    pub major: u8,
    /// Minor format version.
    pub minor: u8,
    /// File identifier, usually a file name or checksum padded with NUL bytes.
    pub file_id: [u8; 20],
}

impl FileDefinition {
    /// Reads and validates a file definition.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] if the magic number is not `CRAM`,
    /// [`io::ErrorKind::Unsupported`] for versions other than 3.x, and any read error.
    pub(crate) fn read<R: Read>(reader: &mut R) -> io::Result<Self> {
        let mut buf = [0u8; 26];
        reader.read_exact(&mut buf)?;
        Self::from_bytes(buf)
    }

    /// Parses and validates a 26-byte CRAM file definition.
    pub(crate) fn from_bytes(buf: [u8; 26]) -> io::Result<Self> {
        if &buf[..4] != b"CRAM" {
            return Err(invalid_data("not a CRAM file (missing CRAM magic number)"));
        }
        let (major, minor) = (buf[4], buf[5]);
        if major != 3 || minor > 1 {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                format!("unsupported CRAM version {major}.{minor}; only 3.0 and 3.1 are supported"),
            ));
        }
        let mut file_id = [0u8; 20];
        file_id.copy_from_slice(&buf[6..]);
        Ok(Self {
            major,
            minor,
            file_id,
        })
    }
}

/// Header of a container.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct ContainerHeader {
    /// Size in bytes of the container payload that follows the header.
    pub(crate) length: usize,
    /// Reference sequence id of the records: `-1` for unmapped, `-2` for multiple references.
    pub(crate) reference_id: i32,
    /// First reference position (1-based) covered by the records.
    pub(crate) alignment_start: i32,
    /// Number of reference positions covered by the records.
    pub(crate) alignment_span: i32,
    /// Number of records.
    pub(crate) record_count: usize,
    /// 0-based index of the first record in the file.
    pub(crate) record_counter: i64,
    /// Number of read bases.
    pub(crate) base_count: i64,
    /// Number of blocks in the payload.
    pub(crate) block_count: usize,
    /// Byte offsets of the slices from the start of the payload.
    pub(crate) landmarks: Vec<usize>,
}

/// Size, reference id and alignment start that identify the end-of-file container.
const EOF_LENGTH: usize = 15;
const EOF_ALIGNMENT_START: i32 = 4_542_278;

impl ContainerHeader {
    /// Reads a container header and verifies its CRC32.
    ///
    /// Returns `None` at a clean end of input (no bytes left before the header).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] for malformed fields or a CRC32 mismatch, and
    /// [`io::ErrorKind::UnexpectedEof`] for a truncated header.
    pub(crate) fn read<R: Read>(reader: &mut R) -> io::Result<Option<Self>> {
        let mut first = [0u8; 4];
        let mut filled = 0;
        while filled < 4 {
            match reader.read(&mut first[filled..]) {
                Ok(0) if filled == 0 => return Ok(None),
                Ok(0) => return Err(eof("a container header")),
                Ok(n) => filled += n,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {},
                Err(e) => return Err(e),
            }
        }

        let length = i32::from_le_bytes(first);
        let length = usize::try_from(length)
            .map_err(|_| invalid_data(format!("negative container length {length}")))?;

        let mut r = CrcReader::new(reader);
        r.update(&first);
        let reference_id = r.read_itf8()?;
        let alignment_start = r.read_itf8()?;
        let alignment_span = r.read_itf8()?;
        let record_count = non_negative(r.read_itf8()?, "record count")?;
        let record_counter = r.read_ltf8()?;
        let base_count = r.read_ltf8()?;
        let block_count = non_negative(r.read_itf8()?, "block count")?;
        let landmark_count = non_negative(r.read_itf8()?, "landmark count")?;
        let mut landmarks = Vec::with_capacity(landmark_count.min(1024));
        for _ in 0..landmark_count {
            landmarks.push(non_negative(r.read_itf8()?, "landmark")?);
        }
        let actual = r.sum();
        let mut stored = [0u8; 4];
        reader.read_exact(&mut stored)?;
        let expected = u32::from_le_bytes(stored);
        if actual != expected {
            return Err(invalid_data(format!(
                "container header CRC32 mismatch: stored {expected:08x}, computed {actual:08x}"
            )));
        }

        Ok(Some(Self {
            length,
            reference_id,
            alignment_start,
            alignment_span,
            record_count,
            record_counter,
            base_count,
            block_count,
            landmarks,
        }))
    }

    /// Returns `true` for the end-of-file container that terminates a CRAM 3 file.
    pub(crate) fn is_eof(&self) -> bool {
        self.length == EOF_LENGTH
            && self.reference_id == -1
            && self.alignment_start == EOF_ALIGNMENT_START
            && self.record_count == 0
    }
}

fn non_negative(n: i32, what: &str) -> io::Result<usize> {
    usize::try_from(n).map_err(|_| invalid_data(format!("negative container {what}: {n}")))
}

/// Content type of a block.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub(crate) enum ContentType {
    /// SAM header text, in the header container.
    FileHeader,
    /// Compression header of a data container.
    CompressionHeader,
    /// Slice header.
    SliceHeader,
    /// External data block, addressed by content id.
    ExternalData,
    /// Core data block, read bit by bit.
    CoreData,
    /// A content type this crate does not know.
    Other(u8),
}

impl From<u8> for ContentType {
    fn from(n: u8) -> Self {
        match n {
            0 => Self::FileHeader,
            1 => Self::CompressionHeader,
            2 => Self::SliceHeader,
            4 => Self::ExternalData,
            5 => Self::CoreData,
            n => Self::Other(n),
        }
    }
}

impl From<ContentType> for u8 {
    fn from(t: ContentType) -> Self {
        match t {
            ContentType::FileHeader => 0,
            ContentType::CompressionHeader => 1,
            ContentType::SliceHeader => 2,
            ContentType::ExternalData => 4,
            ContentType::CoreData => 5,
            ContentType::Other(n) => n,
        }
    }
}

/// A block: a compressed payload with its content type and id.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Block<'a> {
    /// Compression method of the payload.
    pub(crate) method: CompressionMethod,
    /// Kind of content.
    pub(crate) content_type: ContentType,
    /// Content id; external data series and tags refer to blocks by this id.
    pub(crate) content_id: i32,
    /// Uncompressed size of the payload.
    pub(crate) raw_size: usize,
    /// Compressed payload.
    pub(crate) data: &'a [u8],
}

impl<'a> Block<'a> {
    /// Parses a block from the front of `src`, advancing it, and verifies its CRC32.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] for malformed fields or a CRC32 mismatch, and
    /// [`io::ErrorKind::UnexpectedEof`] if `src` is too short.
    pub(crate) fn parse(src: &mut &'a [u8]) -> io::Result<Self> {
        let start = *src;
        let method = CompressionMethod::from(read_u8(src)?);
        let content_type = ContentType::from(read_u8(src)?);
        let content_id = read_itf8(src)?;
        let size = read_itf8_usize(src)?;
        let raw_size = read_itf8_usize(src)?;
        let data = split_off(src, size)?;
        let covered = &start[..start.len() - src.len()];
        let expected = read_u32_le(src)?;
        if crate::num::crc32(covered) != expected {
            return Err(invalid_data(format!(
                "block CRC32 mismatch (content type {content_type:?}, id {content_id})"
            )));
        }
        Ok(Self {
            method,
            content_type,
            content_id,
            raw_size,
            data,
        })
    }

    /// Decompresses the payload.
    ///
    /// # Errors
    ///
    /// As for [`codecs::decompress`].
    pub(crate) fn decode(&self) -> io::Result<Vec<u8>> {
        if self.raw_size == 0 {
            return Ok(Vec::new());
        }
        codecs::decompress(self.method, self.data, self.raw_size)
    }
}

/// Reads the SAM header text from the payload of the header container.
pub(crate) fn read_header_text(payload: &[u8]) -> io::Result<Vec<u8>> {
    let mut src = payload;
    let block = Block::parse(&mut src)?;
    if block.content_type != ContentType::FileHeader {
        return Err(invalid_data(format!(
            "expected a SAM header block, found content type {:?}",
            block.content_type
        )));
    }
    let data = block.decode()?;
    let mut text = data.as_slice();
    let len = crate::num::read_i32_le(&mut text)?;
    let len = usize::try_from(len).map_err(|_| invalid_data("negative SAM header length"))?;
    if len > text.len() {
        return Err(eof("the SAM header text"));
    }
    Ok(text[..len].to_vec())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_unsupported_cram_minor_versions() {
        let mut def = [0u8; 26];
        def[..4].copy_from_slice(b"CRAM");
        def[4] = 3;
        def[5] = 2;
        let err = FileDefinition::read(&mut def.as_slice()).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::Unsupported);

        def[5] = 0;
        assert_eq!(FileDefinition::read(&mut def.as_slice()).unwrap().minor, 0);
        def[5] = 1;
        assert_eq!(FileDefinition::read(&mut def.as_slice()).unwrap().minor, 1);
    }
}
