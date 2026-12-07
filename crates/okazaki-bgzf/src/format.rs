//! BGZF block framing constants and header/trailer parsing (SAMv1 section 4.1).

use std::io;

/// Standard BGZF gzip header length (10-byte gzip header + 2-byte XLEN + 6-byte BC subfield).
pub const BGZF_HEADER_SIZE: usize = 18;

/// Gzip trailer length (4-byte CRC-32 + 4-byte ISIZE).
pub const BGZF_TRAILER_SIZE: usize = 8;

/// Minimum possible BGZF block size in bytes.
pub(crate) const BGZF_MIN_BLOCK_SIZE: usize = BGZF_HEADER_SIZE + BGZF_TRAILER_SIZE;

/// Maximum compressed BGZF block size in bytes (`u16::MAX + 1`).
pub const BGZF_MAX_BLOCK_SIZE: usize = 65_536;

/// Maximum uncompressed BGZF block payload in bytes.
pub const BGZF_MAX_ISIZE: usize = 65_536;

/// Default maximum uncompressed payload per written BGZF block (htslib convention).
/// Guaranteed to fit inside a 64 KiB compressed BGZF block even for incompressible input.
pub const MAX_BLOCK_PAYLOAD: usize = 0xff00;

/// Canonical 28-byte BGZF end-of-file empty block.
pub const EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, b'B', b'C', 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// Returns `true` if `header` begins with a valid BGZF block header.
///
/// Handles both the canonical 18-byte header (`XLEN == 6` with immediate `BC` subfield)
/// and general BGZF headers containing additional gzip extra subfields before `BC`.
#[inline]
pub fn is_bgzf(header: &[u8]) -> bool {
    parse_header_bsize(header).is_ok()
}

/// Parsed fields of a BGZF block header.
#[derive(Debug, Clone, Copy)]
pub(crate) struct HeaderInfo {
    /// Total compressed block size in bytes (`BSIZE + 1`).
    pub(crate) block_size: usize,
    /// Offset where raw DEFLATE payload begins (`12 + XLEN`).
    pub(crate) cdata_offset: usize,
}

/// Parses a canonical 18-byte BGZF header (`XLEN == 6`, immediate `BC` subfield) using two
/// little-endian word loads. Returns `None` when `src` is shorter than 18 bytes or does not match
/// the canonical layout (leaving extended-header and invalid-header handling to the caller).
#[inline(always)]
pub(crate) fn parse_canonical_header_bsize(src: &[u8]) -> Option<io::Result<usize>> {
    if src.len() < BGZF_HEADER_SIZE {
        return None;
    }
    let w0 = u32::from_le_bytes([src[0], src[1], src[2], src[3]]);
    let w1 = u64::from_le_bytes([
        src[10], src[11], src[12], src[13], src[14], src[15], src[16], src[17],
    ]);
    if w0 == 0x0408_8b1f && (w1 & 0x0000_ffff_ffff_ffff) == 0x0002_4342_0006 {
        let block_size = (w1 >> 48) as usize + 1;
        if block_size < BGZF_MIN_BLOCK_SIZE {
            return Some(Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BGZF BSIZE",
            )));
        }
        return Some(Ok(block_size));
    }
    None
}

/// Parses a BGZF header from `src`, returning the total block size and DEFLATE start offset.
///
/// Fast-paths the canonical 18-byte BGZF header (`XLEN == 6`, immediate `BC` subfield).
#[inline]
pub(crate) fn parse_header_bsize(src: &[u8]) -> io::Result<HeaderInfo> {
    if src.len() < BGZF_HEADER_SIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "truncated BGZF header",
        ));
    }

    if let Some(res) = parse_canonical_header_bsize(src) {
        return Ok(HeaderInfo {
            block_size: res?,
            cdata_offset: BGZF_HEADER_SIZE,
        });
    }

    parse_header_slow(src)
}

/// Returns `true` if `hdr` starts with valid BGZF magic (`0x1f, 0x8b`), DEFLATE method (`0x08`),
/// `FEXTRA` (`0x04`) set, and no unsupported or reserved flag bits (`FHCRC`, `FNAME`, `FCOMMENT`,
/// `0xe0`).
#[inline]
pub(crate) fn is_valid_header_prefix(hdr: &[u8]) -> bool {
    hdr.len() >= 4
        && hdr[0] == 0x1f
        && hdr[1] == 0x8b
        && hdr[2] == 0x08
        && (hdr[3] & 0x04) != 0
        && (hdr[3] & !0x05) == 0
}

#[cold]
fn parse_header_slow(src: &[u8]) -> io::Result<HeaderInfo> {
    if !is_valid_header_prefix(src) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BGZF header magic or flags",
        ));
    }
    let xlen = usize::from(u16::from_le_bytes([src[10], src[11]]));
    let extra_end = 12 + xlen;
    if src.len() < extra_end {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "BGZF extra field exceeds available header bytes",
        ));
    }

    let mut pos = 12;
    let mut bsize: Option<u16> = None;
    while pos + 4 <= extra_end {
        let si1 = src[pos];
        let si2 = src[pos + 1];
        let slen = usize::from(u16::from_le_bytes([src[pos + 2], src[pos + 3]]));
        pos += 4;
        if pos + slen > extra_end {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "truncated BGZF extra subfield",
            ));
        }
        if si1 == b'B' && si2 == b'C' && slen == 2 {
            bsize = Some(u16::from_le_bytes([src[pos], src[pos + 1]]));
        }
        pos += slen;
    }
    if pos != extra_end {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "truncated BGZF extra subfield",
        ));
    }

    let bsize = bsize.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidData, "missing BGZF BC extra subfield")
    })?;
    let block_size = usize::from(bsize) + 1;
    let cdata_offset = extra_end;
    if block_size < cdata_offset + BGZF_TRAILER_SIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BGZF BSIZE",
        ));
    }
    Ok(HeaderInfo {
        block_size,
        cdata_offset,
    })
}

/// Checks that `blocks` is a sequence of complete BGZF blocks: each starts with a BGZF header
/// whose `BSIZE` leads exactly to the next block or to the end of `blocks`. Block contents are not
/// inflated.
pub(crate) fn check_block_framing(blocks: &[u8]) -> io::Result<()> {
    let mut pos = 0;
    while pos < blocks.len() {
        let block_size = parse_header_bsize(&blocks[pos..])
            .ok()
            .map(|info| info.block_size)
            .filter(|&size| size <= blocks.len() - pos)
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("not a complete BGZF block at byte {pos} of the pre-compressed data"),
                )
            })?;
        pos += block_size;
    }
    Ok(())
}

/// The error for a stream that ends after a block holding data, without a final empty block.
pub(crate) fn missing_eof_block() -> io::Error {
    io::Error::new(
        io::ErrorKind::UnexpectedEof,
        "BGZF stream ends without the end-of-file marker block; the input is probably truncated",
    )
}

/// Parses the 8-byte BGZF trailer `(crc32, isize)` from the end of a full block slice.
#[inline]
pub(crate) fn parse_trailer(block: &[u8]) -> io::Result<(u32, usize)> {
    let n = block.len();
    if n < BGZF_TRAILER_SIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "truncated BGZF trailer",
        ));
    }
    let t = &block[n - BGZF_TRAILER_SIZE..];
    let crc32 = u32::from_le_bytes([t[0], t[1], t[2], t[3]]);
    let isize = u32::from_le_bytes([t[4], t[5], t[6], t[7]]) as usize;
    if isize > BGZF_MAX_ISIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "BGZF ISIZE exceeds 65536",
        ));
    }
    Ok((crc32, isize))
}

/// Writes the 18-byte canonical BGZF header for a block of `block_size` total bytes.
#[inline]
pub(crate) fn write_header(dst: &mut [u8], block_size: usize) -> io::Result<()> {
    let bsize = u16::try_from(block_size.saturating_sub(1))
        .map_err(|_| io::Error::other("BGZF block exceeds 64 KiB"))?
        .to_le_bytes();
    dst[..BGZF_HEADER_SIZE].copy_from_slice(&[
        0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, b'B', b'C', 0x02,
        0x00, bsize[0], bsize[1],
    ]);
    Ok(())
}
