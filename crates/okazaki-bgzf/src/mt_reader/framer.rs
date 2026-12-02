//! Direct-read framing: splits the compressed input into batches of whole BGZF blocks.

use std::io::{self, Read};

use super::batch::{BatchSlot, RawFrame};
use crate::format::{BGZF_HEADER_SIZE, BGZF_MAX_BLOCK_SIZE, BGZF_TRAILER_SIZE, parse_header_bsize};

/// Result of framing the block that starts at the beginning of a buffer.
pub(super) enum Frame {
    /// A complete block of `len` bytes whose DEFLATE data starts at `cdata_offset`.
    Complete { len: usize, cdata_offset: usize },
    /// The buffer ends before the block does; framing needs at least this many bytes from the
    /// block start to make progress.
    NeedMore(usize),
}

/// Frames the BGZF block starting at `buf[0]`.
///
/// Both reading engines frame through this function, so a given byte sequence yields the same
/// block sizes and the same errors whichever engine reads it. `NeedMore` is final only when `buf`
/// extends to the end of the input; a block is at most 64 KiB, so a buffer holding 64 KiB from
/// the block start always decides it.
///
/// # Errors
///
/// Returns `InvalidData` for an invalid header, `BSIZE` or extra field.
#[inline]
pub(super) fn frame_block(buf: &[u8]) -> io::Result<Frame> {
    let avail = buf.len();
    if avail < BGZF_HEADER_SIZE {
        return Ok(Frame::NeedMore(BGZF_HEADER_SIZE));
    }
    let hdr = buf;
    if hdr[0] == 0x1f
        && hdr[1] == 0x8b
        && hdr[2] == 0x08
        && hdr[3] == 0x04
        && hdr[10] == 0x06
        && hdr[11] == 0x00
        && hdr[12] == b'B'
        && hdr[13] == b'C'
        && hdr[14] == 0x02
        && hdr[15] == 0x00
    {
        let block_size = usize::from(u16::from_le_bytes([hdr[16], hdr[17]])) + 1;
        if block_size < BGZF_HEADER_SIZE + BGZF_TRAILER_SIZE {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BGZF BSIZE",
            ));
        }
        if avail < block_size {
            return Ok(Frame::NeedMore(block_size));
        }
        return Ok(Frame::Complete {
            len: block_size,
            cdata_offset: BGZF_HEADER_SIZE,
        });
    }
    // Extended XLEN header or invalid header.
    if hdr[0] != 0x1f || hdr[1] != 0x8b || hdr[2] != 0x08 || (hdr[3] & 0x04) == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BGZF header",
        ));
    }
    let xlen = usize::from(u16::from_le_bytes([hdr[10], hdr[11]]));
    let extra_end = 12 + xlen;
    if extra_end > BGZF_MAX_BLOCK_SIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "BGZF XLEN exceeds max block size",
        ));
    }
    if avail < extra_end {
        return Ok(Frame::NeedMore(extra_end));
    }
    let info = parse_header_bsize(&hdr[..extra_end])?;
    if avail < info.block_size {
        return Ok(Frame::NeedMore(info.block_size));
    }
    Ok(Frame::Complete {
        len: info.block_size,
        cdata_offset: info.cdata_offset,
    })
}

/// The error for input that ends inside a block.
pub(super) fn truncated_block() -> io::Error {
    io::Error::new(
        io::ErrorKind::UnexpectedEof,
        "truncated BGZF block at end of stream",
    )
}

/// Direct-read BGZF batch framer: reads large chunks directly from `R` into `slot.raw_buf`
/// (without the extra copy of an intermediate `BufReader`) and parses BGZF frame headers in
/// memory.
pub(super) struct DirectFramer<R> {
    reader: R,
    leftover: Vec<u8>,
    cpos: u64,
    eof: bool,
    blocks_per_batch: usize,
    /// Whether the input must end with an empty block.
    require_eof_block: bool,
    /// Whether the last frame framed holds data (`ISIZE > 0`).
    eof_block_pending: bool,
}

impl<R: Read> DirectFramer<R> {
    pub(super) fn new(reader: R, blocks_per_batch: usize, require_eof_block: bool) -> Self {
        Self {
            reader,
            leftover: Vec::with_capacity(BGZF_MAX_BLOCK_SIZE),
            cpos: 0,
            eof: false,
            blocks_per_batch,
            require_eof_block,
            eof_block_pending: false,
        }
    }

    /// Returns `Ok(false)` for a clean end of input, or an error when the last frame holds data
    /// and an end-of-file marker block is required.
    fn end_of_input(&self) -> io::Result<bool> {
        if self.require_eof_block && self.eof_block_pending {
            return Err(crate::format::missing_eof_block());
        }
        Ok(false)
    }

    /// Records a complete frame at `raw[start..start + len]`.
    fn note_frame(&mut self, raw: &[u8], start: usize, len: usize) {
        let isize = &raw[start + len - 4..start + len];
        self.eof_block_pending = isize != [0, 0, 0, 0];
    }

    /// Reads up to `blocks_per_batch` complete BGZF frames directly into `slot`.
    /// Returns `Ok(true)` if `slot` has >= 1 frame, `Ok(false)` on clean EOF.
    pub(super) fn fill_slot(&mut self, slot: &mut BatchSlot) -> io::Result<bool> {
        slot.frames.clear();
        if self.eof && self.leftover.is_empty() {
            return self.end_of_input();
        }

        // Start `slot.raw_buf` with any trailing bytes carried over from the previous batch.
        let mut filled = self.leftover.len();
        if filled > 0 {
            slot.raw_buf[..filled].copy_from_slice(&self.leftover);
            self.leftover.clear();
        }

        // Compressed bytes to read per batch: about `blocks_per_batch` blocks of 32 KiB, in as
        // few `read` calls as the reader allows.
        let read_limit = (self.blocks_per_batch * 32 * 1024)
            .max(BGZF_MAX_BLOCK_SIZE)
            .min(slot.raw_buf.len());

        let mut pos = 0usize;

        loop {
            // Scan all complete BGZF frames already sitting in `slot.raw_buf[pos..filled]`.
            while slot.frames.len() < self.blocks_per_batch {
                let Frame::Complete { len, cdata_offset } =
                    frame_block(&slot.raw_buf[pos..filled])?
                else {
                    break;
                };
                self.note_frame(&slot.raw_buf, pos, len);
                slot.frames.push(RawFrame {
                    compressed_offset: self.cpos,
                    start: pos as u32,
                    len: len as u32,
                    cdata_offset: cdata_offset as u16,
                });
                pos += len;
                self.cpos += len as u64;
            }

            if slot.frames.len() >= self.blocks_per_batch {
                // Save trailing unparsed bytes for the next batch.
                if pos < filled {
                    self.leftover.extend_from_slice(&slot.raw_buf[pos..filled]);
                }
                return Ok(true);
            }

            if self.eof {
                if pos < filled {
                    return Err(truncated_block());
                }
                if slot.frames.is_empty() {
                    return self.end_of_input();
                }
                return Ok(true);
            }

            // More compressed bytes are needed. Without a complete frame yet, read up to one
            // more full 64 KiB block; with at least one frame, read up to `read_limit`, and
            // dispatch the batch once `read_limit` is reached.
            let target_end = if slot.frames.is_empty() {
                (filled + BGZF_MAX_BLOCK_SIZE).min(slot.raw_buf.len())
            } else if filled < read_limit {
                read_limit
            } else {
                // At least one complete frame and `read_limit` reached: keep the partial
                // trailing bytes for the next batch and dispatch this one.
                if pos < filled {
                    self.leftover.extend_from_slice(&slot.raw_buf[pos..filled]);
                }
                return Ok(true);
            };

            if filled == target_end {
                // The buffer is full and the current frame is incomplete. With frames before it
                // (`pos > 0`), keep its bytes for the next batch and dispatch the frames;
                // otherwise the frame does not fit the buffer.
                if pos > 0 {
                    self.leftover.extend_from_slice(&slot.raw_buf[pos..filled]);
                    return Ok(true);
                }
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "BGZF block exceeds buffer capacity",
                ));
            }

            match self.reader.read(&mut slot.raw_buf[filled..target_end]) {
                Ok(0) => self.eof = true,
                Ok(n) => filled += n,
                Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {},
                Err(e) => return Err(e),
            }
        }
    }

    pub(super) fn into_inner(self) -> R {
        self.reader
    }
}
