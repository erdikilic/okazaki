//! Single-threaded BGZF reader with persistent decoder and zero per-block allocations.

use std::fmt;
use std::io::{self, BufRead, Read, Seek, SeekFrom};

use crate::codec::Decoder;
use crate::format::{
    BGZF_HEADER_SIZE, BGZF_MAX_BLOCK_SIZE, BGZF_MAX_ISIZE, BGZF_TRAILER_SIZE,
    is_valid_header_prefix, parse_header_bsize, parse_trailer,
};
use crate::virtual_position::VirtualPosition;

/// Reads one complete BGZF frame into the start of `dst`, returning
/// `Ok(Some((block_size, cdata_offset)))` or `Ok(None)` on clean EOF.
///
/// `dst` must hold at least `BGZF_MAX_BLOCK_SIZE` bytes.
pub(crate) fn read_frame_into_slice<R: Read>(
    reader: &mut R,
    dst: &mut [u8],
) -> io::Result<Option<(usize, usize)>> {
    let header_slice = &mut dst[..BGZF_HEADER_SIZE];
    let mut n = 0;
    while n < BGZF_HEADER_SIZE {
        match reader.read(&mut header_slice[n..]) {
            Ok(0) => {
                if n == 0 {
                    return Ok(None);
                }
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated BGZF block header",
                ));
            },
            Ok(k) => n += k,
            Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {},
            Err(e) => return Err(e),
        }
    }

    // Fast-path canonical 18-byte header, or read extended XLEN if needed.
    let info = if let Some(res) = crate::format::parse_canonical_header_bsize(dst) {
        crate::format::HeaderInfo {
            block_size: res?,
            cdata_offset: BGZF_HEADER_SIZE,
        }
    } else {
        // Check if XLEN extends past 18 bytes and read the remaining extra bytes first.
        if !is_valid_header_prefix(dst) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BGZF header",
            ));
        }
        let xlen = usize::from(u16::from_le_bytes([dst[10], dst[11]]));
        let extra_end = 12 + xlen;
        if extra_end > BGZF_MAX_BLOCK_SIZE {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BGZF XLEN exceeds max block size",
            ));
        }
        if extra_end > BGZF_HEADER_SIZE {
            reader.read_exact(&mut dst[BGZF_HEADER_SIZE..extra_end])?;
        }
        let info = parse_header_bsize(&dst[..extra_end.max(BGZF_HEADER_SIZE)])?;
        if info.block_size > BGZF_MAX_BLOCK_SIZE {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BGZF block exceeds 64 KiB",
            ));
        }
        let already = extra_end.max(BGZF_HEADER_SIZE);
        if info.block_size > already {
            reader.read_exact(&mut dst[already..info.block_size])?;
        }
        return Ok(Some((info.block_size, info.cdata_offset)));
    };

    reader.read_exact(&mut dst[BGZF_HEADER_SIZE..info.block_size])?;
    Ok(Some((info.block_size, info.cdata_offset)))
}

/// A single-threaded BGZF reader with reusable buffers and persistent decoder state.
///
/// A stream must end with an empty block, normally the BGZF end-of-file marker
/// ([`EOF_BLOCK`](crate::EOF_BLOCK)): when the input ends right after a block that holds data,
/// reading fails with [`io::ErrorKind::UnexpectedEof`], because the stream was most likely cut
/// short at a block boundary. Empty input is accepted, as is the end of input directly after a
/// seek. [`set_require_eof_block`](Self::set_require_eof_block) turns the check off for streams
/// written without the marker.
///
/// After a read error (an invalid or truncated block, a checksum mismatch, a missing end-of-file
/// marker, or an error from the underlying reader), every later read returns the same error until
/// [`seek_to_virtual_position`](Self::seek_to_virtual_position) is called.
pub struct Reader<R> {
    inner: R,
    decoder: Decoder,
    verify_crc: bool,
    /// Pre-allocated compressed frame buffer (64 KiB).
    raw_buf: Vec<u8>,
    /// Pre-allocated uncompressed block buffer (64 KiB).
    data_buf: Vec<u8>,
    /// Valid bytes in `data_buf`.
    data_len: usize,
    /// Current read cursor inside `data_buf[..data_len]`.
    data_pos: usize,
    /// Compressed offset of the current block.
    block_cpos: u64,
    /// Compressed offset of the next block to read.
    next_cpos: u64,
    /// First read error, returned again by every later read until the next seek.
    failed: Option<(io::ErrorKind, String)>,
    /// Whether the input must end with an empty block.
    require_eof_block: bool,
    /// Whether a block holding data was read since the last empty block or seek.
    eof_block_pending: bool,
    /// Whether the last block read was empty.
    last_block_empty: bool,
}

impl<R> fmt::Debug for Reader<R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Reader")
            .field("block_cpos", &self.block_cpos)
            .field("next_cpos", &self.next_cpos)
            .field("data_pos", &self.data_pos)
            .field("data_len", &self.data_len)
            .field("verify_crc", &self.verify_crc)
            .finish_non_exhaustive()
    }
}

impl<R> Reader<R> {
    /// Creates a single-threaded BGZF reader over `inner`. CRC-32 verification is enabled.
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            decoder: Decoder::new(),
            verify_crc: true,
            raw_buf: vec![0u8; BGZF_MAX_BLOCK_SIZE],
            data_buf: vec![0u8; BGZF_MAX_ISIZE],
            data_len: 0,
            data_pos: 0,
            block_cpos: 0,
            next_cpos: 0,
            failed: None,
            require_eof_block: true,
            eof_block_pending: false,
            last_block_empty: false,
        }
    }

    /// Enables or disables CRC-32 checksum verification per block (enabled by default).
    pub fn set_verify_crc(&mut self, verify: bool) {
        self.verify_crc = verify;
    }

    /// Sets whether the input must end with an empty block such as the BGZF end-of-file marker
    /// (enabled by default). Disable it to read streams written without the marker; a stream
    /// cut short at a block boundary then reads as a shorter, valid stream.
    pub fn set_require_eof_block(&mut self, require: bool) {
        self.require_eof_block = require;
    }

    /// Returns `true` if the last block read was empty, such as the BGZF end-of-file marker.
    ///
    /// Once reading has reached the end of the input, this tells whether the stream ended with
    /// the marker, which is useful with [`set_require_eof_block(false)`] to warn about a possibly
    /// truncated input instead of failing. Returns `false` before the first block and after a
    /// seek.
    ///
    /// [`set_require_eof_block(false)`]: Self::set_require_eof_block
    pub fn eof_block_seen(&self) -> bool {
        self.last_block_empty
    }

    /// Returns a shared reference to the underlying reader.
    pub fn get_ref(&self) -> &R {
        &self.inner
    }

    /// Returns a mutable reference to the underlying reader.
    pub fn get_mut(&mut self) -> &mut R {
        &mut self.inner
    }

    /// Consumes the reader and returns the underlying stream.
    pub fn into_inner(self) -> R {
        self.inner
    }

    /// Returns the current BGZF virtual position.
    #[inline]
    pub fn virtual_position(&self) -> VirtualPosition {
        if self.data_pos < self.data_len {
            VirtualPosition::new(self.block_cpos, self.data_pos as u16)
                .unwrap_or(VirtualPosition::MAX)
        } else {
            VirtualPosition::new(self.next_cpos, 0).unwrap_or(VirtualPosition::MAX)
        }
    }

    /// Returns `(data_pos, data_len)` when a valid inflated block is currently buffered.
    #[inline]
    pub(crate) fn buffered_window(&self) -> Option<(usize, usize)> {
        if self.data_len > 0 && self.failed.is_none() {
            Some((self.data_pos, self.data_len))
        } else {
            None
        }
    }

    /// Moves the read cursor inside the currently buffered block.
    #[inline]
    pub(crate) fn set_data_pos(&mut self, pos: usize) {
        debug_assert!(pos <= self.data_len);
        self.data_pos = pos;
    }

    /// Number of unread bytes currently buffered in `data_buf`.
    #[inline]
    pub(crate) fn available(&self) -> usize {
        self.data_len - self.data_pos
    }

    /// Returns `true` if the reader is in a failed state after a read or seek error.
    #[inline]
    pub(crate) fn is_failed(&self) -> bool {
        self.failed.is_some()
    }
}

impl<R: Read> Reader<R> {
    /// Reads the next BGZF frame and inflates it into `dst`, or into `data_buf` when `dst` is
    /// `None`. Returns the inflated length, or `None` at end of input.
    ///
    /// After an error the reader is failed: this and every later call return the same error
    /// until a seek, and the virtual position stays at the start of the failing block.
    fn next_block_into(&mut self, dst: Option<&mut [u8]>) -> io::Result<Option<usize>> {
        if let Some((kind, msg)) = &self.failed {
            return Err(io::Error::new(*kind, msg.clone()));
        }
        // Buffered data belongs to the previous block and is discarded.
        self.data_len = 0;
        self.data_pos = 0;
        let res = (|| -> io::Result<Option<(usize, usize)>> {
            let Some((block_size, cdata_offset)) =
                read_frame_into_slice(&mut self.inner, &mut self.raw_buf)?
            else {
                if self.require_eof_block && self.eof_block_pending {
                    return Err(crate::format::missing_eof_block());
                }
                return Ok(None);
            };
            let frame = &self.raw_buf[..block_size];
            let (crc32, isize) = parse_trailer(frame)?;
            let cdata = &frame[cdata_offset..block_size - BGZF_TRAILER_SIZE];
            let out = match dst {
                Some(buf) => &mut buf[..isize],
                None => &mut self.data_buf[..isize],
            };
            self.decoder
                .inflate_block(cdata, out, crc32, self.verify_crc)?;
            Ok(Some((block_size, isize)))
        })();
        match res {
            Ok(Some((block_size, isize))) => {
                self.block_cpos = self.next_cpos;
                self.next_cpos += block_size as u64;
                self.eof_block_pending = isize > 0;
                self.last_block_empty = isize == 0;
                Ok(Some(isize))
            },
            Ok(None) => Ok(None),
            Err(e) => {
                self.failed = Some((e.kind(), e.to_string()));
                Err(e)
            },
        }
    }

    /// Reads and inflates exactly one BGZF block (possibly empty) into `data_buf`.
    /// Returns `Ok(false)` at end of input.
    fn read_block(&mut self) -> io::Result<bool> {
        match self.next_block_into(None)? {
            Some(isize) => {
                self.data_len = isize;
                Ok(true)
            },
            None => Ok(false),
        }
    }

    fn read_next_nonempty_block(&mut self) -> io::Result<bool> {
        loop {
            if !self.read_block()? {
                return Ok(false);
            }
            if self.data_len > 0 {
                return Ok(true);
            }
        }
    }
}

impl<R: Read> BufRead for Reader<R> {
    #[inline]
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.data_pos >= self.data_len {
            self.read_next_nonempty_block()?;
        }
        Ok(&self.data_buf[self.data_pos..self.data_len])
    }

    #[inline]
    fn consume(&mut self, amt: usize) {
        self.data_pos = (self.data_pos + amt).min(self.data_len);
    }
}

impl<R: Read> Read for Reader<R> {
    #[inline]
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        // Fast path: when internal block buffer is empty and caller's buffer can
        // hold a full BGZF block (64 KiB), inflate directly into `buf` to avoid
        // a redundant 64 KiB memcpy.
        if self.data_pos >= self.data_len && buf.len() >= BGZF_MAX_ISIZE {
            loop {
                match self.next_block_into(Some(buf))? {
                    None => return Ok(0),
                    Some(0) => {},
                    Some(isize) => return Ok(isize),
                }
            }
        }
        let src = self.fill_buf()?;
        let n = src.len().min(buf.len());
        buf[..n].copy_from_slice(&src[..n]);
        self.consume(n);
        Ok(n)
    }

    #[inline]
    fn read_exact(&mut self, mut buf: &mut [u8]) -> io::Result<()> {
        let avail = self.data_len - self.data_pos;
        if buf.len() <= avail {
            buf.copy_from_slice(&self.data_buf[self.data_pos..self.data_pos + buf.len()]);
            self.data_pos += buf.len();
            return Ok(());
        }
        while !buf.is_empty() {
            if self.data_pos >= self.data_len && buf.len() >= BGZF_MAX_ISIZE {
                match self.next_block_into(Some(buf))? {
                    None => {
                        return Err(io::Error::new(
                            io::ErrorKind::UnexpectedEof,
                            "unexpected EOF while reading BGZF stream",
                        ));
                    },
                    Some(0) => continue,
                    Some(isize) => {
                        buf = &mut buf[isize..];
                        continue;
                    },
                }
            }
            let src = self.fill_buf()?;
            if src.is_empty() {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "unexpected EOF while reading BGZF stream",
                ));
            }
            let n = src.len().min(buf.len());
            buf[..n].copy_from_slice(&src[..n]);
            self.consume(n);
            buf = &mut buf[n..];
        }
        Ok(())
    }
}

impl<R: Read + Seek> Reader<R> {
    /// Seeks to the given BGZF virtual position and returns it.
    ///
    /// `pos.compressed()` must be the offset of a block start in the underlying stream.
    ///
    /// # Errors
    ///
    /// Returns an error if seeking or reading the underlying stream fails, if the block at
    /// `pos.compressed()` is invalid, or with [`io::ErrorKind::InvalidInput`] if
    /// `pos.uncompressed()` is past the end of that block's inflated data.
    pub fn seek_to_virtual_position(
        &mut self,
        pos: VirtualPosition,
    ) -> io::Result<VirtualPosition> {
        let cpos = pos.compressed();
        let upos = usize::from(pos.uncompressed());
        self.inner.seek(SeekFrom::Start(cpos))?;
        self.block_cpos = cpos;
        self.next_cpos = cpos;
        self.data_len = 0;
        self.data_pos = 0;
        self.failed = None;
        self.eof_block_pending = false;
        self.last_block_empty = false;

        if upos > 0 {
            // The uncompressed offset addresses the block at `cpos` itself; it must not skip
            // over empty blocks into a later one.
            if !self.read_block()? || upos > self.data_len {
                let err = io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "virtual position uncompressed offset out of bounds",
                );
                self.data_len = 0;
                self.data_pos = 0;
                self.next_cpos = cpos;
                self.eof_block_pending = false;
                self.last_block_empty = false;
                self.failed = Some((err.kind(), err.to_string()));
                return Err(err);
            }
            self.data_pos = upos;
        }
        Ok(pos)
    }

    /// Reads the frame header and trailer of the BGZF block at compressed offset `cpos` without
    /// inflating it, returning `Ok(Some((block_size, isize)))` or `Ok(None)` at EOF.
    ///
    /// Restores the underlying stream to compressed offset 0 before returning on success.
    pub(crate) fn inspect_block_at(&mut self, cpos: u64) -> io::Result<Option<(usize, usize)>> {
        self.inner.seek(SeekFrom::Start(cpos))?;
        let Some((block_size, _)) = read_frame_into_slice(&mut self.inner, &mut self.raw_buf)?
        else {
            self.inner.seek(SeekFrom::Start(0))?;
            return Ok(None);
        };
        let (_, isize) = parse_trailer(&self.raw_buf[..block_size])?;
        self.inner.seek(SeekFrom::Start(0))?;
        Ok(Some((block_size, isize)))
    }
}
