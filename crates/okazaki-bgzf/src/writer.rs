//! Single-threaded BGZF writer and stateless/thread-local block encoders.

use std::cell::RefCell;
use std::fmt;
use std::io::{self, Write};

use crate::VirtualPosition;
use crate::codec::{CompressionLevel, Encoder};
use crate::format::{
    BGZF_HEADER_SIZE, BGZF_TRAILER_SIZE, EOF_BLOCK, MAX_BLOCK_PAYLOAD, check_block_framing,
    write_header,
};

thread_local! {
    static THREAD_ENCODER: RefCell<Option<Encoder>> = const { RefCell::new(None) };
}

fn with_thread_encoder<T>(level: CompressionLevel, f: impl FnOnce(&mut Encoder) -> T) -> T {
    THREAD_ENCODER.with(|slot| {
        let mut slot = slot.borrow_mut();
        if !matches!(slot.as_ref(), Some(e) if e.level() == level) {
            *slot = Some(Encoder::new(level));
        }
        f(slot.as_mut().expect("encoder initialized"))
    })
}

/// Encodes a single BGZF block (`payload.len() <= MAX_BLOCK_PAYLOAD`) using `encoder`,
/// appending the framed block to `out`.
///
/// If the DEFLATE output is longer than the stored form (`payload.len() + 5` bytes), emits a
/// canonical RFC 1951 stored DEFLATE block instead. Every block therefore fits the 64 KiB BGZF
/// block limit and no payload is encoded larger than its stored form, independent of the codec
/// backend.
pub(crate) fn encode_block_with(
    encoder: &mut Encoder,
    payload: &[u8],
    out: &mut Vec<u8>,
) -> io::Result<()> {
    debug_assert!(payload.len() <= MAX_BLOCK_PAYLOAD);
    let start = out.len();
    let cdata_start = start + BGZF_HEADER_SIZE;
    let bound = encoder.compress_bound(payload.len());
    out.resize(cdata_start + bound, 0);
    let (mut compressed_len, crc32) = encoder.deflate_block(payload, &mut out[cdata_start..])?;

    let stored_len = payload.len() + 5;
    if compressed_len > stored_len && payload.len() <= u16::MAX as usize {
        // Emit a single final RFC 1951 stored DEFLATE block: BFINAL=1, BTYPE=00 (0x01), LEN, NLEN,
        // payload.
        let len = payload.len() as u16;
        let nlen = !len;
        let dst = &mut out[cdata_start..cdata_start + stored_len];
        dst[0] = 0x01;
        dst[1..3].copy_from_slice(&len.to_le_bytes());
        dst[3..5].copy_from_slice(&nlen.to_le_bytes());
        dst[5..].copy_from_slice(payload);
        compressed_len = stored_len;
    }

    out.truncate(cdata_start + compressed_len);

    let block_size = BGZF_HEADER_SIZE + compressed_len + BGZF_TRAILER_SIZE;
    write_header(&mut out[start..cdata_start], block_size)?;
    out.extend_from_slice(&crc32.to_le_bytes());
    out.extend_from_slice(&(payload.len() as u32).to_le_bytes());
    Ok(())
}

/// Encodes one payload slice (`<= MAX_BLOCK_PAYLOAD`) into a single framed BGZF block
/// using the calling thread's reusable encoder, appending to `out`.
///
/// # Errors
///
/// Returns [`io::ErrorKind::InvalidInput`] if `payload` is longer than [`MAX_BLOCK_PAYLOAD`], or
/// an error if the codec backend fails to compress.
pub fn encode_block(level: CompressionLevel, payload: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
    if payload.len() > MAX_BLOCK_PAYLOAD {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("payload length {} exceeds MAX_BLOCK_PAYLOAD", payload.len()),
        ));
    }
    with_thread_encoder(level, |enc| encode_block_with(enc, payload, out))
}

/// Encodes an arbitrary byte slice into one or more complete BGZF blocks at `level`,
/// appending to `out` (without an EOF marker). Empty input appends nothing.
///
/// `data` is split into blocks of [`MAX_BLOCK_PAYLOAD`] bytes; only the
/// last block can be shorter. The calling thread's reusable encoder is used.
///
/// Together with [`Writer::write_compressed_blocks`] and
/// [`MultithreadedWriter::write_compressed_blocks`](crate::MultithreadedWriter::write_compressed_blocks),
/// this lets worker threads compress their own output while one writer keeps the blocks in order
/// and ends the stream with the EOF marker.
///
/// # Errors
///
/// Returns an error if the codec backend fails to compress; `out` may then contain partial
/// output.
pub fn encode_blocks(level: CompressionLevel, data: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
    if data.is_empty() {
        return Ok(());
    }
    with_thread_encoder(level, |enc| {
        for chunk in data.chunks(MAX_BLOCK_PAYLOAD) {
            encode_block_with(enc, chunk, out)?;
        }
        Ok(())
    })
}

/// A single-threaded streaming BGZF writer with reusable encoder and buffers.
///
/// Call [`finish`](Self::finish) to write the BGZF EOF marker and observe I/O errors. A
/// writer dropped without `finish` still flushes staged data and writes the EOF marker,
/// ignoring any error (like `std::io::BufWriter`), unless a write, flush or `finish` has
/// failed or the thread is panicking: then nothing more is written, so that the incomplete
/// output lacks the EOF marker and reads as truncated.
pub struct Writer<W: Write> {
    /// `None` once the writer has been finished or taken apart.
    inner: Option<W>,
    /// Set when writing to `inner` or encoding failed; the output is then incomplete.
    failed: bool,
    /// Compressed bytes written to `inner` so far.
    position: u64,
    encoder: Encoder,
    staged: Vec<u8>,
    block_buf: Vec<u8>,
}

impl<W: Write> fmt::Debug for Writer<W> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Writer")
            .field("staged", &self.staged.len())
            .field("finished", &self.inner.is_none())
            .finish_non_exhaustive()
    }
}

impl<W: Write> Writer<W> {
    /// Creates a streaming BGZF writer at default compression level (6).
    pub fn new(inner: W) -> Self {
        Self::with_level(inner, CompressionLevel::DEFAULT)
    }

    /// Creates a streaming BGZF writer at the specified compression level.
    pub fn with_level(inner: W, level: CompressionLevel) -> Self {
        Self {
            inner: Some(inner),
            failed: false,
            position: 0,
            encoder: Encoder::new(level),
            staged: Vec::with_capacity(MAX_BLOCK_PAYLOAD),
            block_buf: Vec::with_capacity(MAX_BLOCK_PAYLOAD + 64),
        }
    }

    #[inline]
    fn inner_mut(&mut self) -> &mut W {
        self.inner.as_mut().expect("BGZF writer used after finish")
    }

    #[inline]
    fn check_failed(&self) -> io::Result<()> {
        if self.failed {
            return Err(io::Error::other("BGZF writer failed"));
        }
        Ok(())
    }

    fn flush_block(&mut self) -> io::Result<()> {
        self.check_failed()?;
        if self.staged.is_empty() {
            return Ok(());
        }
        self.block_buf.clear();
        let res = encode_block_with(&mut self.encoder, &self.staged, &mut self.block_buf).and_then(
            |()| {
                let inner = self.inner.as_mut().expect("BGZF writer used after finish");
                inner.write_all(&self.block_buf)
            },
        );
        if res.is_err() {
            self.failed = true;
            self.staged.clear();
        }
        res?;
        self.position += self.block_buf.len() as u64;
        self.staged.clear();
        Ok(())
    }

    /// Returns the virtual position of the next byte written, relative to the start of this
    /// writer's output: the compressed offset of the block being filled and the number of bytes
    /// already staged in it.
    ///
    /// A block is compressed as soon as it is full, so the position of the first byte of a block
    /// is always `(block offset, 0)`, never the end of the previous block. Record positions taken
    /// before and after each record are the chunk bounds of BAI, CSI and tabix indexes.
    ///
    /// # Panics
    ///
    /// Panics if more than 2^48 compressed bytes (256 TiB) have been written, the limit of
    /// virtual positions.
    pub fn virtual_position(&self) -> VirtualPosition {
        VirtualPosition::new(self.position, self.staged.len() as u16)
            .expect("staged bytes stay below one block and positions below 2^48")
    }

    /// Returns a shared reference to the inner writer.
    ///
    /// # Panics
    ///
    /// Panics after the writer has been taken apart, which only happens while it is dropped.
    pub fn get_ref(&self) -> &W {
        self.inner.as_ref().expect("BGZF writer used after finish")
    }

    /// Returns a mutable reference to the inner writer. Writing to it directly corrupts the
    /// BGZF stream unless whole BGZF blocks are written while no bytes are staged.
    pub fn get_mut(&mut self) -> &mut W {
        self.inner_mut()
    }

    /// Writes complete BGZF blocks compressed elsewhere, for example by [`encode_blocks`] on
    /// worker threads, after the bytes written so far.
    ///
    /// Staged bytes are first compressed into a block of their own, so the output stays in write
    /// order. `blocks` must not contain the EOF marker if more data follows; [`finish`] writes
    /// it. Only the block framing is checked; the blocks are not inflated. After this call,
    /// [`virtual_position`](Self::virtual_position) points past the written blocks.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if `blocks` is not a sequence of complete BGZF
    /// blocks (nothing is written then), and any error from compressing the staged bytes or
    /// writing.
    ///
    /// [`finish`]: Self::finish
    pub fn write_compressed_blocks(&mut self, blocks: &[u8]) -> io::Result<()> {
        self.check_failed()?;
        check_block_framing(blocks)?;
        self.flush_block()?;
        let res = self.inner_mut().write_all(blocks);
        if res.is_err() {
            self.failed = true;
        }
        res?;
        self.position += blocks.len() as u64;
        Ok(())
    }

    /// Flushes any staged bytes without writing the EOF block and returns the inner writer.
    pub fn into_inner_without_eof(mut self) -> io::Result<W> {
        self.flush_block()?;
        Ok(self.inner.take().expect("BGZF writer used after finish"))
    }

    /// Flushes staged bytes, writes the 28-byte BGZF EOF marker, flushes the underlying
    /// writer, and returns it.
    pub fn finish(mut self) -> io::Result<W> {
        self.finish_in_place()?;
        Ok(self.inner.take().expect("BGZF writer used after finish"))
    }

    fn finish_in_place(&mut self) -> io::Result<()> {
        self.check_failed()?;
        self.flush_block()?;
        let inner = self.inner_mut();
        let res = inner.write_all(&EOF_BLOCK).and_then(|()| inner.flush());
        if res.is_err() {
            self.failed = true;
        }
        res
    }

    fn stage(&mut self, mut buf: &[u8]) -> io::Result<()> {
        while !buf.is_empty() {
            if self.staged.is_empty() && buf.len() >= MAX_BLOCK_PAYLOAD {
                // Fast path: encode full blocks straight from caller's slice without copying into
                // `staged`.
                self.block_buf.clear();
                encode_block_with(
                    &mut self.encoder,
                    &buf[..MAX_BLOCK_PAYLOAD],
                    &mut self.block_buf,
                )?;
                let inner = self.inner.as_mut().expect("BGZF writer used after finish");
                inner.write_all(&self.block_buf)?;
                self.position += self.block_buf.len() as u64;
                buf = &buf[MAX_BLOCK_PAYLOAD..];
            } else {
                let room = MAX_BLOCK_PAYLOAD - self.staged.len();
                let n = buf.len().min(room);
                self.staged.extend_from_slice(&buf[..n]);
                buf = &buf[n..];
                if self.staged.len() == MAX_BLOCK_PAYLOAD {
                    self.flush_block()?;
                }
            }
        }
        Ok(())
    }
}

impl<W: Write> Drop for Writer<W> {
    fn drop(&mut self) {
        if self.inner.is_some() && !self.failed && !std::thread::panicking() {
            let _ = self.finish_in_place();
        }
    }
}

impl<W: Write> Write for Writer<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.check_failed()?;
        if let Err(e) = self.stage(buf) {
            self.failed = true;
            self.staged.clear();
            return Err(e);
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.check_failed()?;
        self.flush_block()?;
        let res = self.inner_mut().flush();
        if res.is_err() {
            self.failed = true;
        }
        res
    }
}
