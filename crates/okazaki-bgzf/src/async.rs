//! Asynchronous BGZF reading and writing on Tokio (feature `async`).
//!
//! [`Reader`] wraps any [`AsyncRead`] carrying BGZF data and implements [`AsyncRead`] and
//! [`AsyncBufRead`] for the decompressed stream. Blocks are read and inflated one at a time on
//! the task that polls the reader; a block holds at most 64 KiB, so each poll does a bounded
//! amount of CPU work. Framing, CRC-32 and ISIZE checks are the same as for the blocking
//! [`crate::Reader`].
//!
//! [`Writer`] implements [`AsyncWrite`]: it compresses each full block of at most
//! [`MAX_BLOCK_PAYLOAD`] bytes on the polling task, with the same
//! encoder and output as the blocking [`crate::Writer`], and writes the BGZF end-of-file marker
//! on [`shutdown`](tokio::io::AsyncWriteExt::shutdown) or [`Writer::finish`].
//!
//! # Example
//!
//! ```
//! # #[tokio::main(flavor = "current_thread")]
//! # async fn main() -> std::io::Result<()> {
//! use std::io::Write;
//!
//! use okazaki_bgzf::r#async::Reader;
//! use tokio::io::AsyncReadExt;
//!
//! let mut writer = okazaki_bgzf::Writer::new(Vec::new());
//! writer.write_all(b"ACGT\n")?;
//! let compressed = writer.finish()?;
//!
//! let mut reader = Reader::new(compressed.as_slice());
//! let mut text = String::new();
//! reader.read_to_string(&mut text).await?;
//! assert_eq!(text, "ACGT\n");
//! # Ok(())
//! # }
//! ```

use std::pin::Pin;
use std::task::{Context, Poll, ready};
use std::{fmt, io};

use tokio::io::{
    AsyncBufRead, AsyncRead, AsyncSeek, AsyncSeekExt, AsyncWrite, AsyncWriteExt, ReadBuf,
};

use crate::codec::{CompressionLevel, Decoder};
use crate::format::{
    BGZF_HEADER_SIZE, BGZF_MAX_BLOCK_SIZE, BGZF_MAX_ISIZE, BGZF_TRAILER_SIZE, EOF_BLOCK,
    MAX_BLOCK_PAYLOAD, is_valid_header_prefix, parse_header_bsize, parse_trailer,
};
use crate::reader::EofBlockStatus;
use crate::virtual_position::VirtualPosition;

/// Part of the current BGZF frame that is being read into the frame buffer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Stage {
    /// The first [`BGZF_HEADER_SIZE`] bytes.
    Header,
    /// The rest of a gzip extra field that extends past the first 18 bytes.
    Extra { extra_end: usize },
    /// The whole frame, `block_size` bytes, with DEFLATE data from `cdata_offset`.
    Block {
        block_size: usize,
        cdata_offset: usize,
    },
}

impl Stage {
    fn target(self) -> usize {
        match self {
            Self::Header => BGZF_HEADER_SIZE,
            Self::Extra { extra_end } => extra_end,
            Self::Block { block_size, .. } => block_size,
        }
    }
}

/// An asynchronous BGZF reader.
///
/// Implements [`AsyncRead`] and [`AsyncBufRead`] over the decompressed data of `R`. CRC-32
/// verification is enabled by default. With a seekable `R`,
/// [`seek_to_virtual_position`](Reader::seek_to_virtual_position) moves to a BGZF virtual
/// position, as for indexed region queries.
///
/// As with the blocking reader, a stream that ends right after a block holding data, without the
/// end-of-file marker block, is read to its end and
/// [`eof_block_missing`](Reader::eof_block_missing) then returns `true`, as htslib reads it with a
/// warning; [`set_require_eof_block(true)`](Reader::set_require_eof_block) makes it an
/// [`io::ErrorKind::UnexpectedEof`] error instead.
///
/// After a read error, every later read returns the same error until
/// [`seek_to_virtual_position`](Reader::seek_to_virtual_position) is called.
pub struct Reader<R> {
    inner: R,
    decoder: Decoder,
    verify_crc: bool,
    /// Compressed frame buffer (64 KiB); `raw_buf[..raw_filled]` holds the current frame.
    raw_buf: Vec<u8>,
    raw_filled: usize,
    stage: Stage,
    /// Uncompressed data of the current block; `data_buf[data_pos..data_len]` is unread.
    data_buf: Vec<u8>,
    data_len: usize,
    data_pos: usize,
    /// Compressed offset of the current block.
    block_cpos: u64,
    /// Compressed offset of the next block.
    next_cpos: u64,
    /// First read error, returned again by every later read until the next seek.
    failed: Option<(io::ErrorKind, String)>,
    /// Whether the input must end with an empty block.
    require_eof_block: bool,
    /// Whether a block holding data was read since the last empty block or seek.
    eof_block_pending: bool,
    /// Whether the input ended right after a block holding data.
    eof_status: EofBlockStatus,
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
    /// Creates an asynchronous BGZF reader over `inner`. CRC-32 verification is enabled.
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            decoder: Decoder::new(),
            verify_crc: true,
            raw_buf: vec![0u8; BGZF_MAX_BLOCK_SIZE],
            raw_filled: 0,
            stage: Stage::Header,
            data_buf: vec![0u8; BGZF_MAX_ISIZE],
            data_len: 0,
            data_pos: 0,
            block_cpos: 0,
            next_cpos: 0,
            failed: None,
            require_eof_block: false,
            eof_block_pending: false,
            eof_status: EofBlockStatus::default(),
        }
    }

    /// Enables or disables CRC-32 checksum verification per block (enabled by default).
    pub fn set_verify_crc(&mut self, verify: bool) {
        self.verify_crc = verify;
    }

    /// Sets whether the input must end with an empty block such as the BGZF end-of-file marker
    /// (default `false`); see [`crate::Reader::set_require_eof_block`].
    pub fn set_require_eof_block(&mut self, require: bool) {
        self.require_eof_block = require;
    }

    /// Returns `true` if reading has reached the end of the input and the input ended right after
    /// a block holding data, without the end-of-file marker block; see
    /// [`crate::Reader::eof_block_missing`].
    pub fn eof_block_missing(&self) -> bool {
        self.eof_status.eof_block_missing()
    }

    /// Returns a handle that reports what [`eof_block_missing`](Self::eof_block_missing) does,
    /// and stays valid after this reader is moved or consumed.
    pub fn eof_block_status(&self) -> EofBlockStatus {
        self.eof_status.clone()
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

    /// Returns the BGZF virtual position of the next byte to be read.
    pub fn virtual_position(&self) -> VirtualPosition {
        if self.data_pos < self.data_len {
            VirtualPosition::new(self.block_cpos, self.data_pos as u16)
                .unwrap_or(VirtualPosition::MAX)
        } else {
            VirtualPosition::new(self.next_cpos, 0).unwrap_or(VirtualPosition::MAX)
        }
    }
}

impl<R: AsyncRead + Unpin> Reader<R> {
    /// Reads and inflates the next BGZF block (possibly empty) into `data_buf`.
    ///
    /// Resolves to `Ok(false)` at a clean end of input, i.e. when the input ends on a frame
    /// boundary. Partially read frames are kept across `Poll::Pending`.
    ///
    /// After an error the reader is failed: this and every later call resolve to the same error
    /// until a seek, and the virtual position stays at the start of the failing block.
    fn poll_read_block(&mut self, cx: &mut Context<'_>) -> Poll<io::Result<bool>> {
        if let Some((kind, msg)) = &self.failed {
            return Poll::Ready(Err(io::Error::new(*kind, msg.clone())));
        }
        let res = ready!(self.poll_read_block_inner(cx));
        if let Err(e) = &res {
            self.data_len = 0;
            self.data_pos = 0;
            self.failed = Some((e.kind(), e.to_string()));
        }
        Poll::Ready(res)
    }

    fn poll_read_block_inner(&mut self, cx: &mut Context<'_>) -> Poll<io::Result<bool>> {
        loop {
            let target = self.stage.target();
            while self.raw_filled < target {
                let mut buf = ReadBuf::new(&mut self.raw_buf[self.raw_filled..target]);
                ready!(Pin::new(&mut self.inner).poll_read(cx, &mut buf))?;
                let n = buf.filled().len();
                if n == 0 {
                    if self.stage == Stage::Header && self.raw_filled == 0 {
                        self.data_len = 0;
                        self.data_pos = 0;
                        if self.require_eof_block && self.eof_block_pending {
                            return Poll::Ready(Err(crate::format::missing_eof_block()));
                        }
                        self.eof_status.set(self.eof_block_pending);
                        return Poll::Ready(Ok(false));
                    }
                    return Poll::Ready(Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated BGZF block",
                    )));
                }
                self.raw_filled += n;
            }

            match self.stage {
                Stage::Header => {
                    let h = &self.raw_buf[..BGZF_HEADER_SIZE];
                    if !is_valid_header_prefix(h) {
                        return Poll::Ready(Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "invalid BGZF header",
                        )));
                    }
                    let xlen = usize::from(u16::from_le_bytes([h[10], h[11]]));
                    let extra_end = 12 + xlen;
                    if extra_end > BGZF_MAX_BLOCK_SIZE {
                        return Poll::Ready(Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "BGZF XLEN exceeds max block size",
                        )));
                    }
                    if extra_end > BGZF_HEADER_SIZE {
                        self.stage = Stage::Extra { extra_end };
                    } else {
                        self.stage = self.block_stage(BGZF_HEADER_SIZE)?;
                    }
                },
                Stage::Extra { extra_end } => {
                    self.stage = self.block_stage(extra_end)?;
                },
                Stage::Block {
                    block_size,
                    cdata_offset,
                } => {
                    self.stage = Stage::Header;
                    self.raw_filled = 0;
                    let frame = &self.raw_buf[..block_size];
                    let (crc32, isize) = parse_trailer(frame)?;
                    let cdata = &frame[cdata_offset..block_size - BGZF_TRAILER_SIZE];
                    self.data_len = 0;
                    self.data_pos = 0;
                    self.decoder.inflate_block(
                        cdata,
                        &mut self.data_buf[..isize],
                        crc32,
                        self.verify_crc,
                    )?;
                    self.block_cpos = self.next_cpos;
                    self.next_cpos += block_size as u64;
                    self.data_len = isize;
                    self.eof_block_pending = isize > 0;
                    self.eof_status.set(false);
                    return Poll::Ready(Ok(true));
                },
            }
        }
    }

    /// Parses the frame header in `raw_buf[..header_len]` and returns the stage that reads the
    /// whole frame.
    fn block_stage(&self, header_len: usize) -> io::Result<Stage> {
        let info = parse_header_bsize(&self.raw_buf[..header_len])?;
        if info.block_size > BGZF_MAX_BLOCK_SIZE || info.block_size < header_len {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BGZF BSIZE",
            ));
        }
        Ok(Stage::Block {
            block_size: info.block_size,
            cdata_offset: info.cdata_offset,
        })
    }
}

impl<R: AsyncRead + AsyncSeek + Unpin> Reader<R> {
    /// Seeks to the BGZF virtual position `pos`: the block starting at `pos.compressed()`, at
    /// offset `pos.uncompressed()` inside its decompressed data. Returns `pos`.
    ///
    /// # Errors
    ///
    /// Returns any error from seeking or from reading and inflating the block, and
    /// [`io::ErrorKind::InvalidInput`] if the uncompressed offset lies beyond the block.
    pub async fn seek_to_virtual_position(
        &mut self,
        pos: VirtualPosition,
    ) -> io::Result<VirtualPosition> {
        let cpos = pos.compressed();
        let upos = usize::from(pos.uncompressed());
        self.inner.seek(io::SeekFrom::Start(cpos)).await?;
        self.stage = Stage::Header;
        self.raw_filled = 0;
        self.block_cpos = cpos;
        self.next_cpos = cpos;
        self.data_len = 0;
        self.data_pos = 0;
        self.failed = None;
        self.eof_block_pending = false;
        self.eof_status.set(false);
        if upos > 0 {
            // The uncompressed offset addresses the block at `cpos` itself; it must not skip
            // over empty blocks into a later one.
            let read = std::future::poll_fn(|cx| self.poll_read_block(cx)).await?;
            if !read || upos > self.data_len {
                let err = io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "virtual position uncompressed offset out of bounds",
                );
                self.data_len = 0;
                self.data_pos = 0;
                self.next_cpos = cpos;
                self.eof_block_pending = false;
                self.failed = Some((err.kind(), err.to_string()));
                return Err(err);
            }
            self.data_pos = upos;
        }
        Ok(pos)
    }
}

impl<R: AsyncRead + Unpin> AsyncBufRead for Reader<R> {
    fn poll_fill_buf(self: Pin<&mut Self>, cx: &mut Context<'_>) -> Poll<io::Result<&[u8]>> {
        let this = self.get_mut();
        while this.data_pos >= this.data_len {
            if !ready!(this.poll_read_block(cx))? {
                break;
            }
        }
        Poll::Ready(Ok(&this.data_buf[this.data_pos..this.data_len]))
    }

    fn consume(self: Pin<&mut Self>, amt: usize) {
        let this = self.get_mut();
        this.data_pos = (this.data_pos + amt).min(this.data_len);
    }
}

impl<R: AsyncRead + Unpin> AsyncRead for Reader<R> {
    fn poll_read(
        mut self: Pin<&mut Self>,
        cx: &mut Context<'_>,
        buf: &mut ReadBuf<'_>,
    ) -> Poll<io::Result<()>> {
        let src = ready!(self.as_mut().poll_fill_buf(cx))?;
        let n = src.len().min(buf.remaining());
        buf.put_slice(&src[..n]);
        self.consume(n);
        Poll::Ready(Ok(()))
    }
}

/// An asynchronous BGZF writer.
///
/// Implements [`AsyncWrite`]: written bytes are staged until a block of
/// [`MAX_BLOCK_PAYLOAD`] bytes is full, which is then compressed on the
/// polling task and written to `W`. [`flush`](AsyncWriteExt::flush) compresses a partial block,
/// so frequent flushing produces small blocks. Call [`shutdown`](AsyncWriteExt::shutdown) or
/// [`finish`](Self::finish) to write the end-of-file marker; dropping the writer without either
/// loses staged data.
///
/// # Example
///
/// ```
/// # #[tokio::main(flavor = "current_thread")]
/// # async fn main() -> std::io::Result<()> {
/// use std::io::Read;
///
/// use okazaki_bgzf::r#async::Writer;
/// use tokio::io::AsyncWriteExt;
///
/// let mut writer = Writer::new(Vec::new());
/// writer.write_all(b"ACGT\n").await?;
/// let compressed = writer.finish().await?;
///
/// let mut text = String::new();
/// okazaki_bgzf::Reader::new(compressed.as_slice()).read_to_string(&mut text)?;
/// assert_eq!(text, "ACGT\n");
/// # Ok(())
/// # }
/// ```
pub struct Writer<W> {
    inner: W,
    level: CompressionLevel,
    staged: Vec<u8>,
    /// Compressed bytes not yet accepted by `inner`, from `pending_pos`.
    pending: Vec<u8>,
    pending_pos: usize,
    eof_written: bool,
}

impl<W> fmt::Debug for Writer<W> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Writer")
            .field("staged", &self.staged.len())
            .field("pending", &(self.pending.len() - self.pending_pos))
            .field("eof_written", &self.eof_written)
            .finish_non_exhaustive()
    }
}

impl<W> Writer<W> {
    /// Creates a writer at the default compression level (6).
    pub fn new(inner: W) -> Self {
        Self::with_level(inner, CompressionLevel::DEFAULT)
    }

    /// Creates a writer at `level`.
    pub fn with_level(inner: W, level: CompressionLevel) -> Self {
        Self {
            inner,
            level,
            staged: Vec::with_capacity(MAX_BLOCK_PAYLOAD),
            pending: Vec::with_capacity(BGZF_MAX_BLOCK_SIZE),
            pending_pos: 0,
            eof_written: false,
        }
    }

    /// Returns a reference to the inner writer.
    pub fn get_ref(&self) -> &W {
        &self.inner
    }

    /// Returns a mutable reference to the inner writer. Writing to it directly corrupts the
    /// BGZF stream unless all staged data has been flushed.
    pub fn get_mut(&mut self) -> &mut W {
        &mut self.inner
    }

    /// Returns the inner writer, discarding staged and pending data.
    pub fn into_inner(self) -> W {
        self.inner
    }

    /// Compresses the staged bytes into one block appended to `pending`.
    fn compress_staged(&mut self) -> io::Result<()> {
        if self.staged.is_empty() {
            return Ok(());
        }
        if self.pending_pos == self.pending.len() {
            self.pending.clear();
            self.pending_pos = 0;
        }
        crate::writer::encode_block(self.level, &self.staged, &mut self.pending)?;
        self.staged.clear();
        Ok(())
    }
}

impl<W: AsyncWrite + Unpin> Writer<W> {
    /// Writes all pending compressed bytes to `inner`.
    fn poll_drain(&mut self, cx: &mut Context<'_>) -> Poll<io::Result<()>> {
        while self.pending_pos < self.pending.len() {
            let n = ready!(
                Pin::new(&mut self.inner).poll_write(cx, &self.pending[self.pending_pos..])
            )?;
            if n == 0 {
                return Poll::Ready(Err(io::ErrorKind::WriteZero.into()));
            }
            self.pending_pos += n;
        }
        self.pending.clear();
        self.pending_pos = 0;
        Poll::Ready(Ok(()))
    }

    /// Compresses staged data, writes the end-of-file marker and flushes, then returns the
    /// inner writer. Unlike [`shutdown`](AsyncWriteExt::shutdown), does not shut down `W`.
    ///
    /// # Errors
    ///
    /// Returns any error from compressing or from the inner writer.
    pub async fn finish(mut self) -> io::Result<W> {
        self.compress_staged()?;
        if !self.eof_written {
            self.pending.extend_from_slice(&EOF_BLOCK);
            self.eof_written = true;
        }
        std::future::poll_fn(|cx| self.poll_drain(cx)).await?;
        self.inner.flush().await?;
        Ok(self.inner)
    }
}

impl<W: AsyncWrite + Unpin> AsyncWrite for Writer<W> {
    fn poll_write(
        mut self: Pin<&mut Self>,
        cx: &mut Context<'_>,
        buf: &[u8],
    ) -> Poll<io::Result<usize>> {
        let this = &mut *self;
        ready!(this.poll_drain(cx))?;
        let n = buf.len().min(MAX_BLOCK_PAYLOAD - this.staged.len());
        this.staged.extend_from_slice(&buf[..n]);
        if this.staged.len() == MAX_BLOCK_PAYLOAD {
            this.compress_staged()?;
        }
        Poll::Ready(Ok(n))
    }

    fn poll_flush(mut self: Pin<&mut Self>, cx: &mut Context<'_>) -> Poll<io::Result<()>> {
        let this = &mut *self;
        this.compress_staged()?;
        ready!(this.poll_drain(cx))?;
        Pin::new(&mut this.inner).poll_flush(cx)
    }

    fn poll_shutdown(mut self: Pin<&mut Self>, cx: &mut Context<'_>) -> Poll<io::Result<()>> {
        let this = &mut *self;
        this.compress_staged()?;
        if !this.eof_written {
            this.pending.extend_from_slice(&EOF_BLOCK);
            this.eof_written = true;
        }
        ready!(this.poll_drain(cx))?;
        Pin::new(&mut this.inner).poll_shutdown(cx)
    }
}
