//! The end-of-file marker check of the indexed readers.

use std::io::{self, Read, Seek, SeekFrom};

/// The error for BGZF input without the end-of-file marker block when the marker is required.
pub(crate) fn missing_eof_block() -> io::Error {
    io::Error::new(
        io::ErrorKind::UnexpectedEof,
        "BGZF file ends without the end-of-file marker block; the file is probably truncated",
    )
}

/// Whether input of `len` bytes ending with `tail` (its last bytes, at most 28) lacks the BGZF
/// end-of-file marker block. Empty input lacks nothing.
fn tail_lacks_eof_block(len: u64, tail: &[u8]) -> bool {
    len != 0 && tail != okazaki_bgzf::EOF_BLOCK
}

/// The end-of-file marker check of an indexed reader.
///
/// Indexed readers seek, so they rarely read up to the end of the file. As htslib's
/// `bgzf_check_EOF` does when it opens a file, the check compares the last 28 bytes of the file
/// with the marker once, before the first read, and restores the position of the input.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct EofBlockCheck {
    require: bool,
    /// The result, once checked.
    missing: Option<bool>,
}

impl EofBlockCheck {
    pub(crate) fn set_require(&mut self, require: bool) {
        self.require = require;
    }

    /// Whether the check has run and found the marker missing.
    pub(crate) fn missing(&self) -> bool {
        self.missing == Some(true)
    }

    /// Checks `inner` if not done yet, and returns [`io::ErrorKind::UnexpectedEof`] if the
    /// marker is missing and required.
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
            self.missing = Some(tail_lacks_eof_block(len, tail));
        }
        self.enforce()
    }

    /// Async form of [`check`](Self::check).
    #[cfg(feature = "async")]
    pub(crate) async fn check_async<R>(&mut self, inner: &mut R) -> io::Result<()>
    where
        R: tokio::io::AsyncRead + tokio::io::AsyncSeek + Unpin,
    {
        use tokio::io::{AsyncReadExt, AsyncSeekExt};

        if self.missing.is_none() {
            let pos = inner.stream_position().await?;
            let len = inner.seek(SeekFrom::End(0)).await?;
            let mut tail = [0u8; okazaki_bgzf::EOF_BLOCK.len()];
            let tail_len = len.min(tail.len() as u64);
            inner.seek(SeekFrom::Start(len - tail_len)).await?;
            let tail = &mut tail[..tail_len as usize];
            inner.read_exact(tail).await?;
            inner.seek(SeekFrom::Start(pos)).await?;
            self.missing = Some(tail_lacks_eof_block(len, tail));
        }
        self.enforce()
    }

    /// Returns [`io::ErrorKind::UnexpectedEof`] if the check found the marker missing and it is
    /// required.
    pub(crate) fn enforce(&self) -> io::Result<()> {
        if self.require && self.missing() {
            Err(missing_eof_block())
        } else {
            Ok(())
        }
    }
}
