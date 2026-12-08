//! [`AnyWriter`]: uncompressed, single-threaded or multithreaded BGZF output chosen at run time.

use std::io::{self, Write};

use crate::{MultithreadedWriter, VirtualPosition, Writer};

/// An output stream that is uncompressed or BGZF-compressed on the calling thread or on worker
/// threads, chosen at run time.
///
/// The format writer builders of the other okazaki crates (BAM, VCF and BCF `WriterBuilder`s)
/// return their writers over an `AnyWriter`, so that a single writer type serves every
/// compression and thread setting. Call [`finish`](Self::finish) to write the BGZF end-of-file
/// marker block and observe write errors.
///
/// ```
/// use std::io::Write;
/// use std::num::NonZeroUsize;
///
/// use okazaki_bgzf::{AnyWriter, Writer, WriterBuilder};
///
/// let threads = 2;
/// let mut writer = match NonZeroUsize::new(threads) {
///     Some(n) if n.get() > 1 => AnyWriter::Multithreaded(
///         WriterBuilder::new()
///             .set_worker_count(n)
///             .build_from_writer(Vec::new())?,
///     ),
///     _ => AnyWriter::Single(Writer::new(Vec::new())),
/// };
/// writer.write_all(b"ACGT\n")?;
/// let compressed = writer.finish()?;
/// assert!(okazaki_bgzf::is_bgzf(&compressed));
/// # Ok::<(), std::io::Error>(())
/// ```
#[derive(Debug)]
pub enum AnyWriter<W: Write> {
    /// Uncompressed output, written to `W` as it arrives.
    Uncompressed(W),
    /// BGZF compressed on the calling thread.
    Single(Writer<W>),
    /// BGZF compressed on worker threads.
    Multithreaded(MultithreadedWriter<W>),
}

impl<W: Write> AnyWriter<W> {
    /// Returns whether the output is BGZF-compressed.
    pub fn is_bgzf(&self) -> bool {
        !matches!(self, Self::Uncompressed(_))
    }

    /// Returns the virtual position of the next byte written, for single-threaded BGZF output
    /// ([`Writer::virtual_position`]), and `None` otherwise.
    pub fn virtual_position(&self) -> Option<VirtualPosition> {
        match self {
            Self::Single(writer) => Some(writer.virtual_position()),
            Self::Uncompressed(_) | Self::Multithreaded(_) => None,
        }
    }

    /// Finishes the output and returns the inner writer, flushed.
    ///
    /// BGZF output is completed with the remaining blocks and the end-of-file marker block, as
    /// by [`Writer::finish`] and [`MultithreadedWriter::finish`]; uncompressed output is flushed.
    ///
    /// # Errors
    ///
    /// Returns any error from compressing or writing the remaining data, or from flushing.
    ///
    /// # Panics
    ///
    /// Panics if the writer thread of a [`MultithreadedWriter`] panicked.
    pub fn finish(self) -> io::Result<W> {
        match self {
            Self::Uncompressed(mut inner) => {
                inner.flush()?;
                Ok(inner)
            },
            Self::Single(writer) => writer.finish(),
            Self::Multithreaded(writer) => writer.finish(),
        }
    }
}

impl<W: Write> Write for AnyWriter<W> {
    #[inline]
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            Self::Uncompressed(w) => w.write(buf),
            Self::Single(w) => w.write(buf),
            Self::Multithreaded(w) => w.write(buf),
        }
    }

    #[inline]
    fn write_all(&mut self, buf: &[u8]) -> io::Result<()> {
        match self {
            Self::Uncompressed(w) => w.write_all(buf),
            Self::Single(w) => w.write_all(buf),
            Self::Multithreaded(w) => w.write_all(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Uncompressed(w) => w.flush(),
            Self::Single(w) => w.flush(),
            Self::Multithreaded(w) => w.flush(),
        }
    }
}
