//! [`MultithreadedReader`]: streaming [`Read`] / [`BufRead`] adapter over a [`BatchReader`].

use std::fmt;
use std::io::{self, BufRead, Read};
use std::num::NonZeroUsize;

use super::BatchReader;

/// Streaming multithreaded BGZF reader implementing [`Read`] and [`BufRead`], backed by a
/// [`BatchReader`].
///
/// Bytes are delivered in stream order. [`BufRead::fill_buf`] borrows the current inflated batch
/// without copying.
pub struct MultithreadedReader<R> {
    inner: BatchReader<R>,
    pos: usize,
    has_batch: bool,
}

impl<R> fmt::Debug for MultithreadedReader<R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("MultithreadedReader")
            .field("inner", &self.inner)
            .field("pos", &self.pos)
            .finish_non_exhaustive()
    }
}

impl<R: Read + Send + 'static> MultithreadedReader<R> {
    /// Creates a reader with one dedicated inflate thread per available CPU and otherwise
    /// default [`ReaderBuilder`](crate::ReaderBuilder) settings.
    ///
    /// # Errors
    ///
    /// As for [`ReaderBuilder::build_batch_reader`](crate::ReaderBuilder::build_batch_reader).
    pub fn new(inner: R) -> io::Result<Self> {
        BatchReader::new(inner).map(Self::from_batch_reader)
    }

    /// Creates a reader with `worker_count` dedicated inflate threads and otherwise default
    /// [`ReaderBuilder`](crate::ReaderBuilder) settings.
    ///
    /// # Errors
    ///
    /// As for [`ReaderBuilder::build_batch_reader`](crate::ReaderBuilder::build_batch_reader).
    pub fn with_worker_count(worker_count: NonZeroUsize, inner: R) -> io::Result<Self> {
        BatchReader::with_worker_count(worker_count, inner).map(Self::from_batch_reader)
    }

    /// Wraps `inner`; reading starts with the next batch it yields.
    pub fn from_batch_reader(inner: BatchReader<R>) -> Self {
        Self {
            inner,
            pos: 0,
            has_batch: false,
        }
    }

    /// Returns the Rayon pool running the inflate jobs, if the reader was built with
    /// [`ReaderBuilder::set_rayon_pool`](crate::ReaderBuilder::set_rayon_pool).
    #[cfg(feature = "rayon")]
    pub fn rayon_pool(&self) -> Option<&std::sync::Arc<rayon::ThreadPool>> {
        self.inner.rayon_pool()
    }

    /// Returns `true` if reading has reached the end of the input and the input ended right after
    /// a block holding data, without the end-of-file marker block; see
    /// [`BatchReader::eof_block_missing`].
    pub fn eof_block_missing(&self) -> bool {
        self.inner.eof_block_missing()
    }

    /// Returns a handle that reports what [`eof_block_missing`](Self::eof_block_missing) does,
    /// and stays valid after this reader is moved or consumed.
    pub fn eof_block_status(&self) -> crate::EofBlockStatus {
        self.inner.eof_block_status()
    }

    /// Consumes the streaming wrapper and returns the underlying [`BatchReader`] together with a
    /// copy of the unread bytes of the current batch.
    ///
    /// This allows reading a file header through [`Read`] and then processing the remaining
    /// data as [`OwnedBatch`](crate::OwnedBatch)es: the returned bytes precede the first batch the
    /// [`BatchReader`] yields.
    pub fn into_batch_reader_with_remainder(mut self) -> (BatchReader<R>, Vec<u8>) {
        let rem = match self.inner.current.as_ref() {
            Some(s) if self.has_batch && self.pos < s.inflated.data_len => {
                s.inflated.data[self.pos..s.inflated.data_len].to_vec()
            },
            _ => Vec::new(),
        };
        if let Some(prev) = self.inner.current.take()
            && let Some(ref tx) = self.inner.recycle_tx
        {
            let _ = tx.send(prev);
        }
        (self.inner, rem)
    }

    /// Stops the background threads and returns the underlying reader.
    ///
    /// See [`BatchReader::finish`] for the position of the returned reader.
    ///
    /// # Panics
    ///
    /// Panics if the background I/O thread panicked.
    pub fn finish(self) -> R {
        self.inner.finish()
    }
}

impl<R: Read + Send + 'static> BufRead for MultithreadedReader<R> {
    #[inline]
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        let need_next = match self.inner.current.as_ref() {
            Some(s) => !self.has_batch || self.pos >= s.inflated.data_len,
            None => true,
        };
        if need_next {
            self.pos = 0;
            self.has_batch = self.inner.next_batch()?.is_some();
        }
        match self.inner.current.as_ref() {
            Some(s) if self.has_batch => Ok(&s.inflated.data[self.pos..s.inflated.data_len]),
            _ => Ok(&[]),
        }
    }

    #[inline]
    fn consume(&mut self, amt: usize) {
        self.pos += amt;
    }
}

impl<R: Read + Send + 'static> Read for MultithreadedReader<R> {
    #[inline]
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let src = self.fill_buf()?;
        let n = src.len().min(buf.len());
        let drained = n == src.len();
        buf[..n].copy_from_slice(&src[..n]);
        self.consume(n);
        if drained && self.has_batch {
            self.has_batch = false;
            self.pos = 0;
            if let Some(prev) = self.inner.current.take() {
                self.inner.recycle(prev);
            }
        }
        Ok(n)
    }

    #[inline]
    fn read_exact(&mut self, mut buf: &mut [u8]) -> io::Result<()> {
        if self.has_batch
            && let Some(s) = self.inner.current.as_ref()
            && self.pos + buf.len() <= s.inflated.data_len
        {
            buf.copy_from_slice(&s.inflated.data[self.pos..self.pos + buf.len()]);
            self.pos += buf.len();
            return Ok(());
        }
        while !buf.is_empty() {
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
