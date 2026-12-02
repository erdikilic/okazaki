//! [`Reader`]: the parallel decoder behind the [`Read`] interface.

use std::fs::File;
use std::io::{self, BufReader, Read};
use std::path::Path;
use std::sync::Arc;
use std::{fmt, thread};

use crossbeam_channel::Receiver;

use super::{ParallelGzConfig, decompress_file_parallel_with_config};
use crate::gz;

/// Input buffer of the sequential decoder used when the parallel decoder declines.
const SEQUENTIAL_INPUT_BUF: usize = 1 << 20;

/// Decompressed pieces queued between the decoding thread and the reader.
const PIECES_AHEAD: usize = 4;

/// Reads a seekable gzip file, inflating it in parallel on a Rayon pool.
///
/// A coordinating thread runs [`decompress_file_parallel_with_config`] on the pool and hands the
/// decompressed pieces over in stream order, at most a few pieces ahead of the reader. When the
/// parallel decoder declines the file (a pool of fewer than three threads, a file smaller than
/// [`ParallelGzConfig::min_parallel_bytes`], a first gzip header longer than 64 KiB, or no split
/// point near the start of the file), the file is decoded sequentially by [`gz::Reader`] on the
/// calling thread instead; [`is_parallel`](Self::is_parallel) tells which path was taken.
/// Either way the output is the same: every member's CRC-32 and ISIZE are verified and zero
/// padding after the last member is accepted.
///
/// Bytes of a gzip member are returned before that member's trailer has been checked, so after
/// an error, everything read before it must be discarded. Dropping the reader stops the decoder
/// at its next piece and waits for the coordinating thread to end.
///
/// # Example
///
/// ```
/// use std::io::{Read, Write};
/// use std::sync::Arc;
///
/// use okazaki_bgzf::parallel_gz;
///
/// let path = std::env::temp_dir().join(format!("okazaki-pgz-doc-{}.gz", std::process::id()));
/// let mut writer = okazaki_bgzf::Writer::new(std::fs::File::create(&path)?);
/// writer.write_all(b"ACGT\n")?;
/// writer.finish()?;
///
/// let pool = Arc::new(
///     rayon::ThreadPoolBuilder::new()
///         .num_threads(4)
///         .build()
///         .unwrap(),
/// );
/// let mut text = String::new();
/// parallel_gz::Reader::from_path(&path, &pool)?.read_to_string(&mut text)?;
/// assert_eq!(text, "ACGT\n");
/// # std::fs::remove_file(&path)?;
/// # Ok::<(), std::io::Error>(())
/// ```
pub struct Reader {
    inner: Inner,
}

enum Inner {
    Parallel(PieceReader),
    Sequential(Box<gz::Reader<BufReader<File>>>),
}

impl fmt::Debug for Reader {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Reader")
            .field("parallel", &self.is_parallel())
            .finish_non_exhaustive()
    }
}

impl Reader {
    /// Opens the gzip file at `path` for parallel decoding on `pool` with the default
    /// [`ParallelGzConfig`].
    ///
    /// # Errors
    ///
    /// As for [`from_path_with_config`](Self::from_path_with_config).
    pub fn from_path(path: impl AsRef<Path>, pool: &Arc<rayon::ThreadPool>) -> io::Result<Self> {
        Self::from_path_with_config(path, pool, &ParallelGzConfig::default())
    }

    /// Opens the gzip file at `path` for parallel decoding on `pool` with `config`.
    ///
    /// Blocks until the parallel decoder has either delivered its first piece or declined the
    /// file.
    ///
    /// # Errors
    ///
    /// Returns any error from opening the file or spawning the coordinating thread. Errors in
    /// the compressed data, including errors found before the first piece, are returned by
    /// [`read`](Read::read).
    pub fn from_path_with_config(
        path: impl AsRef<Path>,
        pool: &Arc<rayon::ThreadPool>,
        config: &ParallelGzConfig,
    ) -> io::Result<Self> {
        let path = path.as_ref().to_path_buf();
        // Opened first so that a missing file is reported here, as by the sequential path.
        let file = File::open(&path)?;
        // `Ok(None)` marks the end of the stream; a disconnect without it is an error.
        let (tx, rx) = crossbeam_channel::bounded::<io::Result<Option<Vec<u8>>>>(PIECES_AHEAD);
        let (started_tx, started_rx) = crossbeam_channel::bounded::<bool>(1);
        let (pool, config) = (Arc::clone(pool), config.clone());
        let handle = thread::Builder::new()
            .name("okazaki-gz-pieces".into())
            .spawn(move || {
                let mut started = false;
                let res = decompress_file_parallel_with_config(&path, &pool, &config, |piece| {
                    if !started {
                        started = true;
                        let _ = started_tx.send(true);
                    }
                    tx.send(Ok(Some(piece)))
                        .map_err(|_| io::Error::other("parallel gzip reader dropped"))
                });
                match res {
                    Ok(false) => {
                        let _ = started_tx.send(false);
                    },
                    Ok(true) => {
                        if !started {
                            let _ = started_tx.send(true);
                        }
                        let _ = tx.send(Ok(None));
                    },
                    Err(e) => {
                        if !started {
                            let _ = started_tx.send(true);
                        }
                        let _ = tx.send(Err(e));
                    },
                }
            })?;
        if started_rx.recv().unwrap_or(false) {
            return Ok(Self {
                inner: Inner::Parallel(PieceReader {
                    rx: Some(rx),
                    piece: Vec::new(),
                    pos: 0,
                    done: false,
                    failed: None,
                    thread: Some(handle),
                }),
            });
        }
        // Declined before delivering anything (or the thread failed to start decoding): decode
        // sequentially. A panic of the thread surfaces as a failed join and is reported here.
        if handle.join().is_err() {
            return Err(io::Error::other("parallel gzip decoding thread panicked"));
        }
        Ok(Self {
            inner: Inner::Sequential(Box::new(gz::Reader::new(BufReader::with_capacity(
                SEQUENTIAL_INPUT_BUF,
                file,
            )))),
        })
    }

    /// Returns `true` if the file is inflated in parallel, `false` if the parallel decoder
    /// declined it and it is decoded sequentially.
    pub fn is_parallel(&self) -> bool {
        matches!(self.inner, Inner::Parallel(_))
    }
}

impl Read for Reader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match &mut self.inner {
            Inner::Parallel(r) => r.read(buf),
            Inner::Sequential(r) => r.read(buf),
        }
    }
}

/// [`Read`] over decompressed pieces received in order from the coordinating thread.
///
/// The thread sends `Ok(None)` after the last piece. A channel that disconnects before it, for
/// example because the thread panicked, is reported as an error rather than as the end of the
/// stream. Dropping the reader closes the channel, which makes the decoder stop at its next
/// piece, and joins the thread.
struct PieceReader {
    rx: Option<Receiver<io::Result<Option<Vec<u8>>>>>,
    piece: Vec<u8>,
    pos: usize,
    done: bool,
    /// Error already returned; every later read returns it again.
    failed: Option<(io::ErrorKind, String)>,
    thread: Option<thread::JoinHandle<()>>,
}

impl Drop for PieceReader {
    fn drop(&mut self) {
        self.rx = None;
        if let Some(h) = self.thread.take() {
            let _ = h.join();
        }
    }
}

impl Read for PieceReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        while self.pos == self.piece.len() {
            if let Some((kind, msg)) = &self.failed {
                return Err(io::Error::new(*kind, msg.clone()));
            }
            if self.done {
                return Ok(0);
            }
            let Some(rx) = self.rx.as_ref() else {
                return Ok(0);
            };
            let e = match rx.recv() {
                Ok(Ok(Some(piece))) => {
                    self.piece = piece;
                    self.pos = 0;
                    continue;
                },
                Ok(Ok(None)) => {
                    self.done = true;
                    continue;
                },
                Ok(Err(e)) => e,
                Err(_) => {
                    io::Error::other("parallel gzip decoder stopped before the end of the stream")
                },
            };
            self.failed = Some((e.kind(), e.to_string()));
            return Err(e);
        }
        let n = buf.len().min(self.piece.len() - self.pos);
        buf[..n].copy_from_slice(&self.piece[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn piece_reader(rx: Receiver<io::Result<Option<Vec<u8>>>>) -> PieceReader {
        PieceReader {
            rx: Some(rx),
            piece: Vec::new(),
            pos: 0,
            done: false,
            failed: None,
            thread: None,
        }
    }

    #[test]
    fn a_decoder_that_stops_without_end_marker_is_an_error() {
        let (tx, rx) = crossbeam_channel::bounded(4);
        tx.send(Ok(Some(b"ACGT".to_vec()))).unwrap();
        drop(tx);
        let mut reader = piece_reader(rx);
        let mut out = Vec::new();
        assert!(reader.read_to_end(&mut out).is_err());
        assert_eq!(out, b"ACGT");
        assert!(reader.read(&mut [0; 4]).is_err());
    }
}
