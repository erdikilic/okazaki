//! [`Reader`]: the parallel decoder behind the [`Read`] interface.

use std::fs::File;
use std::io::{self, BufReader, Read, Seek};
use std::path::Path;
use std::sync::Arc;
use std::time::Duration;
use std::{fmt, thread};

use crossbeam_channel::{Receiver, RecvError, RecvTimeoutError, Sender, TryRecvError};

use super::{ParallelGzConfig, decompress_opened_file_parallel_with_recycle};
use crate::gz;

/// Input buffer of the sequential decoder used when the parallel decoder declines.
const SEQUENTIAL_INPUT_BUF: usize = 1 << 20;

/// Decompressed pieces queued between the decoding thread and the reader.
const PIECES_AHEAD: usize = 4;

/// Maximum capacity of a piece buffer retained for recycling between reader and workers.
const MAX_RECYCLED_PIECE_CAP: usize = 64 << 20;

/// Reads a seekable gzip file, inflating it in parallel on a Rayon pool.
///
/// A coordinating thread runs
/// [`decompress_file_parallel_with_config`](super::decompress_file_parallel_with_config) on the
/// pool and hands the
/// decompressed pieces over in stream order, at most a few pieces ahead of the reader. When the
/// parallel decoder declines the file (a pool of fewer than two threads, a file smaller than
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
        let mut file = File::open(path)?;
        if !file.metadata()?.is_file() {
            return Ok(Self {
                inner: Inner::Sequential(Box::new(gz::Reader::new(BufReader::with_capacity(
                    SEQUENTIAL_INPUT_BUF,
                    file,
                )))),
            });
        }
        let worker_file = file.try_clone()?;
        // `Ok(None)` marks the end of the stream; a disconnect without it is an error.
        let (tx, rx) = crossbeam_channel::bounded::<io::Result<Option<Vec<u8>>>>(PIECES_AHEAD);
        let (recycle_tx, recycle_rx) = crossbeam_channel::bounded::<Vec<u8>>(PIECES_AHEAD + 4);
        let (started_tx, started_rx) = crossbeam_channel::bounded::<bool>(1);
        let (worker_pool, config) = (Arc::clone(pool), config.clone());
        let handle = thread::Builder::new()
            .name("okazaki-gz-pieces".into())
            .spawn(move || {
                let mut started = false;
                let res = decompress_opened_file_parallel_with_recycle(
                    &worker_file,
                    &worker_pool,
                    &config,
                    Some(recycle_rx),
                    |piece| {
                        if !started {
                            started = true;
                            let _ = started_tx.send(true);
                        }
                        tx.send(Ok(Some(piece)))
                            .map_err(|_| io::Error::other("parallel gzip reader dropped"))
                    },
                );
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
        if recv_helping(&started_rx, pool).unwrap_or(false) {
            return Ok(Self {
                inner: Inner::Parallel(PieceReader {
                    rx: Some(rx),
                    recycle_tx: Some(recycle_tx),
                    pool: Some(Arc::clone(pool)),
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
        if join_helping(handle, pool).is_err() {
            return Err(io::Error::other("parallel gzip decoding thread panicked"));
        }
        file.seek(io::SeekFrom::Start(0))?;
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

/// Receives from `rx`, executing pending jobs of `pool` while waiting if called on one of its
/// threads so that pool workers waiting for pieces never starve the jobs producing them.
fn recv_helping<T>(rx: &Receiver<T>, pool: &rayon::ThreadPool) -> Result<T, RecvError> {
    if pool.current_thread_index().is_none() {
        return rx.recv();
    }
    loop {
        match rx.try_recv() {
            Ok(v) => return Ok(v),
            Err(TryRecvError::Disconnected) => return Err(RecvError),
            Err(TryRecvError::Empty) => {},
        }
        if pool.yield_now() != Some(rayon::Yield::Executed) {
            match rx.recv_timeout(Duration::from_micros(200)) {
                Ok(v) => return Ok(v),
                Err(RecvTimeoutError::Timeout) => {},
                Err(RecvTimeoutError::Disconnected) => return Err(RecvError),
            }
        }
    }
}

/// Joins `handle`, executing pending jobs of `pool` while waiting if called on one of its threads
/// so that joining the coordinating thread never blocks tasks still running in its Rayon scope.
fn join_helping(handle: thread::JoinHandle<()>, pool: &rayon::ThreadPool) -> thread::Result<()> {
    if pool.current_thread_index().is_none() {
        return handle.join();
    }
    while !handle.is_finished() {
        if pool.yield_now() != Some(rayon::Yield::Executed) {
            thread::sleep(Duration::from_micros(200));
        }
    }
    handle.join()
}

/// [`Read`] over decompressed pieces received in order from the coordinating thread.
///
/// The thread sends `Ok(None)` after the last piece. A channel that disconnects before it, for
/// example because the thread panicked, is reported as an error rather than as the end of the
/// stream. Dropping the reader closes the channel, which makes the decoder stop at its next
/// piece, and joins the thread.
struct PieceReader {
    rx: Option<Receiver<io::Result<Option<Vec<u8>>>>>,
    recycle_tx: Option<Sender<Vec<u8>>>,
    pool: Option<Arc<rayon::ThreadPool>>,
    piece: Vec<u8>,
    pos: usize,
    done: bool,
    /// Error already returned; every later read returns it again.
    failed: Option<(io::ErrorKind, String)>,
    thread: Option<thread::JoinHandle<()>>,
}

impl PieceReader {
    fn recycle_current(&mut self) {
        if self.piece.capacity() == 0 {
            return;
        }
        let buf = std::mem::take(&mut self.piece);
        self.pos = 0;
        if buf.capacity() <= MAX_RECYCLED_PIECE_CAP
            && let Some(tx) = &self.recycle_tx
        {
            let _ = tx.try_send(buf);
        }
    }
}

impl Drop for PieceReader {
    fn drop(&mut self) {
        self.rx = None;
        self.recycle_tx = None;
        if let Some(h) = self.thread.take() {
            let _ = match &self.pool {
                Some(pool) => join_helping(h, pool),
                None => h.join(),
            };
        }
    }
}

impl Read for PieceReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        while self.pos == self.piece.len() {
            self.recycle_current();
            if let Some((kind, msg)) = &self.failed {
                return Err(io::Error::new(*kind, msg.clone()));
            }
            if self.done {
                return Ok(0);
            }
            let Some(rx) = self.rx.as_ref() else {
                return Ok(0);
            };
            let msg = match &self.pool {
                Some(pool) => recv_helping(rx, pool),
                None => rx.recv(),
            };
            let e = match msg {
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
        if self.pos == self.piece.len() {
            self.recycle_current();
        }
        Ok(n)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn piece_reader(rx: Receiver<io::Result<Option<Vec<u8>>>>) -> PieceReader {
        PieceReader {
            rx: Some(rx),
            recycle_tx: None,
            pool: None,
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
