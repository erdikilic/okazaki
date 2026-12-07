//! Chunk-parallel SAM record parsing on a Rayon pool.

use std::io::{self, BufRead};
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, Ordering};

use crate::io::{Reader, read_line_simd, strip_crlf};
use crate::record::RecordRef;

/// Smallest chunk size accepted by [`Reader::par_for_each_chunk_on_pool`].
const MIN_CHUNK_BYTES: usize = 64 << 10;

/// A run of whole SAM alignment lines read by [`Reader::par_for_each_chunk_on_pool`].
///
/// Records are parsed on demand by [`records`](Self::records), on the thread that runs the
/// callback, so parsing proceeds in parallel across chunks.
#[derive(Debug, Default)]
pub struct LineChunk {
    index: u64,
    data: Vec<u8>,
}

impl LineChunk {
    /// Position of this chunk in the input, counting from 0.
    ///
    /// Chunks are handed to the callback in no particular order; sorting by this index restores
    /// input order.
    pub fn index(&self) -> u64 {
        self.index
    }

    /// The raw lines of this chunk, each ending in `\n` except possibly the last line of the input.
    pub fn as_bytes(&self) -> &[u8] {
        &self.data
    }

    /// Returns an iterator parsing every non-empty line of the chunk into a [`RecordRef`].
    ///
    /// Line terminators (`\n` or `\r\n`) are removed; empty lines are skipped. Each item is the
    /// result of [`RecordRef::parse_line`].
    pub fn records(&self) -> LineChunkRecords<'_> {
        LineChunkRecords { rest: &self.data }
    }
}

/// Iterator over the records of a [`LineChunk`], returned by [`LineChunk::records`].
#[derive(Debug)]
pub struct LineChunkRecords<'a> {
    rest: &'a [u8],
}

impl<'a> Iterator for LineChunkRecords<'a> {
    type Item = io::Result<RecordRef<'a>>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if self.rest.is_empty() {
                return None;
            }
            let (line, rest) = match memchr::memchr(b'\n', self.rest) {
                Some(pos) => (&self.rest[..pos], &self.rest[pos + 1..]),
                None => (self.rest, &self.rest[self.rest.len()..]),
            };
            self.rest = rest;
            let line = strip_crlf(line);
            if !line.is_empty() {
                return Some(RecordRef::parse_line(line));
            }
        }
    }
}

impl<R: BufRead> Reader<R> {
    /// Calls `f` on chunks of the remaining alignment lines in parallel, on a pool with one
    /// thread per available CPU created for this call; see
    /// [`par_for_each_chunk_on_pool`](Self::par_for_each_chunk_on_pool).
    ///
    /// # Errors
    ///
    /// As for [`par_for_each_chunk_on_pool`](Self::par_for_each_chunk_on_pool), and an error if
    /// the pool cannot be created.
    pub fn par_for_each_chunk<F>(&mut self, chunk_bytes: usize, f: F) -> io::Result<()>
    where
        F: Fn(&LineChunk) -> io::Result<()> + Sync,
    {
        let pool = rayon::ThreadPoolBuilder::new()
            .thread_name(|i| format!("okazaki-sam-{i}"))
            .build()
            .map_err(io::Error::other)?;
        self.par_for_each_chunk_on_pool(&pool, chunk_bytes, f)
    }

    /// Calls `f` on chunks of the remaining alignment lines in parallel across `pool`.
    ///
    /// Call [`read_header`](Self::read_header) first. The calling thread splits the input into
    /// [`LineChunk`]s of about `chunk_bytes` each (at least 64 KiB), always ending a chunk at a
    /// line boundary, and spawns one task per chunk on `pool`; `f` parses the chunk with
    /// [`LineChunk::records`]. Twice the pool's thread count of chunk buffers are allocated and
    /// reused, which bounds memory use. Chunks are processed concurrently and in no particular
    /// order; [`LineChunk::index`] gives their input order.
    ///
    /// Processing stops after the first error: no further chunks are read, chunks already
    /// spawned skip `f`, and the call returns after all spawned tasks finish.
    ///
    /// # Errors
    ///
    /// Returns the first error returned by `f` or by reading the input.
    pub fn par_for_each_chunk_on_pool<F>(
        &mut self,
        pool: &rayon::ThreadPool,
        chunk_bytes: usize,
        f: F,
    ) -> io::Result<()>
    where
        F: Fn(&LineChunk) -> io::Result<()> + Sync,
    {
        /// Returns a chunk to the recycle channel on task exit and signals abort on unwind.
        struct RecycleGuard<'a> {
            chunk: Option<LineChunk>,
            tx: crossbeam_channel::Sender<LineChunk>,
            aborted: &'a AtomicBool,
        }

        impl Drop for RecycleGuard<'_> {
            fn drop(&mut self) {
                if std::thread::panicking() {
                    self.aborted.store(true, Ordering::Relaxed);
                }
                if let Some(chunk) = self.chunk.take() {
                    let _ = self.tx.send(chunk);
                }
            }
        }

        let target = chunk_bytes.max(MIN_CHUNK_BYTES);
        let workers = pool.current_num_threads().max(1);
        let inflight = (workers * 2).max(2);
        let (recycle_tx, recycle_rx) = crossbeam_channel::bounded::<LineChunk>(inflight);
        for _ in 0..inflight {
            let _ = recycle_tx.send(LineChunk::default());
        }

        let aborted = AtomicBool::new(false);
        let first_err: Mutex<Option<io::Error>> = Mutex::new(None);
        let record_err = |e: io::Error| {
            aborted.store(true, Ordering::Relaxed);
            let mut slot = first_err
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            if slot.is_none() {
                *slot = Some(e);
            }
        };
        let on_pool = pool.current_thread_index().is_some();
        let mut next_index = 0u64;

        pool.in_place_scope(|s| {
            while !aborted.load(Ordering::Relaxed) {
                let chunk = if on_pool {
                    // The calling thread is a worker of `pool`: drive pending tasks while waiting
                    // for a recycled chunk so a small or single-threaded pool cannot deadlock.
                    loop {
                        match recycle_rx.try_recv() {
                            Ok(c) => break Some(c),
                            Err(crossbeam_channel::TryRecvError::Disconnected) => break None,
                            Err(crossbeam_channel::TryRecvError::Empty) => {
                                if aborted.load(Ordering::Relaxed) {
                                    break None;
                                }
                                if pool.yield_now() != Some(rayon::Yield::Executed)
                                    && let Ok(c) = recycle_rx
                                        .recv_timeout(std::time::Duration::from_micros(200))
                                {
                                    break Some(c);
                                }
                            },
                        }
                    }
                } else {
                    recycle_rx.recv().ok()
                };
                let Some(mut chunk) = chunk else {
                    break;
                };
                if aborted.load(Ordering::Relaxed) {
                    break;
                }
                match self.fill_chunk(&mut chunk.data, target) {
                    Ok(true) => {
                        chunk.index = next_index;
                        next_index += 1;
                        let tx = recycle_tx.clone();
                        let f_ref = &f;
                        let ab_ref = &aborted;
                        let err_ref = &record_err;
                        s.spawn(move |_| {
                            let guard = RecycleGuard {
                                chunk: Some(chunk),
                                tx,
                                aborted: ab_ref,
                            };
                            if !ab_ref.load(Ordering::Relaxed)
                                && let Some(chunk) = guard.chunk.as_ref()
                                && let Err(e) = f_ref(chunk)
                            {
                                err_ref(e);
                            }
                        });
                    },
                    Ok(false) => break,
                    Err(e) => {
                        record_err(e);
                        break;
                    },
                }
            }
        });

        match first_err
            .into_inner()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
        {
            Some(e) => Err(e),
            None => Ok(()),
        }
    }

    /// Replaces `buf` with the next run of whole lines of about `target` bytes, starting with a
    /// line kept back by [`read_header`](Self::read_header).
    ///
    /// Returns `Ok(false)` when the input is exhausted and `buf` is empty.
    fn fill_chunk(&mut self, buf: &mut Vec<u8>, target: usize) -> io::Result<bool> {
        buf.clear();
        buf.reserve(target.saturating_add(4 << 10));
        if let Some(first) = self.pending_line.take() {
            buf.extend_from_slice(&first);
            buf.push(b'\n');
        }
        while buf.len() < target {
            let avail = match self.inner.fill_buf() {
                Ok(b) => b,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            };
            if avail.is_empty() {
                return Ok(!buf.is_empty());
            }
            let n = avail.len().min(target - buf.len());
            buf.extend_from_slice(&avail[..n]);
            self.inner.consume(n);
        }
        // Finish the line cut by the size limit.
        if buf.last() != Some(&b'\n') {
            read_line_simd(&mut self.inner, buf)?;
        }
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;
    use std::sync::Mutex;

    use super::*;

    fn sam_text(records: usize) -> Vec<u8> {
        let mut text = b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n".to_vec();
        for i in 0..records {
            let line = format!(
                "read{i}\t0\tchr1\t{}\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:{}\n",
                i % 90_000 + 1,
                i % 3
            );
            text.extend_from_slice(line.as_bytes());
            if i % 1000 == 7 {
                text.extend_from_slice(b"\r\n");
            }
        }
        text
    }

    fn names_sequential(text: &[u8]) -> Vec<Vec<u8>> {
        let mut reader = Reader::new(Cursor::new(text));
        reader.read_header().unwrap();
        let mut names = Vec::new();
        reader
            .for_each_line_ref(|r| {
                names.push(r.name().unwrap_or_default().to_vec());
                Ok(())
            })
            .unwrap();
        names
    }

    #[test]
    fn chunks_cover_every_record_once_in_index_order() {
        let text = sam_text(20_000);
        let expected = names_sequential(&text);
        for threads in [1, 3] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            let mut reader = Reader::new(io::BufReader::with_capacity(
                1000,
                Cursor::new(text.clone()),
            ));
            reader.read_header().unwrap();
            let got: Mutex<Vec<(u64, Vec<Vec<u8>>)>> = Mutex::new(Vec::new());
            reader
                .par_for_each_chunk_on_pool(&pool, 1, |chunk| {
                    let mut names = Vec::new();
                    for rec in chunk.records() {
                        names.push(rec?.name().unwrap_or_default().to_vec());
                    }
                    got.lock().unwrap().push((chunk.index(), names));
                    Ok(())
                })
                .unwrap();
            let mut got = got.into_inner().unwrap();
            got.sort_by_key(|(i, _)| *i);
            for (pos, (i, _)) in got.iter().enumerate() {
                assert_eq!(*i, pos as u64);
            }
            let flat: Vec<Vec<u8>> = got.into_iter().flat_map(|(_, n)| n).collect();
            assert_eq!(flat, expected, "threads={threads}");
        }
    }

    #[test]
    fn callback_error_stops_and_is_returned() {
        let text = sam_text(50_000);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let mut reader = Reader::new(Cursor::new(text));
        reader.read_header().unwrap();
        let err = reader
            .par_for_each_chunk_on_pool(&pool, 1, |chunk| {
                if chunk.index() == 2 {
                    return Err(io::Error::other("stop"));
                }
                Ok(())
            })
            .unwrap_err();
        assert_eq!(err.to_string(), "stop");
    }

    #[test]
    fn parse_errors_surface_through_records() {
        let text = b"@HD\tVN:1.6\nnot a sam line\n".to_vec();
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let mut reader = Reader::new(Cursor::new(text));
        reader.read_header().unwrap();
        let err = reader
            .par_for_each_chunk_on_pool(&pool, 1, |chunk| {
                for rec in chunk.records() {
                    rec?;
                }
                Ok(())
            })
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }

    #[test]
    fn runs_from_inside_the_pool() {
        let text = sam_text(5_000);
        let expected = names_sequential(&text).len();
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap();
        let count = std::sync::atomic::AtomicUsize::new(0);
        pool.install(|| {
            let mut reader = Reader::new(Cursor::new(text));
            reader.read_header().unwrap();
            reader
                .par_for_each_chunk_on_pool(&pool, 1, |chunk| {
                    count.fetch_add(chunk.records().count(), Ordering::Relaxed);
                    Ok(())
                })
                .unwrap();
        });
        assert_eq!(count.into_inner(), expected);
    }
}
