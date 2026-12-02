//! Plain gzip input: speculative parallel inflate with record seams joined across chunks, and the
//! sequential fallback.

use std::any::Any;
use std::io::{self, BufReader};
use std::panic::AssertUnwindSafe;
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};

use super::dispatch::complete_seam_record;
use super::{BatchBacking, PARALLEL_GZ_MIN_THREADS, ParallelReader, ZeroCopyBatch};
use crate::error::{ParseError, ParseErrorKind};
use crate::reader::COMPRESSED_INPUT_BUF;
use crate::record::FastqSpan;
use crate::scan::{find_fastq_sync_offset, is_blank_tail, scan_fastq_chunk};

struct GzFastqChunkState {
    aligned: bool,
    lead_in: Vec<u8>,
    carry: Vec<u8>,
    slab_buf: Vec<u8>,
    spans_scratch: Vec<FastqSpan>,
    seam_spans_scratch: Vec<FastqSpan>,
}

struct GzFastqSink<'a, F> {
    f: &'a F,
}

impl<F> okazaki_bgzf::parallel_gz::ParallelGzSink<GzFastqChunkState> for GzFastqSink<'_, F>
where
    F: Fn(&ZeroCopyBatch) -> io::Result<()> + Sync,
{
    fn init_chunk(&self, _chunk_idx: usize, starts_at_file_origin: bool) -> GzFastqChunkState {
        GzFastqChunkState {
            aligned: starts_at_file_origin,
            lead_in: Vec::new(),
            carry: Vec::with_capacity(64 * 1024),
            slab_buf: Vec::with_capacity(1 << 20),
            spans_scratch: Vec::with_capacity(256),
            seam_spans_scratch: Vec::with_capacity(4),
        }
    }

    fn on_slab(&self, st: &mut GzFastqChunkState, slab: &[u8]) -> io::Result<()> {
        if slab.is_empty() {
            return Ok(());
        }

        let slice: &[u8] = if !st.aligned {
            st.lead_in.extend_from_slice(slab);
            if let Some(off) = find_fastq_sync_offset(&st.lead_in) {
                st.aligned = true;
                let tail = st.lead_in[off..].to_vec();
                st.lead_in.truncate(off);
                return self.on_slab(st, &tail);
            }
            return Ok(());
        } else {
            slab
        };

        let mut start_in_slab = 0usize;
        let mut seam_data = Vec::new();
        st.seam_spans_scratch.clear();

        if st.carry.first().is_some_and(|&b| b != b'@') {
            // Trailing blank lines are valid only if nothing but blank lines follows.
            if is_blank_tail(slice) {
                st.carry.extend_from_slice(slice);
                return Ok(());
            }
            return Err(ParseError::new(ParseErrorKind::BlankLine, None, None, None).into());
        }

        if !st.carry.is_empty() {
            match complete_seam_record(&mut st.carry, slice) {
                Some(used) => {
                    start_in_slab = used;
                    seam_data = std::mem::take(&mut st.carry);
                    let c = scan_fastq_chunk(&seam_data, &mut st.seam_spans_scratch, false)
                        .map_err(|e| e.at(None))?;
                    if c < seam_data.len() {
                        st.carry.extend_from_slice(&seam_data[c..]);
                    }
                },
                None => {
                    st.carry.extend_from_slice(slice);
                    return Ok(());
                },
            }
        }

        st.spans_scratch.clear();
        let sub = &slice[start_in_slab..];
        let consumed =
            scan_fastq_chunk(sub, &mut st.spans_scratch, false).map_err(|e| e.at(None))?;
        let tail_start = start_in_slab + consumed;
        if tail_start < slice.len() {
            st.carry.extend_from_slice(&slice[tail_start..]);
        }

        if st.seam_spans_scratch.is_empty() && st.spans_scratch.is_empty() {
            return Ok(());
        }

        let backing = if st.spans_scratch.is_empty() {
            None
        } else {
            st.slab_buf.clear();
            st.slab_buf.extend_from_slice(&sub[..consumed]);
            Some(BatchBacking::BorrowedCopy(std::mem::take(&mut st.slab_buf)))
        };

        let mut batch = ZeroCopyBatch {
            seam_data,
            seam_spans: std::mem::take(&mut st.seam_spans_scratch),
            backing,
            backing_spans: std::mem::take(&mut st.spans_scratch),
        };
        let res = (self.f)(&batch);
        st.seam_spans_scratch = batch.seam_spans;
        st.spans_scratch = batch.backing_spans;
        if let Some(BatchBacking::BorrowedCopy(ref mut v)) = batch.backing {
            st.slab_buf = std::mem::take(v);
        }
        res
    }
}

impl ParallelReader {
    pub(super) fn par_for_each_gzip<F>(&self, pool: &Arc<rayon::ThreadPool>, f: F) -> io::Result<()>
    where
        F: Fn(&ZeroCopyBatch) -> io::Result<()> + Sync,
    {
        // Speculative parallel inflate on the pool (seekable files only). `f_called` records
        // whether any batch reached `f`; a sequential fallback is only legal before that.
        let f_called = AtomicBool::new(false);
        let tracked = |batch: &ZeroCopyBatch| {
            f_called.store(true, Ordering::Relaxed);
            f(batch)
        };
        if let (true, Some(path)) = (
            self.regular && pool.current_num_threads() >= PARALLEL_GZ_MIN_THREADS,
            &self.path,
        ) {
            if self.par_for_each_gzip_parallel(path, pool, &tracked)? {
                return Ok(());
            }
            if f_called.load(Ordering::Relaxed) {
                return Err(io::Error::other(
                    "parallel gzip decoder declined after delivering records",
                ));
            }
        }

        // Sequential inflate on an I/O thread with parallel parsing: small pools, small files,
        // inputs without split points, and non-seekable streams.
        let file = BufReader::with_capacity(COMPRESSED_INPUT_BUF, self.raw_stream()?);
        let dec = okazaki_bgzf::gz::Reader::new(file);
        self.par_for_each_slab_reader(dec, pool, |_, batch| f(batch), |_| true)
    }

    /// Runs the parallel plain-gzip path. Returns `Ok(false)` if it declined before calling `f`.
    fn par_for_each_gzip_parallel<F>(
        &self,
        path: &Path,
        pool: &Arc<rayon::ThreadPool>,
        f: &F,
    ) -> io::Result<bool>
    where
        F: Fn(&ZeroCopyBatch) -> io::Result<()> + Sync,
    {
        let sink = GzFastqSink { f };
        let mut prev_trailing_carry: Vec<u8> = Vec::new();
        // Seam records are parsed and handed to `f` on `pool` without blocking the decoder's
        // coordinating thread. The first error (or panic) of a seam job stops decoding at the
        // next seam and is returned once every seam job has finished.
        let seam_error: Mutex<Option<io::Error>> = Mutex::new(None);
        let seam_panic: Mutex<Option<Box<dyn Any + Send>>> = Mutex::new(None);

        let result = pool.in_place_scope(|scope| {
            okazaki_bgzf::parallel_gz::decompress_file_parallel_streaming_with_config(
                path,
                pool,
                &self.parallel_gz_config,
                &sink,
                |seam_results, is_last_window| {
                    if let Some(e) = seam_error.lock().ok().and_then(|mut e| e.take()) {
                        return Err(e);
                    }
                    // Each seam is `previous chunk's trailing partial record + lead_in` and must
                    // consist of whole records.
                    let mut seam_batches: Vec<(Vec<u8>, bool)> =
                        Vec::with_capacity(seam_results.len());
                    for state in seam_results {
                        let mut combined = std::mem::take(&mut prev_trailing_carry);
                        combined.extend_from_slice(&state.lead_in);
                        if state.aligned {
                            seam_batches.push((combined, false));
                            prev_trailing_carry = state.carry;
                        } else {
                            // No record start was found in this chunk; it joins the next seam.
                            combined.extend_from_slice(&state.carry);
                            prev_trailing_carry = combined;
                        }
                    }
                    if is_last_window && !prev_trailing_carry.is_empty() {
                        seam_batches.push((std::mem::take(&mut prev_trailing_carry), true));
                    }

                    for (seam_buf, is_eof) in seam_batches {
                        if seam_buf.is_empty() {
                            continue;
                        }
                        let (seam_error, seam_panic) = (&seam_error, &seam_panic);
                        scope.spawn(move |_| {
                            if seam_error.lock().map_or(true, |e| e.is_some()) {
                                return;
                            }
                            let r = std::panic::catch_unwind(AssertUnwindSafe(|| {
                                parse_seam(seam_buf, is_eof, f)
                            }));
                            let e = match r {
                                Ok(Ok(())) => return,
                                Ok(Err(e)) => e,
                                Err(payload) => {
                                    if let Ok(mut p) = seam_panic.lock() {
                                        p.get_or_insert(payload);
                                    }
                                    io::Error::other("FASTQ batch callback panicked")
                                },
                            };
                            if let Ok(mut slot) = seam_error.lock() {
                                slot.get_or_insert(e);
                            }
                        });
                    }
                    Ok(())
                },
            )
        });
        if let Some(payload) = seam_panic.into_inner().ok().flatten() {
            std::panic::resume_unwind(payload);
        }
        match seam_error.into_inner().ok().flatten() {
            Some(e) => Err(e),
            None => result,
        }
    }
}

/// Parses one seam buffer, which must consist of whole records, and hands its records to `f`.
fn parse_seam<F>(seam_buf: Vec<u8>, is_eof: bool, f: &F) -> io::Result<()>
where
    F: Fn(&ZeroCopyBatch) -> io::Result<()>,
{
    let mut spans = Vec::with_capacity(256);
    let consumed = scan_fastq_chunk(&seam_buf, &mut spans, is_eof).map_err(|e| e.at(None))?;
    if consumed != seam_buf.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "FASTQ parallel gzip seam verification mismatch (consumed {consumed} != {})",
                seam_buf.len()
            ),
        ));
    }
    if spans.is_empty() {
        return Ok(());
    }
    let batch = ZeroCopyBatch {
        seam_data: seam_buf,
        seam_spans: spans,
        backing: None,
        backing_spans: Vec::new(),
    };
    f(&batch)
}
