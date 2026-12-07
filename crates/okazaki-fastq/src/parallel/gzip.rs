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
use crate::scan::{FastqSyncScanner, is_blank_tail, scan_fastq_chunk};

/// Maximum bytes kept from the start of an aligned chunk to diagnose malformed seams.
const SYNC_HEAD_PREVIEW: usize = 4096;

struct GzFastqChunkState {
    aligned: bool,
    lead_in: Vec<u8>,
    sync: FastqSyncScanner,
    sync_head: Vec<u8>,
    carry: Vec<u8>,
    slab_buf: Vec<u8>,
    spans_scratch: Vec<FastqSpan>,
    seam_spans_scratch: Vec<FastqSpan>,
}

struct GzFastqSink<'a, F> {
    f: &'a F,
    max_record_bytes: usize,
}

impl<F> okazaki_bgzf::parallel_gz::ParallelGzSink<GzFastqChunkState> for GzFastqSink<'_, F>
where
    F: Fn(&ZeroCopyBatch) -> io::Result<()> + Sync,
{
    fn init_chunk(&self, _chunk_idx: usize, starts_at_file_origin: bool) -> GzFastqChunkState {
        GzFastqChunkState {
            aligned: starts_at_file_origin,
            lead_in: Vec::new(),
            sync: FastqSyncScanner::default(),
            sync_head: Vec::new(),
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
            if let Some(off) = st.sync.scan(&st.lead_in) {
                st.aligned = true;
                let tail = st.lead_in[off..].to_vec();
                st.sync_head = tail[..tail.len().min(SYNC_HEAD_PREVIEW)].to_vec();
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
                return Ok(());
            }
            return Err(ParseError::new(ParseErrorKind::BlankLine, None, None, None).into());
        }

        if !st.carry.is_empty() {
            match complete_seam_record(&mut st.carry, slice) {
                Some(used) => {
                    start_in_slab = used;
                    seam_data = std::mem::take(&mut st.carry);
                    if seam_data.len() > self.max_record_bytes {
                        return Err(ParseError::new(
                            ParseErrorKind::RecordTooLarge,
                            None,
                            None,
                            None,
                        )
                        .into());
                    }
                    let c = scan_fastq_chunk(&seam_data, &mut st.seam_spans_scratch, false)
                        .map_err(|e| e.at(None))?;
                    if c < seam_data.len() {
                        st.carry.extend_from_slice(&seam_data[c..]);
                    }
                },
                None => {
                    if st.carry.len().saturating_add(slice.len()) > self.max_record_bytes {
                        return Err(ParseError::new(
                            ParseErrorKind::RecordTooLarge,
                            None,
                            None,
                            None,
                        )
                        .into());
                    }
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
            let tail = &slice[tail_start..];
            if st.carry.len().saturating_add(tail.len()) > self.max_record_bytes {
                return Err(
                    ParseError::new(ParseErrorKind::RecordTooLarge, None, None, None).into(),
                );
            }
            st.carry.extend_from_slice(tail);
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
        let sink = GzFastqSink {
            f,
            max_record_bytes: u32::MAX as usize,
        };
        let mut prev_trailing_carry: Vec<u8> = Vec::new();
        // Seam records are parsed and handed to `f` on `pool` without blocking the decoder's
        // coordinating thread. The first error (or panic) of a seam job sets `aborted` after
        // recording the error so in-flight seam jobs short-circuit and decoding stops at the next
        // seam, and the first error is returned once every seam job has finished.
        let aborted = AtomicBool::new(false);
        let seam_error: Mutex<Option<io::Error>> = Mutex::new(None);
        let seam_panic: Mutex<Option<Box<dyn Any + Send>>> = Mutex::new(None);

        let result = pool.in_place_scope(|scope| {
            okazaki_bgzf::parallel_gz::decompress_file_parallel_streaming_with_config(
                path,
                pool,
                &self.parallel_gz_config,
                &sink,
                |seam_results, is_last_window| {
                    if aborted.load(Ordering::Acquire) {
                        return Err(io::Error::other("FASTQ seam processing aborted"));
                    }
                    // Each seam is `previous chunk's trailing partial record + lead_in` and must
                    // consist of whole records.
                    let mut seam_batches: Vec<(Vec<u8>, bool, Vec<u8>)> =
                        Vec::with_capacity(seam_results.len());
                    for state in seam_results {
                        let mut combined = std::mem::take(&mut prev_trailing_carry);
                        combined.extend_from_slice(&state.lead_in);
                        if state.aligned {
                            seam_batches.push((combined, false, state.sync_head));
                            prev_trailing_carry = state.carry;
                        } else {
                            // No record start was found in this chunk; it joins the next seam.
                            combined.extend_from_slice(&state.carry);
                            prev_trailing_carry = combined;
                        }
                    }
                    if is_last_window && !prev_trailing_carry.is_empty() {
                        seam_batches.push((
                            std::mem::take(&mut prev_trailing_carry),
                            true,
                            Vec::new(),
                        ));
                    }

                    for (seam_buf, is_eof, next_head) in seam_batches {
                        if seam_buf.is_empty() {
                            continue;
                        }
                        let (aborted, seam_error, seam_panic) =
                            (&aborted, &seam_error, &seam_panic);
                        scope.spawn(move |_| {
                            if aborted.load(Ordering::Acquire) {
                                return;
                            }
                            let r = std::panic::catch_unwind(AssertUnwindSafe(|| {
                                parse_seam(seam_buf, is_eof, &next_head, f)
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
                            aborted.store(true, Ordering::Release);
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
fn parse_seam<F>(seam_buf: Vec<u8>, is_eof: bool, next_head: &[u8], f: &F) -> io::Result<()>
where
    F: Fn(&ZeroCopyBatch) -> io::Result<()>,
{
    if seam_buf.len() > u32::MAX as usize {
        return Err(ParseError::new(ParseErrorKind::RecordTooLarge, None, None, None).into());
    }
    let mut spans = Vec::with_capacity(256);
    let consumed = scan_fastq_chunk(&seam_buf, &mut spans, is_eof).map_err(|e| e.at(None))?;
    if consumed != seam_buf.len() {
        let tail = &seam_buf[consumed..];
        if is_blank_tail(tail) {
            return Err(ParseError::new(ParseErrorKind::BlankLine, None, None, None).into());
        }
        // Re-scan the incomplete tail with the leading bytes of the following aligned chunk
        // (starting at `@`) so the caller receives a `ParseError` with the exact kind.
        let suffix = if next_head.is_empty() {
            &b"@"[..]
        } else {
            next_head
        };
        let mut probe = Vec::with_capacity(tail.len() + suffix.len());
        probe.extend_from_slice(tail);
        probe.extend_from_slice(suffix);
        let mut probe_spans = Vec::new();
        scan_fastq_chunk(&probe, &mut probe_spans, true).map_err(|e| e.at(None))?;
        return Err(ParseError::new(ParseErrorKind::Truncated, None, None, None).into());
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

#[cfg(test)]
mod tests {
    use okazaki_bgzf::parallel_gz::ParallelGzSink;

    use super::*;

    #[test]
    fn gzip_sink_rejects_oversized_carried_records() {
        let cb = |_: &ZeroCopyBatch| Ok(());
        let sink = GzFastqSink {
            f: &cb,
            max_record_bytes: 32,
        };
        let mut st = sink.init_chunk(0, true);
        sink.on_slab(&mut st, b"@r1\nAAAAAAAAAAAAAAAA").unwrap();
        let err = sink
            .on_slab(&mut st, b"AAAAAAAAAAAAAAAAAAAAAAAA")
            .unwrap_err();
        let pe = ParseError::from_io_error(&err).expect("ParseError payload");
        assert_eq!(pe.kind(), ParseErrorKind::RecordTooLarge);

        // Record completing past the limit on a seam (20 + 14 = 34 > 32).
        let mut st = sink.init_chunk(0, true);
        sink.on_slab(&mut st, b"@r1\nAAAAAAAAAAAAA\n+\n").unwrap();
        let err = sink.on_slab(&mut st, b"IIIIIIIIIIIII\n").unwrap_err();
        let pe = ParseError::from_io_error(&err).expect("ParseError payload");
        assert_eq!(pe.kind(), ParseErrorKind::RecordTooLarge);
    }

    #[test]
    fn parse_seam_preserves_parse_error_payload_on_non_eof_mismatch() {
        let noop = |_: &ZeroCopyBatch| Ok(());

        // Blank lines before the next chunk's records -> BlankLine.
        let err = parse_seam(
            b"@r1\nACGT\n+\nIIII\n\n".to_vec(),
            false,
            b"@r2\nACGT\n+\nIIII\n",
            &noop,
        )
        .unwrap_err();
        let pe = ParseError::from_io_error(&err).expect("ParseError payload");
        assert_eq!(pe.kind(), ParseErrorKind::BlankLine);

        // Two-line record immediately followed by next chunk's `@` -> InvalidSeparator.
        let err = parse_seam(
            b"@r1\nACGT\n+\nIIII\n@r2\nACGT\n".to_vec(),
            false,
            b"@r3\nACGT\n+\nIIII\n",
            &noop,
        )
        .unwrap_err();
        let pe = ParseError::from_io_error(&err).expect("ParseError payload");
        assert_eq!(pe.kind(), ParseErrorKind::InvalidSeparator { found: b'@' });
        assert_eq!(pe.name(), Some(&b"r2"[..]));

        // Quality line missing trailing newline before next chunk -> LengthMismatch.
        let err = parse_seam(
            b"@r1\nACGT\n+\nIII".to_vec(),
            false,
            b"@r2\nACGT\n+\nIIII\n",
            &noop,
        )
        .unwrap_err();
        let pe = ParseError::from_io_error(&err).expect("ParseError payload");
        assert_eq!(
            pe.kind(),
            ParseErrorKind::LengthMismatch {
                sequence: 4,
                quality: 6
            }
        );
        assert_eq!(pe.name(), Some(&b"r1"[..]));
    }
}
