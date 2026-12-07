//! Multithreaded CRAM writer ([`MultithreadedWriter`]).
//!
//! Records are grouped into slices and containers on the calling thread using the same layout
//! rules as [`Writer`](crate::Writer). Completed containers are encoded and their blocks
//! compressed in parallel on a Rayon thread pool using a shared [`SyncReferenceSource`], and a
//! dedicated writer thread writes serialized containers in strict stream order while building an
//! exact [`crai::Index`].

use std::collections::HashMap;
use std::fmt;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::num::NonZeroUsize;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::thread::{self, JoinHandle};

use crossbeam_channel::{Receiver, Sender};
use okazaki_bam as bam;
use okazaki_sam as sam;
use okazaki_sam::Header;

use crate::codecs::Encoder;
use crate::crai;
use crate::mt_reader::{build_worker_pool, recv_maybe_helping, spawn_named};
use crate::record::Record;
use crate::reference::SyncReferenceSource;
use crate::slice::ReferenceAccess;
use crate::writer::blocks::{
    EOF_CONTAINER, SerializedContainer, encode_file_header, serialize_container,
};
use crate::writer::records::ContainerEncoder;
use crate::writer::{PendingSlice, ReferenceMode, SliceAccumulator, Version, WriterBuilder};

/// Number of containers encoded ahead of the codec choices they start from: container `n` uses
/// the choices learned from containers `0..n - LEARN_LAG`, applied in stream order. Being fixed,
/// it keeps the output independent of scheduling and pool size.
const LEARN_LAG: u64 = 32;

/// Every container whose sequence number is a multiple of this tries every candidate codec for
/// every block.
const RETRY_PERIOD: u64 = 32;

/// Codecs chosen by one container's full trials, as `(content ID, codec)` in block order.
type LearnedUpdates = Vec<(i32, Encoder)>;

enum WriterMsg {
    Container(u64, io::Result<(SerializedContainer, LearnedUpdates)>),
    Finish(u64),
    Abort,
}

struct WriterSetup {
    version: Version,
    mode: ReferenceMode,
    read_names: bool,
    reference: Option<Arc<dyn SyncReferenceSource>>,
    candidates: Arc<[Encoder]>,
    worker_count: NonZeroUsize,
    rayon_pool: Option<Arc<rayon::ThreadPool>>,
}

type WriterThreadResult<W> = io::Result<(W, Vec<crai::Record>)>;

struct WriterPipeline<W> {
    pool: Arc<rayon::ThreadPool>,
    encoder: Arc<ContainerEncoder>,
    reference: Option<Arc<dyn SyncReferenceSource>>,
    candidates: Arc<[Encoder]>,
    learned: Arc<HashMap<i32, Encoder>>,
    learned_applied: u64,
    learned_rx: Receiver<LearnedUpdates>,
    permits_rx: Receiver<()>,
    done_tx: Option<Sender<WriterMsg>>,
    finished_rx: Receiver<()>,
    aborted: Arc<AtomicBool>,
    next_seq: u64,
    writer_handle: Option<JoinHandle<WriterThreadResult<W>>>,
}

impl<W: Write + Send + 'static> WriterPipeline<W> {
    #[allow(clippy::too_many_arguments)]
    /// Starts the writer thread. It writes nothing until the output and its current position
    /// are sent through the returned sender; it exits if the sender is dropped first.
    fn start(
        pool: Arc<rayon::ThreadPool>,
        encoder: Arc<ContainerEncoder>,
        reference: Option<Arc<dyn SyncReferenceSource>>,
        candidates: Arc<[Encoder]>,
    ) -> io::Result<(Self, Sender<(W, u64)>)> {
        let concurrency = pool.current_num_threads().max(1);
        let inflight = (concurrency * 2 + 2).max(4);
        let (permits_tx, permits_rx) = crossbeam_channel::bounded::<()>(inflight);
        for _ in 0..inflight {
            let _ = permits_tx.send(());
        }
        // Capacity holds all in-flight containers plus Finish and Abort signals so Rayon tasks and
        // teardown paths never block on `done_tx.send`.
        let (done_tx, done_rx) = crossbeam_channel::bounded::<WriterMsg>(inflight + 2);
        let (finished_tx, finished_rx) = crossbeam_channel::bounded::<()>(1);
        let aborted = Arc::new(AtomicBool::new(false));
        let writer_aborted = Arc::clone(&aborted);
        let ring_cap = (inflight + 2).next_power_of_two();

        let (output_tx, output_rx) = crossbeam_channel::bounded::<(W, u64)>(1);
        let (learned_tx, learned_rx) = crossbeam_channel::unbounded::<LearnedUpdates>();
        let writer_handle = spawn_named("okazaki-cram-wio", move || {
            let Ok((mut inner, mut position)) = output_rx.recv() else {
                drop(permits_tx);
                let _ = finished_tx.send(());
                return Err(io::Error::other("the CRAM writer was not started"));
            };
            let mut pending: Vec<Option<io::Result<(SerializedContainer, LearnedUpdates)>>> =
                (0..ring_cap).map(|_| None).collect();
            let mask = ring_cap - 1;
            let mut next_seq = 0u64;
            let mut finish_seq: Option<u64> = None;
            let mut index = Vec::new();

            let result: io::Result<(W, Vec<crai::Record>)> = loop {
                let mut write_err: Option<io::Error> = None;
                while let Some(res) = pending[(next_seq as usize) & mask].take() {
                    match res {
                        Ok((serialized, updates)) => {
                            let container_offset = position;
                            for slice in serialized.slices {
                                for span in slice.spans {
                                    index.push(crai::Record {
                                        reference_id: span.reference_id,
                                        alignment_start: span.alignment_start,
                                        alignment_span: span.alignment_span,
                                        container_offset,
                                        slice_offset: slice.landmark,
                                        slice_size: slice.size,
                                    });
                                }
                            }
                            if let Err(e) = inner.write_all(&serialized.bytes) {
                                writer_aborted.store(true, Ordering::Relaxed);
                                write_err = Some(e);
                                break;
                            }
                            position += serialized.bytes.len() as u64;
                            next_seq += 1;
                            let _ = learned_tx.send(updates);
                            let _ = permits_tx.try_send(());
                        },
                        Err(e) => {
                            writer_aborted.store(true, Ordering::Relaxed);
                            write_err = Some(e);
                            break;
                        },
                    }
                }
                if let Some(e) = write_err {
                    break Err(e);
                }
                if finish_seq == Some(next_seq) {
                    if let Err(e) = inner.write_all(&EOF_CONTAINER).and_then(|()| inner.flush()) {
                        writer_aborted.store(true, Ordering::Relaxed);
                        break Err(e);
                    }
                    break Ok((inner, index));
                }

                match done_rx.recv() {
                    Ok(WriterMsg::Container(seq, res)) => {
                        let idx = (seq as usize) & mask;
                        debug_assert!(pending[idx].is_none());
                        pending[idx] = Some(res);
                    },
                    Ok(WriterMsg::Finish(total)) => {
                        finish_seq = Some(total);
                    },
                    Ok(WriterMsg::Abort) => {
                        writer_aborted.store(true, Ordering::Relaxed);
                        break Err(io::Error::other("CRAM writer aborted"));
                    },
                    Err(_) => {
                        writer_aborted.store(true, Ordering::Relaxed);
                        break Err(io::Error::other(
                            "CRAM writer pipeline disconnected unexpectedly",
                        ));
                    },
                }
            };

            drop(permits_tx);
            let _ = finished_tx.send(());
            result
        })?;

        let pipeline = Self {
            pool,
            encoder,
            reference,
            candidates,
            learned: Arc::new(HashMap::new()),
            learned_applied: 0,
            learned_rx,
            permits_rx,
            done_tx: Some(done_tx),
            finished_rx,
            aborted,
            next_seq: 0,
            writer_handle: Some(writer_handle),
        };
        Ok((pipeline, output_tx))
    }
}

impl<W> WriterPipeline<W> {
    fn dispatch(&mut self, slices: Vec<PendingSlice>, start_counter: i64) -> io::Result<()> {
        if self.aborted.load(Ordering::Relaxed) {
            return Err(io::Error::other("CRAM writer failed"));
        }
        recv_maybe_helping(&self.permits_rx).map_err(|_| io::Error::other("CRAM writer failed"))?;
        if self.aborted.load(Ordering::Relaxed) {
            return Err(io::Error::other("CRAM writer failed"));
        }
        let seq = self.next_seq;
        while self.learned_applied < seq.saturating_sub(LEARN_LAG) {
            let updates = recv_maybe_helping(&self.learned_rx)
                .map_err(|_| io::Error::other("CRAM writer failed"))?;
            let learned = Arc::make_mut(&mut self.learned);
            for (id, encoder) in updates {
                learned.insert(id, encoder);
            }
            self.learned_applied += 1;
        }
        let learned = (!seq.is_multiple_of(RETRY_PERIOD)).then(|| Arc::clone(&self.learned));
        self.next_seq += 1;
        let tx = self
            .done_tx
            .as_ref()
            .expect("done_tx present before finish")
            .clone();
        let ab = Arc::clone(&self.aborted);
        let encoder = Arc::clone(&self.encoder);
        let reference = self.reference.clone();
        let candidates = Arc::clone(&self.candidates);

        self.pool.spawn(move || {
            if ab.load(Ordering::Relaxed) {
                return;
            }
            let res = catch_unwind(AssertUnwindSafe(|| {
                let groups: Vec<(&[Record], bool)> = slices
                    .iter()
                    .map(|s| (s.records.as_slice(), s.multi))
                    .collect();
                let ref_access = reference.as_deref().map(ReferenceAccess::Shared);
                let none = HashMap::new();
                let (encoded, updates) = encoder.encode_parallel(
                    ref_access,
                    &groups,
                    start_counter,
                    &candidates,
                    learned.as_deref().unwrap_or(&none),
                )?;
                Ok((serialize_container(encoded, start_counter)?, updates))
            }))
            .unwrap_or_else(|_| Err(io::Error::other("CRAM encode worker panicked")));
            let _ = tx.send(WriterMsg::Container(seq, res));
        });
        Ok(())
    }

    fn finish_and_join(mut self, abort: bool) -> io::Result<(W, Vec<crai::Record>)> {
        if let Some(tx) = self.done_tx.take() {
            let msg = if abort {
                self.aborted.store(true, Ordering::Relaxed);
                WriterMsg::Abort
            } else {
                WriterMsg::Finish(self.next_seq)
            };
            let _ = tx.send(msg);
        }
        let _ = recv_maybe_helping(&self.finished_rx);
        match self.writer_handle.take() {
            Some(handle) => handle
                .join()
                .unwrap_or_else(|_| Err(io::Error::other("CRAM writer thread panicked"))),
            None => Err(io::Error::other("CRAM writer already finished")),
        }
    }
}

/// Multithreaded CRAM 3.0 and 3.1 writer.
///
/// Call [`write_header`](Self::write_header) once, then write records with
/// [`write_record`](Self::write_record), [`write_bam_record`](Self::write_bam_record), or
/// [`write_sam_record`](Self::write_sam_record). Containers and their external blocks are encoded
/// and compressed in parallel on a Rayon thread pool, and written to `W` in strict stream order
/// while building an exact [`crai::Index`].
///
/// The output bytes are the same on every run and for every pool size. They can differ from
/// [`Writer`](crate::Writer)'s output for the same records, because a container chooses codecs
/// from what containers a fixed distance earlier learned; the decoded records are the same.
///
/// Call [`finish`](Self::finish) or [`finish_with_index`](Self::finish_with_index) to flush
/// remaining records, write the end-of-file container, and observe any encoding or I/O error.
/// Dropping without finishing still finishes cleanly unless the thread is panicking or an earlier
/// error occurred, in which case teardown aborts without writing the end-of-file container.
pub struct MultithreadedWriter<W> {
    inner: Option<W>,
    header: Header,
    setup: Option<WriterSetup>,
    pipeline: Option<WriterPipeline<W>>,
    accumulator: SliceAccumulator,
    record_counter: i64,
    multi_reference: bool,
}

impl<W> fmt::Debug for MultithreadedWriter<W> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("MultithreadedWriter")
            .field("records_dispatched", &self.record_counter)
            .field("buffered_records", &self.accumulator.buffered_records())
            .field("started", &self.pipeline.is_some())
            .finish_non_exhaustive()
    }
}

impl MultithreadedWriter<BufWriter<File>> {
    /// Creates (or truncates) a CRAM file at `path` for multithreaded writing with default
    /// settings; see [`WriterBuilder`].
    ///
    /// # Errors
    ///
    /// Returns any error from creating the file.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        WriterBuilder::default().build_multithreaded_from_path(path)
    }
}

impl<W: Write + Send + 'static> MultithreadedWriter<W> {
    /// Creates a multithreaded CRAM writer over `inner` with default settings and no reference.
    ///
    /// Call [`write_header`](Self::write_header) before writing records.
    #[must_use]
    pub fn new(inner: W) -> Self {
        WriterBuilder::default()
            .build_multithreaded_from_writer(inner)
            .expect("the default CRAM writer settings are valid")
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn from_parts(
        inner: W,
        version: Version,
        mode: ReferenceMode,
        read_names: bool,
        reference: Option<Arc<dyn SyncReferenceSource>>,
        candidates: Vec<Encoder>,
        records_per_slice: usize,
        bases_per_slice: usize,
        slices_per_container: usize,
        worker_count: NonZeroUsize,
        rayon_pool: Option<Arc<rayon::ThreadPool>>,
    ) -> Self {
        Self {
            inner: Some(inner),
            header: Header::new(),
            setup: Some(WriterSetup {
                version,
                mode,
                read_names,
                reference: if mode == ReferenceMode::None {
                    None
                } else {
                    reference
                },
                candidates: Arc::from(candidates),
                worker_count,
                rayon_pool,
            }),
            pipeline: None,
            accumulator: SliceAccumulator::new(
                records_per_slice,
                bases_per_slice,
                slices_per_container,
            ),
            record_counter: 0,
            multi_reference: mode != ReferenceMode::Embedded,
        }
    }

    /// Writes the file definition and the SAM header container, and starts the background writer
    /// pipeline.
    ///
    /// Call this once before writing records.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the header has already been written or is too
    /// large, and any write, pool-creation or thread-creation error. After such an error the
    /// header counts as not written, so the call can be repeated; a failed write may already have
    /// passed part of the header to `W`.
    pub fn write_header(&mut self, header: &Header) -> io::Result<()> {
        let setup = self.setup.take().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "the CRAM header has already been written",
            )
        })?;
        let header_bytes = match encode_file_header(setup.version, header) {
            Ok(bytes) => bytes,
            Err(e) => {
                self.setup = Some(setup);
                return Err(e);
            },
        };
        let pool = match &setup.rayon_pool {
            Some(pool) => Ok(Arc::clone(pool)),
            None => build_worker_pool(setup.worker_count.get(), "okazaki-cram-w"),
        };
        let encoder = Arc::new(ContainerEncoder::new(
            Arc::new(header.clone()),
            setup.mode,
            setup.read_names,
        ));
        let started = pool.and_then(|pool| {
            WriterPipeline::start(
                pool,
                encoder,
                setup.reference.clone(),
                Arc::clone(&setup.candidates),
            )
        });
        let (pipeline, output_tx) = match started {
            Ok(started) => started,
            Err(e) => {
                self.setup = Some(setup);
                return Err(e);
            },
        };
        let Some(mut inner) = self.inner.take() else {
            self.setup = Some(setup);
            return Err(io::Error::other("the CRAM output is not available"));
        };
        // On error the pipeline is dropped with `output_tx`, which ends its thread.
        if let Err(e) = inner.write_all(&header_bytes) {
            self.inner = Some(inner);
            self.setup = Some(setup);
            return Err(e);
        }
        if let Err(e) = output_tx.send((inner, header_bytes.len() as u64)) {
            self.inner = Some(e.into_inner().0);
            return Err(io::Error::other(
                "the CRAM writer thread exited before it started",
            ));
        }
        self.header = header.clone();
        self.pipeline = Some(pipeline);
        Ok(())
    }

    /// Returns the SAM header written by [`write_header`](Self::write_header) (empty before).
    pub fn header(&self) -> &Header {
        &self.header
    }

    /// Buffers a record for parallel encoding and writing; see
    /// [`Writer::write_record`](crate::Writer::write_record).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if the header has not been written or the record
    /// names a reference id outside the header, and an error if an earlier background encoding or
    /// write failed (the original error is returned by [`finish`](Self::finish)).
    pub fn write_record(&mut self, record: &Record) -> io::Result<()> {
        self.push(record.clone())
    }

    /// Buffers a BAM record for parallel encoding and writing; see
    /// [`Writer::write_bam_record`](crate::Writer::write_bam_record).
    ///
    /// # Errors
    ///
    /// As for [`write_record`](Self::write_record), and [`io::ErrorKind::InvalidData`] for a
    /// malformed BAM record.
    pub fn write_bam_record(&mut self, record: bam::RecordRef<'_>) -> io::Result<()> {
        self.push(Record::from_bam_record(record)?)
    }

    /// Buffers a SAM record for parallel encoding and writing; see
    /// [`Writer::write_sam_record`](crate::Writer::write_sam_record).
    ///
    /// # Errors
    ///
    /// As for [`write_record`](Self::write_record), and [`io::ErrorKind::InvalidInput`] for a
    /// reference name missing from the header.
    pub fn write_sam_record(&mut self, record: &sam::Record) -> io::Result<()> {
        let record = Record::from_sam_record(record, &self.header)?;
        self.push(record)
    }

    fn push(&mut self, record: Record) -> io::Result<()> {
        if self.pipeline.is_none() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "the CRAM header has not been written (call MultithreadedWriter::write_header first)",
            ));
        }
        if let Some(id) = record.reference_id
            && id >= self.header.references().len()
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("reference id {id} is not in the header"),
            ));
        }
        if let Some(slices) = self.accumulator.push(record, self.multi_reference) {
            self.dispatch_slices(slices)?;
        }
        Ok(())
    }

    fn dispatch_slices(&mut self, slices: Vec<PendingSlice>) -> io::Result<()> {
        let count: i64 = slices.iter().map(|s| s.records.len() as i64).sum();
        let start_counter = self.record_counter;
        self.record_counter += count;
        let pipeline = self.pipeline.as_mut().expect("pipeline started");
        pipeline.dispatch(slices, start_counter)
    }

    /// Flushes remaining buffered records, waits for all worker tasks to finish, writes the
    /// end-of-file container, flushes, and returns the inner writer.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidInput`] if [`write_header`](Self::write_header) has not
    /// been called, and the first encoding, reference, or write error encountered.
    pub fn finish(self) -> io::Result<W> {
        self.finish_with_index().map(|(inner, _)| inner)
    }

    /// Flushes remaining buffered records, writes the end-of-file container, and returns the
    /// inner writer together with the exact [`crai::Index`] of the written file.
    ///
    /// # Errors
    ///
    /// As for [`finish`](Self::finish).
    pub fn finish_with_index(mut self) -> io::Result<(W, crai::Index)> {
        if self.pipeline.is_none() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "the CRAM header has not been written (call MultithreadedWriter::write_header first)",
            ));
        }
        if let Some(slices) = self.accumulator.finish() {
            let _ = self.dispatch_slices(slices);
        }
        let pipeline = self.pipeline.take().expect("pipeline started");
        let (inner, records) = pipeline.finish_and_join(false)?;
        Ok((inner, crai::Index::from_records(records)))
    }
}

impl<W> Drop for MultithreadedWriter<W> {
    fn drop(&mut self) {
        let Some(mut pipeline) = self.pipeline.take() else {
            return;
        };
        let abort = thread::panicking() || pipeline.aborted.load(Ordering::Relaxed);
        if !abort && let Some(slices) = self.accumulator.finish() {
            let count: i64 = slices.iter().map(|s| s.records.len() as i64).sum();
            let start_counter = self.record_counter;
            self.record_counter += count;
            let _ = pipeline.dispatch(slices, start_counter);
        }
        let _ = pipeline.finish_and_join(abort);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Reader;
    use crate::mt_reader::FAIL_SPAWN;
    use crate::mt_reader::tests::unmapped_records;

    #[test]
    fn writer_can_retry_the_header_when_the_writer_thread_cannot_start() {
        let records = unmapped_records(10);
        let mut writer = WriterBuilder::new()
            .set_records_per_slice(3)
            .build_multithreaded_from_writer(Vec::new())
            .unwrap();

        FAIL_SPAWN.with(|f| f.set(true));
        let err = writer.write_header(&Header::new());
        FAIL_SPAWN.with(|f| f.set(false));
        assert!(err.is_err());

        writer.write_header(&Header::new()).unwrap();
        for r in &records {
            writer.write_record(r).unwrap();
        }
        let cram = writer.finish().unwrap();
        let mut reader = Reader::new(cram.as_slice());
        reader.read_header().unwrap();
        let read: Vec<Record> = reader.records().collect::<io::Result<_>>().unwrap();
        assert_eq!(read, records);
    }
}
