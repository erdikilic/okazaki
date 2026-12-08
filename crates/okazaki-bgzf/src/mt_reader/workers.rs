//! Background threads of a streaming [`BatchReader`]: the framing I/O thread and the inflate
//! jobs, run on dedicated worker threads or on a Rayon pool.

#[cfg(feature = "rayon")]
use std::cell::Cell;
use std::io::{self, Read};
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};

use super::batch::{BatchSlot, BlockMeta};
use super::batch_reader::{BatchReader, Engine, StreamMsg, Streaming};
use super::framer::DirectFramer;
use crate::codec::Decoder;
use crate::format::{BGZF_TRAILER_SIZE, parse_trailer};
use crate::try_spawn_named;

#[cfg(feature = "rayon")]
thread_local! {
    static THREAD_DECODER: Cell<Option<Decoder>> = const { Cell::new(None) };
}

/// Runs `f` with this thread's decoder, taking it out of thread-local storage for the duration of
/// `f` so nested Rayon tasks executed on the same thread use their own decoder.
#[cfg(feature = "rayon")]
fn with_thread_decoder<T>(f: impl FnOnce(&mut Decoder) -> T) -> T {
    let mut dec = THREAD_DECODER.take().unwrap_or_else(Decoder::new);
    let out = f(&mut dec);
    THREAD_DECODER.set(Some(dec));
    out
}

enum WorkItem {
    Slot(BatchSlot),
    /// The end of the input, after this many batches, and whether it came right after a block
    /// holding data.
    Eof(u64, bool),
    Error(u64, io::Error),
}

impl<R: Read + Send + 'static> BatchReader<R> {
    #[cfg(feature = "rayon")]
    pub(super) fn start_on_rayon(
        inner: R,
        pool: Arc<rayon::ThreadPool>,
        concurrency: usize,
        blocks_per_batch: usize,
        verify_crc: bool,
        require_eof_block: bool,
        scanner: super::batch::ScannerCell,
    ) -> io::Result<Self> {
        // Extra slots so downstream consumers holding `OwnedBatch`es on Rayon workers never starve
        // inflate.
        let inflight = (concurrency * 3 + 2).max(6);
        let (recycle_tx, recycle_rx) = crossbeam_channel::bounded::<BatchSlot>(inflight + 1);
        let (done_tx, done_rx) = crossbeam_channel::bounded::<StreamMsg>(inflight + 1);
        let (stop_tx, stop_rx) = crossbeam_channel::bounded::<()>(0);

        for _ in 0..=inflight {
            let _ = recycle_tx.send(BatchSlot::with_capacity(blocks_per_batch, &scanner));
        }

        let aborted = Arc::new(AtomicBool::new(false));
        let reader_aborted = Arc::clone(&aborted);
        let help_pool = Some(Arc::clone(&pool));

        let reader_handle = try_spawn_named("okazaki-bgzf-io".into(), move || {
            let mut framer = DirectFramer::new(inner, blocks_per_batch, require_eof_block);
            let mut seq: u64 = 0;

            while !reader_aborted.load(Ordering::Relaxed) {
                let mut slot = crossbeam_channel::select! {
                    recv(stop_rx) -> _ => break,
                    recv(recycle_rx) -> msg => match msg {
                        Ok(s) => s,
                        Err(_) => break,
                    }
                };
                slot.seq = seq;
                match catch_unwind(AssertUnwindSafe(|| framer.fill_slot(&mut slot))) {
                    Ok(Ok(true)) => {
                        seq += 1;
                        let tx = done_tx.clone();
                        let ab = Arc::clone(&reader_aborted);
                        pool.spawn(move || {
                            if ab.load(Ordering::Relaxed) {
                                return;
                            }
                            let s = slot.seq;
                            let res = catch_unwind(AssertUnwindSafe(|| {
                                with_thread_decoder(|dec| inflate_slot(dec, &mut slot, verify_crc))
                            }))
                            .unwrap_or_else(|_| Err(io::Error::other("BGZF inflate job panicked")))
                            .and_then(|()| slot.run_scanner());
                            let _ = tx.send(StreamMsg::Batch(s, res.map(|()| slot)));
                        });
                    },
                    Ok(Ok(false)) => {
                        let _ = done_tx.send(StreamMsg::Eof(seq, framer.eof_block_missing()));
                        break;
                    },
                    Ok(Err(e)) => {
                        let _ = done_tx.send(StreamMsg::IoError(seq, e));
                        break;
                    },
                    Err(_) => {
                        let _ = done_tx.send(StreamMsg::IoError(
                            seq,
                            io::Error::other("BGZF reader thread panicked"),
                        ));
                        break;
                    },
                }
            }
            drop(done_tx);
            framer.into_inner()
        })?;

        let ring_cap = (inflight + 2).next_power_of_two();
        Ok(Self {
            engine: Engine::Streaming(Streaming {
                done_rx,
                stop_tx: Some(stop_tx),
                pending: (0..ring_cap).map(|_| None).collect(),
                pending_count: 0,
                next_seq: 0,
                eof_seq: None,
                eof_block_missing: false,
                io_err: None,
                aborted,
                reader_handle: Some(reader_handle),
                worker_handles: Vec::new(),
                help_pool: help_pool.clone(),
            }),
            recycle_tx: Some(recycle_tx),
            current: None,
            help_pool,
            eof: false,
            eof_status: crate::reader::EofBlockStatus::default(),
            failed: None,
            scanner,
        })
    }

    pub(super) fn start_dedicated(
        inner: R,
        worker_count: usize,
        blocks_per_batch: usize,
        verify_crc: bool,
        require_eof_block: bool,
        scanner: super::batch::ScannerCell,
    ) -> io::Result<Self> {
        let inflight = (worker_count * 2 + 2).max(4);
        let (work_tx, work_rx) = crossbeam_channel::bounded::<WorkItem>(inflight + 1);
        let (recycle_tx, recycle_rx) = crossbeam_channel::bounded::<BatchSlot>(inflight + 1);
        let (done_tx, done_rx) = crossbeam_channel::bounded::<StreamMsg>(inflight + 1);
        let (stop_tx, stop_rx) = crossbeam_channel::bounded::<()>(0);

        for _ in 0..=inflight {
            let _ = recycle_tx.send(BatchSlot::with_capacity(blocks_per_batch, &scanner));
        }

        // The inflate threads start before the I/O thread, so a spawn failure leaves `inner`
        // unread.
        let aborted = Arc::new(AtomicBool::new(false));
        let mut worker_handles = Vec::with_capacity(worker_count);
        for i in 0..worker_count {
            let w_work_rx = work_rx.clone();
            let w_done_tx = done_tx.clone();
            let worker_aborted = Arc::clone(&aborted);

            match try_spawn_named(format!("okazaki-bgzf-w{i}"), move || {
                let mut decoder = Decoder::new();
                while let Ok(item) = w_work_rx.recv() {
                    if worker_aborted.load(Ordering::Relaxed) {
                        break;
                    }
                    match item {
                        WorkItem::Slot(mut slot) => {
                            let seq = slot.seq;
                            let res = catch_unwind(AssertUnwindSafe(|| {
                                inflate_slot(&mut decoder, &mut slot, verify_crc)
                            }))
                            .unwrap_or_else(|_| Err(io::Error::other("BGZF inflate job panicked")))
                            .and_then(|()| slot.run_scanner());
                            let msg = StreamMsg::Batch(seq, res.map(|()| slot));
                            if w_done_tx.send(msg).is_err() {
                                break;
                            }
                        },
                        WorkItem::Eof(seq, missing) => {
                            let _ = w_done_tx.send(StreamMsg::Eof(seq, missing));
                            break;
                        },
                        WorkItem::Error(seq, e) => {
                            let _ = w_done_tx.send(StreamMsg::IoError(seq, e));
                            break;
                        },
                    }
                }
            }) {
                Ok(handle) => worker_handles.push(handle),
                Err(e) => {
                    // The workers started so far exit once `work_tx` is dropped.
                    drop(work_tx);
                    for h in worker_handles {
                        let _ = h.join();
                    }
                    return Err(e);
                },
            }
        }
        drop(done_tx);

        let reader_aborted = Arc::clone(&aborted);
        let reader_handle = match try_spawn_named("okazaki-bgzf-io".into(), move || {
            let mut framer = DirectFramer::new(inner, blocks_per_batch, require_eof_block);
            let mut seq: u64 = 0;

            while !reader_aborted.load(Ordering::Relaxed) {
                let mut slot = crossbeam_channel::select! {
                    recv(stop_rx) -> _ => break,
                    recv(recycle_rx) -> msg => match msg {
                        Ok(s) => s,
                        Err(_) => break,
                    }
                };
                slot.seq = seq;
                match catch_unwind(AssertUnwindSafe(|| framer.fill_slot(&mut slot))) {
                    Ok(Ok(true)) => {
                        seq += 1;
                        if work_tx.send(WorkItem::Slot(slot)).is_err() {
                            break;
                        }
                    },
                    Ok(Ok(false)) => {
                        let _ = work_tx.send(WorkItem::Eof(seq, framer.eof_block_missing()));
                        break;
                    },
                    Ok(Err(e)) => {
                        let _ = work_tx.send(WorkItem::Error(seq, e));
                        break;
                    },
                    Err(_) => {
                        let _ = work_tx.send(WorkItem::Error(
                            seq,
                            io::Error::other("BGZF reader thread panicked"),
                        ));
                        break;
                    },
                }
            }
            framer.into_inner()
        }) {
            Ok(handle) => handle,
            Err(e) => {
                // The failed spawn dropped the closure with `work_tx`, so the workers exit.
                for h in worker_handles {
                    let _ = h.join();
                }
                return Err(e);
            },
        };

        let ring_cap = (inflight + 2).next_power_of_two();
        Ok(Self {
            engine: Engine::Streaming(Streaming {
                done_rx,
                stop_tx: Some(stop_tx),
                pending: (0..ring_cap).map(|_| None).collect(),
                pending_count: 0,
                next_seq: 0,
                eof_seq: None,
                eof_block_missing: false,
                io_err: None,
                aborted,
                reader_handle: Some(reader_handle),
                worker_handles,
                #[cfg(feature = "rayon")]
                help_pool: None,
            }),
            recycle_tx: Some(recycle_tx),
            current: None,
            #[cfg(feature = "rayon")]
            help_pool: None,
            eof: false,
            eof_status: crate::reader::EofBlockStatus::default(),
            failed: None,
            scanner,
        })
    }
}

fn inflate_slot(decoder: &mut Decoder, slot: &mut BatchSlot, verify_crc: bool) -> io::Result<()> {
    slot.inflated.blocks.clear();
    let mut dst_pos = 0usize;

    for frame in &slot.frames {
        let start = frame.start as usize;
        let len = frame.len as usize;
        let slice = &slot.raw_buf[start..start + len];
        let (crc32, isize) = parse_trailer(slice)?;
        let cdata = &slice[usize::from(frame.cdata_offset)..len - BGZF_TRAILER_SIZE];

        decoder.inflate_block(
            cdata,
            &mut slot.inflated.data[dst_pos..dst_pos + isize],
            crc32,
            verify_crc,
        )?;

        slot.inflated.blocks.push(BlockMeta {
            compressed_offset: frame.compressed_offset,
            compressed_size: frame.len,
            data_start: dst_pos as u32,
            data_len: isize as u32,
        });
        dst_pos += isize;
    }

    slot.inflated.data_len = dst_pos;
    Ok(())
}
