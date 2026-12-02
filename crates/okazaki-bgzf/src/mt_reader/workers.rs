//! Background threads of a streaming [`BatchReader`]: the framing I/O thread and the inflate
//! jobs, run on dedicated worker threads or on a Rayon pool.

#[cfg(feature = "rayon")]
use std::cell::RefCell;
use std::collections::BTreeMap;
use std::io::{self, Read};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};

use super::batch::{BatchSlot, BlockMeta};
use super::batch_reader::{BatchReader, Engine, Streaming};
use super::framer::DirectFramer;
use crate::codec::Decoder;
use crate::format::{BGZF_TRAILER_SIZE, parse_trailer};
use crate::spawn_named;

#[cfg(feature = "rayon")]
thread_local! {
    static THREAD_DECODER: RefCell<Option<Decoder>> = const { RefCell::new(None) };
}

#[cfg(feature = "rayon")]
fn with_thread_decoder<T>(f: impl FnOnce(&mut Decoder) -> T) -> T {
    THREAD_DECODER.with(|slot| {
        let mut slot = slot.borrow_mut();
        let dec = slot.get_or_insert_with(Decoder::new);
        f(dec)
    })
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
    ) -> Self {
        // Extra slots so downstream consumers holding `OwnedBatch`es on Rayon workers never starve
        // inflate.
        let inflight = (concurrency * 3 + 2).max(6);
        let (recycle_tx, recycle_rx) = crossbeam_channel::bounded::<BatchSlot>(inflight + 1);
        let (done_tx, done_rx) =
            crossbeam_channel::bounded::<(u64, io::Result<BatchSlot>)>(inflight + 1);
        let (stop_tx, stop_rx) = crossbeam_channel::bounded::<()>(0);

        for _ in 0..=inflight {
            let _ = recycle_tx.send(BatchSlot::with_capacity(blocks_per_batch, &scanner));
        }

        let aborted = Arc::new(AtomicBool::new(false));
        let reader_aborted = Arc::clone(&aborted);
        let help_pool = Some(Arc::clone(&pool));

        let reader_handle = spawn_named("okazaki-bgzf-io".into(), move || {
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
                match framer.fill_slot(&mut slot) {
                    Ok(true) => {
                        seq += 1;
                        let tx = done_tx.clone();
                        let ab = Arc::clone(&reader_aborted);
                        pool.spawn(move || {
                            if ab.load(Ordering::Relaxed) {
                                return;
                            }
                            let s = slot.seq;
                            let res =
                                with_thread_decoder(|dec| inflate_slot(dec, &mut slot, verify_crc));
                            let _ = tx.send((s, res.map(|()| slot)));
                        });
                    },
                    Ok(false) => break,
                    Err(e) => {
                        let _ = done_tx.send((u64::MAX, Err(e)));
                        break;
                    },
                }
            }
            drop(done_tx);
            framer.into_inner()
        });

        Self {
            engine: Engine::Streaming(Streaming {
                done_rx,
                stop_tx: Some(stop_tx),
                pending: BTreeMap::new(),
                next_seq: 0,
                aborted,
                reader_handle: Some(reader_handle),
                worker_handles: Vec::new(),
                help_pool: help_pool.clone(),
            }),
            recycle_tx: Some(recycle_tx),
            current: None,
            help_pool,
            eof: false,
            failed: false,
            scanner,
        }
    }

    pub(super) fn start_dedicated(
        inner: R,
        worker_count: usize,
        blocks_per_batch: usize,
        verify_crc: bool,
        require_eof_block: bool,
        scanner: super::batch::ScannerCell,
    ) -> Self {
        let inflight = (worker_count * 2 + 2).max(4);
        let (work_tx, work_rx) = crossbeam_channel::bounded::<io::Result<BatchSlot>>(inflight + 1);
        let (recycle_tx, recycle_rx) = crossbeam_channel::bounded::<BatchSlot>(inflight + 1);
        let (done_tx, done_rx) =
            crossbeam_channel::bounded::<(u64, io::Result<BatchSlot>)>(inflight + 1);
        let (stop_tx, stop_rx) = crossbeam_channel::bounded::<()>(0);

        for _ in 0..=inflight {
            let _ = recycle_tx.send(BatchSlot::with_capacity(blocks_per_batch, &scanner));
        }

        let aborted = Arc::new(AtomicBool::new(false));
        let reader_aborted = Arc::clone(&aborted);
        let reader_handle = spawn_named("okazaki-bgzf-io".into(), move || {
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
                match framer.fill_slot(&mut slot) {
                    Ok(true) => {
                        seq += 1;
                        if work_tx.send(Ok(slot)).is_err() {
                            break;
                        }
                    },
                    Ok(false) => break,
                    Err(e) => {
                        let _ = work_tx.send(Err(e));
                        break;
                    },
                }
            }
            framer.into_inner()
        });

        let mut worker_handles = Vec::with_capacity(worker_count);
        for i in 0..worker_count {
            let work_rx = work_rx.clone();
            let done_tx = done_tx.clone();
            let worker_aborted = Arc::clone(&aborted);

            worker_handles.push(spawn_named(format!("okazaki-bgzf-w{i}"), move || {
                let mut decoder = Decoder::new();
                while let Ok(item) = work_rx.recv() {
                    if worker_aborted.load(Ordering::Relaxed) {
                        break;
                    }
                    match item {
                        Ok(mut slot) => {
                            let seq = slot.seq;
                            let res = inflate_slot(&mut decoder, &mut slot, verify_crc);
                            let msg = res.map(|()| slot);
                            if done_tx.send((seq, msg)).is_err() {
                                break;
                            }
                        },
                        Err(e) => {
                            let _ = done_tx.send((u64::MAX, Err(e)));
                            break;
                        },
                    }
                }
            }));
        }
        drop(done_tx);

        Self {
            engine: Engine::Streaming(Streaming {
                done_rx,
                stop_tx: Some(stop_tx),
                pending: BTreeMap::new(),
                next_seq: 0,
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
            failed: false,
            scanner,
        }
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
    slot.run_scanner()
}
