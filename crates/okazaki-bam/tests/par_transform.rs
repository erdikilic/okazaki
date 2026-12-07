//! Order-preserving parallel BAM read, transform, and write.

use std::io::{self, Cursor, Read};
use std::path::PathBuf;
use std::sync::Arc;

use okazaki_bam::{Reader, ReaderBuilder, Record, RecordBuilder, RecordEditor, Writer};
use okazaki_bgzf::{CompressionLevel, Reader as BgzfReader};
use okazaki_sam::{AuxValueBuf, Flags, Header, Tag};

fn pool(n: usize) -> Arc<rayon::ThreadPool> {
    Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap(),
    )
}

fn header() -> Header {
    Header::parse_sam_text(b"@HD\tVN:1.6\tSO:unknown\n@CO\tpar transform test\n").unwrap()
}

/// Unmapped records of varying length, enough to span many BGZF batches.
fn records(n: usize) -> Vec<Record> {
    let mut x = 0x9e37_79b9_7f4a_7c15u64;
    (0..n)
        .map(|i| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            let len = 20 + (x % 400) as usize;
            let seq: Vec<u8> = (0..len).map(|k| b"ACGT"[(k + i) % 4]).collect();
            RecordBuilder::new()
                .set_name(format!("read{i}"))
                .set_flags(Flags::UNMAPPED)
                .set_sequence(seq)
                .set_quality_scores(vec![(i % 40) as u8; len])
                .build()
                .unwrap()
        })
        .collect()
}

fn write_bam(name: &str, header: &Header, recs: &[Record]) -> PathBuf {
    let path = std::env::temp_dir().join(format!(
        "okazaki_par_transform_{}_{name}",
        std::process::id()
    ));
    let file = std::fs::File::create(&path).unwrap();
    let mut w = Writer::from_uncompressed(okazaki_bgzf::Writer::with_level(
        file,
        CompressionLevel::FAST,
    ));
    w.write_header(header).unwrap();
    for r in recs {
        w.write_record(r.as_ref()).unwrap();
    }
    w.into_inner().finish().unwrap();
    path
}

/// Drops every seventh record, keeps a base range of the others, and tags them with its length.
fn edit(rec: okazaki_bam::RecordRef<'_>, out: &mut Vec<u8>) -> io::Result<()> {
    let len = rec.sequence_len();
    if rec.raw_name().ends_with(b"7") {
        return Ok(());
    }
    if len < 30 {
        rec.write_framed_into(out);
        return Ok(());
    }
    RecordEditor::new(rec)
        .slice_sequence(5, len - 5)
        .set_aux(Tag::new(b'X', b'L'), AuxValueBuf::Int32((len - 10) as i32))
        .write_framed_into(out)?;
    Ok(())
}

fn decompress(bytes: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    BgzfReader::new(Cursor::new(bytes))
        .read_to_end(&mut out)
        .unwrap();
    out
}

#[test]
fn parallel_transform_matches_sequential_order() {
    let header = header();
    let recs = records(60_000);
    let path = write_bam("order.bam", &header, &recs);

    let mut expected = Vec::new();
    okazaki_bam::write_header(&mut expected, &header).unwrap();
    for r in &recs {
        edit(r.as_ref(), &mut expected).unwrap();
    }

    for threads in [1, 2, 4] {
        let pool = pool(threads);
        let mut reader = ReaderBuilder::new()
            .set_rayon_pool(Arc::clone(&pool))
            .build_from_path(&path)
            .unwrap();
        reader.read_header().unwrap();
        let out = reader
            .into_par_transform_on_pool(
                &pool,
                &header,
                CompressionLevel::FAST,
                Vec::new(),
                |batch, out| {
                    for rec in batch.iter() {
                        edit(rec, out)?;
                    }
                    Ok(())
                },
            )
            .unwrap();
        assert!(out.ends_with(&okazaki_bgzf::EOF_BLOCK));
        assert!(
            decompress(&out) == expected,
            "{threads} threads: output differs"
        );
    }
    let _ = std::fs::remove_file(&path);
}

#[test]
fn transform_error_is_returned() {
    let header = header();
    let path = write_bam("error.bam", &header, &records(40_000));
    let pool = pool(4);
    let mut reader = ReaderBuilder::new()
        .set_rayon_pool(Arc::clone(&pool))
        .build_from_path(&path)
        .unwrap();
    reader.read_header().unwrap();
    let seen = std::sync::atomic::AtomicUsize::new(0);
    let err = reader
        .into_par_transform_on_pool(
            &pool,
            &header,
            CompressionLevel::FAST,
            Vec::new(),
            |batch, out| {
                if seen.fetch_add(1, std::sync::atomic::Ordering::Relaxed) == 3 {
                    return Err(io::Error::other("stop"));
                }
                for rec in batch.iter() {
                    rec.write_framed_into(out);
                }
                Ok(())
            },
        )
        .unwrap_err();
    assert_eq!(err.to_string(), "stop");
    let _ = std::fs::remove_file(&path);
}

/// A writer that fails after some bytes: the error reaches the caller and reading stops.
#[test]
fn write_error_is_returned() {
    #[derive(Debug)]
    struct Failing(usize);
    impl io::Write for Failing {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            if self.0 < buf.len() {
                return Err(io::Error::other("disk full"));
            }
            self.0 -= buf.len();
            Ok(buf.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }
    let header = header();
    let path = write_bam("write_error.bam", &header, &records(60_000));
    let pool = pool(4);
    let mut reader = ReaderBuilder::new()
        .set_rayon_pool(Arc::clone(&pool))
        .build_from_path(&path)
        .unwrap();
    reader.read_header().unwrap();
    let err = reader
        .into_par_transform_on_pool(
            &pool,
            &header,
            CompressionLevel::FAST,
            Failing(200_000),
            |batch, out| {
                for rec in batch.iter() {
                    rec.write_framed_into(out);
                }
                Ok(())
            },
        )
        .unwrap_err();
    assert_eq!(err.to_string(), "disk full");
    let _ = std::fs::remove_file(&path);
}

/// Runs `into_par_transform` on a helper thread with `f` failing on its first batch after the
/// reader has filled the in-flight window, and returns the outcome if it arrives in time.
fn transform_failing_first_batch(name: &str, panic: bool) -> Option<std::thread::Result<String>> {
    let header = header();
    let path = write_bam(name, &header, &records(120_000));
    let (done_tx, done_rx) = std::sync::mpsc::channel();
    let worker_path = path.clone();
    std::thread::spawn(move || {
        let outcome = std::panic::catch_unwind(move || {
            let pool = pool(2);
            let mut reader = ReaderBuilder::new()
                .set_rayon_pool(Arc::clone(&pool))
                .build_from_path(&worker_path)
                .unwrap();
            reader.read_header().unwrap();
            let first = std::sync::atomic::AtomicBool::new(true);
            reader
                .into_par_transform_on_pool(
                    &pool,
                    &header,
                    CompressionLevel::FAST,
                    Vec::new(),
                    |batch, out| {
                        if first.swap(false, std::sync::atomic::Ordering::Relaxed) {
                            std::thread::sleep(std::time::Duration::from_millis(300));
                            if panic {
                                panic!("transform panicked");
                            }
                            return Err(io::Error::other("stop"));
                        }
                        for rec in batch.iter() {
                            rec.write_framed_into(out);
                        }
                        Ok(())
                    },
                )
                .unwrap_err()
                .to_string()
        });
        let _ = done_tx.send(outcome);
    });
    let outcome = done_rx
        .recv_timeout(std::time::Duration::from_secs(30))
        .ok();
    let _ = std::fs::remove_file(&path);
    outcome
}

/// An error from `f` while the reader waits for room in the in-flight window is returned.
#[test]
fn transform_error_with_full_window_is_returned() {
    let outcome = transform_failing_first_batch("full_window_error.bam", false)
        .expect("into_par_transform did not return");
    assert_eq!(outcome.unwrap(), "stop");
}

/// A panic in `f` while the reader waits for room in the in-flight window reaches the caller.
#[test]
fn transform_panic_with_full_window_propagates() {
    let outcome = transform_failing_first_batch("full_window_panic.bam", true)
        .expect("into_par_transform did not return");
    assert!(outcome.is_err());
}

/// Without a pool argument the parallel methods run on the reader's own pool, or on a pool
/// created for the call.
#[test]
fn parallel_methods_without_a_pool() {
    let header = header();
    let recs = records(20_000);
    let path = write_bam("no_pool.bam", &header, &recs);

    let pool = pool(3);
    let mut reader = ReaderBuilder::new()
        .set_rayon_pool(Arc::clone(&pool))
        .build_from_path(&path)
        .unwrap();
    reader.read_header().unwrap();
    let seen = std::sync::atomic::AtomicUsize::new(0);
    reader
        .into_par_for_each_zero_copy(|batch| {
            assert!(pool.current_thread_index().is_some());
            seen.fetch_add(batch.len(), std::sync::atomic::Ordering::Relaxed);
            Ok(())
        })
        .unwrap();
    assert_eq!(seen.into_inner(), recs.len());

    let workers = std::num::NonZeroUsize::new(2).unwrap();
    let mut reader = ReaderBuilder::new()
        .set_worker_count(workers)
        .build_from_path(&path)
        .unwrap();
    reader.read_header().unwrap();
    let out = reader
        .into_par_transform(&header, CompressionLevel::FAST, Vec::new(), |batch, out| {
            for rec in batch.iter() {
                rec.write_framed_into(out);
            }
            Ok(())
        })
        .unwrap();
    let mut reader = Reader::new(Cursor::new(out));
    reader.read_header().unwrap();
    assert_eq!(reader.records().count(), recs.len());

    let mut reader = Reader::from_path(&path).unwrap();
    reader.read_header().unwrap();
    let seen = std::sync::atomic::AtomicUsize::new(0);
    reader
        .par_for_each_batch(1 << 16, |batch| {
            seen.fetch_add(batch.len(), std::sync::atomic::Ordering::Relaxed);
            Ok(())
        })
        .unwrap();
    assert_eq!(seen.into_inner(), recs.len());
    let _ = std::fs::remove_file(&path);
}

#[test]
fn parallel_transform_called_from_within_pool() {
    let header = header();
    let recs = records(30_000);
    let path = write_bam("on_pool.bam", &header, &recs);

    let mut expected = Vec::new();
    okazaki_bam::write_header(&mut expected, &header).unwrap();
    for r in &recs {
        edit(r.as_ref(), &mut expected).unwrap();
    }

    for threads in [1, 2] {
        let pool = pool(threads);
        let pool_ref = Arc::clone(&pool);
        let path_ref = path.clone();
        let header_ref = header.clone();
        let out = pool.install(move || {
            let mut reader = ReaderBuilder::new()
                .set_rayon_pool(Arc::clone(&pool_ref))
                .build_from_path(&path_ref)
                .unwrap();
            reader.read_header().unwrap();
            reader
                .into_par_transform_on_pool(
                    &pool_ref,
                    &header_ref,
                    CompressionLevel::FAST,
                    Vec::new(),
                    |batch, out| {
                        for rec in batch.iter() {
                            edit(rec, out)?;
                        }
                        Ok(())
                    },
                )
                .unwrap()
        });
        assert!(decompress(&out) == expected, "on_pool threads={threads}");
    }
    let _ = std::fs::remove_file(&path);
}
