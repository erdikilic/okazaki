//! Early stops: a panicking callback ends processing, and the paired reader leaves no thread
//! running after it returns.

use std::io::Write;
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

use okazaki_fastq::{PairedReader, ParallelReader};

fn pool(n: usize) -> Arc<rayon::ThreadPool> {
    Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap(),
    )
}

/// About `n * 300` bytes of FASTQ; `prefix` names the reads.
fn fastq(n: usize, prefix: &str) -> Vec<u8> {
    let mut out = Vec::new();
    for i in 0..n {
        writeln!(out, "@{prefix}{i}").unwrap();
        out.extend((0..140).map(|k| b"ACGT"[(k + i) % 4]));
        out.extend_from_slice(b"\n+\n");
        out.extend(std::iter::repeat_n(b'I', 140));
        out.push(b'\n');
    }
    out
}

fn bgzf(data: &[u8]) -> Vec<u8> {
    let mut w = okazaki_bgzf::Writer::new(Vec::new());
    w.write_all(data).unwrap();
    w.finish().unwrap()
}

fn tmp(name: &str, bytes: &[u8]) -> PathBuf {
    let p = std::env::temp_dir().join(format!("okazaki_early_{}_{name}", std::process::id()));
    std::fs::write(&p, bytes).unwrap();
    p
}

#[test]
fn panicking_callback_stops_processing() {
    // About 60 MB: 60 or more batches for both input formats.
    let text = fastq(200_000, "r");
    let inputs = [("plain.fq", text.clone()), ("bgzf.fq.gz", bgzf(&text))];
    let pool = pool(2);
    for (name, bytes) in inputs {
        let path = tmp(name, &bytes);
        let calls = AtomicUsize::new(0);
        let res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            ParallelReader::from_path(&path)
                .unwrap()
                .par_for_each_batch_on_pool(&pool, |_| {
                    calls.fetch_add(1, Ordering::Relaxed);
                    panic!("callback failed");
                })
        }));
        let _ = std::fs::remove_file(&path);
        assert!(res.is_err(), "{name}: the panic did not reach the caller");
        let calls = calls.into_inner();
        assert!(
            calls <= 16,
            "{name}: callback ran {calls} times after panicking"
        );
    }
}

/// The paired reader returns only after its scanner threads have finished: here the R2 scanner
/// is blocked reading a FIFO that stays open for a while after the call has failed.
#[cfg(target_os = "linux")]
#[test]
fn paired_reader_joins_its_threads_on_error() {
    use std::sync::atomic::AtomicBool;

    // The names differ from the first pair on, so the call fails at the first batch.
    let r1 = tmp("r1.fq", &fastq(20_000, "a"));
    let r2 = std::env::temp_dir().join(format!("okazaki_early_{}_r2.fifo", std::process::id()));
    let _ = std::fs::remove_file(&r2);
    let status = std::process::Command::new("mkfifo")
        .arg(&r2)
        .status()
        .unwrap();
    assert!(status.success());

    let closed = Arc::new(AtomicBool::new(false));
    let writer = {
        let (r2, closed) = (r2.clone(), Arc::clone(&closed));
        std::thread::spawn(move || {
            let mut fifo = std::fs::OpenOptions::new().write(true).open(&r2).unwrap();
            // More than one scanner batch (1 MiB), so that pairing starts before the end.
            let _ = fifo.write_all(&fastq(10_000, "b"));
            std::thread::sleep(std::time::Duration::from_millis(500));
            closed.store(true, Ordering::SeqCst);
        })
    };
    let err = PairedReader::from_paths(&r1, &r2)
        .unwrap()
        .par_for_each_batch_on_pool(&pool(2), |_| Ok(()))
        .unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
    assert!(
        closed.load(Ordering::SeqCst),
        "returned while the R2 scanner was still reading"
    );
    writer.join().unwrap();
    let _ = std::fs::remove_file(&r1);
    let _ = std::fs::remove_file(&r2);
}

#[test]
fn panicking_slab_reader_returns_io_error() {
    use std::io::Read;

    struct PanickingReader {
        prefix: Vec<u8>,
        pos: usize,
    }

    impl Read for PanickingReader {
        fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
            if self.pos < self.prefix.len() {
                let n = buf.len().min(self.prefix.len() - self.pos);
                buf[..n].copy_from_slice(&self.prefix[self.pos..self.pos + n]);
                self.pos += n;
                return Ok(n);
            }
            panic!("reader panicked on I/O thread");
        }
    }

    // Four 16-byte records (64 bytes) satisfy the magic probe and end on a record boundary.
    let prefix = b"@r1\nACGT\n+\nIIII\n".repeat(4);
    let reader = ParallelReader::from_reader(PanickingReader { prefix, pos: 0 }).unwrap();
    let err = reader
        .par_for_each_batch_on_pool(&pool(2), |_| Ok(()))
        .unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::Other);
    assert!(
        err.to_string().contains("panicked"),
        "unexpected error: {err}"
    );
}
