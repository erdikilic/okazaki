//! Dropping a batch reader whose I/O thread is blocked in `read` waits without spinning.
#![cfg(target_os = "linux")]

use std::io::{self, Read};
use std::num::NonZeroUsize;
use std::sync::mpsc;
use std::time::Duration;

use okazaki_bgzf::{CompressionLevel, ReaderBuilder, encode_blocks};

/// Serves `data`, then blocks until released and reports the end of input.
struct BlockingRead {
    data: io::Cursor<Vec<u8>>,
    release: mpsc::Receiver<()>,
}

impl Read for BlockingRead {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.data.read(buf)?;
        if n == 0 {
            let _ = self.release.recv();
        }
        Ok(n)
    }
}

/// User plus system CPU time of this process, in clock ticks.
fn process_cpu_ticks() -> u64 {
    let stat = std::fs::read_to_string("/proc/self/stat").unwrap();
    // Fields after the parenthesised command name; utime and stime are fields 14 and 15.
    let rest = &stat[stat.rfind(')').unwrap() + 2..];
    let fields: Vec<&str> = rest.split_whitespace().collect();
    fields[11].parse::<u64>().unwrap() + fields[12].parse::<u64>().unwrap()
}

#[test]
fn drop_while_io_thread_blocks_does_not_spin() {
    let data: Vec<u8> = (0..1_000_000u32).map(|i| (i % 251) as u8).collect();
    let mut compressed = Vec::new();
    encode_blocks(CompressionLevel::FAST, &data, &mut compressed).unwrap();
    let (release_tx, release_rx) = mpsc::channel();
    let reader = ReaderBuilder::new()
        .set_worker_count(NonZeroUsize::new(2).unwrap())
        .build_batch_reader(BlockingRead {
            data: io::Cursor::new(compressed),
            release: release_rx,
        })
        .unwrap();
    // Let the I/O thread consume the data and block.
    std::thread::sleep(Duration::from_millis(200));

    let dropper = std::thread::spawn(move || drop(reader));
    std::thread::sleep(Duration::from_millis(100));
    let before = process_cpu_ticks();
    std::thread::sleep(Duration::from_millis(500));
    let spent = process_cpu_ticks() - before;
    release_tx.send(()).unwrap();
    dropper.join().unwrap();
    // A busy-waiting drop burns about 50 ticks (at 100 Hz) in 500 ms.
    assert!(
        spent < 15,
        "dropping the reader used {spent} CPU ticks while waiting"
    );
}
