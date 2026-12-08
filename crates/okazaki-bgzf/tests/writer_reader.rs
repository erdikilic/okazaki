//! Writer lifecycle, multithreaded flush, virtual-position seeking, and Rayon-pool reentrancy.

use std::io::{self, Cursor, Read, Write};
use std::num::NonZeroUsize;
use std::sync::{Arc, Mutex};
#[cfg(feature = "rayon")]
use std::time::Duration;

use okazaki_bgzf::{
    CompressionLevel, EOF_BLOCK, Reader, VirtualPosition, Writer, WriterBuilder, encode_blocks,
};

fn sample(len: usize) -> Vec<u8> {
    (0..len)
        .map(|i| b"ACGTNacgtn\n"[(i * 7 + i / 5) % 11])
        .collect()
}

fn decompress(bgzf: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    Reader::new(Cursor::new(bgzf))
        .read_to_end(&mut out)
        .unwrap();
    out
}

/// Decompresses a stream that may lack the end-of-file marker block.
fn decompress_unterminated(bgzf: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    let mut r = Reader::new(Cursor::new(bgzf));
    r.set_require_eof_block(false);
    r.read_to_end(&mut out).unwrap();
    out
}

#[test]
fn writer_dropped_without_finish_writes_data_and_eof() {
    let data = sample(200_000);
    let mut buf = Vec::new();
    {
        let mut w = Writer::new(&mut buf);
        w.write_all(&data).unwrap();
    }
    assert!(buf.ends_with(&EOF_BLOCK), "EOF block missing after drop");
    assert_eq!(decompress(&buf), data);

    // Taking the inner writer without EOF must not append one on drop.
    let mut buf = Vec::new();
    {
        let mut w = Writer::new(&mut buf);
        w.write_all(&data).unwrap();
        w.into_inner_without_eof().unwrap();
    }
    assert!(!buf.ends_with(&EOF_BLOCK));
    assert_eq!(decompress_unterminated(&buf), data);
}

#[test]
fn seek_offset_must_lie_inside_the_addressed_block() {
    let mut f = Vec::new();
    f.extend_from_slice(&EOF_BLOCK);
    encode_blocks(CompressionLevel::DEFAULT, b"abcdef", &mut f).unwrap();
    let mut r = Reader::new(Cursor::new(f));
    let res = r.seek_to_virtual_position(VirtualPosition::new(0, 3).unwrap());
    assert!(
        res.is_err(),
        "offset 3 inside an empty block must not resolve"
    );
}

/// Shared sink so the test can inspect what reached the inner writer before `finish`.
#[derive(Clone, Default)]
struct SharedSink {
    bytes: Arc<Mutex<Vec<u8>>>,
    flushes: Arc<Mutex<usize>>,
}

impl Write for SharedSink {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.bytes.lock().unwrap().extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        *self.flushes.lock().unwrap() += 1;
        Ok(())
    }
}

#[test]
fn multithreaded_writer_flush_writes_all_dispatched_blocks() {
    let sink = SharedSink::default();
    let mut w = WriterBuilder::new()
        .set_worker_count(NonZeroUsize::new(4).unwrap())
        .set_blocks_per_batch(2)
        .build_from_writer(sink.clone())
        .unwrap();
    let data = sample(1 << 20);
    w.write_all(&data).unwrap();
    w.flush().unwrap();
    let written = sink.bytes.lock().unwrap().clone();
    assert_eq!(
        decompress_unterminated(&written),
        data,
        "flush returned before data was written"
    );
    assert!(
        *sink.flushes.lock().unwrap() >= 1,
        "inner writer not flushed"
    );

    w.write_all(b"tail").unwrap();
    w.finish().unwrap();
    let mut all = data;
    all.extend_from_slice(b"tail");
    assert_eq!(decompress(&sink.bytes.lock().unwrap()), all);
}

#[cfg(feature = "rayon")]
#[test]
fn batch_reader_on_its_own_single_thread_pool_does_not_deadlock() {
    let data = sample(4 << 20);
    let mut bgzf = Vec::new();
    encode_blocks(CompressionLevel::FAST, &data, &mut bgzf).unwrap();
    bgzf.extend_from_slice(&EOF_BLOCK);
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let pool = Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(1)
                .build()
                .unwrap(),
        );
        let total = pool.install(|| {
            let mut r = okazaki_bgzf::ReaderBuilder::new()
                .set_rayon_pool(Arc::clone(&pool))
                .build_batch_reader(Cursor::new(bgzf))
                .unwrap();
            let mut total = 0usize;
            while let Some(b) = r.next_owned_batch().unwrap() {
                total += b.data().len();
            }
            total
        });
        let _ = tx.send(total);
    });
    let total = rx
        .recv_timeout(Duration::from_secs(30))
        .expect("BGZF batch reader deadlocked inside its own pool");
    assert_eq!(total, data.len());
}

/// Compresses three full blocks and corrupts the CRC-32 of the second; returns the data, the
/// compressed stream and the compressed offset of the second block.
fn three_blocks_with_bad_crc_in_second() -> (Vec<u8>, Vec<u8>, u64) {
    let data = sample(3 * okazaki_bgzf::MAX_BLOCK_PAYLOAD);
    let mut compressed = Vec::new();
    encode_blocks(CompressionLevel::FAST, &data, &mut compressed).unwrap();
    compressed.extend_from_slice(&EOF_BLOCK);
    let first = usize::from(u16::from_le_bytes([compressed[16], compressed[17]])) + 1;
    let second = usize::from(u16::from_le_bytes([
        compressed[first + 16],
        compressed[first + 17],
    ])) + 1;
    compressed[first + second - 8] ^= 0x01;
    (data, compressed, first as u64)
}

#[test]
fn reader_errors_are_sticky() {
    let (data, compressed, second) = three_blocks_with_bad_crc_in_second();
    let block = okazaki_bgzf::MAX_BLOCK_PAYLOAD;

    // Small reads go through the block buffer.
    let mut r = Reader::new(Cursor::new(&compressed));
    let mut buf = vec![0u8; block];
    r.read_exact(&mut buf).unwrap();
    assert_eq!(buf, data[..block]);
    for _ in 0..3 {
        assert_eq!(
            r.read(&mut buf[..100]).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        assert_eq!(
            r.virtual_position(),
            VirtualPosition::new(second, 0).unwrap()
        );
    }

    // Reads of at least one block inflate into the caller's buffer.
    let mut r = Reader::new(Cursor::new(&compressed));
    let mut buf = vec![0u8; 1 << 16];
    assert_eq!(r.read(&mut buf).unwrap(), block);
    for _ in 0..3 {
        assert_eq!(
            r.read(&mut buf).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        assert_eq!(
            r.virtual_position(),
            VirtualPosition::new(second, 0).unwrap()
        );
    }

    // Seeking clears the error.
    r.seek_to_virtual_position(VirtualPosition::new(0, 0).unwrap())
        .unwrap();
    r.read_exact(&mut buf[..block]).unwrap();
    assert_eq!(buf[..block], data[..block]);
}

/// A sink that fails the next write after `fail_after` bytes, then accepts writes again.
#[derive(Debug, Default, Clone)]
struct FlakySink {
    bytes: Arc<Mutex<Vec<u8>>>,
    fail_after: usize,
    failed: Arc<Mutex<bool>>,
}

impl Write for FlakySink {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let mut bytes = self.bytes.lock().unwrap();
        let mut failed = self.failed.lock().unwrap();
        if !*failed && bytes.len() + buf.len() > self.fail_after {
            *failed = true;
            return Err(io::Error::other("disk full"));
        }
        bytes.extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[test]
fn writer_dropped_after_error_or_panic_writes_no_eof() {
    let data = sample(300_000);

    // A failed write leaves the output without the EOF block.
    let sink = FlakySink {
        fail_after: 1_000,
        ..FlakySink::default()
    };
    {
        let mut w = Writer::new(sink.clone());
        assert!(w.write_all(&data).is_err());
    }
    assert!(!sink.bytes.lock().unwrap().ends_with(&EOF_BLOCK));

    // So does a failed finish.
    let sink = FlakySink {
        fail_after: 0,
        ..FlakySink::default()
    };
    let mut w = Writer::new(sink.clone());
    w.write_all(b"staged").unwrap();
    assert!(w.finish().is_err());
    assert!(!sink.bytes.lock().unwrap().ends_with(&EOF_BLOCK));

    // A panic while the writer is alive leaves the output without the EOF block.
    let sink = SharedSink::default();
    let res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let mut w = Writer::new(sink.clone());
        w.write_all(&data).unwrap();
        panic!("producer failed");
    }));
    assert!(res.is_err());
    assert!(!sink.bytes.lock().unwrap().ends_with(&EOF_BLOCK));

    let sink = SharedSink::default();
    let res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let mut w = WriterBuilder::new()
            .set_worker_count(NonZeroUsize::new(2).unwrap())
            .build_from_writer(sink.clone())
            .unwrap();
        w.write_all(&data).unwrap();
        panic!("producer failed");
    }));
    assert!(res.is_err());
    assert!(!sink.bytes.lock().unwrap().ends_with(&EOF_BLOCK));
}

#[test]
fn writer_virtual_positions_seek_to_the_written_bytes() {
    let mut writer = Writer::new(Vec::new());
    assert_eq!(writer.virtual_position(), VirtualPosition::MIN);
    let mut marks = Vec::new();
    for i in 0..5_000u32 {
        marks.push((writer.virtual_position(), i));
        writer.write_all(format!("record {i};").as_bytes()).unwrap();
        if i == 2_000 {
            // A write of more than one block takes the unstaged fast path.
            writer.write_all(&vec![b'x'; 200_000]).unwrap();
        }
    }
    let bgzf = writer.finish().unwrap();
    let mut reader = Reader::new(Cursor::new(&bgzf));
    for &(position, i) in marks.iter().step_by(97) {
        reader.seek_to_virtual_position(position).unwrap();
        let want = format!("record {i};");
        let mut got = vec![0; want.len()];
        reader.read_exact(&mut got).unwrap();
        assert_eq!(got, want.as_bytes(), "{position:?}");
    }
}

#[test]
fn pre_compressed_blocks_follow_the_bytes_written_before_them() {
    let (a, b, c) = (sample(70_000), sample(150_000), sample(1_000));
    let mut blocks = Vec::new();
    encode_blocks(CompressionLevel::FAST, &b, &mut blocks).unwrap();
    let expected: Vec<u8> = [&a[..], &b, &c].concat();

    let mut w = Writer::new(Vec::new());
    w.write_all(&a).unwrap();
    w.write_compressed_blocks(&blocks).unwrap();
    let after = w.virtual_position();
    assert_eq!(after.uncompressed(), 0);
    w.write_all(&c).unwrap();
    let out = w.finish().unwrap();
    assert_eq!(decompress(&out), expected);

    let mut mt = WriterBuilder::new()
        .set_worker_count(NonZeroUsize::new(3).unwrap())
        .build_from_writer(Vec::new())
        .unwrap();
    mt.write_all(&a).unwrap();
    mt.write_compressed_blocks(&blocks).unwrap();
    mt.write_all(&c).unwrap();
    assert_eq!(decompress(&mt.finish().unwrap()), expected);
}

#[test]
fn bytes_that_are_not_bgzf_blocks_are_rejected() {
    let mut blocks = Vec::new();
    encode_blocks(CompressionLevel::FAST, &sample(1_000), &mut blocks).unwrap();
    let mut w = Writer::new(Vec::new());
    for bad in [&b"@r1\nACGT\n+\nIIII\n"[..], &blocks[..blocks.len() - 1]] {
        let err = w.write_compressed_blocks(bad).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    }
    let mut mt = WriterBuilder::new().build_from_writer(Vec::new()).unwrap();
    let err = mt.write_compressed_blocks(b"plain text").unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    // Nothing was written by the rejected calls.
    assert_eq!(w.finish().unwrap(), EOF_BLOCK);
    assert_eq!(mt.finish().unwrap(), EOF_BLOCK);
}

#[test]
#[allow(deprecated)]
fn eof_block_seen_reports_whether_the_stream_ended_with_the_marker() {
    let mut w = Writer::new(Vec::new());
    w.write_all(&sample(100)).unwrap();
    let full = w.finish().unwrap();
    let cut = &full[..full.len() - EOF_BLOCK.len()];

    let mut r = Reader::new(Cursor::new(&full));
    assert!(!r.eof_block_seen());
    r.read_to_end(&mut Vec::new()).unwrap();
    assert!(r.eof_block_seen());

    let mut r = Reader::new(Cursor::new(cut));
    r.set_require_eof_block(false);
    r.read_to_end(&mut Vec::new()).unwrap();
    assert!(!r.eof_block_seen());
}

#[test]
fn any_writer_variants_write_the_same_data() {
    let data = sample(200_000);
    let two = NonZeroUsize::new(2).unwrap();
    let writers = [
        okazaki_bgzf::AnyWriter::Uncompressed(Vec::new()),
        okazaki_bgzf::AnyWriter::Single(Writer::new(Vec::new())),
        okazaki_bgzf::AnyWriter::Multithreaded(
            WriterBuilder::new()
                .set_worker_count(two)
                .build_from_writer(Vec::new())
                .unwrap(),
        ),
    ];
    for mut w in writers {
        let bgzf = w.is_bgzf();
        assert_eq!(
            w.virtual_position().is_some(),
            matches!(w, okazaki_bgzf::AnyWriter::Single(_))
        );
        w.write_all(&data).unwrap();
        let out = w.finish().unwrap();
        if bgzf {
            assert_eq!(decompress(&out), data);
        } else {
            assert_eq!(out, data);
        }
    }
}

#[test]
fn builders_open_and_create_paths() {
    let dir = std::env::temp_dir();
    let path = dir.join(format!("okazaki-bgzf-test-{}-paths.gz", std::process::id()));
    let data = sample(300_000);
    let two = NonZeroUsize::new(2).unwrap();

    let mut w = WriterBuilder::new()
        .set_worker_count(two)
        .build_from_path(&path)
        .unwrap();
    w.write_all(&data).unwrap();
    w.finish().unwrap();

    let mut out = Vec::new();
    okazaki_bgzf::ReaderBuilder::new()
        .set_worker_count(two)
        .build_from_path(&path)
        .unwrap()
        .read_to_end(&mut out)
        .unwrap();
    assert_eq!(out, data);

    let mut batches = okazaki_bgzf::ReaderBuilder::new()
        .set_worker_count(two)
        .build_batch_reader_from_path(&path)
        .unwrap();
    let mut len = 0;
    while let Some(batch) = batches.next_batch().unwrap() {
        len += batch.data().len();
    }
    assert_eq!(len, data.len());
    std::fs::remove_file(&path).unwrap();

    let missing = dir.join(format!(
        "okazaki-bgzf-test-{}-missing/x.gz",
        std::process::id()
    ));
    let err = okazaki_bgzf::ReaderBuilder::new()
        .build_from_path(&missing)
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::NotFound);
}

/// Reader that yields `prefix` and then panics on the next read.
struct PanickingReader {
    prefix: Vec<u8>,
    pos: usize,
}

impl Read for PanickingReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.pos < self.prefix.len() {
            let n = buf.len().min(self.prefix.len() - self.pos);
            buf[..n].copy_from_slice(&self.prefix[self.pos..self.pos + n]);
            self.pos += n;
            return Ok(n);
        }
        panic!("simulated reader panic");
    }
}

#[test]
fn streaming_readers_report_error_when_underlying_read_panics() {
    let mut prefix = Vec::new();
    encode_blocks(CompressionLevel::FAST, &sample(80_000), &mut prefix).unwrap();
    let two = NonZeroUsize::new(2).unwrap();

    // Dedicated worker mode with BatchReader and MultithreadedReader.
    let mut br = okazaki_bgzf::ReaderBuilder::new()
        .set_worker_count(two)
        .set_blocks_per_batch(1)
        .build_batch_reader(PanickingReader {
            prefix: prefix.clone(),
            pos: 0,
        })
        .unwrap();
    let mut saw_err = false;
    loop {
        match br.next_batch() {
            Ok(Some(_)) => {},
            Ok(None) => break,
            Err(_) => {
                saw_err = true;
                break;
            },
        }
    }
    assert!(saw_err, "BatchReader must report an error on reader panic");

    let mut mr = okazaki_bgzf::ReaderBuilder::new()
        .set_worker_count(two)
        .set_blocks_per_batch(1)
        .build_from_reader(PanickingReader {
            prefix: prefix.clone(),
            pos: 0,
        })
        .unwrap();
    let mut out = Vec::new();
    assert!(
        mr.read_to_end(&mut out).is_err(),
        "MultithreadedReader must report an error on reader panic"
    );

    #[cfg(feature = "rayon")]
    {
        let pool = Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(2)
                .build()
                .unwrap(),
        );
        let mut br = okazaki_bgzf::ReaderBuilder::new()
            .set_rayon_pool(pool)
            .set_blocks_per_batch(1)
            .build_batch_reader(PanickingReader { prefix, pos: 0 })
            .unwrap();
        let mut saw_err = false;
        loop {
            match br.next_batch() {
                Ok(Some(_)) => {},
                Ok(None) => break,
                Err(_) => {
                    saw_err = true;
                    break;
                },
            }
        }
        assert!(
            saw_err,
            "Rayon BatchReader must report an error on reader panic"
        );
    }
}

/// Sink whose `flush` always fails while recording every written byte.
#[derive(Clone, Default)]
struct FailingFlushSink {
    bytes: Arc<Mutex<Vec<u8>>>,
}

impl Write for FailingFlushSink {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.bytes.lock().unwrap().extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Err(io::Error::new(io::ErrorKind::BrokenPipe, "flush failed"))
    }
}

#[test]
fn multithreaded_writer_flush_failure_latches_and_omits_eof_block() {
    let two = NonZeroUsize::new(2).unwrap();

    // Case 1: explicit finish after flush failure.
    let sink = FailingFlushSink::default();
    let mut w = WriterBuilder::new()
        .set_worker_count(two)
        .set_blocks_per_batch(1)
        .build_from_writer(sink.clone())
        .unwrap();
    w.write_all(b"ACGT\n").unwrap();
    let err = w.flush().unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::BrokenPipe);
    assert!(w.write_all(b"more").is_err());
    assert!(w.finish().is_err());
    assert!(!sink.bytes.lock().unwrap().ends_with(&EOF_BLOCK));

    // Case 2: drop after flush failure.
    let sink = FailingFlushSink::default();
    {
        let mut w = WriterBuilder::new()
            .set_worker_count(two)
            .set_blocks_per_batch(1)
            .build_from_writer(sink.clone())
            .unwrap();
        w.write_all(b"ACGT\n").unwrap();
        let err = w.flush().unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::BrokenPipe);
    }
    assert!(!sink.bytes.lock().unwrap().ends_with(&EOF_BLOCK));
}

#[test]
fn bgzf_header_flag_and_xlen_validation_is_consistent() {
    let mut canonical = Vec::new();
    encode_blocks(CompressionLevel::FAST, b"hello", &mut canonical).unwrap();
    canonical.extend_from_slice(&EOF_BLOCK);

    // FTEXT | FEXTRA (0x05) is accepted consistently.
    let mut ftext = canonical.clone();
    ftext[3] = 0x05;
    assert!(okazaki_bgzf::is_bgzf(&ftext));
    assert_eq!(decompress(&ftext), b"hello");
    let mut mt_out = Vec::new();
    okazaki_bgzf::MultithreadedReader::with_worker_count(
        NonZeroUsize::new(2).unwrap(),
        Cursor::new(ftext),
    )
    .unwrap()
    .read_to_end(&mut mt_out)
    .unwrap();
    assert_eq!(mt_out, b"hello");

    // FHCRC (0x02), FNAME (0x08), FCOMMENT (0x10), and reserved bits (0x20, 0x80) are rejected.
    for bad_flg in [0x06u8, 0x0c, 0x14, 0x24, 0x84] {
        let mut bad = canonical.clone();
        bad[3] = bad_flg;
        assert!(!okazaki_bgzf::is_bgzf(&bad), "flg {bad_flg:#x}");
        let mut out = Vec::new();
        assert_eq!(
            Reader::new(Cursor::new(bad.clone()))
                .read_to_end(&mut out)
                .unwrap_err()
                .kind(),
            io::ErrorKind::InvalidData,
            "sync reader flg {bad_flg:#x}"
        );
        let mut out = Vec::new();
        assert_eq!(
            okazaki_bgzf::MultithreadedReader::with_worker_count(
                NonZeroUsize::new(2).unwrap(),
                Cursor::new(bad),
            )
            .unwrap()
            .read_to_end(&mut out)
            .unwrap_err()
            .kind(),
            io::ErrorKind::InvalidData,
            "mt reader flg {bad_flg:#x}"
        );
    }

    // Stray trailing bytes inside XLEN after the BC subfield (1..=3 bytes) are rejected.
    let mut single = Vec::new();
    encode_blocks(CompressionLevel::FAST, b"hello", &mut single).unwrap();
    for stray in 1usize..=3 {
        let mut bad = single[..10].to_vec();
        let xlen = (6 + stray) as u16;
        bad.extend_from_slice(&xlen.to_le_bytes());
        bad.extend_from_slice(b"BC\x02\x00");
        let bsize = (single.len() + stray - 1) as u16;
        bad.extend_from_slice(&bsize.to_le_bytes());
        bad.extend(std::iter::repeat_n(0u8, stray));
        bad.extend_from_slice(&single[18..]);
        bad.extend_from_slice(&EOF_BLOCK);

        assert!(!okazaki_bgzf::is_bgzf(&bad), "stray {stray}");
        let mut out = Vec::new();
        assert_eq!(
            Reader::new(Cursor::new(bad.clone()))
                .read_to_end(&mut out)
                .unwrap_err()
                .kind(),
            io::ErrorKind::InvalidData,
            "sync reader stray {stray}"
        );
        let mut out = Vec::new();
        assert_eq!(
            okazaki_bgzf::MultithreadedReader::with_worker_count(
                NonZeroUsize::new(2).unwrap(),
                Cursor::new(bad),
            )
            .unwrap()
            .read_to_end(&mut out)
            .unwrap_err()
            .kind(),
            io::ErrorKind::InvalidData,
            "mt reader stray {stray}"
        );
    }
}

#[test]
fn seek_out_of_bounds_latches_error_and_preserves_position() {
    let mut stream = Vec::new();
    encode_blocks(CompressionLevel::FAST, b"first", &mut stream).unwrap();
    encode_blocks(CompressionLevel::FAST, b"second", &mut stream).unwrap();
    stream.extend_from_slice(&EOF_BLOCK);

    let mut r = Reader::new(Cursor::new(stream));
    let err = r
        .seek_to_virtual_position(VirtualPosition::new(0, 100).unwrap())
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    assert_eq!(r.virtual_position(), VirtualPosition::new(0, 0).unwrap());

    let mut buf = [0u8; 16];
    let err = r.read(&mut buf).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);

    // Seeking to a valid virtual position recovers cleanly.
    r.seek_to_virtual_position(VirtualPosition::new(0, 0).unwrap())
        .unwrap();
    let mut out = Vec::new();
    r.read_to_end(&mut out).unwrap();
    assert_eq!(out, b"firstsecond");
}

/// Sink that fails writes once its byte budget is exhausted.
#[derive(Clone)]
struct BudgetSink {
    bytes: Arc<Mutex<Vec<u8>>>,
    limit: usize,
}

impl Write for BudgetSink {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let mut guard = self.bytes.lock().unwrap();
        if guard.len() >= self.limit {
            return Err(io::Error::new(io::ErrorKind::WriteZero, "budget exhausted"));
        }
        let n = buf.len().min(self.limit - guard.len());
        guard.extend_from_slice(&buf[..n]);
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[test]
fn single_threaded_writer_failure_is_sticky_across_all_operations() {
    let bytes = Arc::new(Mutex::new(Vec::new()));
    let sink = BudgetSink {
        bytes: Arc::clone(&bytes),
        limit: 10,
    };
    let mut precompressed = Vec::new();
    encode_blocks(CompressionLevel::FAST, b"ok", &mut precompressed).unwrap();

    let mut w = Writer::new(sink);
    w.write_all(b"hello world").unwrap();
    assert!(w.flush().is_err());
    let written_after_err = bytes.lock().unwrap().len();

    assert!(w.write_all(b"more").is_err());
    assert!(w.flush().is_err());
    assert!(w.write_compressed_blocks(&precompressed).is_err());
    assert!(w.finish().is_err());
    assert_eq!(bytes.lock().unwrap().len(), written_after_err);
    assert!(!bytes.lock().unwrap().ends_with(&EOF_BLOCK));
}
