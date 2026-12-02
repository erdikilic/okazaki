//! `ParallelReader::par_transform_on_pool`: output in input order for every input format and
//! output compression, and a failing or panicking transform that stops the pipeline.

use std::io::{Read, Write};
use std::num::NonZeroUsize;
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

use okazaki_bgzf::parallel_gz::ParallelGzConfig;
use okazaki_fastq::{
    Compression, CompressionLevel, ParallelReader, Writer, WriterBuilder, append_fastq_ascii,
};

fn pool(n: usize) -> Arc<rayon::ThreadPool> {
    Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap(),
    )
}

/// `n` records of varying length named `r0`, `r1`, ...
fn fastq(n: usize) -> Vec<u8> {
    let mut out = Vec::new();
    for i in 0..n {
        let len = 50 + (i * 37) % 250;
        writeln!(out, "@r{i} sample").unwrap();
        out.extend((0..len).map(|k| b"ACGTN"[(k * 7 + i) % 5]));
        out.extend_from_slice(b"\n+\n");
        out.extend((0..len).map(|k| b'!' + ((k + i) % 41) as u8));
        out.push(b'\n');
    }
    out
}

fn tmp(name: &str, bytes: &[u8]) -> PathBuf {
    let p = std::env::temp_dir().join(format!("okazaki_transform_{}_{name}", std::process::id()));
    std::fs::write(&p, bytes).unwrap();
    p
}

fn compress(text: &[u8], compression: Compression) -> Vec<u8> {
    let mut w = WriterBuilder::new()
        .set_compression(compression)
        .set_compression_level(CompressionLevel::FAST)
        .build_from_writer(Vec::new())
        .unwrap();
    w.write_all(text).unwrap();
    w.finish().unwrap()
}

/// Keeps every record whose number is not a multiple of 3, with its header cut to the read ID.
fn expected(text: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    let mut reader = okazaki_fastq::Reader::new(text);
    let mut rec = okazaki_fastq::Record::default();
    let mut i = 0usize;
    while reader.read_record(&mut rec).unwrap() {
        let r = rec.as_ref();
        if !i.is_multiple_of(3) {
            append_fastq_ascii(&mut out, r.id(), r.sequence(), r.quality_scores());
        }
        i += 1;
    }
    out
}

fn transform(batch: &okazaki_fastq::ZeroCopyBatch, out: &mut Vec<u8>) -> std::io::Result<()> {
    for r in batch.iter() {
        let n: usize = std::str::from_utf8(&r.id()[1..]).unwrap().parse().unwrap();
        if !n.is_multiple_of(3) {
            append_fastq_ascii(out, r.id(), r.sequence(), r.quality_scores());
        }
    }
    Ok(())
}

fn decode(bytes: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    okazaki_fastq::ReaderBuilder::new()
        .build_from_reader(std::io::Cursor::new(bytes.to_vec()))
        .unwrap()
        .into_inner()
        .read_to_end(&mut out)
        .unwrap();
    out
}

#[test]
fn output_keeps_the_input_order_for_every_format() {
    // About 6 MB: many batches per input.
    let text = fastq(40_000);
    let want = expected(&text);
    let small_gz = ParallelGzConfig::default()
        .set_min_parallel_bytes(0)
        .set_chunk_compressed_bytes(64 << 10)
        .set_min_chunk_bytes(16 << 10);
    let inputs = [
        ("plain.fq", text.clone()),
        ("bgzf.fq.gz", compress(&text, Compression::Bgzf)),
        ("gzip.fq.gz", compress(&text, Compression::Gzip)),
    ];
    for (name, bytes) in inputs {
        let path = tmp(name, &bytes);
        for threads in [1, 2, 4] {
            let reader = ParallelReader::from_path(&path)
                .unwrap()
                .set_parallel_gz_config(small_gz.clone());
            let pool = pool(threads);

            let mut plain = Writer::new(Vec::new());
            reader
                .par_transform_on_pool(&pool, &mut plain, transform)
                .unwrap();
            assert!(plain.finish().unwrap() == want, "{name} {threads}: plain");

            let mut bgzf = WriterBuilder::new()
                .set_compression(Compression::Bgzf)
                .set_compression_level(CompressionLevel::FAST)
                .build_from_writer(Vec::new())
                .unwrap();
            reader
                .par_transform_on_pool(&pool, &mut bgzf, transform)
                .unwrap();
            assert!(
                decode(&bgzf.finish().unwrap()) == want,
                "{name} {threads}: bgzf"
            );

            let mut mt = WriterBuilder::new()
                .set_compression(Compression::Gzip)
                .set_worker_count(NonZeroUsize::new(2).unwrap())
                .build_from_writer(Vec::new())
                .unwrap();
            reader
                .par_transform_on_pool(&pool, &mut mt, transform)
                .unwrap();
            assert!(
                decode(&mt.finish().unwrap()) == want,
                "{name} {threads}: mt"
            );
        }
        std::fs::remove_file(&path).unwrap();
    }
}

#[test]
fn several_inputs_append_to_one_writer() {
    let (a, b) = (fastq(3_000), fastq(5_000));
    let (pa, pb) = (
        tmp("first.fq", &a),
        tmp("second.fq.gz", &compress(&b, Compression::Gzip)),
    );
    let mut writer = Writer::new(Vec::new());
    for p in [&pa, &pb] {
        ParallelReader::from_path(p)
            .unwrap()
            .par_transform_on_pool(&pool(3), &mut writer, transform)
            .unwrap();
    }
    assert_eq!(
        writer.finish().unwrap(),
        [expected(&a), expected(&b)].concat()
    );
}

#[test]
fn failing_or_panicking_transform_stops_without_hanging() {
    let text = fastq(100_000);
    let path = tmp("fail.fq", &text);
    let reader = ParallelReader::from_path(&path).unwrap();
    for threads in [1, 2, 4] {
        let calls = AtomicUsize::new(0);
        let mut writer = Writer::new(Vec::new());
        let err = reader
            .par_transform_on_pool(&pool(threads), &mut writer, |batch, out| {
                if calls.fetch_add(1, Ordering::Relaxed) == 3 {
                    return Err(std::io::Error::other("transform failed"));
                }
                transform(batch, out)
            })
            .unwrap_err();
        assert_eq!(err.to_string(), "transform failed");

        let res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let mut writer = Writer::new(Vec::new());
            reader.par_transform_on_pool(&pool(threads), &mut writer, |_, _| {
                panic!("transform panicked")
            })
        }));
        let payload = res.unwrap_err();
        assert_eq!(payload.downcast_ref::<&str>(), Some(&"transform panicked"));
    }
}

#[test]
fn transform_can_run_on_a_worker_of_its_pool() {
    let text = fastq(20_000);
    let path = tmp("on_pool.fq", &text);
    let pool = pool(2);
    let out = pool.install(|| {
        let mut writer = Writer::new(Vec::new());
        ParallelReader::from_path(&path)
            .unwrap()
            .par_transform_on_pool(&pool, &mut writer, transform)
            .unwrap();
        writer.finish().unwrap()
    });
    assert_eq!(out, expected(&text));
}

/// Accepts the given number of bytes, then fails every write.
struct FailingSink(usize);

impl Write for FailingSink {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        if self.0 < buf.len() {
            return Err(std::io::Error::other("disk full"));
        }
        self.0 -= buf.len();
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

#[test]
fn failing_writer_stops_the_reader() {
    let text = fastq(100_000);
    let path = tmp("disk_full.fq", &text);
    for threads in [1, 3] {
        let mut writer = Writer::new(FailingSink(1 << 20));
        let err = ParallelReader::from_path(&path)
            .unwrap()
            .par_transform_on_pool(&pool(threads), &mut writer, transform)
            .unwrap_err();
        assert_eq!(err.to_string(), "disk full");
    }
}
