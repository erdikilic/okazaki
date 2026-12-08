//! Reading with `set_scan_quality_lines(false)` against the default mode: on valid input every
//! reader returns the same records in both modes, for plain, gzip and BGZF input; on input whose
//! qualities contain line breaks, the mode accepts them as documented.

mod common;

use std::io::{Cursor, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use common::{Rec, reference_records};
use flate2::write::GzEncoder;
use okazaki_bgzf::CompressionLevel;
use okazaki_bgzf::parallel_gz::ParallelGzConfig;
use okazaki_fastq::{
    MultiReader, PairedReader, ParallelReader, ParseError, ParseErrorKind, Reader, ReaderBuilder,
    Record, RecordBatch,
};

/// Both modes: `true` searches every quality line (the default), `false` takes the quality by
/// length.
const MODES: [bool; 2] = [true, false];

struct XorShift(u64);

impl XorShift {
    fn below(&mut self, n: u64) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0 % n
    }
}

/// Length of the next read: empty, short, around the 64-byte scan blocks, or, with `long`,
/// thousands of bases, a few of them longer than the 256 KiB positioned reads.
fn read_len(r: &mut XorShift, long: bool) -> usize {
    match r.below(if long { 10 } else { 8 }) {
        0 => 0,
        1 => 1,
        2 => 62 + r.below(5) as usize,
        3 => 126 + r.below(5) as usize,
        4..=7 => r.below(300) as usize,
        8 if r.below(40) == 0 => 256 * 1024 + r.below(70_000) as usize,
        _ => 1_000 + r.below(60_000) as usize,
    }
}

/// Valid FASTQ text of about `target` bytes: LF and CRLF lines, descriptions with `@` and `+`,
/// named `+` lines, qualities starting with `@` or `+`, and, depending on the seed, a final
/// record without its line end or blank lines after the last record.
fn gen_fastq(seed: u64, target: usize, long: bool) -> Vec<u8> {
    let mut r = XorShift(seed | 1);
    let mut out = Vec::with_capacity(target + 1024);
    let mut i = 0u64;
    let mut last_eol: &[u8] = b"\n";
    let mut last_len = 1;
    while out.len() < target || i == 0 {
        let eol: &[u8] = if r.below(4) == 0 { b"\r\n" } else { b"\n" };
        let len = read_len(&mut r, long);
        write!(out, "@r{i}").unwrap();
        if r.below(3) == 0 {
            write!(out, " k=@+{}", r.below(1000)).unwrap();
        }
        out.extend_from_slice(eol);
        out.extend((0..len).map(|_| b"ACGTN"[r.below(5) as usize]));
        out.extend_from_slice(eol);
        out.push(b'+');
        if r.below(4) == 0 {
            write!(out, "r{i}").unwrap();
        }
        out.extend_from_slice(eol);
        out.extend((0..len).map(|k| match (k, r.below(8)) {
            (0, 0) => b'@',
            (0, 1) => b'+',
            _ => b'!' + r.below(94) as u8,
        }));
        out.extend_from_slice(eol);
        (last_eol, last_len) = (eol, len);
        i += 1;
    }
    match r.below(4) {
        // A final record with a quality has no line end.
        0 if last_len > 0 => out.truncate(out.len() - last_eol.len()),
        1 => out.extend_from_slice(b"\n\r\n"),
        _ => {},
    }
    out
}

fn gzip(raw: &[u8]) -> Vec<u8> {
    let mut e = GzEncoder::new(Vec::new(), flate2::Compression::fast());
    e.write_all(raw).unwrap();
    e.finish().unwrap()
}

/// BGZF with blocks of at most `block` uncompressed bytes, so that records straddle blocks.
fn bgzf(raw: &[u8], block: usize) -> Vec<u8> {
    let mut w = okazaki_bgzf::Writer::with_level(Vec::new(), CompressionLevel::FAST);
    for chunk in raw.chunks(block) {
        w.write_all(chunk).unwrap();
        w.flush().unwrap();
    }
    w.finish().unwrap()
}

fn pool(threads: usize) -> Arc<rayon::ThreadPool> {
    Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap(),
    )
}

/// Parallel gzip settings that decode a few MiB in many chunks.
fn small_gz_config() -> ParallelGzConfig {
    ParallelGzConfig::default()
        .set_min_parallel_bytes(0)
        .set_chunk_compressed_bytes(64 << 10)
        .set_min_chunk_bytes(16 << 10)
}

/// A temporary file, removed on drop.
struct TempFile(PathBuf);

impl TempFile {
    fn new(tag: &str, bytes: &[u8]) -> Self {
        use std::sync::atomic::{AtomicUsize, Ordering};
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let n = NEXT.fetch_add(1, Ordering::Relaxed);
        let path =
            std::env::temp_dir().join(format!("okazaki_fq_qual_{}_{n}_{tag}", std::process::id()));
        std::fs::write(&path, bytes).unwrap();
        Self(path)
    }

    fn path(&self) -> &Path {
        &self.0
    }
}

impl Drop for TempFile {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

fn rec(r: okazaki_fastq::RecordRef<'_>) -> Rec {
    (
        r.head().to_vec(),
        r.sequence().to_vec(),
        r.quality_scores().to_vec(),
    )
}

fn sorted(mut v: Vec<Rec>) -> Vec<Rec> {
    v.sort();
    v
}

/// Records of a sequential reader, read one at a time.
fn read_records<R: std::io::Read>(mut reader: Reader<R>) -> std::io::Result<Vec<Rec>> {
    let mut out = Vec::new();
    let mut r = Record::default();
    while reader.read_record(&mut r)? {
        out.push(rec(r.as_ref()));
    }
    Ok(out)
}

/// Records of a sequential reader, read in batches.
fn read_batches<R: std::io::Read>(mut reader: Reader<R>) -> std::io::Result<Vec<Rec>> {
    let mut out = Vec::new();
    let mut batch = RecordBatch::default();
    while reader.read_batch(&mut batch)? > 0 {
        out.extend(batch.iter().map(rec));
    }
    Ok(out)
}

/// Records delivered by a parallel pass, sorted.
fn par_records(reader: &ParallelReader, threads: usize) -> std::io::Result<Vec<Rec>> {
    let seen = Mutex::new(Vec::new());
    reader.par_for_each_batch_on_pool(&pool(threads), |b| {
        let local: Vec<Rec> = b.iter().map(rec).collect();
        seen.lock().unwrap().extend(local);
        Ok(())
    })?;
    Ok(sorted(seen.into_inner().unwrap()))
}

/// The input files of one generated FASTQ text.
struct Inputs {
    raw: Vec<u8>,
    plain: TempFile,
    gz: TempFile,
    bgz: TempFile,
}

impl Inputs {
    fn new(raw: Vec<u8>) -> Self {
        Self {
            plain: TempFile::new("plain.fq", &raw),
            gz: TempFile::new("fq.gz", &gzip(&raw)),
            bgz: TempFile::new("fq.bgz", &bgzf(&raw, 7_000)),
            raw,
        }
    }

    fn par(&self, path: &Path, scan: bool) -> ParallelReader {
        ParallelReader::from_path(path)
            .unwrap()
            .set_parallel_gz_config(small_gz_config())
            .set_bgzf_blocks_per_batch(1)
            .set_scan_quality_lines(scan)
    }

    /// The records of every sequential reader (in input order) and every parallel reader
    /// (sorted), labelled, in mode `scan`.
    fn read_all(&self, scan: bool) -> Vec<(String, std::io::Result<Vec<Rec>>)> {
        let mut out: Vec<(String, std::io::Result<Vec<Rec>>)> = Vec::new();
        let mut push = |label: &str, res| out.push((label.to_string(), res));

        let mut r = Reader::new(Cursor::new(self.raw.clone()));
        r.set_scan_quality_lines(scan);
        assert_eq!(r.scan_quality_lines(), scan);
        push("Reader::read_record", read_records(r));
        let mut r = Reader::with_capacity(Cursor::new(self.raw.clone()), 64 << 10);
        r.set_scan_quality_lines(scan);
        push("Reader::read_batch, 64 KiB buffer", read_batches(r));
        for (label, path) in [("gzip", &self.gz), ("bgzf", &self.bgz)] {
            let bytes = std::fs::read(path.path()).unwrap();
            let r = ReaderBuilder::new()
                .set_scan_quality_lines(scan)
                .build_from_reader(Cursor::new(bytes))
                .unwrap();
            push(&format!("ReaderBuilder {label}"), read_batches(r));
        }
        let seq = self
            .par(self.plain.path(), scan)
            .sequential_reader()
            .unwrap();
        push("ParallelReader::sequential_reader", read_records(seq));

        for threads in [1, 2] {
            let p = self.par(self.plain.path(), scan);
            assert_eq!(p.scan_quality_lines(), scan);
            push(
                &format!("ParallelReader plain, {threads} threads"),
                par_records(&p, threads),
            );
            push(
                &format!("ParallelReader gzip, {threads} threads"),
                par_records(&self.par(self.gz.path(), scan), threads),
            );
        }
        for marks in [false, true] {
            let p = self.par(self.bgz.path(), scan).set_bgzf_record_scan(marks);
            push(
                &format!("ParallelReader bgzf, marks {marks}"),
                par_records(&p, 2),
            );
        }
        let stream = ParallelReader::from_reader(Cursor::new(self.raw.clone())).unwrap();
        push(
            "ParallelReader stream",
            par_records(&stream.set_scan_quality_lines(scan), 2),
        );
        out
    }
}

/// Every reader returns the records of the reference parser, in both modes, on many generated
/// files: short and long reads, plain, gzip and BGZF.
#[test]
fn both_modes_read_identical_records_from_valid_files() {
    let files: Vec<(u64, usize, bool)> = (0..60u64)
        .map(|s| (s, 2_000 + (s as usize % 7) * 9_000, false))
        .chain((0..12u64).map(|s| (1_000 + s, 300_000 + (s as usize % 3) * 200_000, true)))
        .chain((0..2u64).map(|s| (2_000 + s, 5 << 20, true)))
        .collect();
    for (seed, target, long) in files {
        let inputs = Inputs::new(gen_fastq(seed, target, long));
        let expected = reference_records(&inputs.raw);
        let expected_sorted = sorted(expected.clone());
        for scan in MODES {
            for (label, got) in inputs.read_all(scan) {
                let got = got.unwrap_or_else(|e| panic!("seed {seed}, {label}, scan {scan}: {e}"));
                let want = if label.starts_with("ParallelReader") && !label.contains("sequential") {
                    &expected_sorted
                } else {
                    &expected
                };
                assert!(
                    got == *want,
                    "seed {seed}, {label}, scan {scan}: {} records, expected {}",
                    got.len(),
                    want.len()
                );
            }
        }
    }
}

/// The paired and multi-file readers pass the mode to every file.
#[test]
fn paired_and_multi_readers_read_identical_records_in_both_modes() {
    for seed in 0..6u64 {
        let raw = gen_fastq(seed + 77, 400_000, seed % 2 == 0);
        let expected = reference_records(&raw);
        let inputs = Inputs::new(raw);
        for scan in MODES {
            let open = |p: &TempFile| inputs.par(p.path(), true);
            let paired = PairedReader::new(open(&inputs.plain), open(&inputs.bgz))
                .set_scan_quality_lines(scan);
            let mut pairs = Vec::new();
            for pair in paired.pairs().unwrap() {
                let (r1, r2) = pair.unwrap();
                assert_eq!(r1, r2);
                pairs.push(rec(r1.as_ref()));
            }
            assert_eq!(pairs, expected, "seed {seed}, scan {scan}, pairs");
            for threads in [1, 4] {
                let seen = Mutex::new(Vec::new());
                paired
                    .par_for_each_batch_on_pool(&pool(threads), |batch| {
                        let local: Vec<Rec> = batch
                            .iter()
                            .map(|(a, b)| {
                                assert_eq!(a, b);
                                rec(a)
                            })
                            .collect();
                        seen.lock().unwrap().extend(local);
                        Ok(())
                    })
                    .unwrap();
                assert_eq!(
                    sorted(seen.into_inner().unwrap()),
                    sorted(expected.clone()),
                    "seed {seed}, scan {scan}, paired, {threads} threads"
                );
            }

            let multi = || {
                MultiReader::new(vec![
                    open(&inputs.plain),
                    open(&inputs.gz),
                    open(&inputs.bgz),
                ])
                .unwrap()
                .set_scan_quality_lines(scan)
            };
            assert_eq!(multi().scan_quality_lines(), scan);
            let tuples: Vec<Rec> = multi()
                .records()
                .unwrap()
                .map(|t| {
                    let t = t.unwrap();
                    assert!(t.iter().all(|r| *r == t[0]));
                    rec(t[0].as_ref())
                })
                .collect();
            assert_eq!(tuples, expected, "seed {seed}, scan {scan}, multi");
            let seen = Mutex::new(Vec::new());
            multi()
                .par_for_each_batch_on_pool(&pool(2), |batch| {
                    let local: Vec<Rec> = batch.stream(2).map(rec).collect();
                    seen.lock().unwrap().extend(local);
                    Ok(())
                })
                .unwrap();
            assert_eq!(
                sorted(seen.into_inner().unwrap()),
                sorted(expected.clone()),
                "seed {seed}, scan {scan}, multi parallel"
            );
        }
    }
}

/// `n` LF records of at least two bases, as text and as records.
fn simple_records(n: usize, long: bool) -> Vec<Rec> {
    let mut r = XorShift(0x5eed);
    (0..n)
        .map(|i| {
            let len = 2 + read_len(&mut r, long);
            let head = format!("s{i}").into_bytes();
            let seq: Vec<u8> = (0..len).map(|_| b"ACGT"[r.below(4) as usize]).collect();
            let qual: Vec<u8> = (0..len).map(|_| b'#' + r.below(40) as u8).collect();
            (head, seq, qual)
        })
        .collect()
}

/// FASTQ text of `recs`, each quality written as it is.
fn text_of(recs: &[Rec]) -> Vec<u8> {
    let mut raw = Vec::new();
    for (head, seq, qual) in recs {
        raw.push(b'@');
        raw.extend_from_slice(head);
        raw.push(b'\n');
        raw.extend_from_slice(seq);
        raw.extend_from_slice(b"\n+\n");
        raw.extend_from_slice(qual);
        raw.push(b'\n');
    }
    raw
}

/// Text whose records of index `i % 5 == 2` have a quality with a line break inside, of the
/// sequence length in total, and the records read with `set_scan_quality_lines(false)`: the
/// qualities contain the `\n`.
fn split_quality_text(n: usize, long: bool) -> (Vec<u8>, Vec<Rec>) {
    let mut recs = simple_records(n, long);
    for (i, (_, _, qual)) in recs.iter_mut().enumerate() {
        if i % 5 == 2 {
            let at = 1 + (i * 7919) % (qual.len() - 1);
            qual[at] = b'\n';
        }
    }
    (text_of(&recs), recs)
}

/// The documented acceptance: a quality with a line break of the sequence length in total is
/// returned with the `\n` inside it. The default mode rejects the first such record. A parallel
/// pass that succeeds returns the records of the sequential reader.
#[test]
fn qualities_with_line_breaks_are_accepted_only_when_not_scanned() {
    for long in [false, true] {
        let (raw, recs) = split_quality_text(if long { 400 } else { 3_000 }, long);
        let inputs = Inputs::new(raw);
        let first_bad = &recs[2];

        for (label, got) in inputs.read_all(true) {
            let err = got.expect_err(&label);
            let pe = ParseError::from_io_error(&err).unwrap_or_else(|| panic!("{label}: {err}"));
            assert!(
                matches!(pe.kind(), ParseErrorKind::LengthMismatch { .. }),
                "{label}: {pe}"
            );
            if label.starts_with("Reader") {
                assert_eq!(pe.name(), Some(&first_bad.0[..]), "{label}");
            }
        }
        for (label, got) in inputs.read_all(false) {
            let parallel = label.starts_with("ParallelReader") && !label.contains("sequential");
            let partitioned = parallel && (label.contains("plain, 2") || label.contains("gzip, 2"));
            match got {
                Ok(got) if parallel => assert!(got == sorted(recs.clone()), "{label}"),
                Ok(got) => assert!(got == recs, "{label}"),
                // Records read from the middle of the input may not line up with the
                // sequential walk.
                Err(_) if partitioned => {},
                Err(e) => panic!("long {long}, {label}: {e}"),
            }
        }
    }
}

/// A record whose bytes after the sequence length do not end the line is reported with the
/// error of the default mode, in every reader.
#[test]
fn records_without_a_line_end_after_the_quality_fail_in_both_modes() {
    let mut recs = simple_records(2_000, false);
    // One quality line a byte longer than its sequence, far from both ends of the input.
    let bad = recs.len() / 2;
    recs[bad].2.push(b'I');
    let inputs = Inputs::new(text_of(&recs));
    for scan in MODES {
        for (label, got) in inputs.read_all(scan) {
            let err = got.expect_err(&label);
            let pe = ParseError::from_io_error(&err).unwrap_or_else(|| panic!("{label}: {err}"));
            match pe.kind() {
                ParseErrorKind::LengthMismatch { sequence, quality } => {
                    assert_eq!(sequence, recs[bad].1.len(), "{label}, scan {scan}");
                    assert_eq!(quality, sequence + 1, "{label}, scan {scan}");
                },
                kind => panic!("{label}, scan {scan}: {kind:?}"),
            }
        }
    }
}

#[cfg(feature = "async")]
#[tokio::test]
async fn async_reader_reads_identical_records_in_both_modes() {
    use okazaki_fastq::r#async::Reader as AsyncReader;
    for seed in 0..8u64 {
        let raw = gen_fastq(seed + 500, 300_000, seed % 2 == 1);
        let expected = reference_records(&raw);
        for scan in MODES {
            let mut reader = AsyncReader::with_capacity(&raw[..], 64 << 10);
            reader.set_scan_quality_lines(scan);
            assert_eq!(reader.scan_quality_lines(), scan);
            let mut got = Vec::new();
            let mut r = Record::default();
            while reader.read_record(&mut r).await.unwrap() {
                got.push(rec(r.as_ref()));
            }
            assert!(got == expected, "seed {seed}, scan {scan}");
        }
    }
    let (raw, recs) = split_quality_text(50, false);
    let mut reader = AsyncReader::new(&raw[..]);
    reader.set_scan_quality_lines(false);
    let mut got = Vec::new();
    let mut batch = RecordBatch::default();
    while reader.read_batch(&mut batch).await.unwrap() > 0 {
        got.extend(batch.iter().map(rec));
    }
    assert_eq!(got, recs);
}
