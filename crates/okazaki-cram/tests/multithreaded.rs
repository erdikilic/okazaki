//! Multithreaded CRAM reader and writer tests: parity with single-threaded I/O, shared reference
//! sources, parallel unordered container scans, pool-nested deadlock safety, and error/drop paths.

#![cfg(feature = "rayon")]

use std::collections::BTreeMap;
use std::io::{self, Cursor, Write};
use std::num::NonZeroUsize;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

use md5::{Digest, Md5};
use okazaki_cram::{
    MemoryReference, MultithreadedReader, MultithreadedWriter, Reader, ReaderBuilder, Record,
    RefCacheReference, ReferenceMode, SyncReferenceSource, Version, WriterBuilder, crai,
};
use okazaki_fasta::SharedReference;
use okazaki_sam::{AuxValueBuf, CigarKind, CigarOp, Flags, Header, Tag};

fn make_pool(threads: usize) -> Arc<rayon::ThreadPool> {
    Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap(),
    )
}

fn md5_hex(bases: &[u8]) -> String {
    let digest = Md5::digest(bases);
    digest.iter().map(|b| format!("{b:02x}")).collect()
}

type Dataset = (Header, Vec<Record>, Vec<(String, Vec<u8>)>);

fn synthetic_dataset() -> Dataset {
    let mut seq1 = Vec::with_capacity(4096);
    let mut seq2 = Vec::with_capacity(4096);
    for i in 0..4096 {
        seq1.push(b"ACGT"[(i * 7 + 3) % 4]);
        seq2.push(b"TGCA"[(i * 5 + 1) % 4]);
    }
    let m5_1 = md5_hex(&seq1);
    let m5_2 = md5_hex(&seq2);

    let sam_header = format!(
        "@HD\tVN:1.6\tSO:coordinate\n\
         @SQ\tSN:chr1\tLN:{}\tM5:{m5_1}\n\
         @SQ\tSN:chr2\tLN:{}\tM5:{m5_2}\n\
         @RG\tID:rg1\tSM:sample\n",
        seq1.len(),
        seq2.len(),
    );
    let header = Header::parse_sam_text(sam_header.as_bytes()).unwrap();

    let mut records = Vec::new();
    for i in 0..160usize {
        let (ref_id, ref_bases) = if i < 100 {
            (0usize, &seq1)
        } else {
            (1usize, &seq2)
        };
        let pos = ((i % 100) * 30 + 1) as u32;
        let len = 25usize;
        let mut read_seq = ref_bases[(pos - 1) as usize..(pos - 1) as usize + len].to_vec();
        // Introduce deterministic mismatches so reference reconstruction is exercised.
        read_seq[i % len] = match read_seq[i % len] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let qual: Vec<u8> = (0..len).map(|j| 20 + ((i + j) % 20) as u8).collect();
        records.push(Record {
            name: format!("read_{i:04}").into_bytes(),
            flags: if i % 2 == 0 {
                Flags::empty()
            } else {
                Flags::REVERSE_COMPLEMENTED
            },
            reference_id: Some(ref_id),
            alignment_start: Some(pos),
            mapping_quality: Some(60),
            cigar: vec![CigarOp::new(CigarKind::Match, len as u32)],
            sequence: read_seq,
            quality_scores: qual,
            aux: vec![
                (Tag::from(*b"AS"), AuxValueBuf::Int32(i as i32)),
                (Tag::from(*b"RG"), AuxValueBuf::String(b"rg1".to_vec())),
            ],
            ..Record::default()
        });
    }
    // Add unmapped reads at the end.
    for i in 0..20usize {
        records.push(Record {
            name: format!("unmapped_{i:02}").into_bytes(),
            flags: Flags::UNMAPPED,
            sequence: b"ACGTACGTACGT".to_vec(),
            quality_scores: vec![30; 12],
            ..Record::default()
        });
    }

    (
        header,
        records,
        vec![("chr1".to_owned(), seq1), ("chr2".to_owned(), seq2)],
    )
}

fn memory_ref(refs: &[(String, Vec<u8>)]) -> Arc<dyn SyncReferenceSource> {
    let mut mem = MemoryReference::new();
    for (name, seq) in refs {
        mem.insert(name.as_bytes(), seq.as_slice());
    }
    Arc::new(mem)
}

fn temp_path(label: &str) -> std::path::PathBuf {
    static COUNTER: AtomicUsize = AtomicUsize::new(0);
    let n = COUNTER.fetch_add(1, Ordering::Relaxed);
    std::env::temp_dir().join(format!(
        "okazaki-cram-mt-{}-{}-{n}",
        std::process::id(),
        label
    ))
}

fn write_single_threaded(
    header: &Header,
    records: &[Record],
    mem: Option<Arc<dyn SyncReferenceSource>>,
    mode: ReferenceMode,
    version: Version,
    records_per_slice: usize,
    slices_per_container: usize,
) -> (Vec<u8>, crai::Index) {
    let mut builder = WriterBuilder::new()
        .set_version(version)
        .set_records_per_slice(records_per_slice)
        .set_slices_per_container(slices_per_container)
        .set_reference_mode(mode);
    if let Some(m) = mem {
        builder = builder.set_shared_reference(m);
    }
    let mut writer = builder.build_from_writer(Vec::new()).unwrap();
    writer.write_header(header).unwrap();
    for r in records {
        writer.write_record(r).unwrap();
    }
    writer.finish_with_index().unwrap()
}

fn read_single_threaded(cram: &[u8], mem: Option<Arc<dyn SyncReferenceSource>>) -> Vec<Record> {
    let mut builder = ReaderBuilder::new();
    if let Some(m) = mem {
        builder = builder.set_shared_reference(m);
    }
    let mut reader = builder.build_from_reader(cram);
    reader.read_header().unwrap();
    reader.records().collect::<io::Result<Vec<_>>>().unwrap()
}

#[test]
fn mt_reader_matches_single_threaded_across_modes_and_layouts() {
    let (header, records, refs) = synthetic_dataset();
    let mem = memory_ref(&refs);

    // Prepare a FASTA + .fai for SharedReference and a local REF_CACHE directory.
    let fasta_path = temp_path("ref.fa");
    let mut fai_os = fasta_path.as_os_str().to_owned();
    fai_os.push(".fai");
    let fai_path = std::path::PathBuf::from(fai_os);
    let mut fasta_bytes = Vec::new();
    for (name, seq) in &refs {
        fasta_bytes.extend_from_slice(format!(">{name}\n").as_bytes());
        fasta_bytes.extend_from_slice(seq);
        fasta_bytes.push(b'\n');
    }
    std::fs::write(&fasta_path, &fasta_bytes).unwrap();
    let fai = okazaki_fasta::fai::Index::build(fasta_bytes.as_slice()).unwrap();
    let mut fai_buf = Vec::new();
    fai.write(&mut fai_buf).unwrap();
    std::fs::write(&fai_path, &fai_buf).unwrap();
    let shared_fasta: Arc<dyn SyncReferenceSource> =
        Arc::new(SharedReference::from_path(&fasta_path).unwrap());

    let cache_dir = temp_path("refcache");
    std::fs::create_dir_all(&cache_dir).unwrap();
    for (_, seq) in &refs {
        let hex = md5_hex(seq);
        let dir = cache_dir.join(&hex[0..2]).join(&hex[2..4]);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join(&hex[4..]), seq).unwrap();
    }
    let ref_cache: Arc<dyn SyncReferenceSource> =
        Arc::new(RefCacheReference::from_dirs(vec![cache_dir.clone()]));

    let pool = make_pool(2);

    for (mode, rps, spc, version) in [
        (ReferenceMode::External, 15, 1, Version::V3_0),
        (ReferenceMode::External, 15, 3, Version::V3_1),
        (ReferenceMode::Embedded, 15, 2, Version::V3_0),
        (ReferenceMode::None, 15, 2, Version::V3_1),
    ] {
        let ref_opt = (mode != ReferenceMode::None).then(|| Arc::clone(&mem));
        let (cram, _) =
            write_single_threaded(&header, &records, ref_opt.clone(), mode, version, rps, spc);
        let expected = read_single_threaded(&cram, ref_opt);

        // Test with MemoryReference (or None).
        let mut b = ReaderBuilder::new().set_rayon_pool(Arc::clone(&pool));
        if mode == ReferenceMode::External {
            b = b.set_shared_reference(Arc::clone(&mem));
        }
        let mut mt = b.build_multithreaded_from_reader(Cursor::new(cram.clone()));
        assert!(mt.header().is_none());
        assert!(mt.file_definition().is_none());
        let parsed_hdr = mt.read_header().unwrap().clone();
        assert_eq!(mt.header(), Some(&parsed_hdr));
        assert!(mt.file_definition().is_some());
        let got: Vec<Record> = mt.records().collect::<io::Result<_>>().unwrap();
        assert_eq!(got, expected, "MemoryReference mode={mode:?} spc={spc}");

        if mode == ReferenceMode::External {
            // Test with SharedReference.
            let mut mt_fasta = ReaderBuilder::new()
                .set_worker_count(NonZeroUsize::new(2).unwrap())
                .set_shared_reference(Arc::clone(&shared_fasta))
                .build_multithreaded_from_reader(Cursor::new(cram.clone()));
            mt_fasta.read_header().unwrap();
            let got_fasta: Vec<Record> = mt_fasta.records().collect::<io::Result<_>>().unwrap();
            assert_eq!(got_fasta, expected, "SharedReference spc={spc}");

            // Test with RefCacheReference.
            let mut mt_cache = ReaderBuilder::new()
                .set_rayon_pool(Arc::clone(&pool))
                .set_shared_reference(Arc::clone(&ref_cache))
                .build_multithreaded_from_reader(Cursor::new(cram));
            mt_cache.read_header().unwrap();
            let got_cache: Vec<Record> = mt_cache.records().collect::<io::Result<_>>().unwrap();
            assert_eq!(got_cache, expected, "RefCacheReference spc={spc}");
        }
    }

    let _ = std::fs::remove_file(&fasta_path);
    let _ = std::fs::remove_file(&fai_path);
    let _ = std::fs::remove_dir_all(&cache_dir);
}

#[test]
fn mt_writer_matches_single_threaded_records_and_crai() {
    let (header, records, refs) = synthetic_dataset();
    let mem = memory_ref(&refs);
    let pool = make_pool(2);

    for (mode, rps, spc, version) in [
        (ReferenceMode::External, 15, 1, Version::V3_0),
        (ReferenceMode::External, 15, 3, Version::V3_1),
        (ReferenceMode::Embedded, 15, 2, Version::V3_0),
        (ReferenceMode::None, 15, 2, Version::V3_1),
    ] {
        let ref_opt = (mode != ReferenceMode::None).then(|| Arc::clone(&mem));
        let (st_cram, st_index) =
            write_single_threaded(&header, &records, ref_opt.clone(), mode, version, rps, spc);
        let st_decoded = read_single_threaded(&st_cram, ref_opt.clone());

        let mut builder = WriterBuilder::new()
            .set_version(version)
            .set_records_per_slice(rps)
            .set_slices_per_container(spc)
            .set_reference_mode(mode)
            .set_rayon_pool(Arc::clone(&pool));
        if let Some(m) = ref_opt.clone() {
            builder = builder.set_shared_reference(m);
        }
        let mut mt_writer = builder.build_multithreaded_from_writer(Vec::new()).unwrap();
        mt_writer.write_header(&header).unwrap();
        for r in &records {
            mt_writer.write_record(r).unwrap();
        }
        let (mt_cram, mt_index) = mt_writer.finish_with_index().unwrap();

        // Decoded records must match single-threaded Writer identically.
        let mt_decoded = read_single_threaded(&mt_cram, ref_opt.clone());
        assert_eq!(mt_decoded, st_decoded, "records mode={mode:?} spc={spc}");

        // Rebuilt CRAI from the MT-written CRAM must match the returned CRAI identically.
        let rebuilt = crai::Index::build(mt_cram.as_slice(), None).unwrap();
        assert_eq!(
            mt_index.records(),
            rebuilt.records(),
            "rebuilt CRAI mismatch mode={mode:?} spc={spc}"
        );
        // Slice layout (reference_id, alignment_start, alignment_span) must match single-threaded.
        let spans = |idx: &crai::Index| -> Vec<(i32, i64, i64)> {
            idx.records()
                .iter()
                .map(|r| (r.reference_id, r.alignment_start, r.alignment_span))
                .collect()
        };
        assert_eq!(spans(&mt_index), spans(&st_index));
    }
}

#[test]
fn mt_path_builders_and_default_new_work() {
    let (header, records, _) = synthetic_dataset();
    let path = temp_path("sample.cram");

    let mut writer = WriterBuilder::new()
        .set_records_per_slice(20)
        .set_worker_count(NonZeroUsize::new(2).unwrap())
        .build_multithreaded_from_path(&path)
        .unwrap();
    writer.write_header(&header).unwrap();
    for r in &records {
        writer.write_record(r).unwrap();
    }
    writer.finish().unwrap();

    let mut reader = MultithreadedReader::from_path(&path).unwrap();
    reader.read_header().unwrap();
    let decoded: Vec<Record> = reader.records().collect::<io::Result<_>>().unwrap();
    assert_eq!(decoded.len(), records.len());

    // Also test MultithreadedWriter::new and MultithreadedReader::new defaults.
    let mut default_writer = MultithreadedWriter::new(Vec::new());
    default_writer.write_header(&header).unwrap();
    default_writer.write_record(&records[0]).unwrap();
    let bytes = default_writer.finish().unwrap();

    let mut default_reader = MultithreadedReader::new(Cursor::new(bytes));
    default_reader.read_header().unwrap();
    let mut rec = Record::default();
    assert!(default_reader.read_record(&mut rec).unwrap());
    assert_eq!(rec.name, records[0].name);
    assert!(!default_reader.read_record(&mut rec).unwrap());

    let _ = std::fs::remove_file(&path);
}

#[test]
fn par_for_each_container_on_pool_scans_all_records_and_handles_errors_and_panics() {
    let (header, records, refs) = synthetic_dataset();
    let mem = memory_ref(&refs);
    let (cram, _) = write_single_threaded(
        &header,
        &records,
        Some(Arc::clone(&mem)),
        ReferenceMode::External,
        Version::V3_1,
        10,
        1,
    );
    let expected = read_single_threaded(&cram, Some(Arc::clone(&mem)));
    let pool = make_pool(2);

    // Full scan.
    let collected: std::sync::Mutex<BTreeMap<Vec<u8>, Record>> =
        std::sync::Mutex::new(BTreeMap::new());
    let mut reader = ReaderBuilder::new()
        .set_shared_reference(Arc::clone(&mem))
        .build_multithreaded_from_reader(Cursor::new(cram.clone()));
    reader.read_header().unwrap();
    reader
        .par_for_each_container_on_pool(&pool, |batch| {
            let mut map = collected.lock().unwrap();
            for r in batch {
                map.insert(r.name.clone(), r);
            }
            Ok(())
        })
        .unwrap();
    let map = collected.into_inner().unwrap();
    assert_eq!(map.len(), expected.len());
    for r in &expected {
        assert_eq!(map.get(&r.name), Some(r));
    }

    // Error from callback propagates cleanly.
    let mut reader = ReaderBuilder::new()
        .set_shared_reference(Arc::clone(&mem))
        .build_multithreaded_from_reader(Cursor::new(cram.clone()));
    reader.read_header().unwrap();
    let err = reader
        .par_for_each_container_on_pool(&pool, |_| Err(io::Error::other("stop early")))
        .unwrap_err();
    assert_eq!(err.to_string(), "stop early");

    // Panic in callback propagates without deadlocking.
    let panic_res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let mut reader = ReaderBuilder::new()
            .set_shared_reference(Arc::clone(&mem))
            .build_multithreaded_from_reader(Cursor::new(cram.clone()));
        reader.read_header().unwrap();
        let _ = reader.par_for_each_container_on_pool(&pool, |_| -> io::Result<()> {
            panic!("callback panic");
        });
    }));
    assert!(panic_res.is_err());
}

#[test]
fn pool_nested_calls_do_not_deadlock_on_single_thread_pool() {
    let (header, records, refs) = synthetic_dataset();
    let mem = memory_ref(&refs);
    let pool = make_pool(1);

    let (cram, index) = pool.install(|| {
        let mut writer = WriterBuilder::new()
            .set_records_per_slice(10)
            .set_shared_reference(Arc::clone(&mem))
            .set_rayon_pool(Arc::clone(&pool))
            .build_multithreaded_from_writer(Vec::new())
            .unwrap();
        writer.write_header(&header).unwrap();
        for r in &records {
            writer.write_record(r).unwrap();
        }
        writer.finish_with_index().unwrap()
    });
    assert!(!index.records().is_empty());

    let got = pool.install(|| {
        let mut reader = ReaderBuilder::new()
            .set_shared_reference(Arc::clone(&mem))
            .set_rayon_pool(Arc::clone(&pool))
            .build_multithreaded_from_reader(Cursor::new(cram.clone()));
        reader.read_header().unwrap();
        reader.records().collect::<io::Result<Vec<_>>>().unwrap()
    });
    assert_eq!(got.len(), records.len());

    let count = AtomicUsize::new(0);
    pool.install(|| {
        let mut reader = ReaderBuilder::new()
            .set_shared_reference(Arc::clone(&mem))
            .build_multithreaded_from_reader(Cursor::new(cram.clone()));
        reader.read_header().unwrap();
        reader
            .par_for_each_container_on_pool(&pool, |batch| {
                count.fetch_add(batch.len(), Ordering::Relaxed);
                Ok(())
            })
            .unwrap();
    });
    assert_eq!(count.load(Ordering::Relaxed), records.len());
}

#[test]
fn early_drop_and_errors_do_not_deadlock() {
    let (header, records, refs) = synthetic_dataset();
    let mem = memory_ref(&refs);
    let (mut cram, _) = write_single_threaded(
        &header,
        &records,
        Some(Arc::clone(&mem)),
        ReferenceMode::External,
        Version::V3_0,
        10,
        1,
    );
    let pool = make_pool(2);

    // Early drop of MultithreadedReader after 1 record.
    {
        let mut reader = ReaderBuilder::new()
            .set_shared_reference(Arc::clone(&mem))
            .set_rayon_pool(Arc::clone(&pool))
            .build_multithreaded_from_reader(Cursor::new(cram.clone()));
        reader.read_header().unwrap();
        let mut rec = Record::default();
        assert!(reader.read_record(&mut rec).unwrap());
    }

    // Truncated CRAM triggers error cleanly.
    cram.truncate(cram.len() - 60);
    let mut reader = ReaderBuilder::new()
        .set_shared_reference(Arc::clone(&mem))
        .set_rayon_pool(Arc::clone(&pool))
        .build_multithreaded_from_reader(Cursor::new(cram));
    reader.read_header().unwrap();
    let mut saw_err = false;
    for res in reader.records() {
        if res.is_err() {
            saw_err = true;
            break;
        }
    }
    assert!(saw_err);

    // Failing underlying writer surfaces error in finish().
    #[derive(Debug)]
    struct FailAfter {
        limit: usize,
        written: usize,
    }
    impl Write for FailAfter {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            if self.written + buf.len() > self.limit {
                return Err(io::Error::new(io::ErrorKind::BrokenPipe, "disk full"));
            }
            self.written += buf.len();
            Ok(buf.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }
    let mut writer = WriterBuilder::new()
        .set_records_per_slice(10)
        .set_rayon_pool(Arc::clone(&pool))
        .build_multithreaded_from_writer(FailAfter {
            limit: 512,
            written: 0,
        })
        .unwrap();
    writer.write_header(&header).unwrap();
    for r in &records {
        let _ = writer.write_record(r);
    }
    let err = writer.finish().unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::BrokenPipe);

    // Drop without finish while panicking aborts cleanly.
    let drop_res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let mut writer = WriterBuilder::new()
            .set_records_per_slice(10)
            .set_rayon_pool(Arc::clone(&pool))
            .build_multithreaded_from_writer(Vec::new())
            .unwrap();
        writer.write_header(&header).unwrap();
        writer.write_record(&records[0]).unwrap();
        panic!("aborting writer");
    }));
    assert!(drop_res.is_err());
}

#[test]
fn reader_set_reference_non_sync_works_with_multithreaded() {
    let (header, records, refs) = synthetic_dataset();
    let mut fasta_bytes = Vec::new();
    for (name, seq) in &refs {
        fasta_bytes.extend_from_slice(format!(">{name}\n").as_bytes());
        fasta_bytes.extend_from_slice(seq);
        fasta_bytes.push(b'\n');
    }
    let fai = okazaki_fasta::fai::Index::build(fasta_bytes.as_slice()).unwrap();
    let make_ref =
        || okazaki_fasta::IndexedReader::new(Cursor::new(fasta_bytes.clone()), fai.clone());

    let mut writer = WriterBuilder::new()
        .set_records_per_slice(20)
        .set_reference(make_ref())
        .set_worker_count(NonZeroUsize::new(2).unwrap())
        .build_multithreaded_from_writer(Vec::new())
        .unwrap();
    writer.write_header(&header).unwrap();
    for r in &records {
        writer.write_record(r).unwrap();
    }
    let cram = writer.finish().unwrap();

    let mut mt_reader = ReaderBuilder::new()
        .set_reference(make_ref())
        .set_worker_count(NonZeroUsize::new(2).unwrap())
        .build_multithreaded_from_reader(Cursor::new(cram.clone()));
    mt_reader.read_header().unwrap();
    let mt_recs: Vec<Record> = mt_reader.records().collect::<io::Result<_>>().unwrap();

    let mut st_reader = Reader::new(cram.as_slice());
    st_reader.set_reference(make_ref());
    st_reader.read_header().unwrap();
    let st_recs: Vec<Record> = st_reader.records().collect::<io::Result<_>>().unwrap();
    assert_eq!(mt_recs, st_recs);
}

/// Unmapped records whose quality scores change character every few containers, so that the
/// best codec for a block changes along the file.
fn varied_unmapped_records(containers: usize, per_container: usize) -> Vec<Record> {
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let mut records = Vec::with_capacity(containers * per_container);
    for c in 0..containers {
        for j in 0..per_container {
            let sequence: Vec<u8> = (0..60).map(|_| b"ACGT"[(next() % 4) as usize]).collect();
            let quality_scores: Vec<u8> = match (c / 5) % 3 {
                0 => (0..60).map(|_| (next() % 41) as u8).collect(),
                1 => (0..60)
                    .map(|k| {
                        if next() % 50 == 0 {
                            2
                        } else {
                            30 + (k / 20) as u8
                        }
                    })
                    .collect(),
                _ => (0..60).map(|k| ((k * 7 + j) % 13 + 20) as u8).collect(),
            };
            records.push(Record {
                name: format!("q{c}:{j}:{}", next() % 1000).into_bytes(),
                flags: Flags::UNMAPPED,
                mapping_quality: Some(0),
                sequence,
                quality_scores,
                ..Record::default()
            });
        }
    }
    records
}

#[test]
fn mt_writer_output_is_byte_identical_across_runs_and_pool_sizes() {
    let records = varied_unmapped_records(110, 100);
    let header = Header::new();
    let write = |threads: usize| -> Vec<u8> {
        let mut writer = WriterBuilder::new()
            .set_version(Version::V3_0)
            .set_records_per_slice(100)
            .set_slices_per_container(1)
            .set_rayon_pool(make_pool(threads))
            .build_multithreaded_from_writer(Vec::new())
            .unwrap();
        writer.write_header(&header).unwrap();
        for r in &records {
            writer.write_record(r).unwrap();
        }
        writer.finish().unwrap()
    };
    let first = write(4);
    assert_eq!(read_single_threaded(&first, None), records);
    for threads in [1, 2, 4, 8, 4] {
        assert!(
            write(threads) == first,
            "output differs with {threads} threads"
        );
    }
}

/// `Read` adapter counting the bytes read from the inner reader.
struct CountingReader<R> {
    inner: R,
    read: Arc<AtomicUsize>,
}

impl<R: io::Read> io::Read for CountingReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.read.fetch_add(n, Ordering::Relaxed);
        Ok(n)
    }
}

#[test]
fn par_for_each_container_after_read_record_bounds_queued_batches() {
    let records = varied_unmapped_records(300, 2);
    let (cram, _) = write_single_threaded(
        &Header::new(),
        &records,
        None,
        ReferenceMode::None,
        Version::V3_0,
        2,
        1,
    );
    let total = cram.len();
    let read = Arc::new(AtomicUsize::new(0));
    let mut reader = ReaderBuilder::new()
        .set_rayon_pool(make_pool(2))
        .build_multithreaded_from_reader(CountingReader {
            inner: Cursor::new(cram),
            read: Arc::clone(&read),
        });
    reader.read_header().unwrap();
    let mut first = Record::default();
    assert!(reader.read_record(&mut first).unwrap());

    let callback_pool = make_pool(1);
    let calls = AtomicUsize::new(0);
    let read_at_call_20 = AtomicUsize::new(0);
    let seen = AtomicUsize::new(1);
    reader
        .par_for_each_container_on_pool(&callback_pool, |batch| {
            if calls.fetch_add(1, Ordering::Relaxed) == 20 {
                read_at_call_20.store(read.load(Ordering::Relaxed), Ordering::Relaxed);
            }
            seen.fetch_add(batch.len(), Ordering::Relaxed);
            std::thread::sleep(std::time::Duration::from_millis(2));
            Ok(())
        })
        .unwrap();
    assert_eq!(seen.load(Ordering::Relaxed), records.len());
    let at_20 = read_at_call_20.load(Ordering::Relaxed);
    assert!(
        at_20 < total / 5,
        "{at_20} of {total} bytes were read before the 21st callback"
    );
}
