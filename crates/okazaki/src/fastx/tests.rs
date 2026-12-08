use std::io::{self, Cursor, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use super::*;

fn temp_path(tag: &str) -> PathBuf {
    std::env::temp_dir().join(format!("okazaki-fastx-test-{}-{tag}", std::process::id()))
}

struct TempFile(PathBuf);

impl TempFile {
    fn new(tag: &str, data: &[u8]) -> Self {
        let p = temp_path(tag);
        std::fs::write(&p, data).unwrap();
        Self(p)
    }
}

impl Drop for TempFile {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

fn reader(data: &[u8]) -> io::Result<FastxReader> {
    ReaderBuilder::new().build_from_reader(Cursor::new(data.to_vec()))
}

fn read_all(data: &[u8]) -> io::Result<Vec<FastxRecord>> {
    reader(data)?.collect()
}

fn fastq_text(n: usize) -> Vec<u8> {
    let mut out = Vec::new();
    for i in 0..n {
        let len = 20 + i % 37;
        let seq: Vec<u8> = (0..len).map(|j| b"ACGT"[(i * 7 + j) % 4]).collect();
        let qual: Vec<u8> = (0..len).map(|j| b'!' + ((i + j) % 41) as u8).collect();
        out.extend_from_slice(format!("@r{i} d{i}\n").as_bytes());
        out.extend_from_slice(&seq);
        out.extend_from_slice(b"\n+\n");
        out.extend_from_slice(&qual);
        out.push(b'\n');
    }
    out
}

fn compress(data: &[u8], compression: Compression) -> Vec<u8> {
    let mut w = okazaki_fastq::WriterBuilder::new()
        .set_compression(compression)
        .build_from_writer(Vec::new())
        .unwrap();
    w.write_all(data).unwrap();
    w.finish().unwrap()
}

/// `printf '>c1\nACGT\nAC\n>c2\nGG\n' | zstd -c`
#[cfg(feature = "zstd")]
const ZSTD_FASTA: [u8; 32] = [
    0x28, 0xb5, 0x2f, 0xfd, 0x24, 0x13, 0x99, 0x00, 0x00, 0x3e, 0x63, 0x31, 0x0a, 0x41, 0x43, 0x47,
    0x54, 0x0a, 0x41, 0x43, 0x0a, 0x3e, 0x63, 0x32, 0x0a, 0x47, 0x47, 0x0a, 0x6a, 0xd7, 0xe6, 0x72,
];

/// `printf '@r1\nACGT\n+\nIIII\n@r2\nGG\n+\nII\n' | pzstd -c`, which starts with a skippable
/// frame.
#[cfg(feature = "zstd")]
const PZSTD_FASTQ: [u8; 53] = [
    0x50, 0x2a, 0x4d, 0x18, 0x04, 0x00, 0x00, 0x00, 0x29, 0x00, 0x00, 0x00, 0x28, 0xb5, 0x2f, 0xfd,
    0x04, 0x58, 0xe1, 0x00, 0x00, 0x40, 0x72, 0x31, 0x0a, 0x41, 0x43, 0x47, 0x54, 0x0a, 0x2b, 0x0a,
    0x49, 0x49, 0x49, 0x49, 0x0a, 0x40, 0x72, 0x32, 0x0a, 0x47, 0x47, 0x0a, 0x2b, 0x0a, 0x49, 0x49,
    0x0a, 0x59, 0x89, 0xbd, 0x5c,
];

#[test]
fn fastq_and_fasta_round_trip_and_auto_detect() {
    let fq_path = temp_path("rt.fastq.gz");
    let fa_path = temp_path("rt.fasta");
    let r1 = FastxRecord::new_fastq("read1/1 desc", "ACGTACGT", "IIIIIIII");
    let r2 = FastxRecord::new_fastq("read2/1", "GGGGCCCC", "55555555");

    let mut w = create(&fq_path).unwrap();
    assert_eq!(w.format(), Some(FastxFormat::Fastq));
    w.write_record(&r1).unwrap();
    w.write_record(r2.as_ref()).unwrap();
    w.finish().unwrap();
    let mut w = create(&fa_path).unwrap();
    w.write_record(&r1.to_fasta()).unwrap();
    w.write_record(&r2.to_fasta()).unwrap();
    w.finish().unwrap();

    let r = open(&fq_path).unwrap();
    assert_eq!(r.compression(), Compression::Bgzf);
    let got_fq: Vec<_> = r.collect::<io::Result<_>>().unwrap();
    assert_eq!(got_fq, vec![r1.clone(), r2.clone()]);
    assert_eq!(got_fq[0].id(), b"read1/1");
    assert_eq!(got_fq[0].desc(), Some(&b"desc"[..]));

    let got_fa: Vec<_> = open(&fa_path).unwrap().collect::<io::Result<_>>().unwrap();
    assert_eq!(got_fa, vec![r1.to_fasta(), r2.to_fasta()]);

    let st = ReaderBuilder::new().stats(&fq_path, 2).unwrap();
    assert_eq!((st.reads, st.bases, st.n50), (2, 16, 8));
    assert_eq!((st.q20_bases, st.q30_bases), (16, 8));

    let mapped: Vec<_> = par_map(&fq_path, 2, |r| Ok(r.reverse_complement().seq().to_vec()))
        .unwrap()
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(mapped, vec![b"ACGTACGT".to_vec(), b"GGGGCCCC".to_vec()]);

    let filtered: Vec<_> = filter_by_names(&fq_path, [b"read2"])
        .unwrap()
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(filtered.len(), 1);
    assert_eq!(filtered[0].id(), b"read2/1");

    let _ = std::fs::remove_file(&fq_path);
    let _ = std::fs::remove_file(&fa_path);
}

#[test]
fn reader_ends_after_first_error() {
    let r = reader(b"@r1\nACGT\n+\nII\n").unwrap();
    let items: Vec<_> = r.take(5).collect();
    assert_eq!(items.len(), 1);
    assert!(items[0].is_err());

    // `flatten` / `filter_map(Result::ok)` end on malformed input.
    let good_then_bad = b"@r1\nACGT\n+\nIIII\n@r2\nAC\n+\nI\n@r3\nAC\n+\nII\n";
    assert_eq!(reader(good_then_bad).unwrap().flatten().count(), 1);

    let mut r = reader(good_then_bad).unwrap();
    let mut n = 0;
    while let Some(rec) = r.next_ref() {
        if rec.is_err() {
            break;
        }
        n += 1;
    }
    assert_eq!(n, 1);
    assert!(r.next_ref().is_none());
    let mut rec = FastxRecord::default();
    assert!(!r.read_record(&mut rec).unwrap());

    let fa: Vec<u8> = (0..20_000)
        .flat_map(|i| format!(">c{i}\nACGT\n").into_bytes())
        .collect();
    let gz = compress(&fa, Compression::Gzip);
    let items: Vec<_> = reader(&gz[..gz.len() - 4]).unwrap().collect();
    assert!(items.last().unwrap().is_err());
    assert!(items[..items.len() - 1].iter().all(Result::is_ok));
}

#[test]
fn paired_interleaved_multi_and_filter_end_after_error() {
    let a = TempFile::new("fuse-a.fq", b"@x/1\nAC\n+\nII\n@y/1\nAC\n+\nII\n");
    let b = TempFile::new("fuse-b.fq", b"@x/2\nAC\n+\nII\n@z/2\nAC\n+\nII\n");
    let items: Vec<_> = open_paired(&a.0, &b.0).unwrap().take(5).collect();
    assert_eq!(items.len(), 2);
    assert!(items[0].is_ok() && items[1].is_err());
    let msg = items[1].as_ref().unwrap_err().to_string();
    assert!(
        msg.contains("read pair 2") && msg.contains('y') && msg.contains('z'),
        "{msg}"
    );

    let pairs: Vec<_> = ReaderBuilder::new()
        .set_check_names(false)
        .build_paired(&a.0, &b.0)
        .unwrap()
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(pairs.len(), 2);

    let inter = TempFile::new("fuse-i.fq", b"@x/1\nAC\n+\nII\n@y/2\nAC\n+\nII\n");
    let items: Vec<_> = open_interleaved(&inter.0).unwrap().take(5).collect();
    assert_eq!(items.len(), 1);
    assert!(items[0].is_err());

    let items: Vec<_> = open_multi([&a.0, &b.0]).unwrap().take(5).collect();
    assert_eq!(items.len(), 2);
    assert!(items[1].is_err());

    let bad = TempFile::new("fuse-f.fq", b"@x\nAC\n+\nII\n@y\nAC\n+\nI\n");
    let items: Vec<_> = filter_by_names(&bad.0, ["y"]).unwrap().take(5).collect();
    assert_eq!(items.len(), 1);
    assert!(items[0].is_err());
}

#[test]
fn paired_count_mismatch_names_the_shorter_file() {
    let a = TempFile::new("cnt-a.fq", b"@x/1\nAC\n+\nII\n");
    let b = TempFile::new("cnt-b.fq", b"@x/2\nAC\n+\nII\n@y/2\nAC\n+\nII\n");
    let err = open_paired(&a.0, &b.0)
        .unwrap()
        .collect::<io::Result<Vec<_>>>()
        .unwrap_err();
    let msg = err.to_string();
    assert!(
        msg.contains("R1 (") && msg.contains("ends after 1 records"),
        "{msg}"
    );
    assert!(msg.find("R1").unwrap() < msg.find("R2").unwrap(), "{msg}");

    let err = open_multi([&b.0, &a.0])
        .unwrap()
        .collect::<io::Result<Vec<_>>>()
        .unwrap_err();
    assert!(
        err.to_string()
            .starts_with("inputs hold different numbers of records: input 2")
    );

    let inter = TempFile::new(
        "cnt-i.fq",
        b"@x/1\nAC\n+\nII\n@x/2\nAC\n+\nII\n@y/1\nAC\n+\nII\n",
    );
    let err = open_interleaved(&inter.0)
        .unwrap()
        .collect::<io::Result<Vec<_>>>()
        .unwrap_err();
    assert!(err.to_string().contains("unpaired record after 1 pairs"));
}

#[test]
fn paired_inputs_must_share_a_format() {
    let fq = TempFile::new("fmt-a.fq", b"@x/1\nAC\n+\nII\n");
    let fa = TempFile::new("fmt-b.fa", b">x/2\nAC\n");
    let e = open_paired(&fq.0, &fa.0).unwrap_err();
    assert_eq!(e.kind(), io::ErrorKind::InvalidData);
    assert!(e.to_string().contains("different formats"), "{e}");
    assert!(open_multi([&fq.0, &fa.0]).is_err());

    // An empty R1 has no format: the pair fails on its record counts.
    let empty = TempFile::new("fmt-empty.fq", b"");
    let err = open_paired(&empty.0, &fa.0)
        .unwrap()
        .collect::<io::Result<Vec<_>>>()
        .unwrap_err();
    assert!(!err.to_string().contains("different formats"), "{err}");
    assert!(
        err.to_string().contains("different numbers of records"),
        "{err}"
    );
}

#[test]
fn multi_accepts_index_read_suffixes() {
    let r1 = TempFile::new("idx-r1.fq", b"@x/1\nAC\n+\nII\n");
    let r2 = TempFile::new("idx-r2.fq", b"@x/2\nAC\n+\nII\n");
    let i1 = TempFile::new("idx-i1.fq", b"@x/3 bc\nAC\n+\nII\n");
    let mut m = open_multi([&r1.0, &r2.0, &i1.0]).unwrap();
    assert_eq!(m.len(), 3);
    let tuple = m.next().unwrap().unwrap();
    assert_eq!(tuple.len(), 3);
    assert!(m.next().is_none());
}

#[test]
fn paired_interleaved_and_multi_read_pairs() {
    let a1 = FastxRecord::new_fastq("r1/1", "ACGT", "IIII");
    let a2 = FastxRecord::new_fastq("r1/2", "TGCA", "IIII");
    let b1 = FastxRecord::new_fastq("r2/1", "CCCC", "IIII");
    let b2 = FastxRecord::new_fastq("r2/2", "GGGG", "IIII");
    let p1 = temp_path("p1.fastq");
    let p2 = temp_path("p2.fastq");
    let inter = temp_path("inter.fastq");

    let mut w = create_paired(&p1, &p2).unwrap();
    w.write_pair(&a1, &a2).unwrap();
    w.write_pair(&b1, &b2).unwrap();
    w.finish().unwrap();
    let mut wi = create(&inter).unwrap();
    wi.write_pair(&a1, &a2).unwrap();
    wi.write_pair(&b1, &b2).unwrap();
    wi.finish().unwrap();

    let pairs: Vec<_> = open_paired(&p1, &p2)
        .unwrap()
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(
        pairs,
        vec![(a1.clone(), a2.clone()), (b1.clone(), b2.clone())]
    );
    let ipairs: Vec<_> = open_interleaved(&inter)
        .unwrap()
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(ipairs, pairs);

    let mut paired = open_paired(&p1, &p2).unwrap();
    let (mut x, mut y) = (FastxRecord::default(), FastxRecord::default());
    let mut n = 0;
    while paired.read_pair(&mut x, &mut y).unwrap() {
        n += 1;
    }
    assert_eq!(n, 2);

    let multi: Vec<_> = open_multi([&p1, &p2])
        .unwrap()
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(multi, vec![vec![a1, a2], vec![b1, b2]]);

    for p in [&p1, &p2, &inter] {
        let _ = std::fs::remove_file(p);
    }
}

#[cfg(unix)]
#[test]
fn stats_and_process_parallel_read_pipes_once() {
    use std::os::fd::AsRawFd;
    for threads in [1, 3] {
        let (rd, mut wr) = io::pipe().unwrap();
        let t = std::thread::spawn(move || {
            for _ in 0..1000 {
                wr.write_all(b"@r1\nACGT\n+\nIIII\n").unwrap();
            }
        });
        let st = ReaderBuilder::new()
            .stats(format!("/dev/fd/{}", rd.as_raw_fd()), threads)
            .unwrap();
        t.join().unwrap();
        assert_eq!(st.reads, 1000);
    }

    // A gzip stream through a pipe.
    let gz = compress(&fastq_text(500), Compression::Gzip);
    let (rd, mut wr) = io::pipe().unwrap();
    let t = std::thread::spawn(move || wr.write_all(&gz).unwrap());
    let st = ReaderBuilder::new()
        .stats(format!("/dev/fd/{}", rd.as_raw_fd()), 2)
        .unwrap();
    t.join().unwrap();
    assert_eq!(st.reads, 500);
}

#[cfg(unix)]
#[test]
fn named_fifo_is_opened_once() {
    let fifo = temp_path("fifo");
    let _ = std::fs::remove_file(&fifo);
    let Ok(status) = std::process::Command::new("mkfifo").arg(&fifo).status() else {
        return;
    };
    assert!(status.success());
    let path = fifo.clone();
    let t = std::thread::spawn(move || {
        let mut f = std::fs::OpenOptions::new().write(true).open(&path).unwrap();
        for _ in 0..300 {
            f.write_all(b">c\nACGT\n").unwrap();
        }
    });
    let st = ReaderBuilder::new().stats(&fifo, 2).unwrap();
    t.join().unwrap();
    assert_eq!(st.reads, 300);
    let _ = std::fs::remove_file(&fifo);
}

#[cfg(feature = "zstd")]
#[test]
fn zstd_input_detects_fasta_honours_set_format_and_skippable_frames() {
    let r = reader(&ZSTD_FASTA).unwrap();
    assert_eq!(
        (r.format(), r.compression()),
        (FastxFormat::Fasta, Compression::Zstd)
    );
    let recs: Vec<_> = r.collect::<io::Result<_>>().unwrap();
    assert_eq!(recs[0], FastxRecord::new_fasta("c1", "ACGTAC"));

    let forced = ReaderBuilder::new()
        .set_format(FastxFormat::Fastq)
        .build_from_reader(Cursor::new(ZSTD_FASTA.to_vec()))
        .unwrap();
    assert_eq!(forced.format(), FastxFormat::Fastq);
    assert!(forced.collect::<io::Result<Vec<_>>>().is_err());

    let r = reader(&PZSTD_FASTQ).unwrap();
    assert_eq!(r.compression(), Compression::Zstd);
    assert_eq!(r.count(), 2);

    let fa = TempFile::new("z.fa.zst", &ZSTD_FASTA);
    assert_eq!(ReaderBuilder::new().stats(&fa.0, 2).unwrap().reads, 2);
    let pz = TempFile::new("z.fq.zst", &PZSTD_FASTQ);
    assert_eq!(ReaderBuilder::new().stats(&pz.0, 2).unwrap().bases, 6);
}

#[cfg(feature = "zstd")]
#[test]
fn create_writes_zstd() {
    let p = temp_path("out.fq.zst");
    let rec = FastxRecord::new_fastq("r1", "ACGT", "IIII");
    let mut w = create(&p).unwrap();
    w.write_record(&rec).unwrap();
    w.finish().unwrap();
    let r = open(&p).unwrap();
    assert_eq!(r.compression(), Compression::Zstd);
    assert_eq!(r.collect::<io::Result<Vec<_>>>().unwrap(), vec![rec]);
    let _ = std::fs::remove_file(&p);
}

#[cfg(not(feature = "zstd"))]
#[test]
fn create_zstd_without_feature_fails_before_creating_the_file() {
    let p = temp_path("nozstd.fq.zst");
    let err = create(&p).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::Unsupported);
    assert!(!p.exists());
}

#[test]
fn default_builders_match_new() {
    let mut w = okazaki_bgzf::Writer::new(Vec::new());
    w.write_all(b"@r1\nACGT\n+\nIIII\n").unwrap();
    let mut data = w.finish().unwrap();
    data.truncate(data.len() - okazaki_bgzf::EOF_BLOCK.len());
    // Both read BGZF without the end-of-file marker and report it, as htslib does.
    for builder in [ReaderBuilder::default(), ReaderBuilder::new()] {
        let mut r = builder
            .build_from_reader(Cursor::new(data.clone()))
            .unwrap();
        assert!(r.next().unwrap().is_ok());
        assert!(r.next().is_none());
        assert!(r.eof_block_missing());
    }
    let res = ReaderBuilder::new()
        .set_require_eof_block(true)
        .build_from_reader(Cursor::new(data))
        .and_then(Iterator::collect::<io::Result<Vec<_>>>);
    assert_eq!(res.unwrap_err().kind(), io::ErrorKind::UnexpectedEof);

    let write = |b: WriterBuilder| {
        let mut w = b
            .set_compression(Compression::Bgzf)
            .build_from_writer(Vec::new())
            .unwrap();
        w.write_record(&FastxRecord::new_fastq("r", "ACGTACGTAC", "IIIIIIIIII"))
            .unwrap();
        w.finish().unwrap()
    };
    let fast = write(WriterBuilder::new().set_compression_level(CompressionLevel::FAST));
    assert_eq!(write(WriterBuilder::default()), fast);
    assert_eq!(write(WriterBuilder::new()), fast);
}

/// A writer whose output stays readable after the writer is dropped.
#[derive(Clone, Default)]
struct Shared(Arc<Mutex<Vec<u8>>>);

impl Write for Shared {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.0.lock().unwrap().extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[test]
fn drop_finishes_but_not_while_panicking() {
    let rec = FastxRecord::new_fastq("r1", "ACGT", "IIII");
    for workers in [None, std::num::NonZeroUsize::new(2)] {
        let builder = || {
            let b = WriterBuilder::new().set_compression(Compression::Bgzf);
            match workers {
                Some(n) => b.set_worker_count(n),
                None => b,
            }
        };
        let out = Shared::default();
        {
            let mut w = builder().build_from_writer(out.clone()).unwrap();
            w.write_record(&rec).unwrap();
        }
        assert!(out.0.lock().unwrap().ends_with(&okazaki_bgzf::EOF_BLOCK));

        let out = Shared::default();
        let sink = out.clone();
        let rec = rec.clone();
        let res = std::panic::catch_unwind(move || {
            let mut w = builder().build_from_writer(sink).unwrap();
            w.write_record(&rec).unwrap();
            panic!("stop");
        });
        assert!(res.is_err());
        assert!(!out.0.lock().unwrap().ends_with(&okazaki_bgzf::EOF_BLOCK));
    }
}

#[test]
fn writer_returns_inner_and_validates_records() {
    let mut w = WriterBuilder::new().build_from_writer(Vec::new()).unwrap();
    assert_eq!(w.format(), None);
    w.write_record(&FastxRecord::new_fastq("r1", "AC", "II"))
        .unwrap();
    assert_eq!(w.format(), Some(FastxFormat::Fastq));
    let e = w
        .write_record(&FastxRecord::new_fasta("r2", "AC"))
        .unwrap_err();
    assert_eq!(e.kind(), io::ErrorKind::InvalidInput);
    for bad in [
        FastxRecord::new_fastq("a\n@b", "AC", "II"),
        FastxRecord::new_fastq("a", "A\nC", "I\nI"),
        FastxRecord::new_fastq("a", "AC", "I\r"),
        FastxRecord::new_fastq("a", "ACG", "II"),
    ] {
        let e = w.write_record(&bad).unwrap_err();
        assert_eq!(e.kind(), io::ErrorKind::InvalidInput);
    }
    assert_eq!(w.finish().unwrap(), b"@r1\nAC\n+\nII\n");

    let mut w = WriterBuilder::new().build_from_writer(Vec::new()).unwrap();
    w.write_record(&FastxRecord::new_fasta("c1", "ACGT"))
        .unwrap();
    w.write_record(&FastxRecord::new_fastq("c2", "GG", "II"))
        .unwrap();
    assert_eq!(w.finish().unwrap(), b">c1\nACGT\n>c2\nGG\n");

    let e = WriterBuilder::new()
        .set_format(FastxFormat::Bam)
        .build_from_writer(Vec::new())
        .unwrap_err();
    assert_eq!(e.kind(), io::ErrorKind::Unsupported);
}

#[test]
fn output_format_and_compression_follow_the_file_name() {
    use super::writer::infer_from_name;
    let cases = [
        ("x.fq", Some(FastxFormat::Fastq), Compression::Plain),
        ("x.FASTQ.GZ", Some(FastxFormat::Fastq), Compression::Bgzf),
        ("x.fa.bgz", Some(FastxFormat::Fasta), Compression::Bgzf),
        ("x.faa.bgzf", Some(FastxFormat::Fasta), Compression::Bgzf),
        ("x.fsa", Some(FastxFormat::Fasta), Compression::Plain),
        ("x.mfa.zst", Some(FastxFormat::Fasta), Compression::Zstd),
        ("x.txt", None, Compression::Plain),
        ("-", None, Compression::Plain),
        ("reads.gz", None, Compression::Bgzf),
    ];
    for (name, format, compression) in cases {
        assert_eq!(
            infer_from_name(Path::new(name)),
            (format, compression),
            "{name}"
        );
    }

    let p = temp_path("prot.faa");
    let mut w = create(&p).unwrap();
    w.write_record(&FastxRecord::new_fasta("p1", "MKV"))
        .unwrap();
    w.finish().unwrap();
    assert_eq!(std::fs::read(&p).unwrap(), b">p1\nMKV\n");
    let _ = std::fs::remove_file(&p);
}

#[test]
fn leading_blank_lines_and_bom_are_skipped() {
    for (input, format) in [
        (&b"\n\n@r1\nACGT\n+\nIIII\n"[..], FastxFormat::Fastq),
        (b"\r\n\r\n>c1\nACGT\n", FastxFormat::Fasta),
        (b"\xef\xbb\xbf>c1\nACGT\n", FastxFormat::Fasta),
        (b" \t\n>c1\nACGT\n", FastxFormat::Fasta),
    ] {
        let r = reader(input).unwrap();
        assert_eq!(r.format(), format);
        let recs: Vec<_> = r.collect::<io::Result<_>>().unwrap();
        assert_eq!((recs.len(), recs[0].seq()), (1, &b"ACGT"[..]));
    }
    let mut long = vec![b'\n'; 200_000];
    long.extend_from_slice(b">c1\nACGT\n");
    let r = reader(&long).unwrap();
    assert_eq!(r.format(), FastxFormat::Fasta);
    assert_eq!(r.count(), 1);

    // Only blank lines: an empty input.
    assert_eq!(read_all(b"\n \n").unwrap().len(), 0);
    assert_eq!(read_all(b"").unwrap().len(), 0);

    // Leading blank lines in a file are read through the sequential path.
    let f = TempFile::new("blank.fq", b"\n@r1\nACGT\n+\nIIII\n");
    assert_eq!(ReaderBuilder::new().stats(&f.0, 2).unwrap().reads, 1);
}

#[test]
fn sam_cram_and_unknown_input_give_clear_errors() {
    let e = reader(b"@HD\tVN:1.6\n@SQ\tSN:c\tLN:1\n").unwrap_err();
    assert_eq!(e.kind(), io::ErrorKind::InvalidData);
    assert!(e.to_string().contains("SAM"));
    let e = reader(b"CRAM\x03\x01rest").unwrap_err();
    assert!(e.to_string().contains("CRAM"));
    let e = reader(b";comment\n>c\nA\n").unwrap_err();
    assert!(e.to_string().contains("0x3b"));
}

#[test]
fn gzip_inputs_plain_multi_member_and_truncated() {
    let text = fastq_text(50);
    let gz = compress(&text, Compression::Gzip);
    assert_eq!(&gz[..2], &[0x1f, 0x8b]);
    let r = reader(&gz).unwrap();
    assert_eq!(r.compression(), Compression::Gzip);
    assert_eq!(r.count(), 50);

    let mut two = gz.clone();
    two.extend_from_slice(&compress(&fastq_text(3), Compression::Gzip));
    assert_eq!(read_all(&two).unwrap().len(), 53);

    let truncated = &gz[..gz.len() - 10];
    assert!(read_all(truncated).is_err());

    let workers = ReaderBuilder::new()
        .set_worker_count(std::num::NonZeroUsize::new(2).unwrap())
        .build_from_reader(Cursor::new(gz))
        .unwrap();
    assert_eq!(workers.count(), 50);

    let e = read_all(b"@r1\nACGT\n+\nII").unwrap_err();
    assert_eq!(e.kind(), io::ErrorKind::InvalidData);
    let e = read_all(b"@r1\nACGT\n").unwrap_err();
    assert_eq!(e.kind(), io::ErrorKind::UnexpectedEof);
}

#[test]
fn borrowed_batch_and_owned_paths_agree() {
    let text = fastq_text(3000);
    let owned: Vec<_> = read_all(&text).unwrap();

    let mut r = reader(&text).unwrap();
    let mut via_ref = Vec::new();
    while let Some(rec) = r.next_ref() {
        via_ref.push(rec.unwrap().to_owned());
    }
    assert_eq!(via_ref, owned);

    let mut r = reader(&text).unwrap();
    let mut via_each = Vec::new();
    r.for_each_record(|rec| {
        via_each.push(rec.to_owned());
        Ok(())
    })
    .unwrap();
    assert_eq!(via_each, owned);

    let mut r = reader(&text).unwrap();
    let mut batch = FastxBatch::new();
    let mut via_batch = Vec::new();
    while r.read_batch(&mut batch).unwrap() > 0 {
        assert_eq!(batch.iter().len(), batch.len());
        via_batch.extend(batch.iter().map(|r| r.to_owned()));
    }
    assert_eq!(via_batch, owned);

    // Mixing: a batch after some borrowed records continues where they stopped.
    let mut r = reader(&text).unwrap();
    let first = r.next_ref().unwrap().unwrap().to_owned();
    let mut rec = FastxRecord::default();
    assert!(r.read_record(&mut rec).unwrap());
    assert_eq!(r.read_batch(&mut batch).unwrap(), batch.len());
    assert_eq!(batch.get(0).unwrap().to_owned(), owned[2]);
    assert_eq!((first, rec), (owned[0].clone(), owned[1].clone()));

    // FASTA batches.
    let fa: Vec<u8> = (0..5000)
        .flat_map(|i| format!(">c{i}\nACGT\nAC\n").into_bytes())
        .collect();
    let mut r = reader(&fa).unwrap();
    let mut n = 0;
    while r.read_batch(&mut batch).unwrap() > 0 {
        assert!(batch.len() <= 4096);
        n += batch.iter().filter(|r| r.seq() == b"ACGTAC").count();
    }
    assert_eq!(n, 5000);
}

#[test]
fn read_record_reuses_buffers() {
    let text = b"@r1\nACGT\n+\nIIII\n@r2\nTTTT\n+\n####\n@r3\nGGGG\n+\nIIII\n@r4\nAA\n+\nII\n";
    let mut r = reader(text).unwrap();
    let mut rec = FastxRecord::default();
    let mut ptrs = Vec::new();
    while r.read_record(&mut rec).unwrap() {
        ptrs.push((rec.seq().as_ptr(), rec.qual().unwrap().as_ptr()));
    }
    assert!(rec.is_empty());
    // The reader swaps two sets of buffers with the record: no allocation after the second.
    assert_eq!(ptrs[0], ptrs[2]);
    assert_eq!(ptrs[1], ptrs[3]);
}

#[test]
fn par_map_keeps_order_streams_and_stops_at_errors() {
    let text = fastq_text(20_000);
    let f = TempFile::new("pm.fq", &text);
    let ids: Vec<_> = read_all(&text)
        .unwrap()
        .into_iter()
        .map(|r| r.id().to_vec())
        .collect();
    for threads in [1, 2, 4] {
        let got: Vec<_> = par_map(&f.0, threads, |r| Ok(r.id().to_vec()))
            .unwrap()
            .collect::<io::Result<_>>()
            .unwrap();
        assert_eq!(got, ids, "threads {threads}");
    }

    // An error from `f` ends the iterator after the records before it.
    let mut it = par_map(&f.0, 4, |r| {
        if r.id() == b"r1234" {
            Err(io::Error::other("bad read"))
        } else {
            Ok(r.len())
        }
    })
    .unwrap();
    assert_eq!(it.by_ref().take_while(Result::is_ok).count(), 1234);
    assert!(it.next().is_none());

    // Dropping the iterator early stops the pipeline.
    let first: Vec<_> = par_map(&f.0, 4, |r| Ok(r.len())).unwrap().take(3).collect();
    assert_eq!(first.len(), 3);

    // A read error after some records.
    let mut bad = text;
    bad.extend_from_slice(b"@x\nAC\n+\nI\n");
    let results: Vec<_> = reader(&bad).unwrap().par_map(3, |r| Ok(r.len())).collect();
    assert_eq!(results.len(), 20_001);
    assert!(results[20_000].is_err());
}

#[test]
fn par_map_resumes_panics_on_the_consumer() {
    let f = TempFile::new("pm-panic.fq", &fastq_text(100));
    let res = std::panic::catch_unwind(|| {
        par_map(&f.0, 2, |r| -> io::Result<usize> {
            assert!(r.id() != b"r50", "panic in f");
            Ok(r.len())
        })
        .unwrap()
        .count()
    });
    assert!(res.is_err());
}

#[derive(Clone)]
struct Collect<'a> {
    wanted: &'a std::collections::HashSet<Vec<u8>>,
    hits: u64,
    reads: u64,
    merges: u64,
}

impl ParallelProcessor for Collect<'_> {
    fn process_record(&mut self, rec: FastxRef<'_>) -> io::Result<()> {
        self.reads += 1;
        if self.wanted.contains(rec.id()) {
            self.hits += 1;
        }
        Ok(())
    }

    fn merge(&mut self, other: Self) {
        self.reads += other.reads;
        self.hits += other.hits;
        self.merges += 1 + other.merges;
    }
}

/// A multi-block BGZF FASTQ file without the end-of-file marker, as some sequencers write it,
/// is read by every fastx entry point and reported; with `set_require_eof_block(true)` it is an
/// error, and a file cut inside a block is an error either way.
#[test]
fn bgzf_without_eof_block_is_read_and_reported() {
    let text = fastq_text(30_000);
    let mut data = compress(&text, Compression::Bgzf);
    assert!(data.ends_with(&okazaki_bgzf::EOF_BLOCK));
    let full = TempFile::new("eof-full.fq.gz", &data);
    data.truncate(data.len() - okazaki_bgzf::EOF_BLOCK.len());
    let cut = TempFile::new("eof-cut.fq.gz", &data);
    let torn = TempFile::new("eof-torn.fq.gz", &data[..data.len() - 100]);

    let count = |r: &mut FastxReader| {
        let mut n = 0;
        while let Some(rec) = r.next_ref() {
            rec.unwrap();
            n += 1;
        }
        n
    };
    for (file, missing) in [(&full, false), (&cut, true)] {
        let mut r = open(&file.0).unwrap();
        assert!(!r.eof_block_missing());
        assert_eq!(count(&mut r), 30_000);
        assert_eq!(r.eof_block_missing(), missing);

        let mut r = ReaderBuilder::new()
            .set_worker_count(std::num::NonZeroUsize::new(2).unwrap())
            .build_from_path(&file.0)
            .unwrap();
        assert_eq!(count(&mut r), 30_000);
        assert_eq!(r.eof_block_missing(), missing);

        let mut pairs = ReaderBuilder::new().build_paired(&full.0, &file.0).unwrap();
        let (mut a, mut b) = (FastxRecord::default(), FastxRecord::default());
        while pairs.read_pair(&mut a, &mut b).unwrap() {}
        assert_eq!(pairs.eof_block_missing(), missing);
    }

    let wanted = std::collections::HashSet::new();
    for threads in [1, 4] {
        let p = Collect {
            wanted: &wanted,
            hits: 0,
            reads: 0,
            merges: 0,
        };
        let out = process_parallel(&cut.0, threads, p.clone()).unwrap();
        assert_eq!(out.reads, 30_000);
        for (file, missing) in [(&full, false), (&cut, true)] {
            let status = EofBlockStatus::default();
            let out = ReaderBuilder::new()
                .set_eof_block_status(status.clone())
                .process_parallel(&file.0, threads, p.clone())
                .unwrap();
            assert_eq!(out.reads, 30_000);
            assert_eq!(status.eof_block_missing(), missing, "{threads} threads");

            let stats = ReaderBuilder::new().stats(&file.0, threads).unwrap();
            assert_eq!(stats.reads, 30_000);
            assert_eq!(stats.eof_block_missing, missing, "{threads} threads");

            let mut mapped = ReaderBuilder::new()
                .par_map(&file.0, threads, |r| Ok(r.len()))
                .unwrap();
            assert_eq!(mapped.by_ref().map(Result::unwrap).count(), 30_000);
            assert_eq!(mapped.eof_block_missing(), missing, "{threads} threads");
        }
        let Err(err) = ReaderBuilder::new()
            .set_require_eof_block(true)
            .process_parallel(&cut.0, threads, p.clone())
        else {
            panic!("a missing marker must fail when required ({threads} threads)");
        };
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof, "{threads}: {err}");
        for require in [false, true] {
            let res = ReaderBuilder::new()
                .set_require_eof_block(require)
                .process_parallel(&torn.0, threads, p.clone());
            assert!(res.is_err(), "{threads} {require}");
        }
    }

    for (file, missing) in [(&full, false), (&cut, true)] {
        let mut kept = filter_by_names(&file.0, ["r7", "r29999"]).unwrap();
        assert_eq!(kept.by_ref().map(Result::unwrap).count(), 2);
        assert_eq!(kept.eof_block_missing(), missing);
        assert_eq!(stats(&file.0).unwrap().eof_block_missing, missing);
    }

    let mut strict = ReaderBuilder::new()
        .set_require_eof_block(true)
        .build_from_path(&cut.0)
        .unwrap();
    let err = loop {
        match strict.next_ref() {
            Some(Ok(_)) => {},
            Some(Err(e)) => break e,
            None => panic!("a missing marker must fail when required"),
        }
    };
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
    for require in [false, true] {
        let mut r = ReaderBuilder::new()
            .set_require_eof_block(require)
            .build_from_path(&torn.0)
            .unwrap();
        let failed = std::iter::from_fn(|| r.next_ref().map(|res| res.is_err())).any(|e| e);
        assert!(failed, "a block cut short must fail ({require})");
    }
}

#[test]
fn process_parallel_borrows_and_merges_once_per_worker() {
    let wanted: std::collections::HashSet<Vec<u8>> =
        [b"r1".to_vec(), b"r77".to_vec()].into_iter().collect();
    let text = fastq_text(30_000);
    let fa: Vec<u8> = (0..30_000)
        .flat_map(|i| format!(">r{i}\nACGT\n").into_bytes())
        .collect();
    let fq = TempFile::new("pp.fq", &text);
    let fq_gz = TempFile::new("pp.fq.gz", &compress(&text, Compression::Bgzf));
    let fa_file = TempFile::new("pp.fa", &fa);
    for path in [&fq.0, &fq_gz.0, &fa_file.0] {
        for threads in [1, 4] {
            let p = Collect {
                wanted: &wanted,
                hits: 0,
                reads: 0,
                merges: 0,
            };
            let out = process_parallel(path, threads, p).unwrap();
            assert_eq!((out.reads, out.hits), (30_000, 2), "{path:?} {threads}");
            assert!(
                out.merges >= 1 && out.merges <= threads as u64 + 1,
                "{}",
                out.merges
            );
        }
    }

    #[derive(Debug, Clone)]
    struct Fail;
    impl ParallelProcessor for Fail {
        fn process_record(&mut self, rec: FastxRef<'_>) -> io::Result<()> {
            if rec.id() == b"r20000" {
                return Err(io::Error::other("stop"));
            }
            Ok(())
        }

        fn merge(&mut self, _: Self) {}
    }
    for path in [&fq.0, &fa_file.0] {
        let e = process_parallel(path, 3, Fail).unwrap_err();
        assert_eq!(e.to_string(), "stop");
    }
}

fn write_bam(path: &Path, header: &okazaki_sam::Header, recs: &[okazaki_bam::Record]) {
    let mut w = okazaki_bam::Writer::from_path(path).unwrap();
    w.write_header(header).unwrap();
    for r in recs {
        w.write_record(r.as_ref()).unwrap();
    }
    w.finish().unwrap();
}

/// Runs under every feature set with `fastx`, which implies `bam`.
#[test]
fn ubam_auto_detect_and_stats() {
    let bam_path = temp_path("ubam.bam");
    let header = okazaki_sam::Header::new();
    let rec = |name: &str, seq: &str, q: u8| {
        okazaki_bam::RecordBuilder::new()
            .set_name(name)
            .set_flags(okazaki_sam::Flags::UNMAPPED)
            .set_sequence(seq)
            .set_quality_scores(vec![q; seq.len()])
            .build()
            .unwrap()
    };
    write_bam(
        &bam_path,
        &header,
        &[rec("ccs/1", "ACGTACGT", 40), rec("ccs/2", "GGGGCCCC", 25)],
    );

    let r = open(&bam_path).unwrap();
    assert_eq!(r.format(), FastxFormat::Bam);
    let recs: Vec<_> = r.collect::<io::Result<_>>().unwrap();
    assert_eq!(recs.len(), 2);
    assert_eq!(recs[0].id(), b"ccs/1");
    assert_eq!(recs[0].seq(), b"ACGTACGT");
    assert_eq!(recs[0].qual(), Some(&b"IIIIIIII"[..]));

    let st = ReaderBuilder::new().stats(&bam_path, 2).unwrap();
    assert_eq!(
        (st.reads, st.bases, st.q20_bases, st.q30_bases),
        (2, 16, 16, 8)
    );
    let _ = std::fs::remove_file(&bam_path);
}

/// Expected records are the output of `samtools fastq` (samtools 1.24) on the same records.
#[cfg(feature = "bam")]
#[test]
fn aligned_bam_reads_like_samtools_fastq() {
    use okazaki_sam::Flags;
    let mut header = okazaki_sam::Header::new();
    header.add_reference("chr1", 100).unwrap();
    let rec = |name: &str, flags: u16, seq: &str, qual: Option<&[u8]>| {
        let mut b = okazaki_bam::RecordBuilder::new()
            .set_name(name)
            .set_flags(Flags::from_bits(flags))
            .set_sequence(seq);
        if flags & 0x4 == 0 {
            b = b
                .set_reference_id(Some(0))
                .set_alignment_start(Some(1))
                .set_cigar(vec![okazaki_sam::CigarOp::new(
                    okazaki_sam::CigarKind::Match,
                    4,
                )]);
        }
        if let Some(q) = qual {
            b = b.set_quality_scores(q.iter().map(|&c| c - 33).collect::<Vec<_>>());
        }
        b.build().unwrap()
    };
    let path = temp_path("aln.bam");
    write_bam(
        &path,
        &header,
        &[
            rec("fwd", 0, "ACGG", Some(b"ABCD")),
            rec("rev", 16, "AACG", Some(b"ABCD")),
            rec("sec", 256, "TTTT", Some(b"IIII")),
            rec("supp", 2064, "CCCA", Some(b"IIII")),
            rec("unm", 4, "GATC", None),
            rec("r1", 77, "AC", Some(b"II")),
            rec("r1", 141, "GT", Some(b"II")),
        ],
    );
    let got: Vec<_> = open(&path).unwrap().collect::<io::Result<_>>().unwrap();
    let want = vec![
        FastxRecord::new_fastq("fwd", "ACGG", "ABCD"),
        FastxRecord::new_fastq("rev", "CGTT", "DCBA"),
        FastxRecord::new_fasta("unm", "GATC"),
        FastxRecord::new_fastq("r1/1", "AC", "II"),
        FastxRecord::new_fastq("r1/2", "GT", "II"),
    ];
    assert_eq!(got, want);
    assert_eq!(ReaderBuilder::new().stats(&path, 2).unwrap().reads, 5);
    let pairs: Vec<_> = ReaderBuilder::new()
        .build_from_path(&path)
        .unwrap()
        .skip(3)
        .collect::<io::Result<_>>()
        .unwrap();
    assert!(pairs[0].is_mate(&pairs[1]));
    let _ = std::fs::remove_file(&path);
}

#[test]
fn record_helpers_and_mutators() {
    let mut rec = FastxRecord::new_fastq("r1 desc", "AACGTTTGGG", "!!IIIII555");
    assert_eq!(rec.id_str(), "r1");
    assert_eq!(rec.name_str(), "r1 desc");
    assert_eq!(rec.slice(2..).seq(), b"CGTTTGGG");
    assert_eq!(rec.slice(..=1).qual(), Some(&b"!!"[..]));
    assert_eq!(rec.slice(8..100).seq(), b"GG");
    assert_eq!(rec.slice(50..).seq(), b"");
    assert!((rec.gc_content() - 0.5).abs() < 1e-9);
    assert!(rec.mean_quality().unwrap() < 10.0);
    assert!(rec.expected_errors().unwrap() > 2.0);
    assert_eq!(
        FastxRecord::new_fasta("c", "AC")
            .mean_quality()
            .unwrap_or(0.0),
        0.0
    );

    let rc = rec.reverse_complement();
    assert_eq!(rc.seq(), b"CCCAAACGTT");
    assert_eq!(rc.qual(), Some(&b"555IIIII!!"[..]));
    let mut copy = rec.clone();
    copy.reverse_complement_in_place();
    assert_eq!(copy, rc);

    rec.truncate_to(2..8);
    assert_eq!(
        (rec.seq(), rec.qual()),
        (&b"CGTTTG"[..], Some(&b"IIIII5"[..]))
    );
    rec.set_name("renamed");
    rec.seq_mut().push(b'A');
    rec.qual_mut().unwrap().push(b'I');
    let (name, seq, qual) = rec.clone().into_parts();
    assert_eq!(
        (name, seq, qual),
        (
            b"renamed".to_vec(),
            b"CGTTTGA".to_vec(),
            Some(b"IIIII5I".to_vec())
        )
    );

    // The trimmers keep the range okazaki-seq computes, for sequence and qualities alike.
    let seq = b"AAAAAAAATTGGGGGGGGGGGG";
    let mut polyg = FastxRecord::new_fastq("p", &seq[..], vec![b'I'; seq.len()]);
    polyg.trim_poly_g(10);
    let keep = okazaki_seq::trim_poly_g(seq, 10);
    assert!(keep.end < seq.len());
    assert_eq!(polyg.seq(), &seq[keep.clone()]);
    assert_eq!(polyg.qual().unwrap().len(), keep.len());

    let mut q = FastxRecord::new_fastq("q", "ACGTACGTAC", "IIIIIIII##");
    q.trim_quality_window(2, 20.0);
    assert_eq!(q.seq(), b"ACGTACGT");
    assert_eq!(q.qual(), Some(&b"IIIIIIII"[..]));
    let mut fasta = FastxRecord::new_fasta("f", "ACGT");
    fasta.trim_quality_mott(0, 20);
    assert_eq!(fasta.seq(), b"ACGT");

    let r = FastxRef::new(b"x/1", b"AC", None);
    assert!(r.is_mate(FastxRef::new(b"x/2 c", b"GG", None)));
    assert!(FastxRecord::new_fasta("x/1", "A").is_mate(r));
    assert_eq!(r.to_string(), ">x/1\nAC\n");
    assert_eq!(normalize_read_id(b"x/3"), b"x/3");
}

#[test]
fn zero_threads_means_every_cpu() {
    let n = std::thread::available_parallelism().map_or(1, std::num::NonZeroUsize::get);
    assert_eq!(parallel::resolve_threads(0), n);
    assert_eq!(parallel::resolve_threads(3), 3);
}

#[test]
fn reader_and_writer_types_are_send() {
    fn assert_send<T: Send>() {}
    assert_send::<FastxReader>();
    assert_send::<FastxWriter>();
    assert_send::<ParMap<Vec<u8>>>();
    assert_send::<PairedFastxReader>();
    assert_send::<FastxBatch>();
}

/// Compares the borrowed FASTX paths with `okazaki_fastq::Reader` on plain and gzip FASTQ.
///
/// `OKAZAKI_FASTX_BENCH_DIR` names a directory for the generated files (default: the system
/// temporary directory). Run with
/// `cargo test --release -p okazaki --lib fastx::tests::bench_borrowed_path -- --ignored
/// --nocapture`.
#[test]
#[ignore = "benchmark"]
fn bench_borrowed_path() {
    use std::time::Instant;
    let dir =
        std::env::var_os("OKAZAKI_FASTX_BENCH_DIR").map_or_else(std::env::temp_dir, PathBuf::from);
    let mut text = Vec::new();
    for i in 0..400_000usize {
        let seq: Vec<u8> = (0..150).map(|j| b"ACGT"[(i * 31 + j * 7) % 4]).collect();
        let qual: Vec<u8> = (0..150).map(|j| b'!' + ((i + j) % 41) as u8).collect();
        text.extend_from_slice(format!("@read{i} sample=1\n").as_bytes());
        text.extend_from_slice(&seq);
        text.extend_from_slice(b"\n+\n");
        text.extend_from_slice(&qual);
        text.push(b'\n');
    }
    let plain = dir.join("okazaki-fastx-bench.fq");
    let gz = dir.join("okazaki-fastx-bench.fq.gz");
    std::fs::write(&plain, &text).unwrap();
    std::fs::write(&gz, compress(&text, Compression::Gzip)).unwrap();
    let mb = text.len() as f64 / 1e6;

    let time = |label: &str, f: &mut dyn FnMut() -> u64| {
        let mut best = f64::MAX;
        let mut n = 0;
        for _ in 0..5 {
            let t = Instant::now();
            n = f();
            best = best.min(t.elapsed().as_secs_f64());
        }
        println!(
            "{label:<44} {:>8.1} ms {:>8.0} MB/s  ({n} bases)",
            best * 1e3,
            mb / best
        );
    };
    for path in [&plain, &gz] {
        println!("{}", path.display());
        time("okazaki_fastq::Reader::read_record", &mut || {
            let mut r = okazaki_fastq::Reader::from_path(path).unwrap();
            let mut rec = okazaki_fastq::Record::default();
            let mut n = 0;
            while r.read_record(&mut rec).unwrap() {
                n += rec.sequence.len() as u64;
            }
            n
        });
        time("okazaki_fastq::Reader::read_batch", &mut || {
            let mut r = okazaki_fastq::Reader::from_path(path).unwrap();
            let mut batch = okazaki_fastq::RecordBatch::default();
            let mut n = 0;
            while r.read_batch(&mut batch).unwrap() > 0 {
                n += batch.iter().map(|r| r.len() as u64).sum::<u64>();
            }
            n
        });
        time("fastx next_ref", &mut || {
            let mut r = open(path).unwrap();
            let mut n = 0;
            while let Some(rec) = r.next_ref() {
                n += rec.unwrap().len() as u64;
            }
            n
        });
        time("fastx for_each_record", &mut || {
            let mut r = open(path).unwrap();
            let mut n = 0;
            r.for_each_record(|rec| {
                n += rec.len() as u64;
                Ok(())
            })
            .unwrap();
            n
        });
        time("fastx read_batch", &mut || {
            let mut r = open(path).unwrap();
            let mut batch = FastxBatch::new();
            let mut n = 0;
            while r.read_batch(&mut batch).unwrap() > 0 {
                n += batch.iter().map(|r| r.len() as u64).sum::<u64>();
            }
            n
        });
        time("fastx read_record (reused)", &mut || {
            let mut r = open(path).unwrap();
            let mut rec = FastxRecord::default();
            let mut n = 0;
            while r.read_record(&mut rec).unwrap() {
                n += rec.len() as u64;
            }
            n
        });
        time("fastx owned iterator", &mut || {
            open(path).unwrap().map(|r| r.unwrap().len() as u64).sum()
        });
        time("fastx par_map(4) owned", &mut || {
            open(path)
                .unwrap()
                .par_map(4, |r| Ok(r.len() as u64))
                .map(Result::unwrap)
                .sum()
        });
    }
    let _ = std::fs::remove_file(&plain);
    let _ = std::fs::remove_file(&gz);
}

fn fq(name: &str, seq: &str, qual: &str) -> FastxRecord {
    FastxRecord::new_fastq(name, seq, qual)
}

fn names(items: &[FastxRecord]) -> Vec<String> {
    items.iter().map(|r| r.name_str().into_owned()).collect()
}

/// Runs an adapter over `good_then_bad` (one record, then a malformed one) and checks that it
/// yields the error once and then ends.
fn ends_after_error<T, I: Iterator<Item = io::Result<T>>>(iter: I) -> usize {
    let items: Vec<_> = iter.take(10).collect();
    assert!(items.last().unwrap().is_err());
    assert_eq!(items.iter().filter(|r| r.is_err()).count(), 1);
    items.len()
}

#[test]
fn filters_follow_length_bounds_and_error_probability_quality() {
    let recs = vec![
        fq("short", "ACG", "III"),
        fq("min", "ACGT", "IIII"),
        fq("max", "ACGTAC", "IIIIII"),
        fq("long", "ACGTACG", "IIIIIII"),
        // Q10 and Q30: the arithmetic mean is 20, the error-probability mean about 12.97.
        fq("q10q30", "AC", "+?"),
        FastxRecord::new_fasta("fasta", "ACGTA"),
        fq("empty", "", ""),
    ];
    let it = || recs.clone().into_iter().map(Ok);
    let kept: Vec<_> = it().filter_len(4, 6).collect::<io::Result<_>>().unwrap();
    assert_eq!(names(&kept), ["min", "max", "fasta"]);
    let kept: Vec<_> = it()
        .filter_len(0, usize::MAX)
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(kept.len(), recs.len());

    let kept: Vec<_> = it()
        .filter_quality(12.9)
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(
        names(&kept),
        ["short", "min", "max", "long", "q10q30", "fasta"]
    );
    let kept: Vec<_> = it()
        .filter_quality(13.0)
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(names(&kept), ["short", "min", "max", "long", "fasta"]);

    // A pair is kept only if both mates pass.
    let pairs = vec![
        (fq("a/1", "ACGT", "IIII"), fq("a/2", "ACGT", "IIII")),
        (fq("b/1", "ACGT", "IIII"), fq("b/2", "AC", "II")),
        (fq("c/1", "ACGT", "####"), fq("c/2", "ACGT", "IIII")),
    ];
    let kept: Vec<_> = pairs
        .into_iter()
        .map(Ok)
        .filter_len(3, 10)
        .filter_quality(20.0)
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(kept.len(), 1);
    assert_eq!(kept[0].0.name(), b"a/1");
}

#[test]
fn adapters_pass_errors_through_and_end() {
    let good_then_bad = b"@r1\nACGT\n+\nIIII\n@r2\nAC\n+\nI\n@r3\nAC\n+\nII\n";
    let r = || reader(good_then_bad).unwrap();
    assert_eq!(ends_after_error(r().filter_len(0, usize::MAX)), 2);
    assert_eq!(ends_after_error(r().filter_len(100, usize::MAX)), 1);
    assert_eq!(ends_after_error(r().filter_quality(0.0)), 2);
    assert_eq!(ends_after_error(r().trim(TrimSpec::new().crop(1, 1))), 2);
    assert_eq!(ends_after_error(r().subsample(1.0, 7)), 2);
    assert_eq!(ends_after_error(r().subsample(0.0, 7)), 1);

    // The records before an error come first as a shorter chunk.
    let items: Vec<_> = r().chunks(5).take(10).collect();
    assert_eq!(items.len(), 2);
    assert_eq!(items[0].as_ref().unwrap().len(), 1);
    assert!(items[1].is_err());

    // The adapters end after an error even when the inner iterator would go on.
    let errors = || std::iter::repeat_with(|| Err::<FastxRecord, _>(io::Error::other("x")));
    assert_eq!(ends_after_error(errors().filter_len(0, 10)), 1);
    assert_eq!(ends_after_error(errors().filter_quality(0.0)), 1);
    assert_eq!(ends_after_error(errors().trim(TrimSpec::new())), 1);
    assert_eq!(ends_after_error(errors().chunks(3)), 1);
    assert_eq!(ends_after_error(errors().subsample(0.5, 1)), 1);
    let mut chunks = std::iter::once(Ok(fq("a", "A", "I")))
        .chain(errors())
        .chunks(3);
    assert_eq!(chunks.next().unwrap().unwrap().len(), 1);
    assert!(chunks.next().unwrap().is_err());
    assert!(chunks.next().is_none());
}

#[test]
fn chunks_group_reads_and_pairs() {
    let data = fastq_text(10);
    let sizes: Vec<usize> = reader(&data)
        .unwrap()
        .chunks(4)
        .map(|c| c.unwrap().len())
        .collect();
    assert_eq!(sizes, [4, 4, 2]);
    let all: Vec<FastxRecord> = reader(&data)
        .unwrap()
        .chunks(3)
        .collect::<io::Result<Vec<_>>>()
        .unwrap()
        .concat();
    assert_eq!(all, read_all(&data).unwrap());

    let inter = TempFile::new(
        "chunks-i.fq",
        b"@a/1\nA\n+\nI\n@a/2\nC\n+\nI\n@b/1\nG\n+\nI\n@b/2\nT\n+\nI\n",
    );
    let chunks: Vec<Vec<(FastxRecord, FastxRecord)>> = open_interleaved(&inter.0)
        .unwrap()
        .chunks(5)
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(chunks.len(), 1);
    assert_eq!(chunks[0].len(), 2);
}

#[test]
#[should_panic(expected = "chunk size")]
fn chunks_of_zero_panic() {
    let _ = reader(b"").unwrap().chunks(0);
}

#[test]
fn trim_spec_matches_fastp_and_cutadapt() {
    // fastp 1.4.0: `fastp -f 2 -t 1 -A -Q -L --trim_poly_g --poly_g_min_len 10 --trim_poly_x
    // --poly_x_min_len 10`, all qualities `I`. Read c has a poly-A tail before a poly-G tail:
    // poly-G first, then poly-X, removes both.
    let spec = TrimSpec::new().crop(2, 1).poly_g(10).poly_x(10);
    for (seq, want) in [
        ("TTACGTACGTACCAGTCAGGGGGGGGGGGGC", "ACGTACGTACCAGTCA"),
        ("GGCATCAGTTCAGCATGCAAAAAAAAAAAAAAT", "CATCAGTTCAGCATGC"),
        ("TACGTTGCAAGCTAAAAAAAAAAAAGGGGGGGGGGGGA", "CGTTGCAAGCT"),
        ("AACGTTGCAAGCTTTTTTTTTTTTTTAGGGGGGGGTGGGGGGT", "CGTTGCAAGC"),
        ("ACGTACGTAC", "GTACGTA"),
    ] {
        let qual = "I".repeat(seq.len());
        let mut rec = fq("r", seq, &qual);
        let view = rec.as_ref().trim(&spec).to_owned();
        rec.trim(&spec);
        assert_eq!(rec.seq(), want.as_bytes(), "{seq}");
        assert_eq!(rec.qual().unwrap().len(), want.len());
        assert_eq!(view, rec);
    }

    // cutadapt 5.2: `cutadapt -u 2 -u -1 -q 10,20`.
    let spec = TrimSpec::new().crop(2, 1).quality_mott(10, 20);
    for (seq, qual, want_seq, want_qual) in [
        (
            "ACGTACGTACGTACGTACGTAC",
            "##5IIIIIIIIIIIIII+'#&#",
            "GTACGTACGTACGTA",
            "5IIIIIIIIIIIIII",
        ),
        (
            "TTGGCCAATTGGCCAATTGGCC",
            "I#IIIIIII###IIIIIII#5I",
            "GGCCAATTGGCCAATTG",
            "IIIIIII###IIIIIII",
        ),
        ("ACGTACGTAC", "##########", "", ""),
        (
            "GATTACAGATTACA",
            "5+IIII0IIIII'(",
            "TTACAGATTA",
            "IIII0IIIII",
        ),
    ] {
        let mut rec = fq("m", seq, qual);
        rec.trim(&spec);
        assert_eq!(rec.seq(), want_seq.as_bytes(), "{seq}");
        assert_eq!(rec.qual(), Some(want_qual.as_bytes()), "{seq}");
    }
}

#[test]
fn trim_spec_applies_steps_in_order() {
    let spec = TrimSpec::new()
        .crop(1, 2)
        .quality_mott(5, 15)
        .sliding_window(4, 12.0)
        .poly_g(6)
        .poly_x(6);
    let data = fastq_text(200);
    for rec in read_all(&data).unwrap() {
        let mut want = rec.clone();
        want.truncate_to(okazaki_seq::trim_head_tail(want.len(), 1, 2));
        want.trim_quality_mott(5, 15);
        want.trim_quality_window(4, 12.0);
        want.trim_poly_g(6);
        want.trim_poly_x(6);
        let mut got = rec.clone();
        got.trim(&spec);
        assert_eq!(got, want);
        assert_eq!(rec.as_ref().trim(&spec).to_owned(), want);
    }

    // Records without qualities skip the quality steps.
    let mut rec = FastxRecord::new_fasta("f", "TTACGTCAGGGGGGGG");
    let mut want = rec.clone();
    want.trim_poly_g(6);
    rec.trim(
        &TrimSpec::new()
            .quality_mott(30, 30)
            .sliding_window(2, 40.0)
            .poly_g(6),
    );
    assert_eq!(rec, want);
    assert_eq!(rec.seq(), b"TTACGTCA");
    let mut rec = fq("q", "ACGT", "IIII");
    rec.trim(&TrimSpec::new());
    assert_eq!(rec.seq(), b"ACGT");

    // Both mates of a pair are trimmed.
    let pair = (fq("p/1", "AACGT", "IIIII"), fq("p/2", "TTGCA", "IIIII"));
    let (a, b) = std::iter::once(Ok(pair))
        .trim(TrimSpec::new().crop(2, 0))
        .next()
        .unwrap()
        .unwrap();
    assert_eq!((a.seq(), b.seq()), (&b"CGT"[..], &b"GCA"[..]));
}

/// The indices of `read0`..`read39` that `samtools view --subsample fraction --subsample-seed
/// seed` keeps (samtools 1.24, glibc).
const SAMTOOLS_SUBSAMPLE: [(f64, u32, &[usize]); 5] = [
    (0.3, 7, &[11, 13, 15, 18, 21, 23, 26, 30, 31, 34, 35, 37]),
    (0.3, 42, &[1, 3, 5, 7, 14, 19, 25, 27, 29, 35, 39]),
    (
        0.5,
        2_147_483_653,
        &[
            2, 3, 4, 6, 9, 11, 14, 16, 18, 19, 21, 23, 26, 27, 29, 30, 32, 35, 39,
        ],
    ),
    (
        0.5,
        0,
        &[
            0, 3, 4, 5, 6, 9, 11, 13, 16, 19, 20, 25, 26, 27, 29, 32, 33, 36, 39,
        ],
    ),
    (0.25, u32::MAX, &[1, 7, 15, 17, 19, 25, 27, 29, 30, 31, 39]),
];

#[test]
fn subsample_matches_samtools_view_subsample() {
    let r1: Vec<u8> = (0..40)
        .flat_map(|i| format!("@read{i}/1 1:N:0:1\nACGT\n+\nIIII\n").into_bytes())
        .collect();
    let r2: Vec<u8> = (0..40)
        .flat_map(|i| format!("@read{i}/2\nTTTT\n+\nIIII\n").into_bytes())
        .collect();
    let a = TempFile::new("sub-r1.fq", &r1);
    let b = TempFile::new("sub-r2.fq", &r2);
    let index = |name: &[u8]| -> usize {
        std::str::from_utf8(normalize_read_id(name)).unwrap()[4..]
            .parse()
            .unwrap()
    };
    for (fraction, seed, want) in SAMTOOLS_SUBSAMPLE {
        let single: Vec<usize> = reader(&r1)
            .unwrap()
            .subsample(fraction, seed)
            .map(|r| index(r.unwrap().name()))
            .collect();
        assert_eq!(single, want, "fraction {fraction} seed {seed}");
        // R2 on its own keeps the same templates.
        let mates: Vec<usize> = reader(&r2)
            .unwrap()
            .subsample(fraction, seed)
            .map(|r| index(r.unwrap().name()))
            .collect();
        assert_eq!(mates, want);
        let pairs: Vec<usize> = open_paired(&a.0, &b.0)
            .unwrap()
            .subsample(fraction, seed)
            .map(|p| {
                let (x, y) = p.unwrap();
                assert!(x.is_mate(&y));
                index(x.name())
            })
            .collect();
        assert_eq!(pairs, want);
        // The borrowed path agrees.
        let sampler = Subsampler::new(fraction, seed);
        let mut borrowed = Vec::new();
        reader(&r1)
            .unwrap()
            .for_each_record(|rec| {
                if sampler.keep(rec) {
                    borrowed.push(index(rec.name()));
                }
                Ok(())
            })
            .unwrap();
        assert_eq!(borrowed, want);
    }
    assert!(Subsampler::new(0.3, 7).keep_name(b"read11"));
    assert_eq!(reader(&r1).unwrap().subsample(0.0, 7).count(), 0);
    assert_eq!(reader(&r1).unwrap().subsample(1.0, 7).count(), 40);
}

#[test]
#[should_panic(expected = "not within")]
fn subsample_fraction_out_of_range_panics() {
    let _ = Subsampler::new(1.5, 1);
}

#[test]
fn extract_umi_matches_umi_tools_and_fastp() {
    let r1 = fq("r1 1:N:0:ACGT", "ACGTTTGGCCAA", "ABCDEFGHIJKL");
    let r2 = fq("r2", "GGGGAAAACCCCT", "IIIIIIIIIIIII");
    let m1 = fq("r1 2:N:0:ACGT", "TTGGCCAAGG", "abcdefghij");
    let m2 = fq("r2", "CATCATCAT", "IIIIIIIII");
    let tools = |pattern: &str| ReadStructure::from_umi_tools_pattern(pattern).unwrap();

    // umi_tools 1.1.6: `umi_tools extract --bc-pattern=<pattern>`.
    for (structure, want) in [
        (
            tools("NNNN"),
            [
                ("r1_ACGT 1:N:0:ACGT", "TTGGCCAA", "EFGHIJKL"),
                ("r2_GGGG", "AAAACCCCT", "IIIIIIIII"),
            ],
        ),
        (
            tools("CCNNNN"),
            [
                ("r1_AC_GTTT 1:N:0:ACGT", "GGCCAA", "GHIJKL"),
                ("r2_GG_GGAA", "AACCCCT", "IIIIIII"),
            ],
        ),
        (
            tools("NNXXNN"),
            [
                ("r1_ACTT 1:N:0:ACGT", "GTGGCCAA", "CDGHIJKL"),
                ("r2_GGAA", "GGAACCCCT", "IIIIIIIII"),
            ],
        ),
        // `--3prime`.
        (
            "+T4M".parse().unwrap(),
            [
                ("r1_CCAA 1:N:0:ACGT", "ACGTTTGG", "ABCDEFGH"),
                ("r2_CCCT", "GGGGAAAAC", "IIIIIIIII"),
            ],
        ),
    ] {
        for (rec, (name, seq, qual)) in [&r1, &r2].into_iter().zip(want) {
            let out = rec.extract_umi(&structure, UmiStyle::UmiTools).unwrap();
            assert_eq!(out, fq(name, seq, qual), "{structure}");
        }
    }

    // umi_tools: `--bc-pattern=NNN --bc-pattern2=NN`.
    let ex = UmiExtractor::new(tools("NNN")).read2(tools("NN"));
    let (a, b) = r1.extract_umi_pair(&m1, &ex).unwrap();
    assert_eq!(a, fq("r1_ACGTT 1:N:0:ACGT", "TTTGGCCAA", "DEFGHIJKL"));
    assert_eq!(b, fq("r1_ACGTT 2:N:0:ACGT", "GGCCAAGG", "cdefghij"));
    let (a, b) = r2.extract_umi_pair(&m2, &ex).unwrap();
    assert_eq!(a, fq("r2_GGGCA", "GAAAACCCCT", "IIIIIIIIII"));
    assert_eq!(b, fq("r2_GGGCA", "TCATCAT", "IIIIIII"));

    // fastp 1.4.0: `--umi --umi_loc read1 --umi_len 4`.
    let s4: ReadStructure = "4M+T".parse().unwrap();
    let out = r1.extract_umi(&s4, UmiStyle::Fastp).unwrap();
    assert_eq!(out, fq("r1:ACGT 1:N:0:ACGT", "TTGGCCAA", "EFGHIJKL"));
    let out = r2.extract_umi(&s4, UmiStyle::Fastp).unwrap();
    assert_eq!(out, fq("r2:GGGG", "AAAACCCCT", "IIIIIIIII"));
    // fastp: `--umi --umi_loc per_read --umi_len 3`.
    let s3: ReadStructure = "3M+T".parse().unwrap();
    let ex = UmiExtractor::new(s3.clone())
        .read2(s3)
        .style(UmiStyle::Fastp);
    let (a, b) = r1.extract_umi_pair(&m1, &ex).unwrap();
    assert_eq!(a, fq("r1:ACG_TTG 1:N:0:ACGT", "TTTGGCCAA", "DEFGHIJKL"));
    assert_eq!(b, fq("r1:ACG_TTG 2:N:0:ACGT", "GCCAAGG", "defghij"));
    let (a, b) = r2.extract_umi_pair(&m2, &ex).unwrap();
    assert_eq!(a, fq("r2:GGG_CAT", "GAAAACCCCT", "IIIIIIIIII"));
    assert_eq!(b, fq("r2:GGG_CAT", "CATCAT", "IIIIII"));

    // SAM tags replace the comment; FASTA records have no QX.
    let out = r1.extract_umi(&s4, UmiStyle::SamTags).unwrap();
    assert_eq!(out.name(), b"r1\tRX:Z:ACGT\tQX:Z:ABCD");
    let out = FastxRecord::new_fasta("f x", "ACGTTT")
        .extract_umi(&s4, UmiStyle::SamTags)
        .unwrap();
    assert_eq!(out, FastxRecord::new_fasta("f\tRX:Z:ACGT", "TT"));

    // The borrowed view and a prepared extractor give the same record.
    let ex = UmiExtractor::new(tools("NNNN"));
    assert_eq!(
        r1.as_ref().extract_umi_with(&ex).unwrap(),
        r1.extract_umi(&tools("NNNN"), UmiStyle::default()).unwrap()
    );

    assert_eq!(
        fq("s", "ACG", "III").extract_umi(&s4, UmiStyle::UmiTools),
        Err(UmiError::ReadLength {
            len: 3,
            expected: 4
        })
    );
}

/// `set_scan_quality_lines(false)` reaches the sequential, paired and parallel FASTQ readers:
/// valid input gives the same records, and a quality split over two lines of the sequence
/// length in total is accepted only in that mode.
#[test]
fn scan_quality_lines_passes_through_to_every_fastq_reader() {
    let valid = fastq_text(300);
    let split = b"@a\nACGTA\n+\nII\nII\n@b\nAC\n+\nII\n".repeat(50);
    let valid_file = TempFile::new("scanq-valid.fq", &valid);
    let split_file = TempFile::new("scanq-split.fq", &split);
    for scan in [true, false] {
        let builder = || ReaderBuilder::new().set_scan_quality_lines(scan);
        let records = |data: &[u8]| {
            builder()
                .build_from_reader(Cursor::new(data.to_vec()))
                .unwrap()
                .collect::<io::Result<Vec<_>>>()
        };
        assert_eq!(records(&valid).unwrap(), read_all(&valid).unwrap());
        let st = builder().stats(&valid_file.0, 2).unwrap();
        assert_eq!(st.reads, 300);
        let pairs = builder()
            .build_paired(&valid_file.0, &valid_file.0)
            .unwrap()
            .count();
        assert_eq!(pairs, 300);

        let split_records = records(&split);
        let split_stats = builder().stats(&split_file.0, 2);
        let split_pairs = builder()
            .build_paired(&split_file.0, &split_file.0)
            .unwrap()
            .collect::<io::Result<Vec<_>>>();
        if scan {
            assert!(split_records.is_err());
            assert!(split_stats.is_err());
            assert!(split_pairs.is_err());
        } else {
            let recs = split_records.unwrap();
            assert_eq!(recs.len(), 100);
            assert_eq!(recs[0].qual(), Some(&b"II\nII"[..]));
            assert_eq!(split_stats.unwrap().reads, 100);
            assert_eq!(split_pairs.unwrap().len(), 100);
        }
    }
}

/// Chromosome-scale FASTA records read on worker threads: batches recycled after a long record
/// do not keep its buffers, and the batches in flight are bounded by bytes, not only by count.
#[test]
fn long_fasta_records_keep_parallel_memory_bounded() {
    const RECORD: usize = 2 << 20;
    let mut fa = Vec::with_capacity(24 * (RECORD + 16));
    for i in 0..24 {
        fa.extend_from_slice(format!(">chr{i}\n").as_bytes());
        for line in 0..RECORD / 80 {
            fa.extend((0..80).map(|j| b"ACGT"[(i + line + j) % 4]));
            fa.push(b'\n');
        }
    }
    let file = TempFile::new("long.fa", &fa);
    parallel::PEAK_IN_FLIGHT.with(|p| p.set(0));
    let stats = ReaderBuilder::new().stats(&file.0, 4).unwrap();
    assert_eq!(stats.reads, 24);
    assert_eq!(stats.max_len, RECORD / 80 * 80);
    let retained = parallel::RETAINED_AFTER_RUN.with(std::cell::Cell::get);
    assert!(
        retained < 4 << 20,
        "{retained} bytes kept by recycled batches"
    );
    // 4 threads: 10 batches and 10 MiB of records in flight.
    let peak = parallel::PEAK_IN_FLIGHT.with(std::cell::Cell::get);
    assert!(peak > 0 && peak <= 10 << 20, "{peak} bytes in flight");

    let lens: Vec<usize> = ReaderBuilder::new()
        .par_map(&file.0, 4, |r| Ok(r.len()))
        .unwrap()
        .map(Result::unwrap)
        .collect();
    assert_eq!(lens, vec![RECORD / 80 * 80; 24]);
}

/// Names with bytes from `0x80` (`r\xe9{i}\x8a`) are kept as `samtools view --subsample 0.5`
/// keeps them (samtools 1.24 on x86-64, where `char` is signed).
#[test]
fn subsample_matches_samtools_for_non_ascii_names() {
    for (seed, want) in [
        (
            7,
            &[
                0, 1, 2, 3, 4, 5, 6, 8, 11, 13, 14, 15, 16, 20, 21, 22, 26, 27, 28, 30, 33, 35, 36,
                38,
            ][..],
        ),
        (
            42,
            &[
                0, 2, 3, 6, 7, 10, 12, 13, 15, 16, 23, 25, 28, 31, 32, 33, 34, 37, 38, 39,
            ][..],
        ),
    ] {
        let sampler = Subsampler::new(0.5, seed);
        let kept: Vec<usize> = (0..40)
            .filter(|i| sampler.keep_name(&[b"r\xe9", i.to_string().as_bytes(), b"\x8a"].concat()))
            .collect();
        assert_eq!(kept, want, "seed {seed}");
    }
}
