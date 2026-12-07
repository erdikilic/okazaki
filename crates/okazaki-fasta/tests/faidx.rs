//! FASTA index and random-access tests, checked against the layout of generated FASTA files.

use std::io::{Cursor, Write};
use std::path::PathBuf;

use flate2::write::GzEncoder;
use okazaki_bgzf::{CompressionLevel, Writer as BgzfWriter, gzi};
use okazaki_fasta::{IndexedReader, Region, SharedReference, fai};

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        self.0 >> 33
    }

    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

/// A FASTA file with sequences of assorted lengths and line widths, and the sequences.
fn synthetic_fasta(seed: u64, crlf: bool) -> (Vec<u8>, Vec<(String, Vec<u8>)>) {
    let mut rng = Rng(seed);
    let eol: &[u8] = if crlf { b"\r\n" } else { b"\n" };
    let mut out = Vec::new();
    let mut seqs = Vec::new();
    let specs: &[(usize, usize)] = &[
        (1, 60),
        (59, 60),
        (60, 60),
        (61, 60),
        (1_000, 70),
        (12_345, 80),
        (150_000, 60),
        (333, 1_000),
        (5_000, 1),
        (77_777, 61),
    ];
    for (i, &(len, width)) in specs.iter().enumerate() {
        let name = format!("seq{i}");
        let seq: Vec<u8> = (0..len)
            .map(|_| b"ACGTNacgtn"[rng.below(10) as usize])
            .collect();
        out.extend_from_slice(format!(">{name} description {i}").as_bytes());
        out.extend_from_slice(eol);
        for line in seq.chunks(width) {
            out.extend_from_slice(line);
            out.extend_from_slice(eol);
        }
        seqs.push((name, seq));
    }
    (out, seqs)
}

fn fai_text(index: &fai::Index) -> Vec<u8> {
    let mut out = Vec::new();
    index.write(&mut out).unwrap();
    out
}

/// The `.fai` text of `fasta`, in which every record has at least one sequence line and all
/// sequence lines of a record except the last have the same length.
fn expected_fai(fasta: &[u8]) -> Vec<u8> {
    let trimmed = |line: &[u8]| -> usize {
        line.iter()
            .rposition(|&b| b != b'\n' && b != b'\r')
            .map_or(0, |i| i + 1)
    };
    let mut lines = Vec::new();
    let mut offset = 0;
    for line in fasta.split_inclusive(|&b| b == b'\n') {
        lines.push((offset, line));
        offset += line.len();
    }
    let mut out = Vec::new();
    let mut i = 0;
    while i < lines.len() {
        let header = &lines[i].1[1..trimmed(lines[i].1)];
        let name = header.split(|&b| b == b' ').next().unwrap();
        let (seq_offset, first) = lines[i + 1];
        let mut j = i + 1;
        let mut len = 0;
        while j < lines.len() && lines[j].1[0] != b'>' {
            len += trimmed(lines[j].1);
            j += 1;
        }
        out.extend_from_slice(name);
        writeln!(
            out,
            "\t{len}\t{seq_offset}\t{}\t{}",
            trimmed(first),
            first.len()
        )
        .unwrap();
        i = j;
    }
    out
}

fn bgzip(data: &[u8]) -> Vec<u8> {
    let mut w = BgzfWriter::with_level(Vec::new(), CompressionLevel::FAST);
    w.write_all(data).unwrap();
    w.finish().unwrap()
}

/// Random 1-based inclusive regions, plus line-boundary and end-of-sequence cases.
fn regions(seqs: &[(String, Vec<u8>)], seed: u64) -> Vec<(String, u64, u64)> {
    let mut rng = Rng(seed);
    let mut out = Vec::new();
    for (name, seq) in seqs {
        let len = seq.len() as u64;
        out.push((name.clone(), 1, len));
        out.push((name.clone(), len, len));
        out.push((name.clone(), 1, 1));
        for b in [59u64, 60, 61, 120, 121] {
            if b <= len {
                out.push((name.clone(), b, len.min(b + 1)));
            }
        }
        for _ in 0..25 {
            let start = 1 + rng.below(len);
            let end = (start + rng.below(5_000)).min(len);
            out.push((name.clone(), start, end));
        }
    }
    out
}

#[test]
fn fai_build_matches_layout() {
    for crlf in [false, true] {
        let (fasta, _) = synthetic_fasta(1, crlf);
        let ours = fai::Index::build(fasta.as_slice()).unwrap();
        let want = expected_fai(&fasta);
        assert_eq!(fai_text(&ours), want, "crlf={crlf}");

        let reparsed = fai::Index::read(want.as_slice()).unwrap();
        assert_eq!(reparsed, ours);
    }
}

#[test]
fn region_fetches_match_sequences_plain_and_bgzf() {
    for crlf in [false, true] {
        let (fasta, seqs) = synthetic_fasta(2, crlf);
        let index = fai::Index::build(fasta.as_slice()).unwrap();
        let bgzf = bgzip(&fasta);
        let blocks = gzi::Index::build(bgzf.as_slice()).unwrap();
        // An entry per data block after the first.
        assert!(blocks.entries.len() >= 3);

        let mut plain = IndexedReader::new(Cursor::new(&fasta), index.clone());
        let mut compressed = IndexedReader::new_bgzf(Cursor::new(&bgzf), index, blocks);

        for (name, start, end) in regions(&seqs, 3) {
            let region = format!("{name}:{start}-{end}");
            let seq = &seqs.iter().find(|(n, _)| *n == name).unwrap().1;
            let want = &seq[start as usize - 1..end as usize];

            assert_eq!(
                plain.query(&region.parse().unwrap()).unwrap(),
                want,
                "{region}"
            );
            assert_eq!(
                compressed.query(&region.parse().unwrap()).unwrap(),
                want,
                "{region}"
            );
        }

        for (name, seq) in &seqs {
            assert_eq!(
                &plain.query(&Region::whole(name.as_str()).unwrap()).unwrap(),
                seq
            );
            assert_eq!(
                &compressed
                    .query(&Region::whole(name.as_str()).unwrap())
                    .unwrap(),
                seq
            );
        }
    }
}

struct TempDir(PathBuf);

impl TempDir {
    fn new(tag: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("okazaki-faidx-{tag}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[test]
fn from_path_uses_or_builds_sidecar_indexes() {
    let dir = TempDir::new("paths");
    let (fasta, seqs) = synthetic_fasta(4, false);
    let index = fai::Index::build(fasta.as_slice()).unwrap();
    let (name, seq) = &seqs[6];
    let region = format!("{name}:1,001-2,000");
    let want = &seq[1_000..2_000];

    let plain = dir.0.join("ref.fa");
    std::fs::write(&plain, &fasta).unwrap();
    assert_eq!(fai::Index::build_from_path(&plain).unwrap(), index);
    let mut r = IndexedReader::from_path(&plain).unwrap();
    assert_eq!(r.query(&region.parse().unwrap()).unwrap(), want);

    std::fs::write(dir.0.join("ref.fa.fai"), fai_text(&index)).unwrap();
    let mut r = IndexedReader::from_path(&plain).unwrap();
    assert_eq!(r.index(), &index);
    assert_eq!(r.query(&region.parse().unwrap()).unwrap(), want);

    let bgzf = bgzip(&fasta);
    let compressed = dir.0.join("ref.fa.gz");
    std::fs::write(&compressed, &bgzf).unwrap();
    assert_eq!(fai::Index::build_from_path(&compressed).unwrap(), index);
    let mut r = IndexedReader::from_path(&compressed).unwrap();
    assert_eq!(r.query(&region.parse().unwrap()).unwrap(), want);

    let mut gzi_bytes = Vec::new();
    gzi::Index::build(bgzf.as_slice())
        .unwrap()
        .write(&mut gzi_bytes)
        .unwrap();
    std::fs::write(dir.0.join("ref.fa.gz.gzi"), gzi_bytes).unwrap();
    std::fs::write(dir.0.join("ref.fa.gz.fai"), fai_text(&index)).unwrap();
    let mut r = IndexedReader::from_path(&compressed).unwrap();
    assert_eq!(r.query(&region.parse().unwrap()).unwrap(), want);

    let gzip = dir.0.join("plain.fa.gz");
    let mut enc = GzEncoder::new(Vec::new(), flate2::Compression::fast());
    enc.write_all(&fasta).unwrap();
    std::fs::write(&gzip, enc.finish().unwrap()).unwrap();
    for err in [
        IndexedReader::from_path(&gzip).unwrap_err(),
        fai::Index::build_from_path(&gzip).unwrap_err(),
    ] {
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("BGZF"), "{err}");
    }
}

#[test]
fn reader_decodes_gzip_members_with_zero_padding() {
    let dir = TempDir::new("members");
    let (a, b) = (&b">a x\nAC\nGT\n"[..], &b">b\nTT\n"[..]);
    let mut data = Vec::new();
    for part in [a, b] {
        let mut enc = GzEncoder::new(Vec::new(), flate2::Compression::fast());
        enc.write_all(part).unwrap();
        data.extend_from_slice(&enc.finish().unwrap());
    }
    data.extend_from_slice(&[0; 12]);
    let path = dir.0.join("members.fa.gz");
    std::fs::write(&path, &data).unwrap();
    let records: Vec<_> = okazaki_fasta::Reader::from_path(&path)
        .unwrap()
        .records()
        .map(|r| {
            let r = r.unwrap();
            (r.as_ref().id().to_vec(), r.as_ref().sequence().to_vec())
        })
        .collect();
    assert_eq!(
        records,
        [
            (b"a".to_vec(), b"ACGT".to_vec()),
            (b"b".to_vec(), b"TT".to_vec())
        ]
    );

    data.push(1);
    std::fs::write(&path, &data).unwrap();
    let err = okazaki_fasta::Reader::from_path(&path)
        .unwrap()
        .records()
        .find_map(Result::err)
        .unwrap();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
}

#[test]
fn oversized_fai_extents_are_errors_not_aborts() {
    let dir = TempDir::new("oversized");
    let fasta = b">chr1\nAC\n";
    let plain = dir.0.join("ref.fa");
    std::fs::write(&plain, fasta).unwrap();
    let compressed = dir.0.join("ref.fa.gz");
    std::fs::write(&compressed, bgzip(fasta)).unwrap();
    let eof = std::io::ErrorKind::UnexpectedEof;
    // A 1 TiB line width, then a 1 Ti-base length with a valid line layout.
    for fai in [
        "chr1\t2\t6\t1\t1099511627776\n",
        "chr1\t1099511627776\t6\t2\t3\n",
    ] {
        for path in [&plain, &compressed] {
            let mut fai_path = path.clone().into_os_string();
            fai_path.push(".fai");
            std::fs::write(&fai_path, fai).unwrap();
            let whole = Region::whole("chr1").unwrap();
            let mut r = IndexedReader::from_path(path).unwrap();
            assert_eq!(r.query(&whole).unwrap_err().kind(), eof, "{fai}");
            let s = SharedReference::from_path(path).unwrap();
            assert_eq!(s.fetch_region(&whole).unwrap_err().kind(), eof, "{fai}");
            let s = SharedReference::from_path(path)
                .unwrap()
                .with_cache_bytes(0);
            assert_eq!(s.fetch_region(&whole).unwrap_err().kind(), eof, "{fai}");
            if fai.contains("\t1099511627776\n") {
                assert_eq!(
                    r.query(&"chr1:1-2".parse().unwrap()).unwrap_err().kind(),
                    eof
                );
                assert_eq!(s.fetch("chr1", 1, 2).unwrap_err().kind(), eof);
            } else {
                assert_eq!(r.query(&"chr1:1-2".parse().unwrap()).unwrap(), b"AC");
                assert_eq!(s.fetch("chr1", 1, 2).unwrap(), b"AC");
            }
        }
    }
}

/// `.fai` text written by `samtools faidx` 1.24 for each input.
const SAMTOOLS_FAIDX: &[(&[u8], &str)] = &[
    (
        b">chr1 first\nACGTA\nCGTAC\nGT\n>empty\n>chr2\nTTTT\n",
        "chr1\t12\t12\t5\t6\nchr2\t4\t40\t4\t5\n",
    ),
    (b"> chr1 x\nACGT\nAC\n", "chr1\t6\t9\t4\t5\n"),
    (b">chr1\nACGT\n>chr1\nGG\n", "chr1\t4\t6\t4\t5\n"),
    (b">\nACGT\n", "\t4\t2\t4\t5\n"),
    (b">  \nACGT\n", "\t4\t4\t4\t5\n"),
    (b">a\x0bb c\nACGT\n", "a\t4\t7\t4\t5\n"),
    (
        b">a\nACGT\n>b\n\n>c\nGG\n",
        "a\t4\t3\t4\t5\nc\t2\t15\t2\t3\n",
    ),
    (b">a\nAC\r\nAC\r\n", "a\t4\t3\t2\t4\n"),
    (b">a\n>b\nAC\n", "b\t2\t6\t2\t3\n"),
    (b">a\nACGT\n\n", "a\t4\t3\t4\t5\n"),
    (b">a\n\n>b\nAC\n", "b\t2\t7\t2\t3\n"),
    (b">a\n   \n>b\nAC\n", "a\t0\t3\t0\t4\nb\t2\t10\t2\t3\n"),
    (b">a\n\r\n>b\nAC\n", "a\t0\t3\t0\t2\nb\t2\t8\t2\t3\n"),
    (b">a\nACGT \nACGT \nAC\n", "a\t10\t3\t4\t6\n"),
    (
        b">a\r\nACGT\r\n\r\n>b\r\nAC\r\n",
        "a\t4\t4\t4\t6\nb\t2\t16\t2\t4\n",
    ),
    (b">a\nACGT\n\r", "a\t4\t3\t4\t5\n"),
    (b">a\nAC\x01\nAC\n", "a\t4\t3\t2\t4\n"),
];

#[test]
fn fai_build_matches_samtools_faidx() {
    for &(fasta, want) in SAMTOOLS_FAIDX {
        let index = fai::Index::build(fasta).unwrap();
        assert_eq!(
            String::from_utf8(fai_text(&index)).unwrap(),
            want,
            "{}",
            String::from_utf8_lossy(fasta)
        );
        assert_eq!(fai::Index::read(want.as_bytes()).unwrap(), index);
    }
    // Bases after trailing whitespace are read back without it.
    let fasta = b">a\nACGT \nACGT \nAC\n";
    let index = fai::Index::build(&fasta[..]).unwrap();
    let mut r = IndexedReader::new(Cursor::new(&fasta[..]), index);
    assert_eq!(
        r.query(&Region::whole("a").unwrap()).unwrap(),
        b"ACGTACGTAC"
    );
    assert_eq!(r.query(&"a:4-5".parse().unwrap()).unwrap(), b"TA");
}
