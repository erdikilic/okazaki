//! Fixtures shared by the CRAM tests: deterministic references and SAM files with every kind
//! of alignment, readers for them, and the CRAI index derived from a file's container layout.

#![allow(dead_code)]

use std::io::{self, Cursor};

use okazaki_cram::{ReaderBuilder, Record, crai};
use okazaki_fasta::{IndexedReader, fai};
use okazaki_sam as sam;
use okazaki_sam::AuxValueBuf;

/// xorshift64* generator; fixtures are deterministic.
pub(crate) struct Rng(pub(crate) u64);

impl Rng {
    pub(crate) fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }

    pub(crate) fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }

    pub(crate) fn range(&mut self, lo: u64, hi: u64) -> u64 {
        lo + self.below(hi - lo + 1)
    }

    pub(crate) fn chance(&mut self, p: f64) -> bool {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64 <= p
    }

    pub(crate) fn base(&mut self) -> u8 {
        b"ACGT"[self.below(4) as usize]
    }
}

pub(crate) struct Reference {
    pub(crate) name: String,
    pub(crate) seq: Vec<u8>,
}

pub(crate) fn make_references(rng: &mut Rng) -> Vec<Reference> {
    [("chr1", 60_000), ("chr2", 12_000), ("chrM", 4_000)]
        .into_iter()
        .map(|(name, len)| {
            let mut seq: Vec<u8> = (0..len).map(|_| rng.base()).collect();
            // Stretches of N, as in assembly gaps.
            for _ in 0..3 {
                let at = rng.below(len as u64 - 50) as usize;
                seq[at..at + 20].fill(b'N');
            }
            Reference {
                name: name.to_owned(),
                seq,
            }
        })
        .collect()
}

pub(crate) fn fasta_text(refs: &[Reference]) -> Vec<u8> {
    let mut out = Vec::new();
    for r in refs {
        out.extend_from_slice(format!(">{} test\n", r.name).as_bytes());
        for line in r.seq.chunks(60) {
            out.extend_from_slice(line);
            out.push(b'\n');
        }
    }
    out
}

/// One SAM line before sorting.
pub(crate) struct Line {
    pub(crate) ref_id: Option<usize>,
    pub(crate) pos: u64,
    pub(crate) text: String,
}

pub(crate) struct Aln {
    pub(crate) cigar: String,
    pub(crate) seq: Vec<u8>,
    pub(crate) end: u64,
}

/// Builds an alignment starting at 0-based `pos` with random differences from the reference.
pub(crate) fn make_alignment(rng: &mut Rng, reference: &[u8], pos: usize) -> Aln {
    let mut cigar = String::new();
    let mut seq = Vec::new();
    let mut r = pos;
    if rng.chance(0.05) {
        cigar += &format!("{}H", rng.range(1, 30));
    }
    if rng.chance(0.15) {
        let n = rng.range(1, 15);
        cigar += &format!("{n}S");
        seq.extend((0..n).map(|_| rng.base()));
    }
    let segments = rng.range(1, 4);
    for s in 0..segments {
        let m = rng.range(8, 60) as usize;
        cigar += &format!("{m}M");
        for _ in 0..m {
            let mut b = reference[r];
            if rng.chance(0.03) {
                b = if rng.chance(0.1) { b'N' } else { rng.base() };
            }
            seq.push(b);
            r += 1;
        }
        if s + 1 < segments {
            match rng.below(10) {
                0..=3 => {
                    let n = rng.range(1, 6);
                    cigar += &format!("{n}I");
                    seq.extend((0..n).map(|_| rng.base()));
                },
                4..=7 => {
                    let n = rng.range(1, 6);
                    cigar += &format!("{n}D");
                    r += n as usize;
                },
                _ => {
                    let n = rng.range(30, 400);
                    cigar += &format!("{n}N");
                    r += n as usize;
                },
            }
        }
    }
    if rng.chance(0.15) {
        let n = rng.range(1, 15);
        cigar += &format!("{n}S");
        seq.extend((0..n).map(|_| rng.base()));
    }
    if rng.chance(0.05) {
        cigar += &format!("{}H", rng.range(1, 30));
    }
    Aln {
        cigar,
        seq,
        end: r as u64,
    }
}

pub(crate) fn tags(rng: &mut Rng) -> String {
    let mut t = String::new();
    let mut push = |s: String| {
        t.push('\t');
        t.push_str(&s);
    };
    push(format!("NM:i:{}", rng.below(8)));
    if rng.chance(0.7) {
        push(format!("AS:i:{}", rng.below(70_000)));
    }
    if rng.chance(0.3) {
        push(format!("XS:i:-{}", rng.range(1, 40_000)));
    }
    if rng.chance(0.2) {
        push(format!("XN:i:{}", 3_000_000_000u64 + rng.below(1000)));
    }
    if rng.chance(0.3) {
        push(format!(
            "XA:Z:chr2,+{},{}M,{}",
            rng.below(9999),
            rng.range(20, 99),
            rng.below(5)
        ));
    }
    if rng.chance(0.2) {
        push(format!("XC:A:{}", (b'a' + rng.below(26) as u8) as char));
    }
    if rng.chance(0.2) {
        push(format!("XF:f:{}", rng.below(1000) as f32 / 8.0));
    }
    if rng.chance(0.1) {
        push("XH:H:1AE301".to_owned());
    }
    if rng.chance(0.1) {
        push(format!("ZB:B:c,-{},{}", rng.below(128), rng.below(127)));
    }
    if rng.chance(0.1) {
        push(format!(
            "ZC:B:C,{},{},{}",
            rng.below(256),
            rng.below(256),
            rng.below(256)
        ));
    }
    if rng.chance(0.1) {
        push(format!(
            "ZS:B:s,-{},{}",
            rng.below(30_000),
            rng.below(30_000)
        ));
    }
    if rng.chance(0.1) {
        push(format!("ZU:B:S,{}", rng.below(65_536)));
    }
    if rng.chance(0.1) {
        push(format!(
            "ZI:B:i,-{},{}",
            rng.below(1 << 30),
            rng.below(1 << 30)
        ));
    }
    if rng.chance(0.1) {
        push(format!("ZJ:B:I,{}", 3_000_000_000u64 + rng.below(1000)));
    }
    if rng.chance(0.1) {
        push(format!(
            "ZF:B:f,{},-{}",
            rng.below(100) as f32 / 4.0,
            rng.below(100)
        ));
    }
    if rng.chance(0.8) {
        push(format!("RG:Z:rg{}", rng.below(2) + 1));
    }
    t
}

pub(crate) fn qual(rng: &mut Rng, n: usize) -> String {
    (0..n)
        .map(|_| (33 + rng.range(2, 41) as u8) as char)
        .collect()
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn sam_line(
    name: &str,
    flags: u16,
    refs: &[Reference],
    ref_id: Option<usize>,
    pos: u64,
    mapq: u8,
    cigar: &str,
    mate: Option<(usize, u64)>,
    tlen: i64,
    seq: &[u8],
    qual: &str,
    tags: &str,
) -> String {
    let rname = ref_id.map_or("*", |i| refs[i].name.as_str());
    let (rnext, pnext) = match mate {
        Some((m, p)) if Some(m) == ref_id => ("=".to_owned(), p),
        Some((m, p)) => (refs[m].name.clone(), p),
        None => ("*".to_owned(), 0),
    };
    let seq = if seq.is_empty() {
        "*".to_owned()
    } else {
        String::from_utf8(seq.to_vec()).unwrap()
    };
    let qual = if qual.is_empty() { "*" } else { qual };
    format!(
        "{name}\t{flags}\t{rname}\t{pos}\t{mapq}\t{cigar}\t{rnext}\t{pnext}\t{tlen}\t{seq}\t{qual}{tags}"
    )
}

/// Generates a coordinate-sorted SAM file.
pub(crate) fn make_sam(rng: &mut Rng, refs: &[Reference], templates: usize) -> String {
    let mut lines: Vec<Line> = Vec::new();
    for t in 0..templates {
        let name = format!("SIM:{}:{}:{}", 1 + t % 3, 1000 + t / 7, 20_000 + t * 13);
        let ref_id = match rng.below(10) {
            0..=6 => 0,
            7..=8 => 1,
            _ => 2,
        };
        let reference = &refs[ref_id].seq;
        let pos = rng.below(reference.len() as u64 - 2_000) as usize;
        let a = make_alignment(rng, reference, pos);
        let mapq = rng.below(61) as u8;
        // Every record has quality scores; missing qualities are covered by the hand-built
        // fixtures.
        let q1 = qual(rng, a.seq.len());
        let start1 = pos as u64 + 1;
        let kind = rng.below(20);
        match kind {
            // Unpaired read, sometimes secondary. Every mapped record has a sequence.
            0..=5 => {
                let secondary = kind == 0;
                let flags =
                    if secondary { 0x100 } else { 0 } | if rng.chance(0.5) { 0x10 } else { 0 };
                let text = sam_line(
                    &name,
                    flags,
                    refs,
                    Some(ref_id),
                    start1,
                    mapq,
                    &a.cigar,
                    None,
                    0,
                    &a.seq,
                    &q1,
                    &tags(rng),
                );
                lines.push(Line {
                    ref_id: Some(ref_id),
                    pos: start1,
                    text,
                });
            },
            // Pair with the mate unmapped and placed at the read's position.
            6..=7 => {
                let seq2: Vec<u8> = (0..rng.range(30, 120)).map(|_| rng.base()).collect();
                let q2 = qual(rng, seq2.len());
                let text = sam_line(
                    &name,
                    0x1 | 0x8 | 0x40,
                    refs,
                    Some(ref_id),
                    start1,
                    mapq,
                    &a.cigar,
                    Some((ref_id, start1)),
                    0,
                    &a.seq,
                    &q1,
                    &tags(rng),
                );
                lines.push(Line {
                    ref_id: Some(ref_id),
                    pos: start1,
                    text,
                });
                let text = sam_line(
                    &name,
                    0x1 | 0x4 | 0x80,
                    refs,
                    Some(ref_id),
                    start1,
                    0,
                    "*",
                    Some((ref_id, start1)),
                    0,
                    &seq2,
                    &q2,
                    &tags(rng),
                );
                lines.push(Line {
                    ref_id: Some(ref_id),
                    pos: start1,
                    text,
                });
            },
            // Pair on different references.
            8 => {
                let ref2 = (ref_id + 1) % refs.len();
                let pos2 = rng.below(refs[ref2].seq.len() as u64 - 2_000) as usize;
                let b = make_alignment(rng, &refs[ref2].seq, pos2);
                let start2 = pos2 as u64 + 1;
                let q2 = qual(rng, b.seq.len());
                let text = sam_line(
                    &name,
                    0x1 | 0x40 | 0x20,
                    refs,
                    Some(ref_id),
                    start1,
                    mapq,
                    &a.cigar,
                    Some((ref2, start2)),
                    0,
                    &a.seq,
                    &q1,
                    &tags(rng),
                );
                lines.push(Line {
                    ref_id: Some(ref_id),
                    pos: start1,
                    text,
                });
                let text = sam_line(
                    &name,
                    0x1 | 0x80 | 0x10,
                    refs,
                    Some(ref2),
                    start2,
                    mapq,
                    &b.cigar,
                    Some((ref_id, start1)),
                    0,
                    &b.seq,
                    &q2,
                    &tags(rng),
                );
                lines.push(Line {
                    ref_id: Some(ref2),
                    pos: start2,
                    text,
                });
            },
            // Proper pair on the same reference.
            _ => {
                let pos2 = pos + rng.range(0, 600) as usize;
                let b = make_alignment(rng, reference, pos2);
                let start2 = pos2 as u64 + 1;
                let q2 = qual(rng, b.seq.len());
                let left = start1.min(start2);
                let right = a.end.max(b.end);
                let span = (right - left + 1) as i64;
                let (t1, t2) = if start1 <= start2 {
                    (span, -span)
                } else {
                    (-span, span)
                };
                // Occasionally store a template length that differs from the computed one, which
                // forces the writer to detach the mates.
                let t1 = if rng.chance(0.1) { t1 + 7 } else { t1 };
                let proper = if rng.chance(0.8) { 0x2 } else { 0 };
                let text = sam_line(
                    &name,
                    0x1 | proper | 0x40 | 0x20,
                    refs,
                    Some(ref_id),
                    start1,
                    mapq,
                    &a.cigar,
                    Some((ref_id, start2)),
                    t1,
                    &a.seq,
                    &q1,
                    &tags(rng),
                );
                lines.push(Line {
                    ref_id: Some(ref_id),
                    pos: start1,
                    text,
                });
                let text = sam_line(
                    &name,
                    0x1 | proper | 0x80 | 0x10,
                    refs,
                    Some(ref_id),
                    start2,
                    mapq,
                    &b.cigar,
                    Some((ref_id, start1)),
                    t2,
                    &b.seq,
                    &q2,
                    &tags(rng),
                );
                lines.push(Line {
                    ref_id: Some(ref_id),
                    pos: start2,
                    text,
                });
            },
        }
    }
    // Unplaced, unmapped pairs at the end.
    for t in 0..templates / 20 {
        let name = format!("UNMAPPED:{t}");
        for flag in [0x1 | 0x4 | 0x8 | 0x40, 0x1 | 0x4 | 0x8 | 0x80] {
            let seq: Vec<u8> = (0..rng.range(20, 150)).map(|_| rng.base()).collect();
            let q = qual(rng, seq.len());
            let text = sam_line(
                &name,
                flag,
                refs,
                None,
                0,
                0,
                "*",
                None,
                0,
                &seq,
                &q,
                &tags(rng),
            );
            lines.push(Line {
                ref_id: None,
                pos: 0,
                text,
            });
        }
    }
    lines.sort_by_key(|l| (l.ref_id.unwrap_or(usize::MAX), l.pos));

    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    for r in refs {
        sam += &format!("@SQ\tSN:{}\tLN:{}\n", r.name, r.seq.len());
    }
    sam += "@RG\tID:rg1\tSM:a\n@RG\tID:rg2\tSM:b\n@PG\tID:sim\tPN:sim\n";
    for l in lines {
        sam += &l.text;
        sam.push('\n');
    }
    sam
}

pub(crate) fn fasta_reader(refs: &[Reference]) -> IndexedReader<Cursor<Vec<u8>>> {
    let text = fasta_text(refs);
    // `fai::Index::build` rejects a FASTA with no sequences, as `samtools faidx` does.
    let index = if refs.is_empty() {
        fai::Index::default()
    } else {
        fai::Index::build(&text[..]).unwrap()
    };
    IndexedReader::new(Cursor::new(text), index)
}

/// Decodes the stored records, without computing MD and NM.
pub(crate) fn read_okazaki(cram: &[u8], refs: &[Reference]) -> (okazaki_sam::Header, Vec<Record>) {
    let mut reader = ReaderBuilder::new()
        .set_reference(fasta_reader(refs))
        .set_generate_md_nm(false)
        .build_from_reader(cram);
    let header = reader.read_header().unwrap();
    let records = reader.records().collect::<io::Result<Vec<_>>>().unwrap();
    (header, records)
}

/// Integer auxiliary values compared by value: SAM text does not keep the integer width.
pub(crate) fn normalized(
    aux: &[(okazaki_sam::Tag, AuxValueBuf)],
) -> Vec<(okazaki_sam::Tag, String)> {
    let mut v: Vec<_> = aux
        .iter()
        .map(|(t, v)| {
            let s = match v {
                AuxValueBuf::Int8(n) => i64::from(*n).to_string(),
                AuxValueBuf::UInt8(n) => i64::from(*n).to_string(),
                AuxValueBuf::Int16(n) => i64::from(*n).to_string(),
                AuxValueBuf::UInt16(n) => i64::from(*n).to_string(),
                AuxValueBuf::Int32(n) => i64::from(*n).to_string(),
                AuxValueBuf::UInt32(n) => i64::from(*n).to_string(),
                other => format!("{other:?}"),
            };
            (*t, s)
        })
        .collect();
    v.sort_by_key(|(t, _)| <[u8; 2]>::from(*t));
    v
}

pub(crate) fn truth(sam_text: &str) -> Vec<sam::Record> {
    let mut reader = sam::Reader::new(Cursor::new(sam_text.as_bytes()));
    reader.read_header().unwrap();
    let mut out = Vec::new();
    let mut r = sam::Record::new();
    while reader.read_record(&mut r).unwrap() {
        out.push(r.clone());
    }
    out
}

pub(crate) fn fixture(seed: u64, templates: usize) -> (Vec<Reference>, String) {
    let mut rng = Rng(seed);
    let refs = make_references(&mut rng);
    let sam = make_sam(&mut rng, &refs, templates);
    (refs, sam)
}

/// Indexes `cram` from its container and slice layout, with one line per reference of
/// multi-reference slices.
pub(crate) fn build_crai(cram: &[u8], refs: &[Reference]) -> crai::Index {
    crai::Index::build(cram, Some(Box::new(fasta_reader(refs)))).unwrap()
}
