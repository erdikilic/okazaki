//! Decodes CRAM files assembled byte by byte and checks the records against values written out
//! by hand. The files cover the core-block encodings (HUFFMAN, BETA, GAMMA, SUBEXP),
//! multi-reference slices, mapped records without a sequence, missing and partial quality
//! scores, every read feature, slices without a reference, embedded references, and reference
//! MD5 verification. Hostile counts in headers and codec streams must be rejected without
//! allocating memory for them: the test binary refuses allocations above
//! [`ALLOCATION_LIMIT`], which aborts the process.

use std::alloc::{GlobalAlloc, Layout, System};
use std::io::{self, Cursor};

use okazaki_cram::{Reader, ReaderBuilder, Record};
use okazaki_fasta::{IndexedReader, fai};
use okazaki_sam::{AuxValueBuf, CigarOp, Flags, FormatSam, Header, Tag};

/// Largest single allocation the tests allow; none of the inputs here needs more.
const ALLOCATION_LIMIT: usize = 256 << 20;

/// The system allocator, refusing requests above [`ALLOCATION_LIMIT`].
struct Limited;

// SAFETY: every call is forwarded to `System` unchanged, or refused with a null pointer, which
// `GlobalAlloc` permits.
unsafe impl GlobalAlloc for Limited {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        if layout.size() > ALLOCATION_LIMIT {
            return std::ptr::null_mut();
        }
        // SAFETY: the caller upholds the `GlobalAlloc::alloc` contract.
        unsafe { System.alloc(layout) }
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        // SAFETY: `ptr` was allocated by `System` with `layout`.
        unsafe { System.dealloc(ptr, layout) }
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        if layout.size() > ALLOCATION_LIMIT {
            return std::ptr::null_mut();
        }
        // SAFETY: as for `alloc`.
        unsafe { System.alloc_zeroed(layout) }
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        if new_size > ALLOCATION_LIMIT {
            return std::ptr::null_mut();
        }
        // SAFETY: as for `alloc` and `dealloc`.
        unsafe { System.realloc(ptr, layout, new_size) }
    }
}

#[global_allocator]
static ALLOCATOR: Limited = Limited;

fn itf8(v: i32) -> Vec<u8> {
    let u = v as u32;
    if u < 0x80 {
        vec![u as u8]
    } else if u < 0x4000 {
        vec![0x80 | (u >> 8) as u8, u as u8]
    } else if u < 0x20_0000 {
        vec![0xc0 | (u >> 16) as u8, (u >> 8) as u8, u as u8]
    } else if u < 0x1000_0000 {
        vec![
            0xe0 | (u >> 24) as u8,
            (u >> 16) as u8,
            (u >> 8) as u8,
            u as u8,
        ]
    } else {
        vec![
            0xf0 | (u >> 28) as u8,
            (u >> 20) as u8,
            (u >> 12) as u8,
            (u >> 4) as u8,
            (u & 0x0f) as u8,
        ]
    }
}

fn ltf8(v: i64) -> Vec<u8> {
    assert!((0..0x80).contains(&v));
    vec![v as u8]
}

fn crc32(data: &[u8]) -> [u8; 4] {
    let mut crc = flate2::Crc::new();
    crc.update(data);
    crc.sum().to_le_bytes()
}

fn block(content_type: u8, content_id: i32, data: &[u8]) -> Vec<u8> {
    let mut b = vec![0, content_type];
    b.extend(itf8(content_id));
    b.extend(itf8(data.len() as i32));
    b.extend(itf8(data.len() as i32));
    b.extend_from_slice(data);
    let crc = crc32(&b);
    b.extend(crc);
    b
}

fn container(
    ref_id: i32,
    start: i32,
    span: i32,
    records: i32,
    blocks: &[Vec<u8>],
    landmarks: &[i32],
) -> Vec<u8> {
    let payload: Vec<u8> = blocks.concat();
    let mut h = (payload.len() as i32).to_le_bytes().to_vec();
    h.extend(itf8(ref_id));
    h.extend(itf8(start));
    h.extend(itf8(span));
    h.extend(itf8(records));
    h.extend(ltf8(0));
    h.extend(ltf8(0));
    h.extend(itf8(blocks.len() as i32));
    h.extend(itf8(landmarks.len() as i32));
    for &l in landmarks {
        h.extend(itf8(l));
    }
    let crc = crc32(&h);
    h.extend(crc);
    h.extend(payload);
    h
}

const EOF_CONTAINER: [u8; 38] = [
    0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00,
    0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
];

/// Assembles a file: definition, header container, data containers and the EOF container.
fn file(header_text: &str, data: &[Vec<u8>]) -> Vec<u8> {
    let mut f = b"CRAM\x03\x01".to_vec();
    f.extend([0u8; 20]);
    let mut text = (header_text.len() as i32).to_le_bytes().to_vec();
    text.extend_from_slice(header_text.as_bytes());
    f.extend(container(0, 0, 0, 0, &[block(0, 0, &text)], &[]));
    for c in data {
        f.extend_from_slice(c);
    }
    f.extend(EOF_CONTAINER);
    f
}

/// Encoding of a data series, with an encoder for the values written by the tests.
#[derive(Clone)]
enum Enc {
    /// Integers as ITF8, bytes as raw bytes, in an external block.
    Ext(i32),
    /// Canonical Huffman code over the given symbols and code lengths.
    Huff(Vec<(i32, u32)>),
    Beta(i32, u32),
    Gamma(i32),
    Subexp(i32, u32),
    /// Length encoding and byte encoding.
    Len(Box<Enc>, Box<Enc>),
    /// Stop byte and external block.
    Stop(u8, i32),
}

impl Enc {
    fn descriptor(&self) -> Vec<u8> {
        let (id, params): (i32, Vec<u8>) = match self {
            Self::Ext(b) => (1, itf8(*b)),
            Self::Huff(codes) => {
                let mut p = itf8(codes.len() as i32);
                for &(s, _) in codes {
                    p.extend(itf8(s));
                }
                p.extend(itf8(codes.len() as i32));
                for &(_, l) in codes {
                    p.extend(itf8(l as i32));
                }
                (3, p)
            },
            Self::Len(len, value) => (4, [len.descriptor(), value.descriptor()].concat()),
            Self::Stop(stop, b) => (5, [vec![*stop], itf8(*b)].concat()),
            Self::Beta(o, bits) => (6, [itf8(*o), itf8(*bits as i32)].concat()),
            Self::Subexp(o, k) => (7, [itf8(*o), itf8(*k as i32)].concat()),
            Self::Gamma(o) => (9, itf8(*o)),
        };
        [itf8(id), itf8(params.len() as i32), params].concat()
    }
}

/// Collects the core bit stream and external blocks of a slice.
#[derive(Default)]
struct Out {
    bits: Vec<bool>,
    ext: std::collections::BTreeMap<i32, Vec<u8>>,
}

impl Out {
    fn put_bits(&mut self, v: u32, n: u32) {
        for i in (0..n).rev() {
            self.bits.push((v >> i) & 1 == 1);
        }
    }

    fn huffman_code(codes: &[(i32, u32)], value: i32) -> (u32, u32) {
        let mut sorted: Vec<(u32, i32)> = codes.iter().map(|&(s, l)| (l, s)).collect();
        sorted.sort_unstable();
        let mut code = 0u32;
        let mut prev = sorted[0].0;
        for (i, &(l, s)) in sorted.iter().enumerate() {
            if i > 0 {
                code += 1;
            }
            if l > prev {
                code <<= l - prev;
                prev = l;
            }
            if s == value {
                return (code, l);
            }
        }
        panic!("symbol {value} not in Huffman alphabet");
    }

    fn int(&mut self, enc: &Enc, v: i32) {
        match enc {
            Enc::Ext(b) => self.ext.entry(*b).or_default().extend(itf8(v)),
            Enc::Huff(codes) => {
                let (code, len) = Self::huffman_code(codes, v);
                self.put_bits(code, len);
            },
            Enc::Beta(o, bits) => self.put_bits((v + o) as u32, *bits),
            Enc::Gamma(o) => {
                let x = (v + o) as u32;
                assert!(x >= 1);
                let n = 31 - x.leading_zeros();
                self.put_bits(0, n);
                self.put_bits(x, n + 1);
            },
            Enc::Subexp(o, k) => {
                let x = (v + o) as u32;
                if x < (1 << k) {
                    self.put_bits(0, 1);
                    self.put_bits(x, *k);
                } else {
                    let b = 31 - x.leading_zeros();
                    let i = b - k + 1;
                    self.put_bits((1 << i) - 1, i);
                    self.put_bits(0, 1);
                    self.put_bits(x, b);
                }
            },
            _ => panic!("not an integer encoding"),
        }
    }

    fn byte(&mut self, enc: &Enc, v: u8) {
        match enc {
            Enc::Ext(b) => self.ext.entry(*b).or_default().push(v),
            _ => self.int(enc, i32::from(v)),
        }
    }

    fn bytes(&mut self, enc: &Enc, v: &[u8]) {
        match enc {
            Enc::Len(len, value) => {
                self.int(len, v.len() as i32);
                for &b in v {
                    self.byte(value, b);
                }
            },
            Enc::Stop(stop, b) => {
                let e = self.ext.entry(*b).or_default();
                e.extend_from_slice(v);
                e.push(*stop);
            },
            _ => panic!("not a byte array encoding"),
        }
    }

    fn core(&self) -> Vec<u8> {
        self.bits
            .chunks(8)
            .map(|c| {
                c.iter()
                    .enumerate()
                    .fold(0u8, |acc, (i, &b)| acc | (u8::from(b) << (7 - i)))
            })
            .collect()
    }
}

/// The data series encodings used by the slices below, by two-letter key.
fn series() -> Vec<(&'static str, Enc)> {
    use Enc::*;
    let codes = |c: &[u8]| {
        Huff(
            c.iter()
                .enumerate()
                .map(|(i, &b)| (i32::from(b), 2 + i as u32 / 2))
                .collect(),
        )
    };
    vec![
        (
            "BF",
            Huff(vec![
                (0, 2),
                (0x10, 2),
                (0x4, 2),
                (0x1 | 0x40 | 0x2, 3),
                (0x1 | 0x80 | 0x2 | 0x10, 3),
            ]),
        ),
        ("CF", Beta(0, 4)),
        ("RI", Huff(vec![(0, 1), (-1, 2), (1, 2)])),
        ("RL", Gamma(0)),
        ("AP", Subexp(0, 2)),
        ("RG", Huff(vec![(-1, 1), (0, 1)])),
        ("RN", Len(Box::new(Gamma(0)), Box::new(Ext(1)))),
        ("MF", Beta(0, 2)),
        ("NS", Ext(2)),
        ("NP", Ext(2)),
        ("TS", Ext(2)),
        ("NF", Gamma(1)),
        ("TL", Huff(vec![(0, 1), (1, 1)])),
        ("FN", Gamma(1)),
        ("FC", codes(b"bBqQSIiDNPHX")),
        ("FP", Subexp(0, 1)),
        ("DL", Beta(0, 3)),
        ("BB", Len(Box::new(Gamma(0)), Box::new(Ext(3)))),
        (
            "QQ",
            Len(Box::new(Huff(vec![(2, 1), (3, 1)])), Box::new(Ext(4))),
        ),
        ("BS", Beta(0, 2)),
        ("IN", Stop(0, 5)),
        ("RS", Ext(6)),
        ("PD", Beta(0, 2)),
        ("HC", Beta(0, 3)),
        ("SC", Stop(b'\t', 7)),
        ("MQ", Beta(0, 8)),
        ("BA", Ext(8)),
        ("QS", Ext(9)),
    ]
}

fn enc(key: &str) -> Enc {
    series().into_iter().find(|(k, _)| *k == key).unwrap().1
}

/// Compression header with the series above, two tag sets and the given preservation flags.
fn compression_header(reference_required: bool) -> Vec<u8> {
    let mut pm = Vec::new();
    let td = b"XIiXZZ\0\0";
    let mut entries = 0;
    for (key, value) in [
        (b"RN", 1u8),
        (b"AP", 0),
        (b"RR", u8::from(reference_required)),
    ] {
        pm.extend_from_slice(key);
        pm.push(value);
        entries += 1;
    }
    pm.extend_from_slice(b"SM");
    pm.extend([0x1b; 5]);
    pm.extend_from_slice(b"TD");
    pm.extend(itf8(td.len() as i32));
    pm.extend_from_slice(td);
    entries += 2;
    let pm = [itf8(entries), pm].concat();

    let mut ds = Vec::new();
    let all = series();
    for (k, e) in &all {
        ds.extend_from_slice(k.as_bytes());
        ds.extend(e.descriptor());
    }
    let ds = [itf8(all.len() as i32), ds].concat();

    let id = |t: &[u8; 2], ty: u8| (i32::from(t[0]) << 16) | (i32::from(t[1]) << 8) | i32::from(ty);
    let mut tags = Vec::new();
    tags.extend(itf8(id(b"XI", b'i')));
    tags.extend(Enc::Len(Box::new(Enc::Huff(vec![(4, 0)])), Box::new(Enc::Ext(10))).descriptor());
    tags.extend(itf8(id(b"XZ", b'Z')));
    tags.extend(Enc::Stop(0, 11).descriptor());
    let tags = [itf8(2), tags].concat();

    [
        itf8(pm.len() as i32),
        pm,
        itf8(ds.len() as i32),
        ds,
        itf8(tags.len() as i32),
        tags,
    ]
    .concat()
}

/// A slice: header block, core block and external blocks.
fn slice(
    ref_id: i32,
    start: i32,
    span: i32,
    records: i32,
    out: &Out,
    embedded: Option<(i32, &[u8])>,
    md5: [u8; 16],
) -> Vec<u8> {
    let mut externals: Vec<(i32, Vec<u8>)> = out.ext.iter().map(|(k, v)| (*k, v.clone())).collect();
    if let Some((id, bases)) = embedded {
        externals.push((id, bases.to_vec()));
    }
    let mut h = Vec::new();
    h.extend(itf8(ref_id));
    h.extend(itf8(start));
    h.extend(itf8(span));
    h.extend(itf8(records));
    h.extend(ltf8(0));
    h.extend(itf8(externals.len() as i32 + 1));
    h.extend(itf8(externals.len() as i32 + 1));
    h.extend(itf8(0));
    for (id, _) in &externals {
        h.extend(itf8(*id));
    }
    h.extend(itf8(embedded.map_or(-1, |(id, _)| id)));
    h.extend(md5);
    let mut s = block(2, 0, &h);
    s.extend(block(5, 0, &out.core()));
    for (id, data) in &externals {
        s.extend(block(4, *id, data));
    }
    s
}

fn data_container(
    ref_id: i32,
    start: i32,
    span: i32,
    records: i32,
    reference_required: bool,
    slice: Vec<u8>,
) -> Vec<u8> {
    let ch = block(1, 0, &compression_header(reference_required));
    let landmark = ch.len() as i32;
    container(ref_id, start, span, records, &[ch, slice], &[landmark])
}

const HEADER: &str = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:500\n@RG\tID:grp\n";

fn read_all(data: Vec<u8>) -> Vec<Record> {
    let mut reader = Reader::new(Cursor::new(data));
    reader.read_header().unwrap();
    reader.records().collect::<io::Result<Vec<_>>>().unwrap()
}

fn ops(s: &str) -> Vec<CigarOp> {
    let mut v = Vec::new();
    okazaki_sam::parse_cigar_into(s.as_bytes(), &mut v).unwrap();
    v
}

/// Common prefix of a record: flags to read group.
#[allow(clippy::too_many_arguments)]
fn prefix(o: &mut Out, bf: i32, cf: i32, ri: Option<i32>, rl: i32, ap: i32, rg: i32, name: &[u8]) {
    o.int(&enc("BF"), bf);
    o.int(&enc("CF"), cf);
    if let Some(ri) = ri {
        o.int(&enc("RI"), ri);
    }
    o.int(&enc("RL"), rl);
    o.int(&enc("AP"), ap);
    o.int(&enc("RG"), rg);
    o.bytes(&enc("RN"), name);
}

fn feature(o: &mut Out, code: u8, delta: i32) {
    o.byte(&enc("FC"), code);
    o.int(&enc("FP"), delta);
}

#[test]
fn core_encodings_features_and_mates_without_reference() {
    let mut o = Out::default();

    // 0: detached mate, tag set 1 (XI:i, XZ:Z), every base from features.
    prefix(&mut o, 0x1 | 0x40 | 0x2, 0x3, Some(0), 12, 10, 0, b"read0");
    o.int(&enc("MF"), 0x1);
    o.int(&enc("NS"), 1);
    o.int(&enc("NP"), 77);
    o.int(&enc("TS"), -250);
    o.int(&enc("TL"), 0);
    o.bytes(
        &Enc::Len(Box::new(Enc::Huff(vec![(4, 0)])), Box::new(Enc::Ext(10))),
        &(-5i32).to_le_bytes(),
    );
    o.bytes(&Enc::Stop(0, 11), b"hello");
    o.int(&enc("FN"), 6);
    feature(&mut o, b'H', 1);
    o.int(&enc("HC"), 3);
    feature(&mut o, b'S', 0);
    o.bytes(&enc("SC"), b"TT");
    feature(&mut o, b'b', 2);
    o.bytes(&enc("BB"), b"ACGTA");
    feature(&mut o, b'i', 5);
    o.byte(&enc("BA"), b'G');
    feature(&mut o, b'D', 1);
    o.int(&enc("DL"), 2);
    feature(&mut o, b'b', 0);
    o.bytes(&enc("BB"), b"CCAA");
    o.int(&enc("MQ"), 40);
    // Qualities as an array.
    let quals: Vec<u8> = (10..22).collect();
    for &q in &quals {
        o.byte(&enc("QS"), q);
    }

    // 1: mapped without a sequence or qualities.
    prefix(&mut o, 0x10, 0x8, Some(0), 20, 30, -1, b"read1");
    o.int(&enc("TL"), 1);
    o.int(&enc("FN"), 0);
    o.int(&enc("MQ"), 7);

    // 2: attached to record 5; qualities from B and q features.
    prefix(&mut o, 0x1 | 0x40 | 0x2, 0x4, Some(1), 3, 100, -1, b"pair");
    o.int(&enc("NF"), 2);
    o.int(&enc("TL"), 1);
    o.int(&enc("FN"), 3);
    feature(&mut o, b'B', 1);
    o.byte(&enc("BA"), b'A');
    o.byte(&enc("QS"), 30);
    feature(&mut o, b'b', 1);
    o.bytes(&enc("BB"), b"CG");
    feature(&mut o, b'q', 0);
    o.bytes(&enc("QQ"), &[25, 20]);
    o.int(&enc("MQ"), 60);

    // 3: unmapped, unplaced, no qualities.
    prefix(&mut o, 0x4, 0, Some(-1), 5, 0, -1, b"u1");
    o.int(&enc("TL"), 1);
    for &b in b"NNACG" {
        o.byte(&enc("BA"), b);
    }

    // 4: unmapped with qualities.
    prefix(&mut o, 0x4, 0x1, Some(-1), 5, 0, 0, b"u2");
    o.int(&enc("TL"), 1);
    for &b in b"ACGTT" {
        o.byte(&enc("BA"), b);
    }
    for q in 10..15 {
        o.byte(&enc("QS"), q);
    }

    // 5: mate of record 2, with padding, a skip and a partial quality.
    prefix(
        &mut o,
        0x1 | 0x80 | 0x2 | 0x10,
        0,
        Some(1),
        7,
        120,
        -1,
        b"*",
    );
    o.int(&enc("TL"), 1);
    o.int(&enc("FN"), 6);
    feature(&mut o, b'b', 1);
    o.bytes(&enc("BB"), b"AC");
    feature(&mut o, b'P', 2);
    o.int(&enc("PD"), 1);
    feature(&mut o, b'b', 0);
    o.bytes(&enc("BB"), b"GT");
    feature(&mut o, b'N', 2);
    o.int(&enc("RS"), 100);
    feature(&mut o, b'b', 0);
    o.bytes(&enc("BB"), b"TTT");
    feature(&mut o, b'Q', 2);
    o.byte(&enc("QS"), 33);
    o.int(&enc("MQ"), 255);

    let s = slice(-2, 0, 0, 6, &o, None, [0; 16]);
    let data = file(HEADER, &[data_container(-2, 0, 0, 6, false, s)]);
    let records = read_all(data);
    assert_eq!(records.len(), 6);

    let r = &records[0];
    assert_eq!(r.name, b"read0");
    assert_eq!(r.flags, Flags::from(0x1 | 0x40 | 0x2 | 0x20));
    assert_eq!((r.reference_id, r.alignment_start), (Some(0), Some(10)));
    assert_eq!(r.cigar, ops("3H2S5M1I2D4M"));
    assert_eq!(r.sequence, b"TTACGTAGCCAA");
    assert_eq!(r.quality_scores, quals);
    assert_eq!(
        (
            r.mate_reference_id,
            r.mate_alignment_start,
            r.template_length
        ),
        (Some(1), Some(77), -250)
    );
    assert_eq!(r.mapping_quality, Some(40));
    assert_eq!(
        r.aux,
        [
            (Tag::from(*b"XI"), AuxValueBuf::Int32(-5)),
            (Tag::from(*b"XZ"), AuxValueBuf::String(b"hello".to_vec())),
            (Tag::from(*b"RG"), AuxValueBuf::String(b"grp".to_vec())),
        ]
    );
    assert_eq!(r.alignment_end(), Some(10 + 5 + 2 + 4 - 1));

    let r = &records[1];
    assert_eq!(r.cigar, ops("20M"));
    assert!(r.sequence.is_empty() && r.quality_scores.is_empty());
    assert_eq!(r.mapping_quality, Some(7));
    assert!(r.aux.is_empty());

    let (a, b) = (&records[2], &records[5]);
    assert_eq!(a.sequence, b"ACG");
    assert_eq!(a.quality_scores, [30, 25, 20]);
    assert_eq!(b.name, b"pair");
    assert_eq!(b.cigar, ops("2M1P2M100N3M"));
    assert_eq!(b.sequence, b"ACGTTTT");
    // Bases without a stored score get 30 when other bases have one.
    assert_eq!(b.quality_scores, [30, 30, 30, 30, 30, 30, 33]);
    assert_eq!(b.mapping_quality, None);
    assert_eq!(
        (a.mate_reference_id, a.mate_alignment_start),
        (Some(1), Some(120))
    );
    assert_eq!(
        (b.mate_reference_id, b.mate_alignment_start),
        (Some(1), Some(100))
    );
    assert!(a.flags.is_mate_reverse_complemented() && !b.flags.is_mate_reverse_complemented());
    // Template from 100 to 120 + 2 + 2 + 100 + 3 - 1 = 226.
    assert_eq!((a.template_length, b.template_length), (127, -127));

    let r = &records[3];
    assert_eq!((r.reference_id, r.alignment_start), (None, None));
    assert_eq!(r.sequence, b"NNACG");
    assert!(r.quality_scores.is_empty() && r.cigar.is_empty());
    assert_eq!(r.mapping_quality, Some(0));
    assert_eq!(records[4].quality_scores, [10, 11, 12, 13, 14]);
    assert_eq!(
        records[4].aux,
        [(Tag::from(*b"RG"), AuxValueBuf::String(b"grp".to_vec()))]
    );

    // Conversions keep every field.
    let header = Reader::new(Cursor::new(file(HEADER, &[])))
        .read_header()
        .unwrap();
    let sam = records[0].to_sam_record(&header).unwrap();
    assert_eq!(sam.reference_name.as_deref(), Some(&b"chr1"[..]));
    assert_eq!(sam.mate_reference_name.as_deref(), Some(&b"chr2"[..]));
    let (mut line, mut expected) = (Vec::new(), Vec::new());
    records[0].format_sam_into(&header, &mut line).unwrap();
    sam.format_into(&mut expected);
    assert_eq!(line, expected);
    // Reference ids outside the header are errors, not missing names.
    let err = records[0].to_sam_record(&Header::new()).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    let bam = records[0].to_bam_record().unwrap();
    let bam = bam.as_ref();
    assert_eq!(bam.alignment_start(), Some(10));
    assert_eq!(bam.mate_alignment_start(), Some(77));
    assert_eq!(bam.sequence_to_vec(), records[0].sequence);
    assert_eq!(bam.quality_scores(), &quals[..]);
}

/// A slice with one record matching the reference at 101..=108 and one substitution.
fn reference_slice(md5: [u8; 16], embedded: Option<(i32, &[u8])>) -> Vec<u8> {
    let mut o = Out::default();
    prefix(&mut o, 0, 0x1, None, 8, 101, -1, b"r");
    o.int(&enc("TL"), 1);
    o.int(&enc("FN"), 1);
    feature(&mut o, b'X', 3);
    o.byte(&enc("BS"), 2);
    o.int(&enc("MQ"), 30);
    for q in 0..8 {
        o.byte(&enc("QS"), 20 + q);
    }
    slice(0, 101, 8, 1, &o, embedded, md5)
}

fn reference() -> Vec<u8> {
    // Lower case in part, as in soft-masked assemblies; decoded bases are upper case.
    let mut seq = vec![b'A'; 1000];
    seq[100..108].copy_from_slice(b"acgtACGT");
    seq
}

fn fasta(seq: &[u8]) -> IndexedReader<Cursor<Vec<u8>>> {
    let mut text = b">chr1\n".to_vec();
    for line in seq.chunks(70) {
        text.extend_from_slice(line);
        text.push(b'\n');
    }
    text.extend_from_slice(b">chr2\n");
    text.extend(std::iter::repeat_n(b'C', 500));
    text.push(b'\n');
    let index = fai::Index::build(&text[..]).unwrap();
    IndexedReader::new(Cursor::new(text), index)
}

fn md5(bases: &[u8]) -> [u8; 16] {
    use md5::{Digest, Md5};
    Md5::digest(bases.to_ascii_uppercase()).into()
}

#[test]
fn external_reference_with_md5() {
    let seq = reference();
    let digest = md5(&seq[100..108]);
    let s = reference_slice(digest, None);
    let data = file(HEADER, &[data_container(0, 101, 8, 1, true, s)]);

    let mut reader = ReaderBuilder::new()
        .set_reference(fasta(&seq))
        .build_from_reader(Cursor::new(data.clone()));
    reader.read_header().unwrap();
    let records = reader.records().collect::<io::Result<Vec<_>>>().unwrap();
    // Code 2 for reference base G is T with the default substitution matrix.
    assert_eq!(records[0].sequence, b"ACTTACGT");
    assert_eq!(records[0].cigar, ops("8M"));
    assert_eq!(records[0].aux, md_nm("2G5", 1));

    // A reference that differs from the one recorded in the slice is rejected.
    let mut other = seq;
    other[104] = b'T';
    let mut reader = ReaderBuilder::new()
        .set_reference(fasta(&other))
        .build_from_reader(Cursor::new(data.clone()));
    reader.read_header().unwrap();
    let err = reader.records().next().unwrap().unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    assert!(err.to_string().contains("MD5"), "{err}");

    // Without a reference the slice cannot be decoded.
    let mut reader = Reader::new(Cursor::new(data));
    reader.read_header().unwrap();
    let err = reader.records().next().unwrap().unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::NotFound);
}

#[test]
fn embedded_reference() {
    let s = reference_slice([0; 16], Some((40, b"ACGTACGT")));
    let data = file(HEADER, &[data_container(0, 101, 8, 1, false, s)]);
    let records = read_all(data);
    assert_eq!(records[0].sequence, b"ACTTACGT");
    assert_eq!(records[0].aux, md_nm("2G5", 1));

    // A matching non-zero MD5 passes verification.
    let s = reference_slice(md5(b"ACGTACGT"), Some((40, b"ACGTACGT")));
    let data = file(HEADER, &[data_container(0, 101, 8, 1, false, s)]);
    assert_eq!(read_all(data)[0].sequence, b"ACTTACGT");

    // A mismatched non-zero MD5 on an embedded reference is rejected.
    let s = reference_slice(md5(b"TTTTTTTT"), Some((40, b"ACGTACGT")));
    let data = file(HEADER, &[data_container(0, 101, 8, 1, false, s)]);
    let mut reader = Reader::new(Cursor::new(data));
    reader.read_header().unwrap();
    let err = reader.records().next().unwrap().unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    assert!(err.to_string().contains("MD5"), "{err}");
}

fn md_nm(md: &str, nm: u8) -> Vec<(Tag, AuxValueBuf)> {
    vec![
        (
            Tag::from(*b"MD"),
            AuxValueBuf::String(md.as_bytes().to_vec()),
        ),
        (Tag::from(*b"NM"), AuxValueBuf::UInt8(nm)),
    ]
}

/// MD and NM of a read with bases stored verbatim (`B`, `b`) and a deletion: each verbatim base
/// is compared in upper case against the reference base it covers.
#[test]
fn md_and_nm_of_verbatim_bases() {
    let mut o = Out::default();
    prefix(&mut o, 0, 0x1, None, 8, 101, -1, b"r");
    o.int(&enc("TL"), 1);
    o.int(&enc("FN"), 3);
    feature(&mut o, b'B', 1);
    o.byte(&enc("BA"), b'T');
    o.byte(&enc("QS"), 30);
    feature(&mut o, b'b', 2);
    o.bytes(&enc("BB"), b"GG");
    feature(&mut o, b'D', 2);
    o.int(&enc("DL"), 1);
    o.int(&enc("MQ"), 30);
    for q in 0..8 {
        o.byte(&enc("QS"), 20 + q);
    }
    let s = slice(0, 101, 9, 1, &o, None, [0; 16]);
    let data = file(HEADER, &[data_container(0, 101, 9, 1, true, s)]);
    let mut reader = ReaderBuilder::new()
        .set_reference(fasta(&reference()))
        .build_from_reader(Cursor::new(data.clone()));
    reader.read_header().unwrap();
    let records = reader.records().collect::<io::Result<Vec<_>>>().unwrap();
    // Reference 101..=109 is ACGTACGTA; the read is T C GG ^A CGTA. As in htslib, verbatim
    // bases count as mismatches even where they equal the reference (pos 103 G).
    assert_eq!(records[0].sequence, b"TCGGCGTA");
    assert_eq!(records[0].cigar, ops("4M1D4M"));
    assert_eq!(records[0].aux, md_nm("0A1G0T0^A4", 4));

    let mut reader = ReaderBuilder::new()
        .set_reference(fasta(&reference()))
        .build_from_reader(Cursor::new(data));
    reader.read_header().unwrap();
    reader.set_generate_md_nm(false);
    let records = reader.records().collect::<io::Result<Vec<_>>>().unwrap();
    assert!(records[0].aux.is_empty());
}

#[test]
fn corrupt_input_is_an_error() {
    let s = reference_slice([0; 16], Some((40, b"ACGTACGT")));
    let data = file(HEADER, &[data_container(0, 101, 8, 1, false, s)]);
    // Flipping any byte after the file definition breaks a CRC32 or a structure; it must never
    // panic.
    for i in 26..data.len() {
        let mut bad = data.clone();
        bad[i] ^= 0x5a;
        let mut reader = Reader::new(Cursor::new(bad));
        if reader.read_header().is_ok() {
            for r in reader.records() {
                if r.is_err() {
                    break;
                }
            }
        }
    }
    // Truncation is reported.
    for len in [10, 30, data.len() / 2, data.len() - 39] {
        let mut reader = Reader::new(Cursor::new(data[..len].to_vec()));
        let result = reader
            .read_header()
            .and_then(|_| reader.records().collect::<io::Result<Vec<_>>>());
        assert!(result.is_err(), "truncated to {len} bytes");
    }
}

/// Counts read from the input bound the memory reserved up front, so a few bytes cannot demand
/// gigabytes. The codec and compression header cases are unit tests of their modules.
#[test]
fn hostile_counts_do_not_allocate() {
    // A mapped record that declares 2^31 - 16 read features.
    let mut o = Out::default();
    prefix(&mut o, 0, 0x1, None, 8, 101, -1, b"r");
    o.int(&enc("TL"), 1);
    o.int(&enc("FN"), 0x7fff_fff0);
    let s = slice(0, 101, 8, 1, &o, Some((40, b"ACGTACGT")), [0; 16]);
    let data = file(HEADER, &[data_container(0, 101, 8, 1, false, s)]);
    let mut reader = Reader::new(Cursor::new(data));
    reader.read_header().unwrap();
    assert!(reader.records().next().unwrap().is_err());

    // A gzip block declaring 512 MiB raw_size with a tiny corrupt payload does not preallocate
    // past ALLOCATION_LIMIT (256 MiB).
    let mut gz_block = vec![1, 4]; // method = Gzip, content_type = ExternalData
    gz_block.extend(itf8(1));
    gz_block.extend(itf8(4)); // compressed size
    gz_block.extend(itf8(512 << 20)); // raw_size = 512 MiB
    gz_block.extend_from_slice(&[0x1f, 0x8b, 0x00, 0x00]);
    let crc = crc32(&gz_block);
    gz_block.extend(crc);

    let mut sh = Vec::new();
    sh.extend(itf8(0));
    sh.extend(itf8(1));
    sh.extend(itf8(1));
    sh.extend(itf8(1));
    sh.extend(ltf8(0));
    sh.extend(itf8(1));
    sh.extend(itf8(1));
    sh.extend(itf8(1));
    sh.extend(itf8(-1));
    sh.extend([0u8; 16]);
    let mut bad_slice = block(2, 0, &sh);
    bad_slice.extend(gz_block);
    let data = file(HEADER, &[data_container(0, 1, 1, 1, false, bad_slice)]);
    let mut reader = Reader::new(Cursor::new(data));
    reader.read_header().unwrap();
    assert_eq!(
        reader.records().next().unwrap().unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );
}

#[test]
fn overlapping_and_out_of_range_features_are_rejected() {
    // Overlapping feature: `b` of length 3 at pos 1 advances read_pos to 4, then `B` at pos 2
    // has fpos < read_pos.
    let mut o = Out::default();
    prefix(&mut o, 0, 0, None, 4, 101, -1, b"r");
    o.int(&enc("TL"), 1);
    o.int(&enc("FN"), 2);
    feature(&mut o, b'b', 1);
    o.bytes(&enc("BB"), b"ACG");
    feature(&mut o, b'B', 1); // fpos = 2 < read_pos = 4
    o.byte(&enc("BA"), b'T');
    o.byte(&enc("QS"), 30);
    o.int(&enc("MQ"), 30);
    let s = slice(0, 101, 4, 1, &o, Some((40, b"ACGT")), [0; 16]);
    let data = file(HEADER, &[data_container(0, 101, 4, 1, false, s)]);
    let mut reader = Reader::new(Cursor::new(data));
    reader.read_header().unwrap();
    assert_eq!(
        reader.records().next().unwrap().unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );

    // CF_NO_SEQUENCE with feature position beyond read_length + 1 is rejected.
    let mut o = Out::default();
    prefix(&mut o, 0, 0x8, None, 4, 101, -1, b"r");
    o.int(&enc("TL"), 1);
    o.int(&enc("FN"), 1);
    feature(&mut o, b'D', 6); // fpos = 6 > rl + 1 = 5
    o.int(&enc("DL"), 1);
    o.int(&enc("MQ"), 30);
    let s = slice(0, 101, 4, 1, &o, Some((40, b"ACGT")), [0; 16]);
    let data = file(HEADER, &[data_container(0, 101, 4, 1, false, s)]);
    let mut reader = Reader::new(Cursor::new(data));
    reader.read_header().unwrap();
    assert_eq!(
        reader.records().next().unwrap().unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );
}

#[test]
fn duplicate_external_block_id_is_rejected() {
    let mut o = Out::default();
    prefix(&mut o, 0, 0x8, None, 4, 101, -1, b"r");
    o.int(&enc("TL"), 1);
    o.int(&enc("FN"), 0);
    o.int(&enc("MQ"), 30);

    let mut externals: Vec<(i32, Vec<u8>)> = o.ext.iter().map(|(k, v)| (*k, v.clone())).collect();
    externals.push((1, b"dup".to_vec())); // duplicate content_id 1
    let mut h = Vec::new();
    h.extend(itf8(0));
    h.extend(itf8(101));
    h.extend(itf8(4));
    h.extend(itf8(1));
    h.extend(ltf8(0));
    h.extend(itf8(externals.len() as i32 + 1));
    h.extend(itf8(externals.len() as i32 + 1));
    h.extend(itf8(0));
    for (id, _) in &externals {
        h.extend(itf8(*id));
    }
    h.extend(itf8(-1));
    h.extend([0u8; 16]);
    let mut s = block(2, 0, &h);
    s.extend(block(5, 0, &o.core()));
    for (id, data) in &externals {
        s.extend(block(4, *id, data));
    }
    let data = file(HEADER, &[data_container(0, 101, 4, 1, false, s)]);
    let mut reader = Reader::new(Cursor::new(data));
    reader.read_header().unwrap();
    assert_eq!(
        reader.records().next().unwrap().unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );
}

#[test]
fn alignment_start_overflow_past_u32_max_is_rejected() {
    // Compression header with AP deltas enabled and external AP block so we can add two
    // i32::MAX deltas starting from slice alignment_start = 10 -> > u32::MAX.
    let mut pm = Vec::new();
    let td = b"\0";
    for (key, value) in [(b"RN", 0u8), (b"AP", 1), (b"RR", 0)] {
        pm.extend_from_slice(key);
        pm.push(value);
    }
    pm.extend_from_slice(b"SM");
    pm.extend([0x1b; 5]);
    pm.extend_from_slice(b"TD");
    pm.extend(itf8(td.len() as i32));
    pm.extend_from_slice(td);
    let pm = [itf8(5), pm].concat();

    let series_list = [
        ("BF", Enc::Huff(vec![(0, 0)])),
        ("CF", Enc::Huff(vec![(0x8, 0)])),
        ("RL", Enc::Huff(vec![(4, 0)])),
        ("AP", Enc::Ext(1)),
        ("RG", Enc::Huff(vec![(-1, 0)])),
        ("TL", Enc::Huff(vec![(0, 0)])),
        ("FN", Enc::Huff(vec![(0, 0)])),
        ("MQ", Enc::Huff(vec![(30, 0)])),
    ];
    let mut ds = Vec::new();
    for (k, e) in &series_list {
        ds.extend_from_slice(k.as_bytes());
        ds.extend(e.descriptor());
    }
    let ds = [itf8(series_list.len() as i32), ds].concat();
    let tags = itf8(0);
    let ch_raw = [
        itf8(pm.len() as i32),
        pm,
        itf8(ds.len() as i32),
        ds,
        itf8(tags.len() as i32),
        tags,
    ]
    .concat();
    let ch = block(1, 0, &ch_raw);

    let mut o = Out::default();
    o.int(&Enc::Ext(1), i32::MAX);
    o.int(&Enc::Ext(1), i32::MAX);
    o.int(&Enc::Ext(1), 10);
    let s = slice(0, 10, 4, 3, &o, None, [0; 16]);
    let landmark = ch.len() as i32;
    let c = container(0, 10, 4, 3, &[ch, s], &[landmark]);
    let data = file(HEADER, &[c]);
    let mut reader = Reader::new(Cursor::new(data));
    reader.read_header().unwrap();
    assert_eq!(
        reader.records().next().unwrap().unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );
}

#[test]
fn zero_length_mapped_read_with_quality_flag_skips_missing_qs() {
    let mut pm = Vec::new();
    let td = b"\0";
    for (key, value) in [(b"RN", 0u8), (b"AP", 0), (b"RR", 0)] {
        pm.extend_from_slice(key);
        pm.push(value);
    }
    pm.extend_from_slice(b"SM");
    pm.extend([0x1b; 5]);
    pm.extend_from_slice(b"TD");
    pm.extend(itf8(td.len() as i32));
    pm.extend_from_slice(td);
    let pm = [itf8(5), pm].concat();

    // CF = 0x1 (CF_QUALITY_AS_ARRAY), RL = 0, and QS encoding intentionally omitted.
    let series_list = [
        ("BF", Enc::Huff(vec![(0, 0)])),
        ("CF", Enc::Huff(vec![(0x1, 0)])),
        ("RL", Enc::Huff(vec![(0, 0)])),
        ("AP", Enc::Huff(vec![(10, 0)])),
        ("RG", Enc::Huff(vec![(-1, 0)])),
        ("TL", Enc::Huff(vec![(0, 0)])),
        ("FN", Enc::Huff(vec![(0, 0)])),
        ("MQ", Enc::Huff(vec![(30, 0)])),
    ];
    let mut ds = Vec::new();
    for (k, e) in &series_list {
        ds.extend_from_slice(k.as_bytes());
        ds.extend(e.descriptor());
    }
    let ds = [itf8(series_list.len() as i32), ds].concat();
    let tags = itf8(0);
    let ch_raw = [
        itf8(pm.len() as i32),
        pm,
        itf8(ds.len() as i32),
        ds,
        itf8(tags.len() as i32),
        tags,
    ]
    .concat();
    let ch = block(1, 0, &ch_raw);

    let o = Out::default();
    let s = slice(0, 10, 1, 1, &o, None, [0; 16]);
    let landmark = ch.len() as i32;
    let c = container(0, 10, 1, 1, &[ch, s], &[landmark]);
    let records = read_all(file(HEADER, &[c]));
    assert_eq!(records.len(), 1);
    assert!(records[0].sequence.is_empty());
    assert!(records[0].quality_scores.is_empty());
}

#[test]
fn zero_bit_constant_huffman_bombs_do_not_allocate() {
    let build = |record_count: i32, series_list: &[(&str, Enc)]| -> Vec<u8> {
        let mut pm = Vec::new();
        let td = b"\0";
        for (key, value) in [(b"RN", 1u8), (b"AP", 0), (b"RR", 0)] {
            pm.extend_from_slice(key);
            pm.push(value);
        }
        pm.extend_from_slice(b"SM");
        pm.extend([0x1b; 5]);
        pm.extend_from_slice(b"TD");
        pm.extend(itf8(td.len() as i32));
        pm.extend_from_slice(td);
        let pm = [itf8(5), pm].concat();

        let mut ds = Vec::new();
        for (k, e) in series_list {
            ds.extend_from_slice(k.as_bytes());
            ds.extend(e.descriptor());
        }
        let ds = [itf8(series_list.len() as i32), ds].concat();
        let tags = itf8(0);
        let ch_raw = [
            itf8(pm.len() as i32),
            pm,
            itf8(ds.len() as i32),
            ds,
            itf8(tags.len() as i32),
            tags,
        ]
        .concat();
        let ch = block(1, 0, &ch_raw);
        let s = slice(0, 10, 1, record_count, &Out::default(), None, [0; 16]);
        let landmark = ch.len() as i32;
        let c = container(0, 10, 1, record_count, &[ch, s], &[landmark]);
        file(HEADER, &[c])
    };

    // Case 1: 0-bit constant ByteArrayLen on RN declaring 1 GiB of constant 'A'.
    let data = build(
        1,
        &[
            ("BF", Enc::Huff(vec![(0, 0)])),
            ("CF", Enc::Huff(vec![(0x8, 0)])),
            ("RL", Enc::Huff(vec![(4, 0)])),
            ("AP", Enc::Huff(vec![(10, 0)])),
            ("RG", Enc::Huff(vec![(-1, 0)])),
            (
                "RN",
                Enc::Len(
                    Box::new(Enc::Huff(vec![(1 << 30, 0)])),
                    Box::new(Enc::Huff(vec![(i32::from(b'A'), 0)])),
                ),
            ),
            ("TL", Enc::Huff(vec![(0, 0)])),
            ("FN", Enc::Huff(vec![(0, 0)])),
            ("MQ", Enc::Huff(vec![(30, 0)])),
        ],
    );
    let mut reader = Reader::new(Cursor::new(data));
    reader.read_header().unwrap();
    assert_eq!(
        reader.records().next().unwrap().unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );

    // Case 2: 0-bit constant FN = 100_000_000 with 0-bit constant HC features.
    let data = build(
        1,
        &[
            ("BF", Enc::Huff(vec![(0, 0)])),
            ("CF", Enc::Huff(vec![(0x8, 0)])),
            ("RL", Enc::Huff(vec![(4, 0)])),
            ("AP", Enc::Huff(vec![(10, 0)])),
            ("RG", Enc::Huff(vec![(-1, 0)])),
            (
                "RN",
                Enc::Len(
                    Box::new(Enc::Huff(vec![(1, 0)])),
                    Box::new(Enc::Huff(vec![(i32::from(b'r'), 0)])),
                ),
            ),
            ("TL", Enc::Huff(vec![(0, 0)])),
            ("FN", Enc::Huff(vec![(100_000_000, 0)])),
            ("FC", Enc::Huff(vec![(i32::from(b'H'), 0)])),
            ("FP", Enc::Huff(vec![(0, 0)])),
            ("HC", Enc::Huff(vec![(1, 0)])),
            ("MQ", Enc::Huff(vec![(30, 0)])),
        ],
    );
    let mut reader = Reader::new(Cursor::new(data));
    reader.read_header().unwrap();
    assert_eq!(
        reader.records().next().unwrap().unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );

    // Case 3: huge record_count with all 0-bit constant series.
    let data = build(
        10_000_000,
        &[
            ("BF", Enc::Huff(vec![(0, 0)])),
            ("CF", Enc::Huff(vec![(0x8, 0)])),
            ("RL", Enc::Huff(vec![(4, 0)])),
            ("AP", Enc::Huff(vec![(10, 0)])),
            ("RG", Enc::Huff(vec![(-1, 0)])),
            (
                "RN",
                Enc::Len(
                    Box::new(Enc::Huff(vec![(1, 0)])),
                    Box::new(Enc::Huff(vec![(i32::from(b'r'), 0)])),
                ),
            ),
            ("TL", Enc::Huff(vec![(0, 0)])),
            ("FN", Enc::Huff(vec![(0, 0)])),
            ("MQ", Enc::Huff(vec![(30, 0)])),
        ],
    );
    let mut reader = Reader::new(Cursor::new(data));
    reader.read_header().unwrap();
    assert_eq!(
        reader.records().next().unwrap().unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );
}
