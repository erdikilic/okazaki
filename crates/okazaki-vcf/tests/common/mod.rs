//! Helpers shared by the integration tests: record readers, a seeded generator of VCF records,
//! and temporary directories.
#![allow(dead_code, unreachable_pub)]

use std::path::PathBuf;

use okazaki_vcf::{Array, Header, Reader, Record, RecordBuilder, Value, bcf};

pub const FIXTURE: &[u8] = include_bytes!("../data/sample.vcf");

pub struct TempDir(pub PathBuf);

impl TempDir {
    pub fn new(tag: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("okazaki-vcf-{tag}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }

    pub fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

pub fn okazaki_records(vcf: &[u8]) -> (Header, Vec<Record>) {
    let mut reader = Reader::new(vcf);
    let header = reader.read_header().unwrap();
    let mut records = Vec::new();
    let mut record = Record::default();
    while reader.read_record(&mut record).unwrap() {
        records.push(record.clone());
    }
    (header, records)
}

pub fn bcf_records(data: &[u8]) -> (Header, Vec<Record>) {
    let mut reader = bcf::Reader::new(data);
    let header = reader.read_header().unwrap();
    let mut records = Vec::new();
    let mut record = Record::default();
    while reader.read_record(&mut record).unwrap() {
        records.push(record.clone());
    }
    (header, records)
}

/// SplitMix64.
pub struct Rng(pub u64);

impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }

    pub fn chance(&mut self, percent: u64) -> bool {
        self.below(100) < percent
    }

    pub fn int(&mut self) -> i32 {
        match self.below(4) {
            0 => self.below(100) as i32 - 50,
            1 => self.below(60_000) as i32 - 30_000,
            2 => (self.next() as i32).clamp(-2_000_000_000, 2_000_000_000),
            _ => self.below(127) as i32,
        }
    }

    pub fn float(&mut self) -> f32 {
        f32::from_bits(self.next() as u32 & 0x3fff_ffff) * if self.chance(50) { -1.0 } else { 1.0 }
    }

    pub fn word(&mut self) -> String {
        let len = 1 + self.below(6) as usize;
        (0..len)
            .map(|_| char::from(b'a' + self.below(26) as u8))
            .collect()
    }

    pub fn bases(&mut self) -> String {
        let len = 1 + self.below(4) as usize;
        (0..len)
            .map(|_| char::from(b"ACGT"[self.below(4) as usize]))
            .collect()
    }
}

pub const GENERATED_HEADER: &str = "##fileformat=VCFv4.3
##contig=<ID=chr1,length=300000000>
##contig=<ID=chr2,length=300000000>
##INFO=<ID=I1,Number=1,Type=Integer,Description=\"int\">
##INFO=<ID=IA,Number=.,Type=Integer,Description=\"ints\">
##INFO=<ID=F1,Number=1,Type=Float,Description=\"float\">
##INFO=<ID=FA,Number=A,Type=Float,Description=\"floats\">
##INFO=<ID=FL,Number=0,Type=Flag,Description=\"flag\">
##INFO=<ID=S1,Number=1,Type=String,Description=\"string\">
##INFO=<ID=SA,Number=.,Type=String,Description=\"strings\">
##INFO=<ID=C1,Number=1,Type=Character,Description=\"char\">
##FILTER=<ID=f1,Description=\"filter 1\">
##FILTER=<ID=f2,Description=\"filter 2\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"depth\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"allele depths\">
##FORMAT=<ID=GL,Number=G,Type=Float,Description=\"likelihoods\">
##FORMAT=<ID=NM,Number=1,Type=String,Description=\"name\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3
";

/// Generates sorted VCF text with `n` random records using [`RecordBuilder`].
pub fn generated_vcf(seed: u64, n: usize) -> Vec<u8> {
    let mut rng = Rng(seed);
    let mut out = GENERATED_HEADER.as_bytes().to_vec();
    let mut pos = 1;
    for i in 0..n {
        let chrom = if i < n / 2 { "chr1" } else { "chr2" };
        if i == n / 2 {
            pos = 1;
        }
        pos += 1 + rng.below(3_000);
        let n_alt = rng.below(3) as usize;
        let mut b = RecordBuilder::new()
            .set_chromosome(chrom)
            .set_position(pos)
            .set_reference_bases(rng.bases())
            .set_alternate_bases((0..n_alt).map(|_| rng.bases()).collect::<Vec<_>>());
        if rng.chance(30) {
            b = b.set_ids([format!("rs{i}")]);
        }
        if rng.chance(70) {
            b = b.set_quality_score(Some((rng.below(100_000) as f32) / 8.0));
        }
        match rng.below(3) {
            0 => b = b.set_filters(["PASS"]),
            1 => b = b.set_filters(["f1", "f2"][..1 + rng.below(2) as usize].to_vec()),
            _ => {},
        }
        if rng.chance(60) {
            b = b.push_info("I1", Some(Value::Integer(rng.int())));
        }
        if rng.chance(40) {
            let len = 1 + rng.below(20) as usize;
            let v = (0..len)
                .map(|_| (!rng.chance(10)).then(|| rng.int()))
                .collect();
            b = b.push_info("IA", Some(Value::Array(Array::Integer(v))));
        }
        if rng.chance(50) {
            b = b.push_info("F1", Some(Value::Float(rng.float())));
        }
        if n_alt > 0 && rng.chance(50) {
            let v = (0..n_alt).map(|_| Some(rng.float())).collect();
            b = b.push_info("FA", Some(Value::Array(Array::Float(v))));
        }
        if rng.chance(30) {
            b = b.push_info("FL", Some(Value::Flag));
        }
        if rng.chance(40) {
            b = b.push_info("S1", Some(Value::String(rng.word())));
        }
        if rng.chance(30) {
            let v = (0..1 + rng.below(4)).map(|_| Some(rng.word())).collect();
            b = b.push_info("SA", Some(Value::Array(Array::String(v))));
        }
        if rng.chance(20) {
            b = b.push_info("C1", Some(Value::Character('x')));
        }
        let n_allele = n_alt as u64 + 1;
        b = b.set_format(["GT", "DP", "AD", "GL", "NM"]);
        for _ in 0..3 {
            let a = rng.below(n_allele);
            let c = rng.below(n_allele);
            let gt = match rng.below(4) {
                0 => format!("{a}|{c}"),
                1 => format!("{a}/{c}"),
                2 => "./.".to_owned(),
                _ => format!("{a}"),
            };
            let n_gl = (n_allele * (n_allele + 1) / 2) as usize;
            b = b.push_sample([
                Some(Value::String(gt)),
                (!rng.chance(20)).then(|| Value::Integer(rng.int())),
                Some(Value::Array(Array::Integer(
                    (0..n_allele).map(|_| Some(rng.below(500) as i32)).collect(),
                ))),
                Some(Value::Array(Array::Float(
                    (0..n_gl).map(|_| Some(rng.float())).collect(),
                ))),
                Some(Value::String(rng.word())),
            ]);
        }
        let record = b.build().unwrap();
        out.extend_from_slice(record.as_str().as_bytes());
        out.push(b'\n');
    }
    out
}

/// Overlap test used by htslib when it indexes VCF records without `SVLEN` or `LEN`: the record
/// ends at the larger of `POS + len(REF) - 1` and INFO `END`.
pub fn overlaps(record: &Record, start: u64, end: u64) -> bool {
    let pos = record.position().unwrap();
    let ref_end = pos + record.reference_bases().len() as u64 - 1;
    let rec_end = match record.info().get("END") {
        Some(Some(e)) => ref_end.max(e.parse().unwrap()),
        _ => ref_end,
    };
    pos <= end && rec_end >= start
}
