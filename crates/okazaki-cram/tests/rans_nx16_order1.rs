//! rANS Nx16 order-1 encoding of skewed quality distributions: okazaki and samtools decode the
//! scores okazaki writes back unchanged.

use std::io::Cursor;

use okazaki_cram::codecs::{Encoder, rans_nx16};
use okazaki_cram::{ReaderBuilder, Record, Version, WriterBuilder};
use okazaki_sam::{Flags, Header};

/// Oxford Nanopore quality scores; a 253-value read whose order-1 encoding broke another
/// CRAM writer (noodles issue 452).
const ONT_SCORES: &[u8] = &[
    43, 50, 50, 50, 50, 43, 40, 50, 50, 50, 50, 46, 42, 39, 39, 50, 50, 43, 50, 48, 47, 47, 42, 42,
    50, 47, 50, 50, 50, 42, 50, 47, 50, 44, 50, 50, 50, 50, 43, 40, 40, 41, 46, 41, 44, 45, 50, 50,
    50, 50, 50, 50, 50, 49, 50, 50, 44, 44, 50, 50, 44, 50, 50, 50, 50, 50, 50, 50, 43, 50, 50, 38,
    50, 40, 40, 50, 50, 50, 50, 50, 46, 50, 50, 50, 50, 50, 50, 50, 50, 50, 41, 44, 44, 50, 44, 50,
    50, 50, 50, 48, 50, 50, 50, 44, 50, 44, 40, 50, 50, 50, 42, 50, 50, 50, 50, 50, 50, 50, 50, 50,
    50, 50, 50, 50, 50, 50, 40, 50, 50, 50, 50, 50, 50, 50, 50, 50, 50, 50, 50, 50, 50, 50, 50, 50,
    50, 50, 50, 50, 50, 50, 50, 50, 50, 50, 50, 50, 50, 47, 43, 50, 50, 50, 50, 50, 50, 50, 50, 50,
    50, 44, 44, 50, 50, 50, 38, 38, 36, 36, 36, 50, 50, 50, 44, 41, 44, 40, 50, 50, 36, 36, 35, 40,
    50, 50, 50, 50, 50, 50, 50, 50, 50, 50, 50, 50, 50, 41, 19, 19, 19, 50, 50, 43, 50, 50, 50, 50,
    50, 50, 39, 41, 44, 50, 50, 50, 50, 50, 50, 43, 50, 50, 50, 50, 50, 50, 50, 50, 50, 50, 50, 50,
    50, 50, 50, 50, 50, 50, 50, 50, 43, 50, 50, 50, 39,
];

fn lcg(seed: &mut u64) -> u64 {
    *seed = seed
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    *seed >> 33
}

fn write_cram(quals: &[Vec<u8>], encoder: Encoder) -> Vec<u8> {
    let header = Header::new();
    let mut writer = WriterBuilder::new()
        .set_version(Version::V3_1)
        .set_block_encoders([encoder])
        .build_from_writer(Vec::new())
        .unwrap();
    writer.write_header(&header).unwrap();
    for (i, q) in quals.iter().enumerate() {
        let record = Record {
            name: format!("r{i}").into_bytes(),
            flags: Flags::UNMAPPED,
            sequence: vec![b'A'; q.len()],
            quality_scores: q.clone(),
            ..Record::default()
        };
        writer.write_record(&record).unwrap();
    }
    writer.finish().unwrap()
}

fn read_quals(cram: &[u8]) -> Vec<Vec<u8>> {
    let mut reader = ReaderBuilder::new().build_from_reader(Cursor::new(cram.to_vec()));
    reader.read_header().unwrap();
    reader
        .records()
        .map(|r| r.unwrap().quality_scores)
        .collect()
}

fn samtools_quals(cram: &[u8], label: &str) -> Option<Vec<Vec<u8>>> {
    let samtools = std::env::var_os("OKAZAKI_TEST_SAMTOOLS").unwrap_or_else(|| "samtools".into());
    let dir = std::env::temp_dir().join(format!("okazaki-nx16-o1-{}-{label}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("in.cram");
    std::fs::write(&path, cram).unwrap();
    let out = std::process::Command::new(samtools)
        .arg("view")
        .arg(&path)
        .output()
        .ok()?;
    std::fs::remove_dir_all(&dir).ok();
    assert!(
        out.status.success(),
        "samtools view failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    Some(
        String::from_utf8(out.stdout)
            .unwrap()
            .lines()
            .map(|l| {
                l.split('\t')
                    .nth(10)
                    .unwrap()
                    .bytes()
                    .map(|b| b - 33)
                    .collect()
            })
            .collect(),
    )
}

fn check(label: &str, quals: &[Vec<u8>]) {
    for flags in [rans_nx16::ORDER, rans_nx16::ORDER | rans_nx16::X32] {
        let cram = write_cram(quals, Encoder::RansNx16(flags));
        // The writer keeps a block raw when the encoder does not shrink it; a smaller file shows
        // the qualities went through rANS Nx16.
        assert!(
            cram.len() < write_cram(quals, Encoder::Raw).len(),
            "{label} flags={flags:#x}: rANS Nx16 was not used"
        );
        assert_eq!(
            read_quals(&cram),
            quals,
            "{label} flags={flags:#x}: okazaki read-back"
        );
        if let Some(got) = samtools_quals(&cram, &format!("{label}-{flags}")) {
            assert_eq!(got, quals, "{label} flags={flags:#x}: samtools read-back");
        } else {
            assert!(std::env::var_os("CI").is_none(), "samtools not found");
            eprintln!("samtools not found; only okazaki's own read-back was checked");
        }
    }
}

#[test]
fn order1_round_trips_real_ont_scores() {
    check("ont", &[ONT_SCORES.to_vec()]);
    check("ont-x40", &vec![ONT_SCORES.to_vec(); 40]);
}

#[test]
fn order1_round_trips_skewed_scores_with_a_rare_symbol() {
    for seed in 0..8u64 {
        let mut s = seed + 1;
        let mut q: Vec<u8> = (0..5000).map(|_| 4 + (lcg(&mut s) % 10) as u8).collect();
        let at = (lcg(&mut s) % 5000) as usize;
        q[at] = 60;
        check(&format!("skew{seed}"), &[q]);
    }
}
