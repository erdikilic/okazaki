//! Differential tests against expected values produced by the reference tools.
//!
//! - `cutadapt_qtrim.tsv`: `front back qual start stop` from cutadapt 5.2
//!   `cutadapt.qualtrim.quality_trim_index(qual, front, back, 33)`.
//! - `fastp_polyx.tsv`: `min_len seq poly_g_len poly_x_len` from fastp `PolyX::trimPolyG` and
//!   `PolyX::trimPolyX` (src/polyx.cpp), compiled in a harness.
//! - `minimap2_sketch.tsv`: `k w seq minimizers` from minimap2 `mm_sketch` (sketch.c, no HPC),
//!   compiled in a harness; each minimizer is `last_base_pos:strand:hash`.
//! - `biopython_iupac.tsv`: `table translations` from Biopython 1.88 `Seq(codon).translate(table)`
//!   for every codon over `ACGTRYSWKMBDHVN`, in lexicographic order of that alphabet.

use okazaki_seq::{
    GeneticCode, canonical_minimizers, translate, trim_poly_g, trim_poly_x, trim_quality_mott,
};

#[test]
fn quality_trim_matches_cutadapt() {
    let data = include_str!("data/cutadapt_qtrim.tsv");
    let mut n = 0;
    for line in data.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let front: u8 = f[0].parse().unwrap();
        let back: u8 = f[1].parse().unwrap();
        let start: usize = f[3].parse().unwrap();
        let stop: usize = f[4].parse().unwrap();
        assert_eq!(
            trim_quality_mott(f[2].as_bytes(), front, back),
            start..stop,
            "{line}"
        );
        n += 1;
    }
    assert_eq!(n, 400);
}

#[test]
fn poly_tails_match_fastp() {
    let data = include_str!("data/fastp_polyx.tsv");
    let mut n = 0;
    for line in data.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let min_len: usize = f[0].parse().unwrap();
        let seq = f[1].as_bytes();
        let g: usize = f[2].parse().unwrap();
        let x: usize = f[3].parse().unwrap();
        assert_eq!(trim_poly_g(seq, min_len), 0..g, "poly-G {line}");
        assert_eq!(trim_poly_x(seq, min_len), 0..x, "poly-X {line}");
        n += 1;
    }
    assert!(n > 400);
}

#[test]
fn canonical_minimizers_match_minimap2() {
    let data = include_str!("data/minimap2_sketch.tsv");
    let mut n = 0;
    for line in data.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let k: usize = f[0].parse().unwrap();
        let w: usize = f[1].parse().unwrap();
        let expected: Vec<(usize, bool, u64)> =
            f.get(3)
                .filter(|s| !s.is_empty())
                .map_or_else(Vec::new, |s| {
                    s.split(',')
                        .map(|m| {
                            let p: Vec<&str> = m.split(':').collect();
                            (p[0].parse().unwrap(), p[1] == "1", p[2].parse().unwrap())
                        })
                        .collect()
                });
        let got: Vec<(usize, bool, u64)> = canonical_minimizers(f[2].as_bytes(), k, w)
            .map(|m| (m.pos + k - 1, m.is_reverse, m.hash))
            .collect();
        assert_eq!(got, expected, "k={k} w={w} {}", f[2]);
        n += 1;
    }
    assert_eq!(n, 303);
}

#[test]
fn iupac_codons_translate_like_biopython() {
    const IUPAC: &[u8; 15] = b"ACGTRYSWKMBDHVN";
    let data = include_str!("data/biopython_iupac.tsv");
    let mut n = 0;
    for line in data.lines() {
        let (id, expected) = line.split_once('\t').unwrap();
        let code = GeneticCode::from_ncbi_id(id.parse().unwrap()).unwrap();
        let mut codons = Vec::with_capacity(3 * 15 * 15 * 15);
        for &a in IUPAC {
            for &b in IUPAC {
                for &c in IUPAC {
                    codons.extend_from_slice(&[a, b, c]);
                }
            }
        }
        assert_eq!(
            String::from_utf8(translate(&codons, &code)).unwrap(),
            expected,
            "table {id}"
        );
        n += 1;
    }
    assert_eq!(n, 5);
}
