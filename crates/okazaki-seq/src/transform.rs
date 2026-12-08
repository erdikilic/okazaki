//! DNA normalization, homopolymer compression (HPC), and codon translation.

use okazaki_core::seq::reverse_complement;

/// Normalizes DNA/RNA bytes in place: converts ASCII letters to uppercase, converts `U` to `T`,
/// and (when `iupac_to_n` is `true`) replaces any non-`A`/`C`/`G`/`T` byte with `N`.
pub fn normalize_dna_in_place(seq: &mut [u8], iupac_to_n: bool) {
    for b in seq.iter_mut() {
        let u = b.to_ascii_uppercase();
        let u = if u == b'U' { b'T' } else { u };
        *b = if iupac_to_n && !matches!(u, b'A' | b'C' | b'G' | b'T') {
            b'N'
        } else {
            u
        };
    }
}

/// Returns a normalized copy of `seq`; see [`normalize_dna_in_place`].
#[must_use]
pub fn normalize_dna(seq: &[u8], iupac_to_n: bool) -> Vec<u8> {
    let mut out = seq.to_vec();
    normalize_dna_in_place(&mut out, iupac_to_n);
    out
}

/// Homopolymer-compresses `seq` (`AAACCT` -> `ACT`), collapsing consecutive identical bytes
/// (case-insensitively, preserving the first byte of each run).
///
/// Every byte is compressed, so runs of `N` or `-` collapse to one byte too; minimap2's HPC
/// collapses only `A`, `C`, `G` and `T` runs and keeps each `N`.
#[must_use]
pub fn homopolymer_compress(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    let mut prev: Option<u8> = None;
    for &b in seq {
        let u = b.to_ascii_uppercase();
        if prev != Some(u) {
            out.push(b);
            prev = Some(u);
        }
    }
    out
}

/// Homopolymer-compresses `seq` and also returns the run length of each collapsed base; see
/// [`homopolymer_compress`].
#[must_use]
pub fn homopolymer_compress_with_runs(seq: &[u8]) -> (Vec<u8>, Vec<u32>) {
    let mut bases = Vec::with_capacity(seq.len());
    let mut runs: Vec<u32> = Vec::with_capacity(seq.len());
    let mut prev: Option<u8> = None;
    for &b in seq {
        let u = b.to_ascii_uppercase();
        if prev == Some(u) {
            if let Some(last) = runs.last_mut() {
                *last = last.saturating_add(1);
            }
        } else {
            bases.push(b);
            runs.push(1);
            prev = Some(u);
        }
    }
    (bases, runs)
}

/// A genetic code: the codon-to-amino-acid table and start codons of an NCBI translation table.
///
/// Amino acids use one-letter codes and stops are `*`, as in NCBI and Biopython. Codons with
/// IUPAC ambiguity codes are resolved as Biopython resolves them: the amino acid shared by every
/// expansion, `B` (D/N), `Z` (E/Q) or `J` (I/L) for those pairs, `*` if every expansion is a
/// stop, and `X` otherwise (including a mix of stops and amino acids, and invalid bytes).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GeneticCode {
    id: Option<u8>,
    table: [u8; 64],
    starts: u64,
}

/// NCBI translation tables `(id, amino acids, start-codon bit set)`, indexed by
/// `(b0 << 4) | (b1 << 2) | b2` with `A=0, C=1, G=2, T=3`. Generated from Biopython 1.88
/// `Bio.Data.CodonTable.unambiguous_dna_by_id`; codons that are both a stop and an amino acid
/// (tables 27, 28 and 31) translate to the amino acid, as in Biopython.
const NCBI_TABLES: [(u8, &[u8; 64], u64); 27] = [
    (
        1,
        b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF",
        0x4000000040004000,
    ),
    (
        2,
        b"KNKNTTTT*S*SMIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSSWCWCLFLF",
        0x000040000000f000,
    ),
    (
        3,
        b"KNKNTTTTRSRSMIMIQHQHPPPPRRRRTTTTEDEDAAAAGGGGVVVV*Y*YSSSSWCWCLFLF",
        0x0000400000005000,
    ),
    (
        4,
        b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSSWCWCLFLF",
        0x500040004000f000,
    ),
    (
        5,
        b"KNKNTTTTSSSSMIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSSWCWCLFLF",
        0x400040000000f000,
    ),
    (
        6,
        b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVVQYQYSSSS*CWCLFLF",
        0x0000000000004000,
    ),
    (
        9,
        b"NNKNTTTTSSSSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSSWCWCLFLF",
        0x0000400000004000,
    ),
    (
        10,
        b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSSCCWCLFLF",
        0x0000000000004000,
    ),
    (
        11,
        b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF",
        0x400040004000f000,
    ),
    (
        12,
        b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLSLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF",
        0x0000000040004000,
    ),
    (
        13,
        b"KNKNTTTTGSGSMIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSSWCWCLFLF",
        0x4000400000005000,
    ),
    (
        14,
        b"NNKNTTTTSSSSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVVYY*YSSSSWCWCLFLF",
        0x0000000000004000,
    ),
    (
        15,
        b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*YQYSSSS*CWCLFLF",
        0x0000000000004000,
    ),
    (
        16,
        b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*YLYSSSS*CWCLFLF",
        0x0000000000004000,
    ),
    (
        21,
        b"NNKNTTTTSSSSMIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSSWCWCLFLF",
        0x0000400000004000,
    ),
    (
        22,
        b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*YLY*SSS*CWCLFLF",
        0x0000000000004000,
    ),
    (
        23,
        b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWC*FLF",
        0x000040000000c000,
    ),
    (
        24,
        b"KNKNTTTTSSKSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSSWCWCLFLF",
        0x4000400040004000,
    ),
    (
        25,
        b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSSGCWCLFLF",
        0x4000400000004000,
    ),
    (
        26,
        b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLALEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF",
        0x0000000040004000,
    ),
    (
        27,
        b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVVQYQYSSSSWCWCLFLF",
        0x0000000000004000,
    ),
    (
        28,
        b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVVQYQYSSSSWCWCLFLF",
        0x0000000000004000,
    ),
    (
        29,
        b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVVYYYYSSSS*CWCLFLF",
        0x0000000000004000,
    ),
    (
        30,
        b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVVEYEYSSSS*CWCLFLF",
        0x0000000000004000,
    ),
    (
        31,
        b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVVEYEYSSSSWCWCLFLF",
        0x0000000000004000,
    ),
    (
        32,
        b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*YWYSSSS*CWCLFLF",
        0x400040004000f000,
    ),
    (
        33,
        b"KNKNTTTTSSKSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVVYY*YSSSSWCWCLFLF",
        0x4000400040004000,
    ),
];

impl Default for GeneticCode {
    fn default() -> Self {
        Self::standard()
    }
}

impl GeneticCode {
    /// NCBI translation table 1 (Standard).
    #[must_use]
    pub const fn standard() -> Self {
        Self::ncbi_row(0)
    }

    /// NCBI translation table 2 (Vertebrate Mitochondrial).
    #[must_use]
    pub const fn vertebrate_mitochondrial() -> Self {
        Self::ncbi_row(1)
    }

    /// NCBI translation table 11 (Bacterial, Archaeal and Plant Plastid): the codon table of
    /// table 1 with more start codons.
    #[must_use]
    pub const fn bacterial() -> Self {
        Self::ncbi_row(8)
    }

    const fn ncbi_row(row: usize) -> Self {
        let (id, table, starts) = NCBI_TABLES[row];
        Self {
            id: Some(id),
            table: *table,
            starts,
        }
    }

    /// Returns NCBI translation table `id` (1-6, 9-16 and 21-33), or `None` for an unassigned
    /// id.
    ///
    /// # Examples
    ///
    /// ```
    /// use okazaki_seq::{GeneticCode, translate};
    ///
    /// let yeast_mito = GeneticCode::from_ncbi_id(3).unwrap();
    /// assert_eq!(translate(b"ATGCTAATA", &yeast_mito), b"MTM");
    /// assert!(GeneticCode::from_ncbi_id(7).is_none());
    /// ```
    #[must_use]
    pub const fn from_ncbi_id(id: u8) -> Option<Self> {
        let mut row = 0;
        while row < NCBI_TABLES.len() {
            if NCBI_TABLES[row].0 == id {
                return Some(Self::ncbi_row(row));
            }
            row += 1;
        }
        None
    }

    /// Creates a custom genetic code from a 64-entry table indexed by `(b0 << 4) | (b1 << 2) | b2`
    /// with `A=0, C=1, G=2, T/U=3`; `ATG` is its only start codon.
    #[must_use]
    pub const fn custom(table: [u8; 64]) -> Self {
        Self {
            id: None,
            table,
            starts: 1 << 0b00_11_10,
        }
    }

    /// The NCBI translation table id, or `None` for a [`custom`](Self::custom) code.
    #[must_use]
    pub const fn ncbi_id(&self) -> Option<u8> {
        self.id
    }

    /// Returns `true` if the unambiguous codon `b0 b1 b2` is a start codon of this code.
    #[must_use]
    pub const fn is_start_codon(&self, b0: u8, b1: u8, b2: u8) -> bool {
        let (m0, m1, m2) = (base_mask(b0), base_mask(b1), base_mask(b2));
        if m0.count_ones() != 1 || m1.count_ones() != 1 || m2.count_ones() != 1 {
            return false;
        }
        let idx = (m0.trailing_zeros() << 4) | (m1.trailing_zeros() << 2) | m2.trailing_zeros();
        self.starts & (1 << idx) != 0
    }

    /// Translates a single 3-base codon, resolving IUPAC ambiguity codes as described on
    /// [`GeneticCode`].
    #[inline]
    #[must_use]
    pub const fn translate_codon(&self, b0: u8, b1: u8, b2: u8) -> u8 {
        let (m0, m1, m2) = (base_mask(b0), base_mask(b1), base_mask(b2));
        if m0 == 0 || m1 == 0 || m2 == 0 {
            return b'X';
        }
        if m0.count_ones() == 1 && m1.count_ones() == 1 && m2.count_ones() == 1 {
            let idx = (m0.trailing_zeros() << 4) | (m1.trailing_zeros() << 2) | m2.trailing_zeros();
            return self.table[idx as usize];
        }
        // Union of the amino acids of every expansion, as a bit set over `A..=Z` plus bit 26
        // for a stop.
        let mut seen = 0u32;
        let mut c0 = 0;
        while c0 < 4 {
            let mut c1 = 0;
            while c1 < 4 {
                let mut c2 = 0;
                while c2 < 4 {
                    if m0 & (1 << c0) != 0 && m1 & (1 << c1) != 0 && m2 & (1 << c2) != 0 {
                        let aa = self.table[(c0 << 4) | (c1 << 2) | c2];
                        seen |= if aa.is_ascii_uppercase() {
                            1 << (aa - b'A')
                        } else {
                            1 << 26
                        };
                    }
                    c2 += 1;
                }
                c1 += 1;
            }
            c0 += 1;
        }
        const STOP: u32 = 1 << 26;
        const fn aa_bit(aa: u8) -> u32 {
            1 << (aa - b'A')
        }
        if seen == STOP {
            b'*'
        } else if seen & STOP != 0 {
            b'X'
        } else if seen.count_ones() == 1 {
            b'A' + seen.trailing_zeros() as u8
        } else if seen & !(aa_bit(b'D') | aa_bit(b'N')) == 0 {
            b'B'
        } else if seen & !(aa_bit(b'E') | aa_bit(b'Q')) == 0 {
            b'Z'
        } else if seen & !(aa_bit(b'I') | aa_bit(b'L')) == 0 {
            b'J'
        } else {
            b'X'
        }
    }
}

/// IUPAC nucleotide code as a bit set over `A=1, C=2, G=4, T/U=8`; 0 for any other byte.
#[inline]
const fn base_mask(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => 0b0001,
        b'C' => 0b0010,
        b'G' => 0b0100,
        b'T' | b'U' => 0b1000,
        b'R' => 0b0101,
        b'Y' => 0b1010,
        b'S' => 0b0110,
        b'W' => 0b1001,
        b'K' => 0b1100,
        b'M' => 0b0011,
        b'B' => 0b1110,
        b'D' => 0b1101,
        b'H' => 0b1011,
        b'V' => 0b0111,
        b'N' => 0b1111,
        _ => 0,
    }
}

/// Translates DNA/RNA `seq` in reading frame 0 using `code`, ignoring trailing incomplete codons.
#[must_use]
pub fn translate(seq: &[u8], code: &GeneticCode) -> Vec<u8> {
    translate_frame(seq, 0, code)
}

/// Translates DNA/RNA `seq` starting at offset `frame` (`0`, `1`, or `2`).
#[must_use]
pub fn translate_frame(seq: &[u8], frame: usize, code: &GeneticCode) -> Vec<u8> {
    if frame >= seq.len() {
        return Vec::new();
    }
    let slice = &seq[frame..];
    let n_codons = slice.len() / 3;
    let mut out = Vec::with_capacity(n_codons);
    for chunk in slice.as_chunks::<3>().0 {
        out.push(code.translate_codon(chunk[0], chunk[1], chunk[2]));
    }
    out
}

/// Translates `seq` in all 6 reading frames: `[+0, +1, +2, -0, -1, -2]`.
#[must_use]
pub fn translate_six_frames(seq: &[u8], code: &GeneticCode) -> [Vec<u8>; 6] {
    let rc = reverse_complement(seq);
    [
        translate_frame(seq, 0, code),
        translate_frame(seq, 1, code),
        translate_frame(seq, 2, code),
        translate_frame(&rc, 0, code),
        translate_frame(&rc, 1, code),
        translate_frame(&rc, 2, code),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normalize_and_hpc() {
        assert_eq!(normalize_dna(b"acguNry", true), b"ACGTNNN");
        assert_eq!(normalize_dna(b"acguNry", false), b"ACGTNRY");
        assert_eq!(homopolymer_compress(b"AAAaaCCCTg"), b"ACTg");
        let (b, r) = homopolymer_compress_with_runs(b"AAACCT");
        assert_eq!((&b[..], &r[..]), (&b"ACT"[..], &[3u32, 2, 1][..]));
    }

    #[test]
    fn translate_standard_and_mito() {
        let std = GeneticCode::standard();
        assert_eq!(
            translate(b"ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG", &std),
            b"MAIVMGR*KGAR*"
        );
        assert_eq!(translate(b"ATGNAA", &std), b"MX");

        // TGA is stop in standard, Trp ('W') in vertebrate mitochondrial.
        let mito = GeneticCode::vertebrate_mitochondrial();
        assert_eq!(translate(b"ATGTGA", &std), b"M*");
        assert_eq!(translate(b"ATGTGA", &mito), b"MW");

        // Biopython 1.88: Seq("GCNTGRATH").translate() == "AXI".
        assert_eq!(translate(b"GCNTGRATH", &std), b"AXI");
        assert_eq!(translate(b"gcnrayTAR", &std), b"AB*");
        assert_ne!(GeneticCode::bacterial(), std);
        assert_eq!(GeneticCode::bacterial().ncbi_id(), Some(11));
        assert!(GeneticCode::bacterial().is_start_codon(b'G', b'T', b'G'));
        assert!(!std.is_start_codon(b'G', b'T', b'G'));
        assert!(std.is_start_codon(b'a', b'u', b'g'));
        assert_eq!(GeneticCode::from_ncbi_id(1), Some(std.clone()));
        assert!(GeneticCode::from_ncbi_id(0).is_none());
        assert!(GeneticCode::from_ncbi_id(34).is_none());

        let frames = translate_six_frames(b"ATGGCC", &std);
        assert_eq!(frames[0], b"MA");
        assert_eq!(frames[3], b"GH"); // revcomp(ATGGCC) = GGCCAT -> G, H
    }
}
