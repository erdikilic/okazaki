//! Rolling 2-bit k-mer and canonical k-mer iterators, and minimap2-compatible minimizers.
//!
//! The k-mer iterators skip `N` and other non-ACGTU bases without re-encoding the window, and
//! support `k <= 32` (`u64`) and `k <= 64` (`u128`). Minimizers support `k <= 32`.
//!
//! The free functions ([`kmers_u64`], [`minimizers`], ...) panic on an invalid `k` or `w`; the
//! constructors ([`Kmers64::new`], [`Minimizers::new_canonical`], ...) return a [`KmerError`]
//! instead, for parameters taken from user input.

use std::collections::VecDeque;
use std::fmt;
use std::iter::FusedIterator;

use okazaki_core::seq::{decode_2bit_into, encode_2bit_into};

/// Maps ASCII bytes to 2-bit codes (`A=0, C=1, G=2, T/U=3`, invalid = `0xFF`).
const fn build_base_lut() -> [u8; 256] {
    let mut t = [0xffu8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t[b'U' as usize] = 3;
    t[b'u' as usize] = 3;
    t
}

const BASE_LUT: [u8; 256] = build_base_lut();

/// An invalid k-mer length or minimizer window.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum KmerError {
    /// `k` is 0 or larger than `max`.
    InvalidK {
        /// The requested k-mer length.
        k: usize,
        /// The largest supported k-mer length.
        max: usize,
    },
    /// The minimizer window `w` is 0 or larger than [`MAX_MINIMIZER_WINDOW`].
    InvalidWindow {
        /// The requested window, in k-mers.
        w: usize,
    },
}

impl fmt::Display for KmerError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidK { k, max } => write!(f, "k-mer length {k} is not in 1..={max}"),
            Self::InvalidWindow { w } => write!(
                f,
                "minimizer window {w} is not in 1..={MAX_MINIMIZER_WINDOW}"
            ),
        }
    }
}

impl std::error::Error for KmerError {}

fn check_k(k: usize, max: usize) -> Result<(), KmerError> {
    if (1..=max).contains(&k) {
        Ok(())
    } else {
        Err(KmerError::InvalidK { k, max })
    }
}

/// Encodes `seq` into packed 2-bit bytes (`A=0, C=1, G=2, T/U=3`), returning `Err(pos)` on the
/// first non-ACGTU byte.
///
/// # Errors
///
/// Returns the 0-based index of the first non-ACGTU byte.
pub fn encode_2bit(seq: &[u8]) -> Result<Vec<u8>, usize> {
    let mut out = Vec::with_capacity(seq.len().div_ceil(4));
    encode_2bit_into(seq, &mut out)?;
    Ok(out)
}

/// Decodes `len` bases from 2-bit packed bytes into uppercase ASCII `A/C/G/T`.
#[must_use]
pub fn decode_2bit(packed: &[u8], len: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(len);
    decode_2bit_into(packed, len, &mut out);
    out
}

/// Rolling 2-bit k-mer iterator (`1 <= k <= 32`) yielding `(start_pos, kmer)` in `u64`.
#[derive(Debug, Clone)]
pub struct Kmers64<'a> {
    seq: &'a [u8],
    pos: usize,
    k: usize,
    mask: u64,
    rc_shift: u32,
    canonical: bool,
    fwd: u64,
    rev: u64,
    valid: usize,
}

impl<'a> Kmers64<'a> {
    /// Creates an iterator over forward k-mers; see [`kmers_u64`].
    ///
    /// # Errors
    ///
    /// Returns [`KmerError::InvalidK`] if `k` is not in `1..=32`.
    pub fn new(seq: &'a [u8], k: usize) -> Result<Self, KmerError> {
        check_k(k, 32)?;
        Ok(Self::build(seq, k, false))
    }

    /// Creates an iterator over canonical k-mers; see [`canonical_kmers_u64`].
    ///
    /// # Errors
    ///
    /// Returns [`KmerError::InvalidK`] if `k` is not in `1..=32`.
    pub fn new_canonical(seq: &'a [u8], k: usize) -> Result<Self, KmerError> {
        check_k(k, 32)?;
        Ok(Self::build(seq, k, true))
    }

    fn build(seq: &'a [u8], k: usize, canonical: bool) -> Self {
        let mask = if k == 32 {
            u64::MAX
        } else {
            (1u64 << (2 * k)) - 1
        };
        Self {
            seq,
            pos: 0,
            k,
            mask,
            rc_shift: (2 * (k - 1)) as u32,
            canonical,
            fwd: 0,
            rev: 0,
            valid: 0,
        }
    }
}

impl Iterator for Kmers64<'_> {
    type Item = (usize, u64);

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        while self.pos < self.seq.len() {
            let code = BASE_LUT[usize::from(self.seq[self.pos])];
            self.pos += 1;
            if code == 0xff {
                self.valid = 0;
                self.fwd = 0;
                self.rev = 0;
                continue;
            }
            let c = u64::from(code);
            self.fwd = ((self.fwd << 2) | c) & self.mask;
            if self.canonical {
                let comp = 3 - c;
                self.rev = (self.rev >> 2) | (comp << self.rc_shift);
            }
            self.valid += 1;
            if self.valid >= self.k {
                let start = self.pos - self.k;
                let val = if self.canonical {
                    self.fwd.min(self.rev)
                } else {
                    self.fwd
                };
                return Some((start, val));
            }
        }
        None
    }
}

impl FusedIterator for Kmers64<'_> {}

/// Rolling 2-bit k-mer iterator (`1 <= k <= 64`) yielding `(start_pos, kmer)` in `u128`.
#[derive(Debug, Clone)]
pub struct Kmers128<'a> {
    seq: &'a [u8],
    pos: usize,
    k: usize,
    mask: u128,
    rc_shift: u32,
    canonical: bool,
    fwd: u128,
    rev: u128,
    valid: usize,
}

impl<'a> Kmers128<'a> {
    /// Creates an iterator over forward k-mers; see [`kmers_u128`].
    ///
    /// # Errors
    ///
    /// Returns [`KmerError::InvalidK`] if `k` is not in `1..=64`.
    pub fn new(seq: &'a [u8], k: usize) -> Result<Self, KmerError> {
        check_k(k, 64)?;
        Ok(Self::build(seq, k, false))
    }

    /// Creates an iterator over canonical k-mers; see [`canonical_kmers_u128`].
    ///
    /// # Errors
    ///
    /// Returns [`KmerError::InvalidK`] if `k` is not in `1..=64`.
    pub fn new_canonical(seq: &'a [u8], k: usize) -> Result<Self, KmerError> {
        check_k(k, 64)?;
        Ok(Self::build(seq, k, true))
    }

    fn build(seq: &'a [u8], k: usize, canonical: bool) -> Self {
        let mask = if k == 64 {
            u128::MAX
        } else {
            (1u128 << (2 * k)) - 1
        };
        Self {
            seq,
            pos: 0,
            k,
            mask,
            rc_shift: (2 * (k - 1)) as u32,
            canonical,
            fwd: 0,
            rev: 0,
            valid: 0,
        }
    }
}

impl Iterator for Kmers128<'_> {
    type Item = (usize, u128);

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        while self.pos < self.seq.len() {
            let code = BASE_LUT[usize::from(self.seq[self.pos])];
            self.pos += 1;
            if code == 0xff {
                self.valid = 0;
                self.fwd = 0;
                self.rev = 0;
                continue;
            }
            let c = u128::from(code);
            self.fwd = ((self.fwd << 2) | c) & self.mask;
            if self.canonical {
                let comp = 3 - c;
                self.rev = (self.rev >> 2) | (comp << self.rc_shift);
            }
            self.valid += 1;
            if self.valid >= self.k {
                let start = self.pos - self.k;
                let val = if self.canonical {
                    self.fwd.min(self.rev)
                } else {
                    self.fwd
                };
                return Some((start, val));
            }
        }
        None
    }
}

impl FusedIterator for Kmers128<'_> {}

/// Iterates over forward 2-bit k-mers (`1 <= k <= 32`) as `(start_pos, u64)`, skipping `N` and
/// non-ACGTU bases.
///
/// # Panics
///
/// Panics if `k == 0` or `k > 32`; [`Kmers64::new`] returns an error instead.
#[must_use]
pub fn kmers_u64(seq: &[u8], k: usize) -> Kmers64<'_> {
    Kmers64::new(seq, k).unwrap_or_else(|e| panic!("{e}"))
}

/// Iterates over canonical 2-bit k-mers (`min(fwd, revcomp)`, `1 <= k <= 32`) as
/// `(start_pos, u64)`, skipping `N` and non-ACGTU bases.
///
/// # Panics
///
/// Panics if `k == 0` or `k > 32`; [`Kmers64::new_canonical`] returns an error instead.
#[must_use]
pub fn canonical_kmers_u64(seq: &[u8], k: usize) -> Kmers64<'_> {
    Kmers64::new_canonical(seq, k).unwrap_or_else(|e| panic!("{e}"))
}

/// Iterates over forward 2-bit k-mers (`1 <= k <= 64`) as `(start_pos, u128)`, skipping `N` and
/// non-ACGTU bases.
///
/// # Panics
///
/// Panics if `k == 0` or `k > 64`; [`Kmers128::new`] returns an error instead.
#[must_use]
pub fn kmers_u128(seq: &[u8], k: usize) -> Kmers128<'_> {
    Kmers128::new(seq, k).unwrap_or_else(|e| panic!("{e}"))
}

/// Iterates over canonical 2-bit k-mers (`1 <= k <= 64`) as `(start_pos, u128)`, skipping `N` and
/// non-ACGTU bases.
///
/// # Panics
///
/// Panics if `k == 0` or `k > 64`; [`Kmers128::new_canonical`] returns an error instead.
#[must_use]
pub fn canonical_kmers_u128(seq: &[u8], k: usize) -> Kmers128<'_> {
    Kmers128::new_canonical(seq, k).unwrap_or_else(|e| panic!("{e}"))
}

/// minimap2's `hash64`: an invertible integer hash over the low `2k` bits (`mask`), so distinct
/// k-mers get distinct hashes and the all-`A` k-mer does not hash to 0.
#[inline]
const fn hash64(key: u64, mask: u64) -> u64 {
    let mut key = (!key).wrapping_add(key << 21) & mask;
    key ^= key >> 24;
    key = key.wrapping_add(key << 3).wrapping_add(key << 8) & mask;
    key ^= key >> 14;
    key = key.wrapping_add(key << 2).wrapping_add(key << 4) & mask;
    key ^= key >> 28;
    key.wrapping_add(key << 31) & mask
}

/// The largest minimizer window `w`, as in minimap2.
pub const MAX_MINIMIZER_WINDOW: usize = 255;

/// A selected minimizer k-mer.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub struct Minimizer {
    /// 0-based start of the k-mer in the sequence.
    pub pos: usize,
    /// 2-bit encoded k-mer (`A=0, C=1, G=2, T=3`) on the strand it was taken from: the forward
    /// k-mer, or for a canonical minimizer whose reverse complement is smaller, the reverse
    /// complement.
    pub kmer: u64,
    /// minimap2 `hash64` of `kmer`, the value minimizers are chosen by.
    pub hash: u64,
    /// `true` if `kmer` is the reverse complement of the sequence at `pos` (minimap2's strand
    /// bit); always `false` for forward minimizers.
    pub is_reverse: bool,
}

/// A window slot: minimap2's `mm128_t` with `x = hash` (or the empty sentinel) and
/// `y = last_base_pos << 1 | strand`.
#[derive(Debug, Clone, Copy)]
struct Slot {
    x: u128,
    y: u64,
    kmer: u64,
}

const EMPTY_SLOT: Slot = Slot {
    x: u128::MAX,
    y: u64::MAX,
    kmer: 0,
};

impl Slot {
    const fn is_empty(self) -> bool {
        self.x == u128::MAX
    }
}

/// Streaming `(w, k)` minimizer iterator, a port of minimap2's `mm_sketch` (without HPC).
///
/// For each window of `w` consecutive k-mers the k-mer with the smallest minimap2 `hash64` (see
/// [`Minimizer::hash`]) is selected; every k-mer tied with the minimum is reported, and a
/// minimizer shared by consecutive windows is reported once. Output follows minimap2's order (by
/// position within each emission). The behaviour matches minimap2 in each case it handles
/// specially:
///
/// - An `N` (any non-ACGTU byte) restarts the k-mer, but the window buffer is not cleared, as in
///   minimap2.
/// - A run of bases between `N`s reports minimizers only once it is `w + k - 1` bases long, so
///   shorter runs before the last one report none. At the end of the sequence the minimum of the
///   window buffer is reported, which gives a sequence shorter than `w + k - 1` bases one
///   minimizer.
/// - Canonical mode skips k-mers equal to their reverse complement (minimap2 cannot assign them a
///   strand); they occupy no window slot.
///
/// Differences: minimap2 limits `k` to 28 and compares `hash << 8`; for `k` in `29..=32` the full
/// hash is compared, so results are only defined by this crate there. Forward
/// ([`minimizers`]) mode has no minimap2 counterpart; it runs the same algorithm on forward
/// k-mers without the symmetric-k-mer skip.
#[derive(Debug, Clone)]
pub struct Minimizers<'a> {
    seq: &'a [u8],
    i: usize,
    k: usize,
    w: usize,
    mask: u64,
    shift1: u32,
    canonical: bool,
    kmer: [u64; 2],
    l: usize,
    buf: Vec<Slot>,
    buf_pos: usize,
    min_pos: usize,
    min: Slot,
    pending: VecDeque<Slot>,
    finished: bool,
}

impl<'a> Minimizers<'a> {
    /// Creates an iterator over forward minimizers; see [`minimizers`].
    ///
    /// # Errors
    ///
    /// Returns [`KmerError::InvalidK`] if `k` is not in `1..=32` and
    /// [`KmerError::InvalidWindow`] if `w` is not in `1..=255`.
    pub fn new(seq: &'a [u8], k: usize, w: usize) -> Result<Self, KmerError> {
        Self::build(seq, k, w, false)
    }

    /// Creates an iterator over canonical minimizers; see [`canonical_minimizers`].
    ///
    /// # Errors
    ///
    /// Returns [`KmerError::InvalidK`] if `k` is not in `1..=32` and
    /// [`KmerError::InvalidWindow`] if `w` is not in `1..=255`.
    pub fn new_canonical(seq: &'a [u8], k: usize, w: usize) -> Result<Self, KmerError> {
        Self::build(seq, k, w, true)
    }

    fn build(seq: &'a [u8], k: usize, w: usize, canonical: bool) -> Result<Self, KmerError> {
        check_k(k, 32)?;
        if !(1..=MAX_MINIMIZER_WINDOW).contains(&w) {
            return Err(KmerError::InvalidWindow { w });
        }
        let mask = if k == 32 {
            u64::MAX
        } else {
            (1u64 << (2 * k)) - 1
        };
        Ok(Self {
            seq,
            i: 0,
            k,
            w,
            mask,
            shift1: (2 * (k - 1)) as u32,
            canonical,
            kmer: [0; 2],
            l: 0,
            buf: vec![EMPTY_SLOT; w],
            buf_pos: 0,
            min_pos: 0,
            min: EMPTY_SLOT,
            pending: VecDeque::new(),
            finished: false,
        })
    }

    fn to_minimizer(&self, slot: Slot) -> Minimizer {
        let last = (slot.y >> 1) as usize;
        Minimizer {
            pos: last + 1 - self.k,
            kmer: slot.kmer,
            hash: slot.x as u64,
            is_reverse: slot.y & 1 == 1,
        }
    }

    /// Pushes every slot tied with `min` in buffer order `buf_pos + 1 .. w`, then `0 .. end`.
    fn push_ties(&mut self, end: usize) {
        let min = self.min;
        for j in (self.buf_pos + 1..self.w).chain(0..end) {
            let s = self.buf[j];
            if s.x == min.x && s.y != min.y {
                self.pending.push_back(s);
            }
        }
    }

    /// One iteration of `mm_sketch`'s main loop, for the base at `self.i`.
    fn step(&mut self) {
        let i = self.i;
        self.i += 1;
        let (w, k) = (self.w, self.k);
        let code = BASE_LUT[usize::from(self.seq[i])];
        let mut info = EMPTY_SLOT;
        if code == 0xff {
            self.l = 0;
        } else {
            let c = u64::from(code);
            self.kmer[0] = ((self.kmer[0] << 2) | c) & self.mask;
            let z = if self.canonical {
                self.kmer[1] = (self.kmer[1] >> 2) | ((3 ^ c) << self.shift1);
                if self.kmer[0] == self.kmer[1] {
                    return;
                }
                usize::from(self.kmer[0] >= self.kmer[1])
            } else {
                0
            };
            self.l += 1;
            if self.l >= k {
                let kmer = self.kmer[z];
                info = Slot {
                    x: u128::from(hash64(kmer, self.mask)),
                    y: ((i as u64) << 1) | z as u64,
                    kmer,
                };
            }
        }
        self.buf[self.buf_pos] = info;
        let l = self.l;
        if l == w + k - 1 && !self.min.is_empty() {
            self.push_ties(self.buf_pos);
        }
        if info.x <= self.min.x {
            if l >= w + k && !self.min.is_empty() {
                self.pending.push_back(self.min);
            }
            self.min = info;
            self.min_pos = self.buf_pos;
        } else if self.buf_pos == self.min_pos {
            if l + 1 >= w + k && !self.min.is_empty() {
                self.pending.push_back(self.min);
            }
            self.min = EMPTY_SLOT;
            for j in (self.buf_pos + 1..w).chain(0..=self.buf_pos) {
                if self.min.x >= self.buf[j].x {
                    self.min = self.buf[j];
                    self.min_pos = j;
                }
            }
            if l + 1 >= w + k && !self.min.is_empty() {
                self.push_ties(self.buf_pos + 1);
            }
        }
        self.buf_pos += 1;
        if self.buf_pos == w {
            self.buf_pos = 0;
        }
    }
}

impl Iterator for Minimizers<'_> {
    type Item = Minimizer;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if let Some(slot) = self.pending.pop_front() {
                return Some(self.to_minimizer(slot));
            }
            if self.i < self.seq.len() {
                self.step();
            } else if !self.finished {
                self.finished = true;
                if !self.min.is_empty() {
                    self.pending.push_back(self.min);
                }
            } else {
                return None;
            }
        }
    }
}

impl FusedIterator for Minimizers<'_> {}

/// Iterates over forward `(k, w)` minimizers of `seq`; see [`Minimizers`] for the definition.
///
/// # Panics
///
/// Panics if `k` is not in `1..=32` or `w` is not in `1..=255`; [`Minimizers::new`] returns an
/// error instead.
#[must_use]
pub fn minimizers(seq: &[u8], k: usize, w: usize) -> Minimizers<'_> {
    Minimizers::new(seq, k, w).unwrap_or_else(|e| panic!("{e}"))
}

/// Iterates over canonical `(k, w)` minimizers of `seq`, as minimap2's `mm_sketch` selects them
/// (without HPC); see [`Minimizers`] for the definition.
///
/// # Panics
///
/// Panics if `k` is not in `1..=32` or `w` is not in `1..=255`; [`Minimizers::new_canonical`]
/// returns an error instead.
///
/// # Examples
///
/// ```
/// use okazaki_seq::canonical_minimizers;
///
/// // Seven 15-mers are fewer than one window of 10, and minimap2 still reports their minimum.
/// let mins: Vec<_> = canonical_minimizers(b"ACGTACGTACGTACGTACGTA", 15, 10).collect();
/// assert_eq!(mins.len(), 1);
/// assert_eq!(mins[0].pos, 6);
/// ```
#[must_use]
pub fn canonical_minimizers(seq: &[u8], k: usize, w: usize) -> Minimizers<'_> {
    Minimizers::new_canonical(seq, k, w).unwrap_or_else(|e| panic!("{e}"))
}

#[cfg(test)]
mod tests {
    use okazaki_core::seq::{encode_2bit_kmer, reverse_complement};

    use super::*;

    #[test]
    fn kmers_u64_and_canonical_skip_n() {
        let seq = b"ACGTNACGT";
        let fwd: Vec<_> = kmers_u64(seq, 3).collect();
        assert_eq!(
            fwd,
            vec![
                (0, encode_2bit_kmer(b"ACG").unwrap()),
                (1, encode_2bit_kmer(b"CGT").unwrap()),
                (5, encode_2bit_kmer(b"ACG").unwrap()),
                (6, encode_2bit_kmer(b"CGT").unwrap()),
            ]
        );
        // "ACG" and its reverse complement "CGT" share one canonical k-mer.
        let can: Vec<_> = canonical_kmers_u64(b"ACG", 3).collect();
        let can_rc: Vec<_> = canonical_kmers_u64(b"CGT", 3).collect();
        assert_eq!(can[0].1, can_rc[0].1);
    }

    #[test]
    fn kmers_u128_handles_k_up_to_64() {
        let seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let ks: Vec<_> = canonical_kmers_u128(seq, 64).collect();
        assert_eq!(ks.len(), seq.len() - 63);
        let rc = reverse_complement(seq);
        let rc_ks: Vec<_> = canonical_kmers_u128(&rc, 64).collect();
        let mut a: Vec<u128> = ks.iter().map(|&(_, v)| v).collect();
        let mut b: Vec<u128> = rc_ks.iter().map(|&(_, v)| v).collect();
        a.sort_unstable();
        b.sort_unstable();
        assert_eq!(a, b);
    }

    #[test]
    fn invalid_parameters_are_errors() {
        assert_eq!(
            Kmers64::new(b"ACGT", 0).unwrap_err(),
            KmerError::InvalidK { k: 0, max: 32 }
        );
        assert!(Kmers64::new_canonical(b"ACGT", 33).is_err());
        assert!(Kmers128::new(b"ACGT", 65).is_err());
        assert!(Kmers128::new_canonical(b"ACGT", 64).is_ok());
        assert_eq!(
            Minimizers::new(b"ACGT", 3, 0).unwrap_err(),
            KmerError::InvalidWindow { w: 0 }
        );
        assert!(Minimizers::new_canonical(b"ACGT", 3, 256).is_err());
        assert!(Minimizers::new_canonical(b"ACGT", 33, 5).is_err());
    }

    #[test]
    fn hash64_matches_minimap2() {
        // minimap2 `hash64(0, (1 << 30) - 1)`: the all-A 15-mer does not hash to 0.
        assert_eq!(hash64(0, (1 << 30) - 1), 1_072_721_685);
        assert_ne!(hash64(0, u64::MAX), 0);
    }

    #[test]
    fn canonical_minimizers_match_reverse_complement() {
        let seq = b"ACGTTGCAATGCCGTAACCGGTTACGTACGTGCATGCAT";
        let rc = reverse_complement(seq);
        let mut h1: Vec<u64> = canonical_minimizers(seq, 7, 5).map(|m| m.hash).collect();
        let mut h2: Vec<u64> = canonical_minimizers(&rc, 7, 5).map(|m| m.hash).collect();
        h1.sort_unstable();
        h2.sort_unstable();
        h1.dedup();
        h2.dedup();
        assert_eq!(h1, h2);
        assert!(!h1.is_empty());
    }

    /// Runs between `N`s shorter than `w + k - 1` bases report no minimizer; the end of the
    /// sequence reports the minimum of the window buffer once.
    #[test]
    fn short_runs_between_ns_report_no_minimizer() {
        let run = |len: usize| -> Vec<u8> {
            let mut seq = Vec::new();
            for i in 0..400 {
                seq.push(if i % len == len - 1 {
                    b'N'
                } else {
                    b"ACGTTGCA"[(i * 7 + i / 3) % 8]
                });
            }
            seq
        };
        assert_eq!(canonical_minimizers(&run(20), 15, 10).count(), 1);
        assert!(canonical_minimizers(&run(40), 15, 10).count() > 10);
        assert_eq!(
            canonical_minimizers(b"ACGTTGCAACGTTGCAAC", 15, 10).count(),
            1
        );
    }

    #[test]
    fn minimizer_records_kmer_and_strand() {
        for m in canonical_minimizers(b"TTTTTGGGCCCAAACGATCGGATCA", 5, 3) {
            let fwd = encode_2bit_kmer(&b"TTTTTGGGCCCAAACGATCGGATCA"[m.pos..m.pos + 5]).unwrap();
            let rev = encode_2bit_kmer(&reverse_complement(
                &b"TTTTTGGGCCCAAACGATCGGATCA"[m.pos..m.pos + 5],
            ))
            .unwrap();
            assert_eq!(m.kmer, if m.is_reverse { rev } else { fwd });
            assert_eq!(m.kmer, fwd.min(rev));
            assert_eq!(m.hash, hash64(m.kmer, (1 << 10) - 1));
        }
        assert!(minimizers(b"ACGTACGT", 3, 2).all(|m| !m.is_reverse));
    }
}
