//! Read trimming kernels.
//!
//! Every trimmer returns the kept half-open `Range<usize>`, so callers can slice the sequence and
//! the quality buffer together without allocating. Quality trimmers take Phred+33 ASCII bytes;
//! the `_raw` variants take raw Phred scores, such as BAM qualities.
//!
//! | Function                | Reference behaviour                                   |
//! |-------------------------|-------------------------------------------------------|
//! | [`trim_head_tail`]      | Trimmomatic `HEADCROP` + `CROP`-style fixed crop      |
//! | [`trim_quality_mott`]   | cutadapt `-q front,back` (`quality_trim_index`)       |
//! | [`trim_quality_window`] | Trimmomatic `SLIDINGWINDOW`                           |
//! | [`trim_poly_g`]         | fastp `--trim_poly_g` (`trimPolyG`)                   |
//! | [`trim_poly_x`]         | fastp `--trim_poly_x` (`trimPolyX`)                   |
//!
//! UMI and barcode extraction, laid out by a read structure such as `8M+T` (a fixed-length prefix)
//! or `+T8M` (a suffix), is in [`crate::umi`].

use std::ops::Range;

/// Trims `head` bases from the 5' start and `tail` bases from the 3' end of a read of length
/// `len`, returning the kept half-open range.
#[inline]
#[must_use]
pub fn trim_head_tail(len: usize, head: usize, tail: usize) -> Range<usize> {
    let start = head.min(len);
    let end = len.saturating_sub(tail).max(start);
    start..end
}

/// Quality trimming with cutadapt's `-q cutoff_front,cutoff_back` algorithm (the BWA
/// `bwa_trim_read` rule applied to each end) over Phred+33 ASCII quality bytes.
///
/// The 3' end is scanned from the last base towards the first, summing `cutoff_back - q`; the
/// scan stops as soon as the sum is negative, and the read is cut where the sum was largest. The
/// 5' end is handled the same way from the first base with `cutoff_front`. A cutoff of `0`
/// disables trimming at that end, so `trim_quality_mott(qual, 0, 20)` is `cutadapt -q 20`. The
/// result equals cutadapt's `quality_trim_index(qual, cutoff_front, cutoff_back, 33)`; when the
/// two cuts cross, the result is `0..0`.
///
/// # Examples
///
/// ```
/// use okazaki_seq::trim_quality_mott;
///
/// // A low-quality dip followed by good bases is kept, as with `cutadapt -q 20`.
/// let qual = b"IIIIIIIIII####################IIIII";
/// assert_eq!(trim_quality_mott(qual, 0, 20), 0..35);
/// assert_eq!(trim_quality_mott(b"###IIIIIIIIII####", 20, 20), 3..13);
/// ```
#[must_use]
pub fn trim_quality_mott(qual_ascii: &[u8], cutoff_front: u8, cutoff_back: u8) -> Range<usize> {
    mott(qual_ascii, cutoff_front, cutoff_back, 33)
}

/// [`trim_quality_mott`] over raw (un-offset) Phred scores, such as BAM qualities.
///
/// A BAM record without qualities stores `0xFF` in every byte, which reads as Q255 and is never
/// trimmed; check for it before calling.
#[must_use]
pub fn trim_quality_mott_raw(raw_qual: &[u8], cutoff_front: u8, cutoff_back: u8) -> Range<usize> {
    mott(raw_qual, cutoff_front, cutoff_back, 0)
}

fn mott(qual: &[u8], cutoff_front: u8, cutoff_back: u8, base: i64) -> Range<usize> {
    let phred = |b: u8| i64::from(b) - base;
    let mut stop = qual.len();
    let (mut sum, mut max) = (0i64, 0i64);
    for (i, &b) in qual.iter().enumerate().rev() {
        sum += i64::from(cutoff_back) - phred(b);
        if sum < 0 {
            break;
        }
        if sum > max {
            max = sum;
            stop = i;
        }
    }
    let mut start = 0usize;
    let (mut sum, mut max) = (0i64, 0i64);
    for (i, &b) in qual.iter().enumerate() {
        sum += i64::from(cutoff_front) - phred(b);
        if sum < 0 {
            break;
        }
        if sum > max {
            max = sum;
            start = i + 1;
        }
    }
    if start >= stop { 0..0 } else { start..stop }
}

/// Sliding-window quality trimming with Trimmomatic's `SLIDINGWINDOW:window:min_mean_q` rule
/// over Phred+33 ASCII quality bytes.
///
/// The window slides from the 5' end; the read is cut at the last base of the first window whose
/// mean Phred score is below `min_mean_q`, and trailing bases below `min_mean_q` are then removed
/// (always keeping the first base). As in Trimmomatic, a read shorter than `window`, or whose
/// first window already fails, is dropped (`0..0`). `window == 0` keeps the whole read. Bytes
/// below the offset count as Q0.
///
/// `min_mean_q` is a float because Trimmomatic parses the required quality as one.
#[must_use]
pub fn trim_quality_window(qual_ascii: &[u8], window: usize, min_mean_q: f64) -> Range<usize> {
    sliding_window(qual_ascii, window, min_mean_q, 33)
}

/// [`trim_quality_window`] over raw (un-offset) Phred scores, such as BAM qualities.
#[must_use]
pub fn trim_quality_window_raw(raw_qual: &[u8], window: usize, min_mean_q: f64) -> Range<usize> {
    sliding_window(raw_qual, window, min_mean_q, 0)
}

fn sliding_window(qual: &[u8], window: usize, min_mean_q: f64, base: u8) -> Range<usize> {
    let n = qual.len();
    if window == 0 {
        return 0..n;
    }
    if n < window {
        return 0..0;
    }
    let phred = |b: u8| b.saturating_sub(base);
    let min_sum = min_mean_q * window as f64;
    let mut sum: u64 = qual[..window].iter().map(|&b| u64::from(phred(b))).sum();
    if (sum as f64) < min_sum {
        return 0..0;
    }
    let mut cut = n;
    for i in window..n {
        sum += u64::from(phred(qual[i]));
        sum -= u64::from(phred(qual[i - window]));
        if (sum as f64) < min_sum {
            cut = i;
            break;
        }
    }
    while cut > 1 && f64::from(phred(qual[cut - 1])) < min_mean_q {
        cut -= 1;
    }
    0..cut
}

/// Bases scanned per allowed mismatch in fastp's poly-G and poly-X rules.
const POLY_BASES_PER_MISMATCH: isize = 8;
/// Largest number of mismatches fastp allows in a poly-G or poly-X tail.
const POLY_MAX_MISMATCH: isize = 5;

/// Trims a 3' homopolymer tail of `base` with fastp's poly-G rule (`trimPolyG`) applied to any
/// base. Returns the kept range `0..end`.
///
/// The tail is scanned from the 3' end, allowing one mismatch per 8 scanned bases and at most 5
/// in total; once `min_len` bases are scanned, the first violation stops the scan. If the scan
/// covered at least `min_len` bases, the read is cut before the 5'-most `base` seen. Comparison
/// is byte-exact, as in fastp: `g` and `N` are mismatches for `b'G'`. With a `min_len` of 0,
/// fastp's arithmetic cuts the last base even when it is not `base` (`trim_poly_g(b"ACGT", 0)` is
/// `0..3`); pass at least 1.
#[must_use]
pub fn trim_poly_tail(seq: &[u8], base: u8, min_len: usize) -> Range<usize> {
    let rlen = seq.len();
    let compare_req = isize::try_from(min_len).unwrap_or(isize::MAX);
    let mut mismatch = 0isize;
    let mut first_match = rlen.saturating_sub(1);
    let mut scanned = 0usize;
    while scanned < rlen {
        let i = rlen - scanned - 1;
        if seq[i] == base {
            first_match = i;
        } else {
            mismatch += 1;
        }
        let pos = scanned as isize;
        let allowed = (pos + 1) / POLY_BASES_PER_MISMATCH;
        if mismatch > POLY_MAX_MISMATCH || (mismatch > allowed && pos >= compare_req - 1) {
            break;
        }
        scanned += 1;
    }
    if scanned as isize >= compare_req {
        0..first_match
    } else {
        0..rlen
    }
}

/// Trims a 3' poly-G tail (the no-signal artifact of two-color Illumina NovaSeq/NextSeq runs)
/// exactly as fastp `--trim_poly_g --poly_g_min_len min_len` does. Returns the kept range
/// `0..end`.
///
/// See [`trim_poly_tail`] for the rule; fastp's default `min_len` is 10.
///
/// # Examples
///
/// ```
/// use okazaki_seq::trim_poly_g;
///
/// assert_eq!(trim_poly_g(b"TTCATCACCCAATGGGGGGGGG", 10), 0..13);
/// ```
#[inline]
#[must_use]
pub fn trim_poly_g(seq: &[u8], min_len: usize) -> Range<usize> {
    trim_poly_tail(seq, b'G', min_len)
}

/// Trims a 3' poly-X tail exactly as fastp `--trim_poly_x --poly_x_min_len min_len` does
/// (`trimPolyX`). Returns the kept range `0..end`.
///
/// The tail is scanned from the 3' end while counting `A`, `T`, `C` and `G`; an `N` counts as
/// every base. The scan stops at a base after which no base is within the mismatch budget (one
/// per 8 scanned bases, at most 5), once more than 8 bases or at least `min_len - 1` bases have
/// been scanned. The tail is trimmed if the scan examined at least `min_len` bases, the one that
/// stopped it included, or if it ran to the 5' end of a read of at least `min_len - 1` bases.
/// The most frequent base of the scanned tail (ties resolved in `A`, `T`, `C`, `G` order) is
/// then the poly-X base, and the read is cut before its 5'-most occurrence in the tail. Comparison
/// is byte-exact, as in fastp, so lowercase bases match nothing. fastp's default `min_len` is 10.
///
/// # Examples
///
/// ```
/// use okazaki_seq::trim_poly_x;
///
/// assert_eq!(trim_poly_x(b"CCGTGGGTGTCGAAAAANAAANAANTAA", 10), 0..12);
/// ```
#[must_use]
pub fn trim_poly_x(seq: &[u8], min_len: usize) -> Range<usize> {
    const BASES: [u8; 4] = *b"ATCG";
    let rlen = seq.len() as isize;
    let compare_req = isize::try_from(min_len).unwrap_or(isize::MAX);
    let mut counts = [0isize; 4];
    let mut pos = 0isize;
    while pos < rlen {
        match seq[(rlen - pos - 1) as usize] {
            b'A' => counts[0] += 1,
            b'T' => counts[1] += 1,
            b'C' => counts[2] += 1,
            b'G' => counts[3] += 1,
            b'N' => counts.iter_mut().for_each(|c| *c += 1),
            _ => {},
        }
        let cmp = pos + 1;
        let allowed = POLY_MAX_MISMATCH.min(cmp / POLY_BASES_PER_MISMATCH);
        let need_break = counts.iter().all(|&c| cmp - c > allowed);
        if need_break && (pos >= POLY_BASES_PER_MISMATCH || pos + 1 >= compare_req - 1) {
            break;
        }
        pos += 1;
    }
    if pos + 1 < compare_req {
        return 0..seq.len();
    }
    let mut poly = 0usize;
    for b in 1..4 {
        if counts[b] > counts[poly] {
            poly = b;
        }
    }
    let poly_base = BASES[poly];
    // When the scan covered the whole read, fastp first looks one byte before the sequence; that
    // byte is never a base, so a position outside the read never matches.
    while pos >= 0 {
        let idx = rlen - pos - 1;
        if (0..rlen).contains(&idx) && seq[idx as usize] == poly_base {
            break;
        }
        pos -= 1;
    }
    0..(rlen - pos - 1) as usize
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn head_tail_crop() {
        assert_eq!(trim_head_tail(10, 2, 3), 2..7);
        assert_eq!(trim_head_tail(4, 3, 3), 3..3);
    }

    /// Expected ranges from cutadapt 5.2 `cutadapt.qualtrim.quality_trim_index(q, front, back,
    /// 33)`.
    #[test]
    fn mott_matches_cutadapt() {
        let cases: [(&[u8], u8, u8, Range<usize>); 9] = [
            (b"IIIIIIIIII####################IIIII", 0, 20, 0..35),
            (b"5555555555", 0, 20, 0..10),
            (b"###IIIIIIIIII####", 0, 20, 0..13),
            (b"###IIIIIIIIII####", 20, 20, 3..13),
            (b"##IIIIIIII", 20, 20, 2..10),
            (b"", 0, 20, 0..0),
            (b"#", 0, 20, 0..0),
            (b"####", 0, 20, 0..0),
            (b"IIIII#IIIII", 10, 30, 0..11),
        ];
        for (qual, front, back, expected) in cases {
            assert_eq!(trim_quality_mott(qual, front, back), expected, "{qual:?}");
            let raw: Vec<u8> = qual.iter().map(|b| b - 33).collect();
            assert_eq!(trim_quality_mott_raw(&raw, front, back), expected);
        }
    }

    #[test]
    fn sliding_window_matches_trimmomatic() {
        assert_eq!(trim_quality_window(b"IIIIIIIIII#####", 4, 20.0), 0..10);
        // Trimmomatic drops a read shorter than the window.
        assert_eq!(trim_quality_window(b"5", 7, 20.0), 0..0);
        assert_eq!(trim_quality_window(b"", 4, 20.0), 0..0);
        assert_eq!(trim_quality_window(b"#####IIIII", 4, 20.0), 0..0);
        assert_eq!(trim_quality_window(b"IIII", 0, 20.0), 0..4);
        assert_eq!(trim_quality_window_raw(&[40; 10], 4, 20.0), 0..10);
    }

    #[test]
    fn poly_tails_match_fastp() {
        // Expected lengths from fastp `trimPolyG` / `trimPolyX` (src/polyx.cpp).
        assert_eq!(trim_poly_g(b"TATCTTAATTTAGGGGGGGGCGGGGGGGGGAGG", 10), 0..21);
        assert_eq!(trim_poly_g(b"TTCATCACCCAATGGGGGGGGG", 10), 0..13);
        assert_eq!(trim_poly_x(b"CCGTGGGTGTCGAAAAANAAANAANTAA", 10), 0..12);
        assert_eq!(trim_poly_x(b"AAAAAAAAAAAA", 10), 0..0);
        // fastp's own self-test in `PolyX::test`.
        let read = b"ATTTTAAAAAAAAAATAAAAAAAAAAAAACAAAAAAAAAAAAAAAAAAAAAAAAAT";
        assert_eq!(trim_poly_x(read, 10), 0..5);
        assert_eq!(trim_poly_tail(b"ACGTACGTAAAAAAAAAAA", b'A', 10), 0..8);
        assert_eq!(trim_poly_g(b"", 10), 0..0);
        assert_eq!(trim_poly_g(b"", 0), 0..0);
        // fastp's arithmetic with `min_len` 0 cuts a last base that does not match.
        assert_eq!(trim_poly_g(b"ACGT", 0), 0..3);
        assert_eq!(trim_poly_g(b"ACGT", 1), 0..4);
    }
}
