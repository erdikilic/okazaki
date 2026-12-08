//! Phred quality mathematics in error-probability space, encoding conversion and detection, GC
//! fraction, and reverse complement with the qualities reversed alongside.

use okazaki_core::seq::{count_bases, reverse_complement, reverse_complement_in_place};

/// Precomputed `10^(-q / 10)` error probabilities for raw Phred scores `0..=93`.
const PHRED_ERR_LUT: [f64; 94] = [
    1.0,
    0.7943282347242815,
    0.6309573444801932,
    0.5011872336272722,
    0.3981071705534972,
    0.31622776601683794,
    0.251188643150958,
    0.19952623149688797,
    0.15848931924611134,
    0.12589254117941673,
    0.1,
    0.07943282347242814,
    0.06309573444801933,
    0.05011872336272722,
    0.039810717055349734,
    0.03162277660168379,
    0.025118864315095794,
    0.0199526231496888,
    0.015848931924611134,
    0.012589254117941675,
    0.01,
    0.007943282347242814,
    0.00630957344480193,
    0.005011872336272725,
    0.003981071705534973,
    0.0031622776601683794,
    0.0025118864315095794,
    0.001995262314968879,
    0.001584893192461114,
    0.0012589254117941675,
    0.001,
    0.0007943282347242813,
    0.000630957344480193,
    0.0005011872336272725,
    0.00039810717055349735,
    0.00031622776601683794,
    0.00025118864315095795,
    0.00019952623149688788,
    0.00015848931924611142,
    0.00012589254117941674,
    0.0001,
    7.943282347242822e-05,
    6.309573444801929e-05,
    5.011872336272725e-05,
    3.9810717055349695e-05,
    3.1622776601683795e-05,
    2.5118864315095822e-05,
    1.9952623149688786e-05,
    1.584893192461114e-05,
    1.2589254117941661e-05,
    1e-05,
    7.943282347242822e-06,
    6.30957344480193e-06,
    5.011872336272725e-06,
    3.981071705534969e-06,
    3.162277660168379e-06,
    2.5118864315095823e-06,
    1.9952623149688787e-06,
    1.584893192461114e-06,
    1.2589254117941661e-06,
    1e-06,
    7.943282347242822e-07,
    6.30957344480193e-07,
    5.011872336272725e-07,
    3.981071705534969e-07,
    3.162277660168379e-07,
    2.5118864315095823e-07,
    1.9952623149688787e-07,
    1.584893192461114e-07,
    1.2589254117941662e-07,
    1e-07,
    7.943282347242822e-08,
    6.30957344480193e-08,
    5.011872336272725e-08,
    3.981071705534969e-08,
    3.162277660168379e-08,
    2.511886431509582e-08,
    1.9952623149688786e-08,
    1.5848931924611143e-08,
    1.2589254117941661e-08,
    1e-08,
    7.943282347242822e-09,
    6.309573444801943e-09,
    5.011872336272715e-09,
    3.981071705534969e-09,
    3.1622776601683795e-09,
    2.511886431509582e-09,
    1.9952623149688828e-09,
    1.584893192461111e-09,
    1.2589254117941663e-09,
    1e-09,
    7.943282347242822e-10,
    6.309573444801942e-10,
    5.011872336272714e-10,
];

/// Phred ASCII quality encoding reported by [`detect_phred_encoding`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum PhredEncoding {
    /// Sanger / Illumina 1.8+ Phred+33 (`!`..=`~`, bytes `33..=126`).
    Phred33,
    /// Legacy Illumina 1.3-1.7 Phred+64 (`@`..=`i`, bytes `64..=105`; Illumina 1.5+ reaches
    /// Q41, `i`).
    Phred64,
    /// The bytes fit both encodings and cannot be told apart: the lowest byte is at least 64
    /// (`@`) and the highest is above 105 (`i`), or the input is empty.
    Ambiguous,
    /// A byte lies outside the printable quality range `33..=126`.
    Invalid,
}

/// Converts a raw Phred quality score `q` to its base-call error probability `10^(-q / 10)`.
#[inline]
#[must_use]
pub fn phred_to_error_prob(q: u8) -> f64 {
    PHRED_ERR_LUT
        .get(usize::from(q))
        .copied()
        .unwrap_or_else(|| 10.0_f64.powf(-f64::from(q) / 10.0))
}

/// Converts a base-call error probability `p` in `(0, 1]` to a Phred score `-10 * log10(p)`.
///
/// Returns `0.0` for `p >= 1.0` or NaN, and `93.0` for `p <= 1e-9.3`.
#[inline]
#[must_use]
pub fn error_prob_to_phred(p: f64) -> f64 {
    if !p.is_finite() || p >= 1.0 {
        return 0.0;
    }
    if p <= 0.0 {
        return 93.0;
    }
    (-10.0 * p.log10()).clamp(0.0, 93.0)
}

/// Expected number of base errors across Phred+33 ASCII quality bytes (`sum(10^(-q/10))`).
///
/// Matches `vsearch --fastq_eeout`. Bytes below 33 count as Q0 and bytes above 126 as Q93, where
/// vsearch rejects such qualities unless `--fastq_qmin`/`--fastq_qmax` allow them.
#[inline]
#[must_use]
pub fn expected_errors(qual_ascii: &[u8]) -> f64 {
    let mut sum = 0.0_f64;
    for &b in qual_ascii {
        let q = usize::from(b.saturating_sub(33).min(93));
        sum += PHRED_ERR_LUT[q];
    }
    sum
}

/// Expected number of base errors across raw (un-offset) Phred quality scores, such as BAM
/// qualities. Scores above 93 use the exact `10^(-q/10)`.
#[inline]
#[must_use]
pub fn expected_errors_raw(raw_qual: &[u8]) -> f64 {
    let mut sum = 0.0_f64;
    for &q in raw_qual {
        sum += phred_to_error_prob(q);
    }
    sum
}

/// Mean per-base error probability across Phred+33 ASCII quality bytes. Returns `0.0` if empty.
#[inline]
#[must_use]
pub fn mean_error_prob(qual_ascii: &[u8]) -> f64 {
    if qual_ascii.is_empty() {
        return 0.0;
    }
    expected_errors(qual_ascii) / qual_ascii.len() as f64
}

/// Mean per-base error probability across raw Phred quality scores. Returns `0.0` if empty.
#[inline]
#[must_use]
pub fn mean_error_prob_raw(raw_qual: &[u8]) -> f64 {
    if raw_qual.is_empty() {
        return 0.0;
    }
    expected_errors_raw(raw_qual) / raw_qual.len() as f64
}

/// Mean Phred quality computed in error-probability space (`-10 * log10(mean(10^(-q/10)))`)
/// over Phred+33 ASCII quality bytes, as `chopper` and `NanoFilt` compute it.
///
/// Returns `0.0` for an empty slice.
///
/// # Examples
///
/// ```
/// use okazaki_seq::mean_quality;
///
/// // Q10 and Q30: the arithmetic mean is 20, the error-probability mean is about 12.97.
/// assert!((mean_quality(b"+?") - 12.967).abs() < 1e-3);
/// ```
#[inline]
#[must_use]
pub fn mean_quality(qual_ascii: &[u8]) -> f64 {
    if qual_ascii.is_empty() {
        return 0.0;
    }
    error_prob_to_phred(mean_error_prob(qual_ascii))
}

/// [`mean_quality`] over raw (un-offset) Phred scores, such as BAM qualities. Returns `0.0` if
/// empty. A BAM record without qualities stores `0xFF` in every byte, which reads as Q255; check
/// for it before calling.
#[inline]
#[must_use]
pub fn mean_quality_raw(raw_qual: &[u8]) -> f64 {
    if raw_qual.is_empty() {
        return 0.0;
    }
    error_prob_to_phred(mean_error_prob_raw(raw_qual))
}

/// Counts Phred+33 ASCII quality bytes whose raw Phred score is at least `min_q` (e.g. `20` for
/// Q20, `30` for Q30).
#[inline]
#[must_use]
pub fn count_q_ge(qual_ascii: &[u8], min_q: u8) -> usize {
    let cutoff = min_q.saturating_add(33);
    let mut count = 0usize;
    for &b in qual_ascii {
        count += usize::from(b >= cutoff);
    }
    count
}

/// Converts Phred+33 ASCII quality bytes to Phred+64 in place.
///
/// # Errors
///
/// Returns `Err(index)` on the first byte outside `33..=95` (which cannot fit in `64..=126`).
pub fn phred33_to_phred64(qual: &mut [u8]) -> Result<(), usize> {
    for (i, b) in qual.iter().enumerate() {
        if *b < 33 || *b > 95 {
            return Err(i);
        }
    }
    for b in qual.iter_mut() {
        *b += 31;
    }
    Ok(())
}

/// Converts Phred+64 ASCII quality bytes to Phred+33 in place.
///
/// # Errors
///
/// Returns `Err(index)` on the first byte outside `64..=126`.
pub fn phred64_to_phred33(qual: &mut [u8]) -> Result<(), usize> {
    for (i, b) in qual.iter().enumerate() {
        if *b < 64 || *b > 126 {
            return Err(i);
        }
    }
    for b in qual.iter_mut() {
        *b -= 31;
    }
    Ok(())
}

/// Detects whether ASCII quality bytes are Phred+33 or Phred+64 from their lowest and highest
/// byte, as FastQC does from the lowest byte.
///
/// - Any byte outside `33..=126` gives [`PhredEncoding::Invalid`].
/// - A lowest byte below 64 (`@`) gives [`PhredEncoding::Phred33`], since Phred+64 has no such
///   byte.
/// - A lowest byte of at least 64 with a highest byte of at most 105 (`i`, Q41 in Phred+64) gives
///   [`PhredEncoding::Phred64`].
/// - A lowest byte of at least 64 with a higher byte gives [`PhredEncoding::Ambiguous`]: this is
///   high-quality Phred+33 data (PacBio HiFi, recent ONT) as often as Phred+64. Empty input is
///   ambiguous too.
///
/// One read can have no low-quality base, so pass the qualities of many reads (for example the
/// first 10,000), concatenated, for a reliable answer.
///
/// # Examples
///
/// ```
/// use okazaki_seq::{PhredEncoding, detect_phred_encoding};
///
/// assert_eq!(detect_phred_encoding(b"#,:FFF"), PhredEncoding::Phred33);
/// assert_eq!(detect_phred_encoding(b"BBBhhh"), PhredEncoding::Phred64);
/// // PacBio HiFi qualities in Phred+33.
/// assert_eq!(detect_phred_encoding(b"?DI]~~~SI@"), PhredEncoding::Phred33);
/// ```
#[must_use]
pub fn detect_phred_encoding(qual: &[u8]) -> PhredEncoding {
    let (Some(&min), Some(&max)) = (qual.iter().min(), qual.iter().max()) else {
        return PhredEncoding::Ambiguous;
    };
    if min < 33 || max > 126 {
        PhredEncoding::Invalid
    } else if min < 64 {
        PhredEncoding::Phred33
    } else if max <= 105 {
        PhredEncoding::Phred64
    } else {
        PhredEncoding::Ambiguous
    }
}

/// Returns the GC fraction `(G + C) / len` of `seq` (case-insensitive).
///
/// The denominator is the full length, so `N` and other IUPAC codes count as non-GC and `S` is
/// not counted as GC. This is the `GC(%)` of `seqkit stats`; for the fraction over `A`, `C`,
/// `G` and `T` only (FastQC, `seqkit fx2tab -g`), use [`gc_content_acgt`]. Returns `0.0` for an
/// empty sequence.
///
/// # Examples
///
/// ```
/// use okazaki_seq::{gc_content, gc_content_acgt};
///
/// assert!((gc_content(b"ACGTNNNNRYSW") - 2.0 / 12.0).abs() < 1e-12);
/// assert!((gc_content_acgt(b"ACGTNNNNRYSW") - 0.5).abs() < 1e-12);
/// ```
#[inline]
#[must_use]
pub fn gc_content(seq: &[u8]) -> f64 {
    if seq.is_empty() {
        return 0.0;
    }
    let counts = count_bases(seq);
    (counts.c + counts.g) as f64 / seq.len() as f64
}

/// Returns the GC fraction `(G + C) / (A + C + G + T)` of `seq` (case-insensitive), ignoring `N`
/// and other non-ACGT bytes. Returns `0.0` when `seq` has no `A`, `C`, `G` or `T`.
#[inline]
#[must_use]
pub fn gc_content_acgt(seq: &[u8]) -> f64 {
    let counts = count_bases(seq);
    let acgt = counts.a + counts.c + counts.g + counts.t;
    if acgt == 0 {
        return 0.0;
    }
    (counts.c + counts.g) as f64 / acgt as f64
}

/// Returns the reverse complement of `seq` together with the reversed quality scores.
///
/// `seq` and `qual` are expected to have the same length; debug builds assert it.
#[must_use]
pub fn reverse_complement_with_qual(seq: &[u8], qual: &[u8]) -> (Vec<u8>, Vec<u8>) {
    debug_assert_eq!(seq.len(), qual.len(), "sequence and quality lengths differ");
    let rc_seq = reverse_complement(seq);
    let mut rc_qual = qual.to_vec();
    rc_qual.reverse();
    (rc_seq, rc_qual)
}

/// Reverse-complements `seq` and reverses `qual` in place.
///
/// `seq` and `qual` are expected to have the same length; debug builds assert it.
pub fn reverse_complement_with_qual_in_place(seq: &mut [u8], qual: &mut [u8]) {
    debug_assert_eq!(seq.len(), qual.len(), "sequence and quality lengths differ");
    reverse_complement_in_place(seq);
    qual.reverse();
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn phred_error_math_is_accurate() {
        // Uniform Q20 ('5' = 53) => mean error prob 0.01, mean Q 20.0.
        let q20 = b"5555555555";
        assert!((mean_error_prob(q20) - 0.01).abs() < 1e-12);
        assert!((mean_quality(q20) - 20.0).abs() < 1e-9);
        assert!((expected_errors(q20) - 0.1).abs() < 1e-12);
        assert_eq!(count_q_ge(q20, 20), 10);
        assert_eq!(count_q_ge(q20, 21), 0);

        // Mix of Q10 ('+' = 43, p=0.1) and Q30 ('?' = 63, p=0.001):
        // arithmetic mean would be 20, but true error-space mean is -10*log10(0.0505) ~= 12.967.
        let mixed = b"+?";
        let expected = -10.0 * ((0.1_f64 + 0.001) / 2.0).log10();
        assert!((mean_quality(mixed) - expected).abs() < 1e-9);
    }

    #[test]
    fn phred_offset_conversion_and_detection() {
        let mut q = b"IIIII!!!!".to_vec();
        assert_eq!(detect_phred_encoding(&q), PhredEncoding::Phred33);
        phred33_to_phred64(&mut q).unwrap();
        assert_eq!(detect_phred_encoding(&q), PhredEncoding::Phred64);
        assert_eq!(&q, b"hhhhh@@@@");
        phred64_to_phred33(&mut q).unwrap();
        assert_eq!(&q, b"IIIII!!!!");
        assert_eq!(detect_phred_encoding(b"jjjkkk"), PhredEncoding::Ambiguous);
        // Illumina 1.5+: `B` to `i` (Q41).
        assert_eq!(detect_phred_encoding(b"BBhhii"), PhredEncoding::Phred64);
    }

    #[test]
    fn phred_detection_keeps_hifi_as_phred33() {
        // Q30, 35, 40, 60, 93, 93, 93, 50, 40, 31 in Phred+33.
        assert_eq!(detect_phred_encoding(b"?DI]~~~SI@"), PhredEncoding::Phred33);
        // Q26-Q30: bytes 59..=63 exist only in Phred+33.
        assert_eq!(detect_phred_encoding(b";<=>?"), PhredEncoding::Phred33);
        // All bytes >= 64 and some above Q40 in Phred+64.
        assert_eq!(detect_phred_encoding(b"@~~~"), PhredEncoding::Ambiguous);
        assert_eq!(detect_phred_encoding(b""), PhredEncoding::Ambiguous);
        assert_eq!(detect_phred_encoding(b"II\x1fI"), PhredEncoding::Invalid);
        assert_eq!(detect_phred_encoding(&[73, 127]), PhredEncoding::Invalid);
    }

    #[test]
    fn revcomp_with_qual_and_gc() {
        let (s, q) = reverse_complement_with_qual(b"ACGTR", b"12345");
        assert_eq!(&s, b"YACGT");
        assert_eq!(&q, b"54321");
        assert!((gc_content(b"ACGTgc") - 4.0 / 6.0).abs() < 1e-12);
        // seqkit 2.13.0: `stats` reports 16.67% and `fx2tab -g` 50.00% for ACGTNNNNRYSW.
        assert!((gc_content(b"ACGTNNNNRYSW") - 1.0 / 6.0).abs() < 1e-12);
        assert!((gc_content_acgt(b"ACGTNNNNRYSW") - 0.5).abs() < 1e-12);
        assert_eq!(gc_content_acgt(b"NNN"), 0.0);
    }
}
