//! Single-pass, parallel-mergeable FASTX summary statistics (`seqkit stats` / `pyfastx` style).

use std::collections::BTreeMap;

use okazaki_core::seq::count_bases;

use crate::qual::{error_prob_to_phred, phred_to_error_prob};

/// Summary statistics for a FASTA, FASTQ, or uBAM dataset, produced by
/// [`FastxStatsAccumulator::finish`].
///
/// GC follows [`gc_content`](crate::gc_content): `gc_fraction` is `gc_bases / bases`, with `N`
/// and IUPAC codes in the denominator, as `seqkit stats` reports it.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct FastxStats {
    /// Total number of records.
    pub reads: u64,
    /// Total number of bases across all records.
    pub bases: u64,
    /// Total `G` + `C` bases (case-insensitive).
    pub gc_bases: u64,
    /// Total `N` bases (case-insensitive).
    pub n_bases: u64,
    /// Total bases with Phred quality >= 20 (0 for FASTA).
    pub q20_bases: u64,
    /// Total bases with Phred quality >= 30 (0 for FASTA).
    pub q30_bases: u64,
    /// Total bases that had quality scores (0 for FASTA).
    pub qual_bases: u64,
    /// Shortest record length (0 if `reads == 0`).
    pub min_len: usize,
    /// Longest record length (0 if `reads == 0`).
    pub max_len: usize,
    /// Mean record length (`0.0` if `reads == 0`).
    pub mean_len: f64,
    /// Median record length (`0.0` if `reads == 0`).
    pub median_len: f64,
    /// N50 length (shortest read length at which >= 50% of total bases are covered).
    pub n50: usize,
    /// L50 count (minimum number of reads needed to reach 50% of total bases).
    pub l50: u64,
    /// GC fraction (`gc_bases / bases`).
    pub gc_fraction: f64,
    /// Fraction of quality-scored bases with Q >= 20; `None` when no base had a quality (FASTA).
    pub q20_fraction: Option<f64>,
    /// Fraction of quality-scored bases with Q >= 30; `None` when no base had a quality (FASTA).
    pub q30_fraction: Option<f64>,
    /// Error-probability-space mean Phred quality across all quality-scored bases (see
    /// [`mean_quality`](crate::mean_quality)); `None` when no base had a quality (FASTA).
    pub mean_quality: Option<f64>,
    /// Exact read-length histogram (`length -> count`).
    pub len_histogram: BTreeMap<usize, u64>,
    /// Exact raw Phred quality histogram (`qual_histogram[q]` for `q in 0..=93`).
    pub qual_histogram: Vec<u64>,
    /// `true` if the input was BGZF that ended without the BGZF end-of-file marker block, so it
    /// may have been cut short at a block boundary. Set by readers that compute the statistics
    /// of a file, such as `okazaki::fastx::stats`; always `false` from
    /// [`FastxStatsAccumulator::finish`].
    #[cfg_attr(feature = "serde", serde(default))]
    pub eof_block_missing: bool,
}

/// Streaming, mergeable accumulator for [`FastxStats`].
///
/// Each worker thread can keep its own [`FastxStatsAccumulator`], feed records via
/// [`add_record`](Self::add_record), merge accumulators with [`merge`](Self::merge), and finalize
/// into [`FastxStats`] with [`finish`](Self::finish).
#[derive(Debug, Clone)]
pub struct FastxStatsAccumulator {
    reads: u64,
    bases: u64,
    gc_bases: u64,
    n_bases: u64,
    q20_bases: u64,
    q30_bases: u64,
    qual_bases: u64,
    expected_err_sum: f64,
    min_len: usize,
    max_len: usize,
    len_histogram: BTreeMap<usize, u64>,
    qual_histogram: [u64; 94],
}

impl Default for FastxStatsAccumulator {
    fn default() -> Self {
        Self::new()
    }
}

impl FastxStatsAccumulator {
    /// Creates an empty statistics accumulator.
    #[must_use]
    pub fn new() -> Self {
        Self {
            reads: 0,
            bases: 0,
            gc_bases: 0,
            n_bases: 0,
            q20_bases: 0,
            q30_bases: 0,
            qual_bases: 0,
            expected_err_sum: 0.0,
            min_len: usize::MAX,
            max_len: 0,
            len_histogram: BTreeMap::new(),
            qual_histogram: [0; 94],
        }
    }

    /// Adds one sequence record with optional Phred+33 ASCII quality scores.
    ///
    /// The quality is expected to have the length of the sequence; debug builds assert it.
    pub fn add_record(&mut self, seq: &[u8], qual_ascii: Option<&[u8]>) {
        self.add(seq, qual_ascii, 33);
    }

    /// Adds one sequence record with raw (un-offset) Phred quality scores (e.g. from BAM/uBAM).
    ///
    /// The quality is expected to have the length of the sequence; debug builds assert it. A BAM
    /// record without qualities stores `0xFF` in every quality byte; a quality starting with
    /// `0xFF` is counted as no quality.
    pub fn add_record_raw_qual(&mut self, seq: &[u8], raw_qual: Option<&[u8]>) {
        let raw_qual = raw_qual.filter(|q| q.first() != Some(&0xff));
        self.add(seq, raw_qual, 0);
    }

    fn add(&mut self, seq: &[u8], qual: Option<&[u8]>, offset: u8) {
        let len = seq.len();
        self.reads += 1;
        self.bases += len as u64;
        self.min_len = self.min_len.min(len);
        self.max_len = self.max_len.max(len);
        *self.len_histogram.entry(len).or_insert(0) += 1;

        let counts = count_bases(seq);
        self.gc_bases += counts.c + counts.g;
        self.n_bases += counts.n;

        if let Some(q) = qual {
            debug_assert_eq!(q.len(), len, "sequence and quality lengths differ");
            self.qual_bases += q.len() as u64;
            for &b in q {
                let raw = b.saturating_sub(offset).min(93);
                self.expected_err_sum += phred_to_error_prob(raw);
                self.qual_histogram[usize::from(raw)] += 1;
                if raw >= 20 {
                    self.q20_bases += 1;
                }
                if raw >= 30 {
                    self.q30_bases += 1;
                }
            }
        }
    }

    /// Merges another accumulator (for example from a worker thread) into `self`.
    pub fn merge(&mut self, other: Self) {
        if other.reads == 0 {
            return;
        }
        self.reads += other.reads;
        self.bases += other.bases;
        self.gc_bases += other.gc_bases;
        self.n_bases += other.n_bases;
        self.q20_bases += other.q20_bases;
        self.q30_bases += other.q30_bases;
        self.qual_bases += other.qual_bases;
        self.expected_err_sum += other.expected_err_sum;
        self.min_len = self.min_len.min(other.min_len);
        self.max_len = self.max_len.max(other.max_len);
        for (len, count) in other.len_histogram {
            *self.len_histogram.entry(len).or_insert(0) += count;
        }
        for (dst, src) in self.qual_histogram.iter_mut().zip(other.qual_histogram) {
            *dst += src;
        }
    }

    /// Computes final summary statistics including exact N50, L50, and median length.
    #[must_use]
    pub fn finish(self) -> FastxStats {
        if self.reads == 0 {
            return FastxStats {
                reads: 0,
                bases: 0,
                gc_bases: 0,
                n_bases: 0,
                q20_bases: 0,
                q30_bases: 0,
                qual_bases: 0,
                min_len: 0,
                max_len: 0,
                mean_len: 0.0,
                median_len: 0.0,
                n50: 0,
                l50: 0,
                gc_fraction: 0.0,
                q20_fraction: None,
                q30_fraction: None,
                mean_quality: None,
                len_histogram: BTreeMap::new(),
                qual_histogram: vec![0; 94],
                eof_block_missing: false,
            };
        }

        // Exact N50 and L50 from descending length histogram.
        let half_bases = self.bases.div_ceil(2);
        let mut cum_bases = 0u64;
        let mut cum_reads = 0u64;
        let mut n50 = 0usize;
        let mut l50 = 0u64;
        for (&len, &count) in self.len_histogram.iter().rev() {
            let group_bases = (len as u64).saturating_mul(count);
            if cum_bases + group_bases >= half_bases {
                let needed = half_bases.saturating_sub(cum_bases);
                let take = if len == 0 {
                    1
                } else {
                    needed.div_ceil(len as u64).max(1)
                };
                n50 = len;
                l50 = cum_reads + take;
                break;
            }
            cum_bases += group_bases;
            cum_reads += count;
        }

        // Exact median length from ascending length histogram.
        let median_len = compute_median(&self.len_histogram, self.reads);

        let mean_len = self.bases as f64 / self.reads as f64;
        let gc_fraction = if self.bases == 0 {
            0.0
        } else {
            self.gc_bases as f64 / self.bases as f64
        };
        let (q20_fraction, q30_fraction, mean_quality) = if self.qual_bases == 0 {
            (None, None, None)
        } else {
            let qb = self.qual_bases as f64;
            (
                Some(self.q20_bases as f64 / qb),
                Some(self.q30_bases as f64 / qb),
                Some(error_prob_to_phred(self.expected_err_sum / qb)),
            )
        };

        FastxStats {
            reads: self.reads,
            bases: self.bases,
            gc_bases: self.gc_bases,
            n_bases: self.n_bases,
            q20_bases: self.q20_bases,
            q30_bases: self.q30_bases,
            qual_bases: self.qual_bases,
            min_len: self.min_len,
            max_len: self.max_len,
            mean_len,
            median_len,
            n50,
            l50,
            gc_fraction,
            q20_fraction,
            q30_fraction,
            mean_quality,
            len_histogram: self.len_histogram,
            qual_histogram: self.qual_histogram.to_vec(),
            eof_block_missing: false,
        }
    }
}

fn compute_median(hist: &BTreeMap<usize, u64>, total: u64) -> f64 {
    let idx_lo = (total - 1) / 2;
    let idx_hi = total / 2;
    let mut seen = 0u64;
    let mut lo_val = 0usize;
    let mut hi_val = 0usize;
    let mut got_lo = false;
    for (&len, &count) in hist {
        let next = seen + count;
        if !got_lo && next > idx_lo {
            lo_val = len;
            got_lo = true;
        }
        if next > idx_hi {
            hi_val = len;
            break;
        }
        seen = next;
    }
    (lo_val as f64 + hi_val as f64) / 2.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stats_n50_l50_median_and_merge() {
        let mut a = FastxStatsAccumulator::new();
        a.add_record(b"ACGTACGTAC", Some(b"IIIIIIIIII")); // len 10, Q40
        a.add_record(b"GGGGGG", Some(b"555555")); // len 6, Q20
        let mut b = FastxStatsAccumulator::new();
        b.add_record(b"AAAA", Some(b"++++")); // len 4, Q10
        a.merge(b);

        let s = a.finish();
        assert_eq!(s.reads, 3);
        assert_eq!(s.bases, 20);
        assert_eq!(s.min_len, 4);
        assert_eq!(s.max_len, 10);
        assert!((s.median_len - 6.0).abs() < 1e-12);
        assert_eq!(s.n50, 10);
        assert_eq!(s.l50, 1);
        assert_eq!(s.q20_bases, 16);
        assert_eq!(s.q30_bases, 10);
        assert_eq!(s.gc_bases, 11);
        let expected = -10.0 * ((10.0 * 1e-4 + 6.0 * 0.01 + 4.0 * 0.1) / 20.0_f64).log10();
        assert!((s.mean_quality.unwrap() - expected).abs() < 1e-9);
    }

    #[test]
    fn fasta_has_no_mean_quality_and_raw_matches_ascii() {
        let mut fasta = FastxStatsAccumulator::new();
        fasta.add_record(b"ACGT", None);
        let s = fasta.finish();
        assert_eq!(
            (s.mean_quality, s.q20_fraction, s.q30_fraction),
            (None, None, None)
        );

        let mut ascii = FastxStatsAccumulator::new();
        ascii.add_record(b"ACGT", Some(b"I5+#"));
        let mut raw = FastxStatsAccumulator::new();
        raw.add_record_raw_qual(b"ACGT", Some(&[40, 20, 10, 2]));
        let (mut ascii, mut raw) = (ascii.finish(), raw.finish());
        // Miri perturbs the floating-point results of `log10` and `powf` slightly.
        let (a, r) = (ascii.mean_quality.take(), raw.mean_quality.take());
        assert!((a.unwrap() - r.unwrap()).abs() < 1e-9);
        assert_eq!(ascii, raw);

        // A BAM record without qualities (`0xFF` bytes) has no quality, like FASTA.
        let mut absent = FastxStatsAccumulator::new();
        absent.add_record_raw_qual(b"ACGT", Some(&[0xff; 4]));
        let s = absent.finish();
        assert_eq!((s.qual_bases, s.q30_bases, s.mean_quality), (0, 0, None));
    }
}
