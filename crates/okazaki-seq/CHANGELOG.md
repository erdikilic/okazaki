# Changelog

## 0.3.0 - 2026-12-08

Initial release.

### Added

  * Quality: `mean_quality` (error-probability mean, as chopper), `expected_errors` (vsearch),
    Phred encoding detection.
  * k-mers and canonical k-mers (k ≤ 64), minimap2-compatible minimizers (k ≤ 32).
  * Trimming: cutadapt `-q` Mott, Trimmomatic sliding window, fastp poly-G/poly-X, head/tail crop.
  * `umi`: fgbio read structures and umi_tools patterns; UMI extraction into the read name in
    umi_tools, fastp (with `--umi_prefix`/`--umi_delim` equivalents) or SAM-tag (`RX`/`QX`)
    style, single or paired. Output matches the tools.
  * Translation (NCBI tables 1–33, IUPAC codons), reverse complement, homopolymer compression,
    `FastxStats` (N50/L50, length and quality histograms, GC, Q20/Q30).

