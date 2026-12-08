#![forbid(unsafe_code)]
#![cfg_attr(docsrs, feature(doc_cfg))]
//! Fast DNA/RNA sequence, quality, k-mer, minimizer, trimming, translation, and read statistics
//! helpers.
//!
//! `okazaki-seq` depends only on [`okazaki_core`] (plus optional `serde`), contains no `unsafe`
//! code of its own, re-exports the SIMD kernels of `okazaki-core::seq`, and builds for
//! `wasm32-unknown-unknown`.
//!
//! # Modules
//!
//! - [`qual`]: Phred quality math in error-probability space (`mean_quality`, `mean_error_prob`,
//!   `expected_errors`, `count_q_ge`), Phred+33/+64 conversion and detection, GC fraction, and
//!   reverse complement with the qualities reversed alongside.
//! - [`kmer`]: rolling 2-bit k-mer and canonical k-mer iterators for `k <= 32` (`u64`) and `k <=
//!   64` (`u128`) that skip `N`/ambiguous bases, minimap2-compatible minimizers for `k <= 32`, and
//!   2-bit encode/decode wrappers.
//! - [`trim`]: range-returning trimmers (head/tail crop, cutadapt quality trimming, Trimmomatic
//!   sliding window, fastp poly-G/poly-X).
//! - [`transform`]: IUPAC DNA normalization, homopolymer compression (HPC), and configurable
//!   codon/6-frame translation.
//! - [`umi`]: fgbio read-structure (`8M+T`) UMI, sample- and cell-barcode extraction, moving the
//!   UMI into the read name (`umi_tools`, fastp or SAM-tag style), single or paired.
//! - [`stats`]: single-pass mergeable FASTX summary statistics ([`FastxStats`] and
//!   [`FastxStatsAccumulator`]: read count, bases, N50/L50, GC%, Q20/Q30%, histograms).
//!
//! # Feature flags
//!
//! - `serde`: derives `serde::Serialize` and `serde::Deserialize` on [`FastxStats`] and
//!   [`PhredEncoding`], and enables the `serde` feature of `okazaki-core` (for example for
//!   [`BaseCounts`]).
//!
//! The crate has no default features and no C dependencies.

pub mod kmer;
pub mod qual;
pub mod stats;
pub mod transform;
pub mod trim;
pub mod umi;

pub use kmer::{
    KmerError, Kmers64, Kmers128, MAX_MINIMIZER_WINDOW, Minimizer, Minimizers, canonical_kmers_u64,
    canonical_kmers_u128, canonical_minimizers, decode_2bit, encode_2bit, kmers_u64, kmers_u128,
    minimizers,
};
pub use okazaki_core::seq::{
    BaseCounts, count_bases, decode_2bit_into, encode_2bit_into, encode_2bit_kmer,
    reverse_complement, reverse_complement_in_place, reverse_complement_into,
};
pub use qual::{
    PhredEncoding, count_q_ge, detect_phred_encoding, error_prob_to_phred, expected_errors,
    expected_errors_raw, gc_content, gc_content_acgt, mean_error_prob, mean_error_prob_raw,
    mean_quality, mean_quality_raw, phred_to_error_prob, phred33_to_phred64, phred64_to_phred33,
    reverse_complement_with_qual, reverse_complement_with_qual_in_place,
};
pub use stats::{FastxStats, FastxStatsAccumulator};
pub use transform::{
    GeneticCode, homopolymer_compress, homopolymer_compress_with_runs, normalize_dna,
    normalize_dna_in_place, translate, translate_frame, translate_six_frames,
};
pub use trim::{
    trim_head_tail, trim_poly_g, trim_poly_tail, trim_poly_x, trim_quality_mott,
    trim_quality_mott_raw, trim_quality_window, trim_quality_window_raw,
};
pub use umi::{
    ExtractedRead, ReadSegment, ReadStructure, SegmentKind, UmiError, UmiExtractor, UmiRead,
    UmiRecord, UmiStyle,
};
