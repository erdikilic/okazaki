# Changelog

## 0.2.0 - 2026-12-07

### Added

  * `alignment` module: `AlignmentReader` and `AlignmentWriter` for SAM, BAM and CRAM with
    format detection, re-exported at the crate root (feature `sam`). Reads gzip/BGZF SAM and BAM.

### Changed

  * `async` also enables the SAM and CRAM async readers.
  * Requires the 0.2 component crates; see their changelogs.

## 0.1.2 - 2026-12-07

### Fixed

  * Depends on `okazaki-vcf` 0.1.2 (BCF reading no longer panics on an empty `GT` vector).

## 0.1.1 - 2026-12-07

### Fixed

  * The `bgzf` feature enables the pure-Rust `zlib-rs` codec, so builds without `libdeflate`
    compile.

## 0.1.0 - 2026-12-02

Initial release.

### Added

  * Umbrella crate re-exporting `okazaki-bgzf`, `okazaki-csi`, `okazaki-sam`, `okazaki-bam`,
    `okazaki-fastq`, `okazaki-fasta`, `okazaki-vcf` and `okazaki-cram` behind features, and
    `okazaki-core` (as `core`) and `rayon` always.
  * Runnable examples: FASTQ counting and filtering, paired-end FASTQ counting, an ordered BAM
    filter, BAM region queries, asynchronous BAM counting, multithreaded BGZF compression, and
    VCF to BCF conversion with a CSI index.
  * One configuration pattern across the crates: `Reader::new`, `Reader::from_path`,
    `Writer::new` and `Writer::from_path` for the common case, and `ReaderBuilder` and
    `WriterBuilder` with `set_*` setters and the `build_from_path`, `build_from_reader` and
    `build_from_writer` terminals for threads, compression and other options.
  * `libdeflate` (default), `zlib-rs`, `gz`, `parallel-gz`, `zstd` and `async` features
    forwarded to the component crates; FASTQ, FASTA and gzip build in pure Rust with
    `--no-default-features --features fastq,fasta,zlib-rs`.
