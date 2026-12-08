# Changelog

## 0.3.1 - 2026-12-08

### Fixed

  * Depends on `okazaki-seq` 0.1.0, its first version (0.3.0 was published with the wrong
    version number and is yanked).

## 0.3.0 - 2026-12-08

### Added

  * `fastx`: one reader and writer for FASTA, FASTQ and uBAM, plain, gzip, BGZF or zstd
    (`fastx::open`, `fastx::create`); paired, interleaved and multi-file readers; a borrowed fast
    path; ordered `par_map`; `ParallelProcessor`; `stats`; iterator adapters (filter, trim,
    chunks, `subsample` as samtools); `extract_umi`. Parallel helpers keep memory bounded and
    report a missing BGZF end-of-file block.
  * `alignment::open`, `AlignmentReaderBuilder` and `AlignmentIndexedReader` (BAM `.bai`/`.csi`,
    CRAM `.crai`); CRAM `idxstats`; `eof_block_missing()` on alignment readers.
  * `seq` module (`okazaki-seq`); features `fastx`, `seq`, `rayon` (default), `serde`, `ndarray`.

### Changed

  * Breaking: features never select a BGZF codec; with `default-features = false`, add
    `libdeflate` or `zlib-rs`. Parallel APIs need the `rayon` feature.
  * Breaking: BGZF input without the end-of-file marker block is read by default, as in the
    component crates.
  * Breaking: `AlignmentFormat` is `#[non_exhaustive]`; `AlignmentReader::from_path("-")` reads
    standard input; gzip/BGZF alignment input that is not BAM is read as SAM.
  * Requires the 0.3 component crates; see their changelogs.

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
