# Changelog

## 0.3.0 - 2026-12-08

### Added

  * `open` and `VariantReaderBuilder` (VCF/BCF, threads, samples, `-` for stdin); lazy region
    queries taking a `Region` or a region string.
  * BCF pass-through (`write_record_ref`), `RecordEditor` (FILTER, QUAL, INFO by name).
  * `GenotypeMatrix` (flat `Vec`, optional `ndarray` 0.17 views), `GenotypeClass`,
    `Record::info_as` / `format_as`.
  * Cohort statistics matching `bcftools +fill-tags`: AN, AC, AF, MAF, NS, F_MISSING,
    AC_Het/Hom/Hemi, HWE, ExcHet.
  * `eof_block_missing()` on every reader.

### Changed

  * Breaking: BGZF input without the end-of-file marker block is read by default;
    `set_require_eof_block(true)` restores the error.
  * Breaking: with `default-features = false`, enable `libdeflate` or `zlib-rs`.
  * Breaking: indexed `query` takes `impl TryIntoRegion` instead of `&Region` (pass `"chr1:1-1000"`
    directly or a typed `&Region`).
  * Output extensions are matched case-insensitively (`.GZ`, `.BGZ`): `out.VCF.GZ` is BGZF.
  * Deprecated: `BcfGenotype::is_missing`; use `is_all_missing` or `is_any_missing`.
  * Plain gzip VCF decodes about 1.28× faster (flate2 ≥ 1.1.10 with CPU detection).

## 0.2.0 - 2026-12-07

### Added

  * Zero-copy BCF records: `bcf::RecordRef`, `read_record_ref`, `for_each_record_ref`.
  * `ParallelReader` and `bcf::ParallelReader` (feature `rayon`, default); batches carry a
    `sequence` number.
  * `IndexedReader` for `.tbi` or `.csi`; `tabix::GenericIndexedReader`; `bed`, `gff`, `paf`.
  * `.tbi` while writing (`WriterBuilder::set_index`, `Writer::finish_with_index`).
  * `query_regions` on all indexed readers; async `BcfReader`, `TabixIndexedReader`.

### Changed

  * Breaking: `WriterBuilder::build_from_writer` returns `io::Result` and rejects an index
    with plain output or worker threads.
  * BCF INFO keys without a value and empty FORMAT strings print as bcftools prints them.
  * New default feature `rayon`.

### Performance

  * Faster BCF decoding and encoding, and positioned reads for BGZF files.

## 0.1.2 - 2026-12-07

### Fixed

  * Reading a BCF record with an empty `GT` vector under a VCF 4.4 header no longer panics.

## 0.1.1 - 2026-12-07

### Added

  * `bcf::Reader::get_ref`.

### Changed

  * BCF genotype phasing, header duplicate handling, `IDX` numbering, flag values and `rlen`
    follow htslib/bcftools 1.24.
  * BCF records whose sample count disagrees with the header are rejected.

### Fixed

  * Tabix/CSI queries and BCF `rlen` use the htslib record end (END, SVLEN, FORMAT/LEN), so
    structural variants are found by region queries.
  * Tabix, CSI, BCF and async VCF parsing reject malformed input instead of panicking.

## 0.1.0 - 2026-12-02

Initial release.

### Added

  * VCF header with typed INFO, FORMAT, FILTER and contig definitions, including the `Number`
    codes of VCF 4.4 (`P`) and 4.5 (`LA`, `LR`, `LG`, `M`).
  * VCF reader (plain, BGZF, gzip) and writer (`get_ref`, `get_mut`, `into_inner`); lazy
    record views and a record builder.
  * BCF 2.2 reader and writer; the writer can build the CSI index as it writes
    (`bcf::WriterBuilder::set_index`, `finish_with_index`).
  * `ReaderBuilder` and `bcf::ReaderBuilder` (`set_compression`, `set_worker_count`,
    `set_require_eof_block`; `build_from_path`, `build_from_reader`) detect or take the
    compression and inflate BGZF on the calling thread or on worker threads; `Reader::from_path`
    and `bcf::Reader::from_path` use them with the defaults.
  * `WriterBuilder` and `bcf::WriterBuilder` (`set_compression`, `set_compression_level`,
    `set_worker_count`, and `set_index` for BCF; `build_from_path`, `build_from_writer`) build
    writers over an `okazaki_bgzf::AnyWriter`, whose `finish` writes the BGZF end-of-file marker.
    The VCF writer builder takes the compression from the file extension by default. A BCF
    index combined with worker threads or uncompressed output is rejected.
  * `Compression` (`Plain`, `Bgzf`).
  * `records()` iterators of owned records on the VCF and BCF readers.
  * Tabix (`.tbi`) and CSI indexes: build, read, write (the CSI type is `okazaki_csi::Index`);
    lazy `query(&Region)` on VCF (tabix) and BCF (CSI) with 1-based inclusive regions.
  * Asynchronous VCF reader and writer on Tokio (feature `async`).
  * Typed genotypes: `Sample::genotype` returns a `Genotype` of `Allele`s (index and
    `Phasing`), parsed and written as in VCF 4.4.
  * `RecordBuilder::from_record`, `set_info`, `remove_info` and `select_samples`;
    `Header::{remove_info, remove_format, subset_samples}`.
