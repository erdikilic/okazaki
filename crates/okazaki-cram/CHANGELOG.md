# Changelog

## 0.3.0 - 2026-12-08

### Changed

  * Breaking: with `default-features = false`, enable `libdeflate` or `zlib-rs`.

### Fixed

  * Builds without the `rayon` feature.

## 0.2.0 - 2026-12-07

### Added

  * `MultithreadedReader`, `MultithreadedWriter`, `par_for_each_container` (feature `rayon`,
    default).
  * `RefCacheReference` (`REF_CACHE`/`REF_PATH` as htslib resolves them), `MemoryReference`,
    `SyncReferenceSource`.
  * CRAM 3.1 encoders: arithmetic, fqzcomp, name tokeniser; `codecs::arith` flags.
  * `IndexedReader::query_regions`; async `r#async::Reader` (feature `async`).

### Changed

  * CRAM 3.1 writers try the new codecs by default. `MultithreadedWriter` output is the same
    across runs and pool sizes.
  * New default features `libdeflate` and `rayon`.

### Performance

  * Faster rANS Nx16 (AVX2/NEON), fqzcomp, name tokeniser and slice decoding.

## 0.1.1 - 2026-12-07

### Added

  * `Reader::header`.

### Fixed

  * Match htslib/htscodecs: rANS 4x8 tables summing to 4095, fqzcomp parameter selection,
    `B`/`b` bases counted in MD/NM, embedded-reference MD5 over the stored block.
  * Codec output sizes, name-tokeniser tokens, rANS Nx16 frequency tables and decoded tags are
    checked against limits before allocating.
  * Writer rejects out-of-range coordinates and NUL bytes.

## 0.1.0 - 2026-12-02

Initial release.

### Added

  * CRAM 3.0 and 3.1 reader with every block codec: gzip, bzip2, xz, rANS 4x8, rANS Nx16, the
    arithmetic coder, fqzcomp and the name tokeniser.
  * Reference-based sequence reconstruction from `.fai`-indexed FASTA, embedded references and
    reference-free slices, with MD5 checks.
  * `MD` and `NM` computed for mapped reads that do not store them, as htslib does
    (`Reader::set_generate_md_nm`).
  * CRAM 3.0 and 3.1 writer with CRAI index building; the header is written with
    `Writer::write_header`. `WriterBuilder` sets the version, slice sizes, reference and block
    codecs, and builds with `build_from_path` or `build_from_writer`.
  * `ReaderBuilder` (`set_reference`, `set_name_prefix`, `set_generate_md_nm`;
    `build_from_path`, `build_from_reader`).
  * `crai::Index` and `IndexedReader`: lazy `query(&Region)` with 1-based inclusive regions,
    decoding one slice at a time, `query_unmapped`, and sequential reading.
  * `ReferenceSource` is `Send`, so readers and writers with a reference move between threads.
  * `Record` implements `okazaki_sam::FormatSam`; `Record::to_sam_record` converts a record to
    SAM and fails on reference IDs missing from the header.
  * Block encoders for the writer (`codecs::Encoder`, `WriterBuilder::set_block_encoders`).
