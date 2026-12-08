# Changelog

## 0.3.0 - 2026-12-08

### Added

  * `set_scan_quality_lines(false)`: a faster mode for trusted input; valid input gives the same
    records, the default is unchanged.
  * AVX2 record scanner with a scalar fallback; positioned parallel reading of plain files.
  * `eof_block_missing()` on every reader; `r#async::ReaderBuilder`.

### Changed

  * Breaking: BGZF input without the end-of-file marker block is read by default;
    `set_require_eof_block(true)` restores the error.
  * Breaking: with `default-features = false`, enable `libdeflate` or `zlib-rs`; no longer enables
    `okazaki-sam/rayon`.
  * Breaking: `.gz` output names are written as BGZF (valid gzip), as `fastx::create` does; set
    `Compression::Gzip` for single-member gzip.
  * Output extensions are matched case-insensitively (`.GZ`, `.BGZ`, `.ZST`).
  * Parallel gzip from 2 pool threads (was 3); single-thread gzip about 25% faster.

### Fixed

  * The plain parallel reader stops promptly after an error or panic and keeps memory bounded on
    input it cannot synchronise on; callbacks always run on the pool.

## 0.2.0 - 2026-12-07

### Added

  * Multi-line FASTQ (`set_multiline`) in the sync and async readers.
  * `MultiReader` for 3+ synchronized files.
  * Parallel BGZF in `PairedReader`; parallel scanning of plain `.fastq` files.

### Changed

  * Parallel gzip uses `DeliveryMode::Auto` by default.
  * Paired `.fastq.gz` reading splits the parallel gzip memory budget between the mates.

### Performance

  * Smaller records, fewer copies and faster SIMD kernels.

## 0.1.1 - 2026-12-07

### Changed

  * `read_batch` (sync and async) fills a full batch from short reads without rescanning.
  * `PairedReader::check_names` is `#[must_use]`.

### Fixed

  * Worker panics are propagated, channels are bounded, and SIMD tail cases in quality/GC.

## 0.1.0 - 2026-12-02

Initial release.

### Added

  * Streaming `Reader` with `read_record`, `read_batch` and a `records()` iterator.
    `Reader::from_path`, `Reader::from_compressed` and `ReaderBuilder` (`set_compression`,
    `set_worker_count`, `set_require_eof_block`; `build_from_path`, `build_from_reader`) detect
    the compression of a file or a non-seekable stream (plain, BGZF, gzip, Zstandard) and decode
    it on the calling thread or ahead of it on other threads.
  * `ParallelReader`: zero-copy parsing in parallel batches over files (`from_path`) and streams
    such as `stdin` (`from_reader`), with parallel decompression of BGZF and plain gzip.
    `par_for_each_batch` runs on a Rayon pool created for the call and
    `par_for_each_batch_on_pool` on a shared pool; `rayon` is re-exported.
    `ParallelReader::set_parallel_gz_config` configures the parallel gzip decoder, including its
    delivery mode, and `set_require_eof_block` reads BGZF input without the end-of-file marker
    block.
  * Parallel reading of BGZF files reads the compressed input with positioned reads on the
    pool, without a dedicated I/O thread, and locates record boundaries mostly on the inflate
    threads, from a speculative scan checked against the true record chain.
  * `ParallelReader::par_transform` and `par_transform_on_pool`: batches rewritten in parallel
    and written in input order to a `Writer`, with a bounded number of batches in flight.
  * `PairedReader`: paired-end R1/R2 files read in step, with name checks, in parallel batches
    or pair by pair (`pairs`, `Pairs::read_pair`).
  * `Writer` for plain, BGZF, gzip and Zstandard output (`Writer::from_path` chooses by
    extension; `WriterBuilder` with `set_compression`, `set_compression_level` and
    `set_worker_count` for multithreaded BGZF, built with `build_from_path` or
    `build_from_writer`). `write_bgzf_blocks` takes BGZF blocks compressed on other threads, and
    `finish` ends the compressed stream.
  * `Record` and `RecordRef` with `sequence` and `quality_scores` (ASCII Phred+33).
  * `ParseError`: malformed records are reported as `io::Error`s carrying the record number,
    line number and read name.
  * SIMD kernels for quality validation, Phred conversion and GC counting.
  * Asynchronous FASTQ reader, writer and `async::WriterBuilder` (`set_compression`,
    `set_compression_level`, `build_from_writer`) on Tokio (feature `async`).
  * Zstandard input and output (feature `zstd`).
  * `libdeflate` feature (default); without it, and without `zstd`, the crate builds in pure
    Rust.

### Behaviour

  * BGZF input must end with the BGZF end-of-file marker block; a file without it, most likely
    truncated, fails with `UnexpectedEof` unless `set_require_eof_block(false)` is set.
