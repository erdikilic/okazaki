# Changelog

## 0.3.0 - 2026-12-08

### Added

  * `open` (BAM and uBAM, `-` for stdin); typed tags on records, `RecordBuilder` and
    `RecordEditor`.
  * uBAM tools with builders: `BamToFastq` (`samtools fastq -T`), `FastqToUbam`
    (`samtools import`), `CopyTags`, `SplitBy` (`samtools split`); outputs match samtools 1.24.
  * `IndexedReader::idxstats` and `count` with `RecordFilter`; `eof_block_missing()` on readers,
    indexed readers and uBAM tool results; default `fastq` feature for the uBAM tools.

### Changed

  * Breaking: BAM without the BGZF end-of-file marker block is read by default;
    `set_require_eof_block(true)` restores the error.
  * Breaking: `ReaderBuilder::build_from_reader` returns `io::Result`; with
    `default-features = false`, enable `libdeflate` or `zlib-rs`; no longer enables
    `okazaki-sam/rayon`.
  * Breaking: `RecordEditor` applies tag edits in call order, and repeated tags follow one rule
    (remove drops all, set replaces the first).

## 0.2.0 - 2026-12-07

### Added

  * `RecordRef` helpers: `seq_base`, `query_alignment_start`/`end`, `aligned_blocks`,
    `aligned_pairs`, `base_modifications`, `compute_md_nm`.
  * `md_nm` module and `RecordEditor::{set_md_nm, recompute_md_nm, set_strict}`.
  * `pileup` module and `per_base_depth`.
  * `IndexedReader::query_regions` (multi-region union, no duplicates).

### Changed

  * MD/NM, pileup `min_mapq` and `per_base_depth` follow `samtools calmd`, `mpileup` and
    `depth`; SEQ packing maps `U` and `0123` as htslib does.

### Performance

  * More SIMD kernels (including NEON) and a faster `into_par_transform`.

## 0.1.1 - 2026-12-07

### Fixed

  * Deadlock when called inside a Rayon pool; binning wraparound at the BAI maximum position.
  * Index building retries `EINTR`.
  * Batch preallocation is capped at 64 MiB and the zero-copy seam buffer at 256 MiB, so corrupt
    or huge sizes no longer panic or grow without bound.

## 0.1.0 - 2026-12-02

Initial release.

### Added

  * BAM reader: records one at a time (`read_record`, `records`), in batches, or zero-copy in
    parallel. The parallel methods run on the BGZF reader's Rayon pool or on one created for
    the call; their `_on_pool` forms take a `&rayon::ThreadPool`. `rayon` is re-exported.
  * `into_par_for_each_zero_copy` and `into_par_transform` locate record boundaries mostly on
    the BGZF inflate threads, from a speculative walk checked against the true record chain,
    so the reading thread does not walk every record.
  * `Reader::into_par_transform`: parallel read, edit and write that keeps the input order.
  * BAM writer, single-threaded and multithreaded. With single-threaded compression it builds a
    BAI or CSI index as it writes (`WriterBuilder::set_index_format`,
    `Writer::finish_with_index`).
  * `ReaderBuilder` (`set_worker_count`, `set_rayon_pool`, `set_require_eof_block`;
    `build_from_path`, `build_from_reader`) builds readers over a multithreaded BGZF reader;
    readers built with `ReaderBuilder::build_from_path` read the compressed file with
    positioned reads on the inflate threads, without a dedicated I/O thread.
    `WriterBuilder` (`set_compression_level`, `set_worker_count`, `set_index_format`;
    `build_from_path`, `build_from_writer`) builds writers over an `okazaki_bgzf::AnyWriter`,
    and rejects an index combined with a worker count. `Reader::new`, `Reader::from_path`,
    `Writer::new` and `Writer::from_path` read and write on the calling thread.
  * Reading a header whose text lacks `@SQ` lines adds them from the binary reference
    dictionary.
  * `RecordBuilder`: builds records from fields, from an existing record
    (`RecordBuilder::from_record`) or from a SAM record (`RecordBuilder::from_sam_record`), with
    `set_aux` and `remove_aux`.
  * `RecordEditor`: replaces names (borrowed or owned), flags, core fields
    (`set_reference_id`, `set_alignment_start`, `set_mapping_quality`, `set_cigar`,
    `set_mate_reference_id`, `set_mate_alignment_start`, `set_template_length`,
    `set_sequence_and_quality_scores`, recomputing `bin`) and auxiliary fields, keeps a base
    range, and soft- or hard-clips alignments.
  * `RecordRef::{sequence_iter, sequence_base, alignment_end}`.
  * BAM to SAM record conversion: `RecordRef::to_sam_record(_into)` and `FormatSam` for
    `RecordRef` and `Record`; a record converts to SAM and back to the same bytes.
  * BAI and CSI indexes: build, read and write (the CSI type is `okazaki_csi::Index`).
  * `IndexedReader`: lazy `query(&Region)` with 1-based inclusive regions, `query_unmapped`,
    and sequential `read_record` and `records`.
  * SIMD kernels for 4-bit sequence packing, unpacking, slicing and GC counting.
  * Asynchronous BAM reader, writer (`async::WriterBuilder` with `set_compression_level` and
    `build_from_writer`) and indexed region queries on Tokio (feature `async`).
