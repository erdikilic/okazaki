# Changelog

## 0.3.0 - 2026-12-08

### Added

  * `BinningIndex::reference_metadata` default method.

### Changed

  * Breaking: with `default-features = false`, enable `libdeflate` or `zlib-rs`.

## 0.2.0 - 2026-12-07

### Changed

  * Depends on `okazaki-bgzf` 0.2. No other changes.

## 0.1.1 - 2026-12-07

### Fixed

  * Binning and index reading reject invalid `min_shift`/`depth`, overflowing coordinates and
    oversized counts.
  * `Indexer` stores references sparsely, so large reference IDs no longer allocate densely.

## 0.1.0 - 2026-12-02

Initial release.

### Added

  * `Index`: CSIv1 coordinate-sorted index; read (BGZF-compressed or plain), write, and chunk
    queries, including references longer than `2^29` bases.
  * `Indexer`: builds an `Index` from records in file order, deepening the bin hierarchy as
    record ends require (`Indexer::set_max_depth`); `Indexer::replace_end` lets writers end the
    last chunk at the start of the next block, as indexes built from files do.
  * `BinningIndex`: the query interface shared by CSI, BAI and tabix indexes, with `Chunk`,
    `merge_chunks` and `Metadata`.
  * `binning`: bin arithmetic (`reg2bin`, `reg2bins`, bin counts, coordinate limits).
