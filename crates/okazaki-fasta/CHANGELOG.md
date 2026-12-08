# Changelog

## 0.3.0 - 2026-12-08

### Added

  * `eof_block_missing()` and `set_require_eof_block()` on `IndexedReader` and
    `SharedReference`; `r#async::ReaderBuilder`.

### Changed

  * Breaking: BGZF input without the end-of-file marker block is read by default and reported by
    `eof_block_missing()`; `set_require_eof_block(true)` restores the error.

### Fixed

  * Gzip input decoded at about half speed.

## 0.2.0 - 2026-12-07

### Added

  * `dict` module for `.dict` sequence dictionaries (output as `samtools dict`).
  * `SharedReference`: thread-safe cached reference reads (plain or BGZF FASTA).

### Changed

  * `fai::Index::build` writes the same index as `samtools faidx`, and rejects input with no
    sequences as it does.
  * Breaking: `dict::Dictionary` and `dict::SequenceRecord` are `#[non_exhaustive]`; use
    their `new` constructors.

### Performance

  * Faster `Reader`, `fai::Index::build` and `Writer`.

## 0.1.1 - 2026-12-07

### Fixed

  * Async `Writer` flushes in order; compression detection on short input;
    `fai::Index::build` on FIFOs and other non-seekable input.

## 0.1.0 - 2026-12-02

Initial release.

### Added

  * FASTA reader (`Reader`) returning records with `head` and `sequence`, one at a time
    (`read_record`) or through `records`, which borrows the reader. `Reader::from_path` and
    `ReaderBuilder` (`set_require_eof_block`; `build_from_path`, `build_from_reader`) detect
    plain, BGZF and gzip input (concatenated members, zero padding), from streams as well.
  * FASTA writer with configurable line wrapping (`get_ref`, `get_mut`, `into_inner`,
    `finish`): `Writer::new`, `Writer::from_path`, and `WriterBuilder` (`set_line_width`;
    `build_from_path`, `build_from_writer`); `append_record` formats a record into a buffer.
  * `.fai` indexes (`fai::Index`): build, read and write.
  * `IndexedReader`: `query(&Region)` with 1-based inclusive regions on plain or
    BGZF-compressed FASTA; `Region::parse_with` resolves `samtools faidx`-style strings
    against the index names.
  * Asynchronous FASTA reader, writer and `async::WriterBuilder` on Tokio (feature `async`).
  * `libdeflate` (default) and `zlib-rs` features select the BGZF codec; without
    `libdeflate` the crate builds in pure Rust.

### Behaviour

  * BGZF input must end with the BGZF end-of-file marker block; a file without it, most likely
    truncated, fails with `UnexpectedEof` unless `ReaderBuilder::set_require_eof_block(false)`
    is set.
