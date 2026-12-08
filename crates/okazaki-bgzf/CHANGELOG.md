# Changelog

## 0.3.0 - 2026-12-08

### Added

  * `EofBlockStatus`, `eof_block_missing()` and `eof_block_status()` on the readers.

### Changed

  * Breaking: input without the BGZF end-of-file marker block is read by default and reported by
    `eof_block_missing()`, as htslib does; `set_require_eof_block(true)` restores the error.
  * Breaking: thread-spawning builders and constructors return `io::Result`.
  * Breaking: no feature selects a codec implicitly; enable `libdeflate` or `zlib-rs`. Levels
    10–12 need `libdeflate`.
  * Deprecated: `Reader::eof_block_seen`; use `eof_block_missing()`.
  * `gz::Reader` decodes with `sirocco`: single-thread gzip is about 25% faster.
  * A malformed gzip header byte is `InvalidData` as soon as it is read.

### Fixed

  * Gzip decoding with only the `gz` feature ran at about half speed.
  * A multithreaded reader repeats the error that stopped it instead of a generic one.
  * A thread-spawn failure no longer waits on a blocked input reader.

## 0.2.0 - 2026-12-07

### Added

  * `gzi::IndexedReader`: `Read`, `BufRead` and `Seek` over BGZF with a `.gzi` index.
  * `parallel_gz::DeliveryMode::Auto` and `ParallelGzConfig::set_redecode_threshold`.
  * `gz::ThreadedReader` implements `BufRead`.

### Changed

  * `parallel_gz` defaults to `DeliveryMode::Auto`: it samples the first 64 KiB and picks
    `Redecode` or `Resolve`. It runs in parallel from 2 threads (was 3).
  * With `Redecode`, `symbol_memory_bytes` also bounds the output of delivered chunks.
  * `gzi::Index::build` skips empty blocks, so indexes match `bgzip -i`.
  * `gz::Reader` reports corrupt data and CRC/size mismatches as `InvalidData`.

### Performance

  * Faster parallel gzip decoding, and faster BGZF reading and writing.

## 0.1.1 - 2026-12-07

### Changed

  * Stricter BGZF header checks (gzip flags, `BC` subfield, `BSIZE`/`ISIZE`).
  * `set_blocks_per_batch` clamps to `1..=4096`.

### Fixed

  * Positioned reader deadlock on early stop or error, and `EINTR` livelock.
  * `MultithreadedWriter` reports errors on flush and drop, and allocates batches as they fill.
  * `parallel_gz`: memory stays bounded on highly compressible input; concurrency fixes.

## 0.1.0 - 2026-12-02

Initial release.

### Added

  * Single-threaded BGZF reader with virtual-position seeking (`Reader`), and writer reporting
    the virtual position of the next byte (`Writer::virtual_position`).
    `Reader::eof_block_seen` tells whether the stream ended with the end-of-file marker.
  * Multithreaded BGZF reader (streaming and batch interfaces) and multithreaded writer.
    `ReaderBuilder` builds them with `build_from_reader` and `build_from_path` (streaming) or
    `build_batch_reader` and `build_batch_reader_from_path` (batches); `WriterBuilder` with
    `build_from_writer` and `build_from_path`.
  * Positioned reads: multithreaded readers read a regular `File` without an I/O thread, with
    `pread` on Unix and `seek_read` on Windows (other platforms and other inputs stream). Each
    inflate job reads its own byte range and locates the BGZF blocks in it; the reader confirms
    the block boundaries in stream order, so data, block metadata and errors are those of
    sequential reading. `ReaderBuilder::set_positioned_reads(false)` keeps streaming reads, and
    `BatchReader::uses_positioned_reads` reports the engine in use.
  * Batch scanners (`BatchScanner`): `ReaderBuilder::set_batch_scanner` and
    `BatchReader::set_batch_scanner` run a function on each inflated batch on the thread that
    inflated it; `InflatedBatch::scan_marks` and `OwnedBatch::scan_marks` return its output as
    hints for the consumer. A panicking scanner fails its batch with an error.
  * `AnyWriter`: uncompressed, single-threaded or multithreaded BGZF output chosen at run time,
    with `finish`; the output type of the BAM, VCF and BCF writer builders.
  * `encode_block` and `encode_blocks` compress buffers into BGZF blocks on any thread;
    `Writer::write_compressed_blocks` and `MultithreadedWriter::write_compressed_blocks` append
    such blocks to a stream in order, after checking their framing.
  * `.gzi` block index (`gzi::Index`): build, read, write, and seek to uncompressed offsets.
  * Decoding of concatenated gzip members (plain gzip and BGZF, zero padding after the last
    member) from any `BufRead`, on the calling thread (`gz::Reader`) or a dedicated one
    (`gz::ThreadedReader`) (feature `gz`).
  * Parallel decompression of seekable plain gzip files (`parallel_gz`, feature
    `parallel-gz`): chunks are decoded speculatively on a `rayon::ThreadPool` and confirmed in
    stream order, including multi-member files and the fixed-Huffman streams that zlib-ng and
    zlib-rs write at level 1. `parallel_gz::Reader` exposes it through `io::Read` and falls back
    to sequential decoding when the parallel decoder declines a file.
  * `parallel_gz::ParallelGzConfig` with `set_*` methods and getters, and a streaming interface
    (`decompress_file_parallel_streaming`, `ParallelGzSink`) that hands each chunk's state to
    the caller in order.
  * `parallel_gz::DeliveryMode`, set with `ParallelGzConfig::set_delivery_mode`: `Resolve`, the
    default, decodes each chunk once and resolves its references to the preceding output when
    it is delivered; `Redecode`, opt-in, decodes each chunk a second time once the preceding
    output is known, which lowers memory traffic and helps on highly compressed input at high
    thread counts.
  * Asynchronous BGZF reader with virtual-position seeking, and writer, on Tokio (feature
    `async`).
  * DEFLATE backends: libdeflate (default) or pure-Rust zlib-rs (feature `zlib-rs`); a build
    without either fails with one error naming the features. `--no-default-features --features
    zlib-rs` builds without C code.
  * `rayon` re-exported (feature `rayon`); multithreaded readers report the pool they run on.

### Behaviour

  * All BGZF readers fail with `UnexpectedEof` when the input ends after a block holding data
    instead of the end-of-file marker block, which is how a file cut short at a block boundary
    looks. Empty input is accepted. `set_require_eof_block(false)` (on `Reader`,
    `async::Reader` and `ReaderBuilder`) reads streams written without the marker.
  * `Writer` and `MultithreadedWriter` dropped without `finish` after a failed write, or while
    the thread is panicking, do not write the end-of-file marker, so incomplete output reads as
    truncated.
