# Migration guide

Short, side-by-side examples for switching to `okazaki` from `rust-htslib`, `noodles`,
`needletail`, `paraseq`, or `seq_io`, and the changes to make when upgrading from okazaki 0.2.
The Rust examples in this guide are compiled as doctests of the `okazaki` crate, and
`crates/okazaki/tests/migration.rs` runs each of them on small test files.

## Feature selection

The default `okazaki` crate enables `bgzf`, `sam`, `bam`, `fastq`, `fasta`, `seq`, `fastx`,
`parallel-gz`, `libdeflate` and `rayon`. Optional features include `vcf`, `cram`, `gz`, `zstd`,
`async`, `serde`, `ndarray` and `zlib-rs`.

Every format that uses BGZF needs exactly one DEFLATE codec feature:

- `libdeflate` (default): the libdeflate C library, the fastest codec; compression levels 0 to 12.
- `zlib-rs`: pure Rust; compression levels 0 to 9.

With `default-features = false`, enable one of them. Without a codec the build stops with an
error that names both features. For a pure-Rust build with no C toolchain:

```toml
[dependencies]
okazaki = { version = "0.3", default-features = false, features = ["bam", "vcf", "fastx", "zlib-rs"] }
```

The same rule applies to the component crates `okazaki-bgzf`, `okazaki-csi`, `okazaki-bam`,
`okazaki-vcf`, `okazaki-cram`, `okazaki-fasta` and `okazaki-fastq`:

```toml
[dependencies]
okazaki-bam = { version = "0.3", default-features = false, features = ["zlib-rs"] }
```

`rayon` enables the parallel readers, writers and processing APIs of `sam` and `vcf`, and the
[`rayon`](https://docs.rs/rayon) re-export. `bam`, `fastq`, `fastx` and `cram` (which implies
`bam`) always use Rayon and turn it on. `fastx` implies `bam`, so `fastx::open` reads uBAM in
every build with `fastx`.

### WebAssembly (`wasm32-unknown-unknown`)

The pure-Rust feature sets build for `wasm32-unknown-unknown`, for example
`default-features = false, features = ["sam", "vcf", "seq", "serde", "zlib-rs"]`, which does not
depend on Rayon. On that target:

- The single-threaded readers and writers work over any `Read` or `Write`, such as a `&[u8]` or a
  `Vec<u8>`. The target has no file system, so `from_path` and `build_from_path` return an error.
- The target cannot start threads. Multithreaded builders and constructors (`set_worker_count`,
  `bgzf::MultithreadedReader`, `bgzf::MultithreadedWriter`) and the parallel APIs (`par_*`,
  `ParallelReader`, `process_parallel`) return an error there; use the single-threaded types.
- `async` is not supported: Tokio's file system support does not build for wasm32.
- `zstd` and `libdeflate` are C libraries and are not supported.

## Upgrading from 0.2

- **Thread-spawning builders return `io::Result`.** `bgzf::ReaderBuilder::build_from_reader`,
  `build_batch_reader`, `bgzf::WriterBuilder::build_from_writer`,
  `bam::ReaderBuilder::build_from_reader`, and the constructors `bgzf::MultithreadedReader::new`,
  `with_worker_count`, `bgzf::BatchReader::new`, `with_worker_count`,
  `bgzf::MultithreadedWriter::new` and `with_worker_count` return an error when the OS refuses to
  start a thread, instead of panicking. Add `?`.
- **An explicit codec with `default-features = false`.** `okazaki-csi`, `okazaki-bam`,
  `okazaki-vcf`, `okazaki-cram` and `okazaki-fastq` with `default-features = false` need
  `features = ["zlib-rs"]` (or `"libdeflate"`). In 0.2 they compiled libdeflate (or zlib-rs, for
  `okazaki-fastq`) in without asking.
- **The umbrella crate never picks a codec.** `okazaki = { default-features = false, features =
  ["bam"] }` used libdeflate in 0.2; in 0.3 it needs `"libdeflate"` or `"zlib-rs"` in the list.
- **The umbrella `rayon` feature.** The umbrella `sam` and `vcf` features no longer turn on the
  parallel APIs of their crates. With `default-features = false`, those APIs,
  `bgzf::ReaderBuilder::set_rayon_pool` and the `okazaki::rayon` re-export need `"rayon"` in the
  feature list.
- **`okazaki-sam` without `rayon` through other crates.** `okazaki-bam` and `okazaki-fastq` no
  longer turn on `okazaki-sam/rayon`. Code that used its parallel APIs (such as
  `Reader::par_for_each_chunk`) through them depends on `okazaki-sam` with its default features.
- **`okazaki-bgzf`'s `parallel-gz` feature** no longer selects the `zlib-rs` codec.
- **`flate2` 1.1.10 or later.** The workspace (`okazaki-vcf`, `okazaki-fastq`, `okazaki-cram`)
  builds `flate2` with `runtime_detection`, which appeared in 1.1.10; run `cargo update -p flate2`
  if an older one is locked.
- **BGZF input without the end-of-file marker block is read.** 0.2 returned `UnexpectedEof`; 0.3
  reads such a file, as htslib does with the warning "EOF marker is absent", and reports it:
  `eof_block_missing()` on the readers (`eof_block_status()` on the parallel readers, an
  `eof_block_missing` field in the uBAM counts and `FastxStats`, a status given with
  `fastx::ReaderBuilder::set_eof_block_status` for `process_parallel`).
  `set_require_eof_block(true)` on the builder or reader restores the 0.2 error (for async FASTQ
  and FASTA through `fastq::r#async::ReaderBuilder` and `fasta::r#async::ReaderBuilder`). This
  covers the `bgzf`, `bam`, `vcf`/`bcf`, `fastq` and `fasta` readers and `AlignmentReader`;
  indexed readers check the last 28 bytes when they open a file.
- **`bam::RecordEditor` applies tag edits in call order.** In 0.2 the last edit per tag won:
  `.remove_aux(X).set_aux(X, v)` now appends `X` at the end, and
  `.set_aux(X, v).slice_aux_array(X, ..)` slices `v`. Setting a repeated tag replaces its first
  copy and removes the others. Order the calls as the result should be built.
- **`AlignmentReader::from_path("-")` and `alignment::open("-")` read standard input.** Open a
  file named `-` as `./-`.
- **Gzip or BGZF alignment input that is not BAM is read as SAM**, as htslib detects it; 0.2 read
  it as BAM and failed. Match on `reader.format()` if the format matters.
- **`AlignmentFormat` is `#[non_exhaustive]`.** Add a `_` arm to `match` statements over it.
- **`bgzf::Reader::eof_block_seen` and `vcf::bcf::BcfGenotype::is_missing` are deprecated** (a
  warning, an error under `-D warnings`). Use `eof_block_missing()` instead of `eof_block_seen()`,
  and `is_all_missing()` (for the 0.2 meaning) or `is_any_missing()` instead of `is_missing()`.
- **VCF and BCF indexed `query` takes a region or a region string** (`impl TryIntoRegion`).
  `query(&region)` still works; `query(&"chr1:1-1000".parse()?)` no longer infers its type: write
  `query("chr1:1-1000")`.
- **Gzip error kinds.** Bytes after the last gzip member that cannot start a member (such as
  `1f 8c`) are `InvalidData`; only the start of a valid gzip header cut short is
  `UnexpectedEof`.
- **`okazaki-fastq` writes BGZF for `.gz`.** `fastq::WriterBuilder::build_from_path` and
  `fastq::Writer::from_path` write BGZF, which is valid gzip, for `.gz` names, as `fastx::create`
  does. Set `Compression::Gzip` for single-member gzip.

## Quick one-line front door

- **FASTA / FASTQ / uBAM:** `okazaki::fastx::open(path)?`, `fastx::open_paired(r1, r2)?`,
  `fastx::open_interleaved(path)?`, `fastx::open_multi([..])?`, `fastx::create(path)?`,
  `fastx::stats(path)?`, `fastx::par_map(path, threads, |rec| ...)?`, and
  `fastx::process_parallel(path, threads, proc)?`.
- **SAM / BAM / uBAM / CRAM:** `okazaki::alignment::open(path)?`,
  `okazaki::AlignmentIndexedReader::from_path(path)?` (`.query("chr1:1-1000")`, `.query_intervals`,
  `.query_unmapped()`, `.count(..)`, `.idxstats()`), typed tags `rec.tag::<f32>("rq")`,
  `TagPredicate::tag("rq").ge(0.99)`, `bam::bam_to_fastq`, `bam::fastq_to_ubam`, `bam::copy_tags`,
  and `bam::split_by_tag`.
- **VCF / BCF:** `okazaki::vcf::open(path)?.with_samples(&["s1", "s2"])?` (INFO is kept as
  with `bcftools view -I -s`; `vcf::VariantReaderBuilder::set_update_ac_an` recomputes AC/AN as
  `bcftools view -s` does), `okazaki::vcf::VariantIndexedReader::open(path)?.query(&region)?`
  (a lazy iterator), `vcf::GenotypeMatrix::builder()` (flat `Vec`, plus optional `ndarray`
  views), `bcf::Writer::write_record_ref`, and `bcf::RecordEditor` (keys checked against the
  header; write a sample subset under a header from `Header::subset_samples`).

### Any FASTA or FASTQ file

```rust
fn total_bases(path: &std::path::Path) -> std::io::Result<usize> {
    let mut bases = 0;
    for record in okazaki::fastx::open(path)? {
        bases += record?.seq().len();
    }
    Ok(bases)
}
```

## From `rust-htslib`

| Task | `rust-htslib` | `okazaki` |
|---|---|---|
| Sequential BAM read | `bam::Reader::from_path(p)?` + `read(&mut rec)` | `okazaki::bam::Reader::from_path(p)?` + `read_header()?` + `records()` |
| Multithreaded BAM read | `reader.set_threads(n)?` | `bam::ReaderBuilder::new().set_worker_count(n).build_from_path(p)?` |
| Parallel record loop | manual chunking (`Record` is `!Send` pitfalls) | `reader.into_par_for_each_zero_copy(\|batch\| ...)` |
| Indexed region query | `bam::IndexedReader::from_path(p)?` + `fetch("chr1:1-1000")` | `bam::IndexedReader::from_path(p)?` + `read_header()?` + `query(&"chr1:1-1000".parse()?)`, or `okazaki::AlignmentIndexedReader::from_path(p)?.query("chr1:1-1000")` |
| Base modifications (`MM`/`ML`) | `rec.base_modifications()` | `rec.base_modifications()` (`okazaki::sam::base_mods`) |
| Pileup | `reader.pileup()` | `okazaki::bam::Pileup::new(...)` |
| BCF zero-copy scan | `bcf::Reader::from_path(p)?` | `okazaki::vcf::bcf::Reader::from_path(p)?` + `read_record_ref()` / `bcf::ParallelReader` |

### BAM parallel scan (replacing `rust-htslib::bam::Reader`)

```rust
use std::num::NonZeroUsize;
use std::sync::atomic::{AtomicU64, Ordering};

use okazaki::bam::ReaderBuilder;

fn count_mapped(path: &std::path::Path) -> std::io::Result<u64> {
    let mut reader = ReaderBuilder::new()
        .set_worker_count(NonZeroUsize::new(8).unwrap())
        .build_from_path(path)?;
    reader.read_header()?;
    let mapped = AtomicU64::new(0);
    reader.into_par_for_each_zero_copy(|batch| {
        let mut local = 0u64;
        for rec in batch.iter() {
            if !rec.flags().is_unmapped() && rec.mapping_quality().is_some_and(|q| q >= 30) {
                local += 1;
            }
        }
        mapped.fetch_add(local, Ordering::Relaxed);
        Ok(())
    })?;
    Ok(mapped.into_inner())
}
```

### BAM indexed region query

```rust
use okazaki::bam::IndexedReader;
use okazaki::core::Region;

fn count_region(path: &std::path::Path, spec: &str) -> std::io::Result<usize> {
    let mut reader = IndexedReader::from_path(path)?;
    reader.read_header()?;
    let region: Region = spec.parse()?;
    let mut count = 0usize;
    for rec in reader.query(&region)? {
        let _rec = rec?;
        count += 1;
    }
    Ok(count)
}
```

## From `noodles`

| Task | `noodles` | `okazaki` |
|---|---|---|
| SAM / BAM / CRAM auto-detect | `noodles_util::alignment::io::reader::Builder` (boxed trait dispatch) | `okazaki::AlignmentReader::from_path(p)?` (enum dispatch) |
| Parallel BGZF read/write | `noodles_bgzf::MultithreadedReader` / `MultithreadedWriter` | `okazaki::bgzf::ReaderBuilder` / `WriterBuilder` |
| Indexed VCF/BCF query | separate `noodles_vcf` + `noodles_bcf` + `noodles_tabix` + `noodles_csi` | `okazaki::vcf::IndexedReader` / `okazaki::vcf::bcf::IndexedReader` (`.tbi` & `.csi`) |
| CRAM 3.0 / 3.1 parallel | single-threaded `noodles_cram` | `okazaki::cram::MultithreadedReader` / `MultithreadedWriter` |
| Parallel plain `.fastq.gz` | single-threaded gzip | `okazaki::fastq::ParallelReader::from_path(p)?` (`parallel_gz` auto mode) |

### Format-agnostic SAM / BAM / CRAM reading

`AlignmentReader::from_path` reads the header; `header()` returns it.

```rust
use okazaki::AlignmentReader;

fn scan_any_alignment(path: &std::path::Path) -> std::io::Result<u64> {
    let mut reader = AlignmentReader::from_path(path)?;
    let _header = reader.header();
    let mut count = 0u64;
    for rec in reader.records() {
        let _rec = rec?;
        count += 1;
    }
    Ok(count)
}
```

## From `needletail`, `paraseq`, or `seq_io`

| Task | `needletail` / `paraseq` / `seq_io` | `okazaki` |
|---|---|---|
| Sequential FASTA or FASTQ (plain / `.gz` / `.bgz` / `.zst`) | `needletail::parse_fastx_file(p)?` | `okazaki::fastx::open(p)?` |
| Sequential FASTQ only | `seq_io::fastq::Reader::from_path(p)?` | `okazaki::fastq::Reader::from_path(p)?` |
| Parallel FASTQ (incl. plain `.fastq.gz`) | `paraseq::fastq::Reader` + `ParallelProcessor` trait | `okazaki::fastq::ParallelReader::from_path(p)?.par_for_each_batch(\|b\| ...)` |
| Paired-end parallel FASTQ | `paraseq` paired reader | `okazaki::fastq::PairedReader::from_paths(r1, r2)?.par_for_each_batch(\|b\| ...)` |
| Ordered parallel filter & compress | custom channel reordering | `ParallelReader::from_path(p)?.par_transform(...)` |
| Indexed FASTA region fetch | `needletail` (not supported) / `noodles-fasta` | `okazaki::fasta::IndexedReader::from_path(p)?` |

### Parallel FASTQ QC scan (plain, `.fastq.bgz`, `.fastq.gz`, or `.fastq.zst`)

```rust
use std::sync::atomic::{AtomicU64, Ordering};

use okazaki::fastq::ParallelReader;

fn fastq_gc(path: &std::path::Path) -> std::io::Result<(u64, u64)> {
    let bases = AtomicU64::new(0);
    let gc = AtomicU64::new(0);
    ParallelReader::from_path(path)?.par_for_each_batch(|batch| {
        let (mut lb, mut lg) = (0u64, 0u64);
        for rec in batch.iter() {
            lb += rec.len() as u64;
            lg += rec.gc_count() as u64;
        }
        bases.fetch_add(lb, Ordering::Relaxed);
        gc.fetch_add(lg, Ordering::Relaxed);
        Ok(())
    })?;
    Ok((bases.into_inner(), gc.into_inner()))
}
```

### Paired-end parallel FASTQ with mate-name checking

```rust
use std::sync::atomic::{AtomicU64, Ordering};

use okazaki::fastq::PairedReader;

fn count_pairs(r1: &std::path::Path, r2: &std::path::Path) -> std::io::Result<u64> {
    let pairs = AtomicU64::new(0);
    PairedReader::from_paths(r1, r2)?
        .check_names(true)
        .par_for_each_batch(|batch| {
            pairs.fetch_add(batch.len() as u64, Ordering::Relaxed);
            Ok(())
        })?;
    Ok(pairs.into_inner())
}
```

## Error handling notes

- Every builder or constructor that starts threads returns `io::Result` and reports a refused
  thread as an error with the name of the thread. The input reader or output writer given to it
  is dropped without being read or written, and the threads that did start are stopped first. A
  file created by `build_from_path` before the error is left empty.
- Parallel gzip decoding streams decoded output before verifying the member CRC-32 and ISIZE
  trailer at member end; discard delivered output if the read returns an error.
