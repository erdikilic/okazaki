# Testing and correctness

## Correctness

The test suite checks output against values written out from the format
specifications, against small reference implementations inside the tests (a
FASTQ parser, a FASTA index builder, linear scans for region queries), against
`flate2` for gzip and BGZF, and through write-read round trips, including
truncated, corrupt and hostile input. The CRAM tests also run the hts-specs
CRAM conformance suite and the htscodecs codec test vectors when they are
available (see below).

Output is also cross-checked against other libraries (`noodles` for BGZF,
GZI, SAM, BAM, BAI, CSI, CRAM, CRAI, FASTA, VCF, BCF and tabix; `seq_io` for
FASTQ and FASTA) in a separate workspace that is not part of this repository,
which keeps those libraries out of the dependency graph.

Data handed to a callback during parallel gzip decoding is delivered before
the gzip CRC-32 and size are checked at the end of each member; when a read
returns an error, discard what it delivered.

## Test data

```sh
cargo test --workspace --all-features
```

Tests on real files run when these point to them, and are skipped otherwise:

| variable | file |
|---|---|
| `OKAZAKI_TEST_BAM` | a BAM file, decompressed and compared with `flate2`, read in parallel and sequentially, and converted to SAM records and back to the same bytes |
| `OKAZAKI_TEST_GZ` | a large `.fastq.gz`, for the ignored `profile_real_hg002_gz` timing test |
| `OKAZAKI_TEST_CRAM_BAM` | a BAM file, written as CRAM 3.0 and 3.1, decoded and compared with the BAM records, with the file sizes reported |
| `OKAZAKI_TEST_CRAM_REF` | the FASTA reference for `OKAZAKI_TEST_CRAM_BAM`; without it, or when it lacks a sequence of the BAM header, the CRAM files are written without a reference |
| `OKAZAKI_TEST_CRAM_SPECS` | the `test/cram` directory of the hts-specs repository: the CRAM conformance suite, decoded and compared with its SAM files and index queries; its SAM files are also written as CRAM and read back |
| `OKAZAKI_TEST_HTSCODECS` | the `tests` directory of an htscodecs checkout, whose precompressed CRAM codec streams are decoded and compared |
| `OKAZAKI_TEST_HTSCODECS_TOOLS` | a directory holding the htscodecs `rans4x8` and `rans4x16pr` tools, used to check that the CRAM rANS encoders write streams htscodecs decodes |

## Miri

`scripts/miri.sh` runs the unit tests that reach `unsafe` code under Miri, with the nightly
toolchain and its `miri` and `rust-src` components; CI runs it on every pull request, and
`scripts/miri.sh extended` weekly. Miri treats every target feature that is not enabled at
compile time as absent, so it checks the scalar and SSE2 kernels and the unchecked slicing of the
FASTQ scanner and the BAM and BCF decoders, not the AVX2, SSSE3 or NEON kernels. Tests that run
on a Rayon pool are only in the extended set, under Miri's Tree Borrows model
(`-Zmiri-tree-borrows`), because crossbeam-epoch, which Rayon uses, fails the default Stacked
Borrows model, and with `-Zmiri-ignore-leaks`, because the threads of a dropped pool outlive the
test.

## Seeded fuzz tests

The randomized tests of the parallel gzip decoder
(`crates/okazaki-bgzf/tests/parallel_gz_fuzz.rs`) and of compressed FASTQ
reading (`crates/okazaki-fastq/tests/gz_fuzz.rs`) compare every case with a
sequential `flate2` decoder. They run with fixed seeds by default; these
variables change them:

| variable | effect |
|---|---|
| `OKAZAKI_FUZZ_ITERS` | iterations per randomized scenario (default 10 for gzip and 8 for FASTQ; 3 and 4 in unoptimized builds) |
| `OKAZAKI_FUZZ_SEED` | base seed; the seed of a failing case is printed |
| `OKAZAKI_FUZZ_SCALE` | multiplier for the size of the generated data (default 1) |
| `OKAZAKI_FUZZ_HEAVY` | when set, also runs the gzip tests that take several seconds |
| `OKAZAKI_FUZZ_STORED_MIB` | size in MiB of the stored-block input of a heavy test (default 256) |
| `OKAZAKI_FUZZ_VERBOSE` | when set, prints each gzip case the parallel decoder declines |

The coverage-guided fuzz targets under `fuzz/` are described in
[CONTRIBUTING.md](../CONTRIBUTING.md#fuzzing).
