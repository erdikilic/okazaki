# Contributing to okazaki

Bug reports, questions and pull requests are welcome. Please follow the
[Code of Conduct](CODE_OF_CONDUCT.md), and report security issues privately
as [SECURITY.md](SECURITY.md) describes.

## Commit messages

Every commit subject follows the Conventional Commit format:

```text
<type>[(<scope>)][!]: <description>
```

The type is one of `build`, `chore`, `ci`, `docs`, `feat`, `fix`, `perf`,
`refactor`, `revert`, `style` or `test`; the optional scope is lower case,
usually the crate without its `okazaki-` prefix (`core`, `bgzf`, `csi`, `sam`,
`bam`, `cram`, `fastq`, `fasta`, `vcf`, or `okazaki` for the umbrella crate),
or an area such as `gz` or `fuzz`. For example:

```text
feat(bam): add CSI index reading
fix(fastq): reject a quality line shorter than its sequence
perf(gz)!: change the chunk size of parallel gzip decoding
```

A message is that subject line only: at most 72 characters, with no body,
and it says what the change does. It names no letter-number code such as
`A1`.

CI checks the message of every commit in a pull request with
`scripts/validate-commit-message.sh`. To run the same check on each commit
you make, point git at the repository's hooks once per clone:

```sh
git config core.hooksPath .githooks
```

## Before opening a pull request

```sh
cargo fmt --all -- --check
cargo +nightly fmt --all -- --check
cargo clippy --workspace --all-targets --all-features --locked -- -D warnings
cargo test --workspace --all-features --locked
RUSTDOCFLAGS="-D warnings" cargo doc --workspace --all-features --no-deps
```

`rustfmt.toml` uses some nightly-only options; format with
`cargo +nightly fmt --all`, and stable `cargo fmt` then agrees.

A change to decoded output must be intended and explained. A change to a hot
path comes with throughput measurements before and after, on the same
machine.

## Fuzzing

The [`fuzz/`](fuzz/) directory holds [cargo-fuzz](https://github.com/rust-fuzz/cargo-fuzz)
targets. It is not a workspace member and needs a nightly toolchain:

```sh
cargo install cargo-fuzz
cd fuzz
cargo +nightly fuzz list
cargo +nightly fuzz run bam_record -- -max_total_time=60
```

| Target        | Input                                                              |
| ------------- | ------------------------------------------------------------------ |
| `bam_record`  | one raw BAM record, and an uncompressed BAM stream                 |
| `sam_line`    | SAM header text, single SAM lines, and a SAM stream                |
| `fastq`       | FASTQ records and batches                                          |
| `fasta`       | FASTA records, `.fai` text, and region fetches                     |
| `bgzf_reader` | BGZF data, raw or generated from the input, single and multithread |
| `index`       | `.bai`, `.csi` and `.gzi` indexes, with a region query             |
| `parallel_gz` | gzip data, raw or generated, decoded by `parallel_gz` from a file  |
| `vcf`         | VCF header and records, and uncompressed BCF                       |
| `cram`        | CRAM files, decoded, written back and decoded again                |

A target fails only on a panic, a sanitizer report or a broken invariant (for
example, two readers disagreeing on the same input); returning an error is
expected. Crashing inputs are written to `fuzz/artifacts/<target>/`; reproduce
one with `cargo +nightly fuzz run <target> <file>`, and add it as a test in
the affected crate when fixing the defect.
