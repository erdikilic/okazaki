<div align="center">

**Fast, parallel BAM, CRAM, VCF, FASTQ and gzip I/O for Rust.**

[![crates.io](https://img.shields.io/crates/v/okazaki.svg)](https://crates.io/crates/okazaki)
[![docs.rs](https://img.shields.io/docsrs/okazaki)](https://docs.rs/okazaki)
[![License: Apache 2.0](https://img.shields.io/badge/license-Apache--2.0-blue.svg)](LICENSE)
![Rust](https://img.shields.io/badge/rust-2024%20edition-000000?logo=rust&logoColor=white)
![MSRV](https://img.shields.io/badge/MSRV-1.100-000000?logo=rust&logoColor=white)

</div>

okazaki reads and writes the file formats of sequencing data: BGZF and gzip,
SAM, BAM, CRAM, VCF, BCF, FASTQ and FASTA, with their indexes. It decodes and
encodes on every core, including plain single-member `.fastq.gz` files, and it
hands records out without copying them.

It is named after Okazaki fragments: a cell copies DNA in short pieces and joins
them into one strand, and okazaki decodes a compressed file the same way.

## Install

```toml
[dependencies]
okazaki = "0.3"
```

Or depend on one format, such as `okazaki-bam` or `okazaki-fastq`. BGZF uses
libdeflate (C) by default. Every format also builds in pure Rust with the
`zlib-rs` codec instead; with `default-features = false`, name one of the two
codecs:

```toml
okazaki = { version = "0.3", default-features = false, features = ["bam", "vcf", "fastq", "fasta", "zlib-rs"] }
```

The pure-Rust single-threaded readers and writers also build for
`wasm32-unknown-unknown`; threads, files and `async` are not available there.
See [Migration](docs/migration.md#webassembly-wasm32-unknown-unknown) for the
details and for the changes from 0.2.

## Documentation

The [API documentation](https://docs.rs/okazaki) describes every crate, with
examples, and `cargo doc --open` builds it locally. Runnable programs are in
[`crates/okazaki/examples`](crates/okazaki/examples), side-by-side examples for
switching from `rust-htslib`, `noodles`, `needletail`, `paraseq` and `seq_io`
are in [Migration](docs/migration.md), and how the code is tested in
[Testing](docs/testing.md).

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md).

## License

Licensed under the [Apache License 2.0](LICENSE).
