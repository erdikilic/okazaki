<div align="center">

![okazaki: a compressed file is decoded in parallel fragments and joined back in order](docs/figures/banner.svg)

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
okazaki = "0.1"
```

Or depend on one format, such as `okazaki-bam` or `okazaki-fastq`. BGZF uses
libdeflate by default; FASTQ, FASTA and gzip also build in pure Rust:

```toml
okazaki = { version = "0.1", default-features = false, features = ["fastq", "fasta", "zlib-rs"] }
```

## Documentation

The [API documentation](https://docs.rs/okazaki) describes every crate, with
examples, and `cargo doc --open` builds it locally. Runnable programs are in
[`crates/okazaki/examples`](crates/okazaki/examples), and how the code is
tested in [Testing](docs/testing.md).

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md).

## License

Licensed under the [Apache License 2.0](LICENSE).
