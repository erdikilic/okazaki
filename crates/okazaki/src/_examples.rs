//! The programs of the `examples` directory of the repository.
//!
//! Each program reads its input paths from the command line; run one in a checkout with
//! `cargo run --release --example <name> -- <arguments>`, adding `--features` for the programs
//! that need a feature outside the defaults. This module exists only in the documentation.

#![cfg_attr(feature = "bam", doc = "\n# `bam_filter`\n\n```no_run")]
#![cfg_attr(feature = "bam", doc = include_str!("../examples/bam_filter.rs"))]
#![cfg_attr(feature = "bam", doc = "```")]
#![cfg_attr(feature = "bam", doc = "\n# `bam_region`\n\n```no_run")]
#![cfg_attr(feature = "bam", doc = include_str!("../examples/bam_region.rs"))]
#![cfg_attr(feature = "bam", doc = "```")]
#![cfg_attr(
    all(feature = "async", feature = "bam"),
    doc = "\n# `async_bam_count`\n\n```no_run"
)]
#![cfg_attr(
    all(feature = "async", feature = "bam"),
    doc = include_str!("../examples/async_bam_count.rs")
)]
#![cfg_attr(all(feature = "async", feature = "bam"), doc = "```")]
#![cfg_attr(feature = "bgzf", doc = "\n# `bgzf_compress`\n\n```no_run")]
#![cfg_attr(feature = "bgzf", doc = include_str!("../examples/bgzf_compress.rs"))]
#![cfg_attr(feature = "bgzf", doc = "```")]
#![cfg_attr(feature = "fastq", doc = "\n# `fastq_count`\n\n```no_run")]
#![cfg_attr(feature = "fastq", doc = include_str!("../examples/fastq_count.rs"))]
#![cfg_attr(feature = "fastq", doc = "```")]
#![cfg_attr(feature = "fastq", doc = "\n# `fastq_filter`\n\n```no_run")]
#![cfg_attr(feature = "fastq", doc = include_str!("../examples/fastq_filter.rs"))]
#![cfg_attr(feature = "fastq", doc = "```")]
#![cfg_attr(feature = "fastq", doc = "\n# `paired_count`\n\n```no_run")]
#![cfg_attr(feature = "fastq", doc = include_str!("../examples/paired_count.rs"))]
#![cfg_attr(feature = "fastq", doc = "```")]
#![cfg_attr(feature = "vcf", doc = "\n# `vcf_to_bcf`\n\n```no_run")]
#![cfg_attr(feature = "vcf", doc = include_str!("../examples/vcf_to_bcf.rs"))]
#![cfg_attr(feature = "vcf", doc = "```")]
