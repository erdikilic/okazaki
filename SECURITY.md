# Security policy

## Supported versions

okazaki is pre-1.0. Only the most recent release receives fixes.

## Reporting a vulnerability

Please report privately through GitHub's
[private vulnerability reporting](https://github.com/erdikilic/okazaki/security/advisories/new)
rather than opening a public issue.

Include the crate and version, the platform, the enabled features, and enough
detail to reproduce — ideally a minimal input file. You can expect an
acknowledgement within a week.

## Threat model

okazaki is a library that parses files. It opens no sockets and executes no
code from its input. The realistic exposure is **untrusted input files**:
sequencing data and indexes are routinely shared between labs and downloaded
from third parties.

In scope:

- Memory-safety faults, panics, hangs, or unbounded allocation triggered by a
  malformed or hostile input file of a supported format: BGZF, gzip, SAM, BAM,
  CRAM, VCF, BCF, FASTQ, FASTA, or a BAI, CSI, CRAI, tabix, FAI or GZI index.
- Wrong data returned as success: a corrupt input that decodes without an
  error to records different from its contents.
- Unsoundness in the SIMD kernels, or in any `unsafe` block, reachable through
  the public API.

Out of scope:

- Denial of service from large but well-formed inputs.
- Behaviour that the documentation describes, such as records delivered by
  parallel gzip decoding before the member's CRC-32 is checked (see below).

## Known characteristics

- **Parallel gzip decoding delivers data before it is verified.** A gzip
  member's CRC-32 and length are in its trailer, so records decoded in
  parallel reach the callback before the trailer is checked. A corrupt file
  then ends in an error; discard what that read delivered.
- **SIMD kernels are chosen at run time** from the features the CPU reports
  (AVX2, SSSE3 or SSE2 on x86-64, NEON on aarch64), with a scalar fallback.
