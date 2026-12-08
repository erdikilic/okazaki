#!/bin/sh
# Runs the unsafe code of okazaki under Miri (nightly, components `miri` and `rust-src`).
#
#   scripts/miri.sh             the set run by CI on every pull request
#   scripts/miri.sh extended    adds the tests that run on a Rayon pool (weekly in CI)
#
# MIRI_CARGO replaces `cargo +nightly`, for example to run it through a wrapper script.
#
# Miri reports every target feature that is not enabled at compile time as absent, so these runs
# cover the scalar and SSE2 kernels, the unchecked slicing of the FASTQ scanner and the BCF and
# BAM decoding, but not the AVX2, SSSE3 or NEON kernels.
#
# Tests that run on a Rayon pool are left out of the default set: crossbeam-epoch, which Rayon
# uses, fails Miri's default Stacked Borrows model. The extended set runs them under Tree Borrows
# (`-Zmiri-tree-borrows`), which accepts crossbeam-epoch, and with `-Zmiri-ignore-leaks`, because
# the worker threads of a dropped pool and their crossbeam-epoch entries outlive the test.
set -eu

cargo=${MIRI_CARGO:-cargo +nightly}
flags=${MIRIFLAGS:--Zmiri-disable-isolation}
codec="--no-default-features --features zlib-rs"

run() {
    echo "+ MIRIFLAGS=\"$MIRIFLAGS\" $cargo miri test $*"
    # shellcheck disable=SC2086
    $cargo miri test "$@"
}

export MIRIFLAGS="$flags"
run -p okazaki-core --lib
run -p okazaki-seq --lib
# shellcheck disable=SC2086
run -p okazaki-fastq $codec --lib -- scan:: record:: simd::
# shellcheck disable=SC2086
run -p okazaki-bam $codec --lib -- simd::
# shellcheck disable=SC2086
run -p okazaki-vcf $codec --lib -- bcf::record_ref:: bcf::tests::

if [ "${1:-}" = extended ]; then
    export MIRIFLAGS="$flags -Zmiri-tree-borrows -Zmiri-ignore-leaks"
    # shellcheck disable=SC2086
    run -p okazaki-fastq $codec --lib -- parallel::plain::tests::positioned_plain_reports_parse_errors
    # The rANS tests take more than 40 minutes under Miri.
    export MIRIFLAGS="$flags"
    # shellcheck disable=SC2086
    run -p okazaki-cram $codec --lib -- rans4x8
fi
