## Summary

<!-- What this changes and why. Link the issue if there is one. -->

## Checklist

- [ ] `cargo fmt --all -- --check` and `cargo +nightly fmt --all -- --check`
- [ ] `cargo clippy --workspace --all-targets --all-features --locked -- -D warnings`
- [ ] `cargo test --workspace --all-features --locked`
- [ ] Every commit message is a Conventional Commit subject of at most 72 characters, with no body (see `CONTRIBUTING.md`)
- [ ] Decoded output is unchanged, or the change is intended and explained
- [ ] A change to a hot path is measured before and after on the same machine
