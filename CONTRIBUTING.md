# Contributing

Use the exact toolchain in `rust-toolchain.toml`. Submit focused English
changes with tests for public behavior, especially boundary cases and input
ordering. Keep packaging and the lockfile reproducible.

```sh
cargo fmt --all -- --check
cargo clippy --all-targets --all-features --locked -- -D warnings
cargo test --all-features --locked
cargo test --no-default-features --locked
```

The compatibility job builds the pinned BEDTools reference and compares
stdout. New differential cases should name the expected semantics and use
small synthetic or redistributable fixtures. Report reference version and
dataset provenance with benchmark results. Do not commit generated large
datasets.
