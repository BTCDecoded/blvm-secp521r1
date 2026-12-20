# Contributing to blvm-secp521r1

Thank you for your interest in contributing. For comprehensive guidelines, see the [BLVM Documentation](https://docs.btcdecoded.org/blvm/development/contributing.html).

## Development Setup

```bash
cargo test --all-targets
cargo test --doc
cargo test --release --all-targets
cargo fmt --all -- --check
cargo clippy --all-targets -- -D warnings
cargo bench --profile release --bench crypto_ops
```

`tests/differential.rs` calls `python3` and `tests/data/hashstone_oracle.py`.
Dudect stays ignored unless `--include-ignored` is passed.

Timing tests stay ignored in ordinary `cargo test`. On an isolated CPU:

```bash
taskset -c 0 cargo test --release --test ct_timing -- \
    --test-threads=1 --include-ignored --nocapture
```

Report security issues to security@thebitcoincommons.org.
