# Native persistence library

The bridge factors a filtered chain complex with the OAT differential U-match algorithm. Julia supplies sorted cells and compressed boundary columns. Rust constructs the transpose, verifies grading and the chain condition in the selected field, and returns the birth/death cell pairing. Both sides retain ownership of their allocations.

The original `simplicial_oat_pairs` entry point uses Boolean coefficients. The additional `simplicial_oat_pairs_field_v1` entry point accepts signed integer coefficients parallel to the boundary indices. A prime modulus up to `2^31 - 1` selects a finite field, and modulus zero selects arbitrary-precision rational arithmetic. Repeated entries are added in the selected field.

The pinned oat_rust 0.2.0 crate corresponds to upstream commit `b4cd29e2bed2b21e19d67d559ba42d5d720e8e8d`. The build script checks the published crate checksum before removing its unconditional PyO3 dependency and two Python-specific imports/derives. Dependency versions and registry checksums are in Cargo.lock. The crate's LICENSE.md, DISCLAIMER.md and ATTRIBUTIONS.md accompany the binary distribution.

Developers can reproduce a native build from the repository root with Rust 1.91.1.

```sh
bash native/prepare-oat.sh
cargo test --manifest-path native/Cargo.toml --locked
cargo build --manifest-path native/Cargo.toml --locked --release
```

The output is native/target/release/libsimplicial_oat.so on Linux and native/target/release/libsimplicial_oat.dylib on macOS. To test a development build, set SIMPLICIAL_OAT_LIBRARY to the absolute library path before running the Julia suite.
