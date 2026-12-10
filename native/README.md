# Native persistence library

The bridge factors a general filtered chain complex with the OAT differential U-match algorithm over the Boolean field. Julia supplies sorted cells and compressed boundary columns. Rust constructs the transpose, verifies grading and the chain condition, and returns the birth/death cell pairing. Both sides retain ownership of their allocations. Repeated entries in a boundary cancel modulo two. Arbitrary integer filtration values are valid for explicit chains and directed filtrations.

The pinned oat_rust 0.2.0 crate corresponds to upstream commit `b4cd29e2bed2b21e19d67d559ba42d5d720e8e8d`. The build script checks the published crate checksum before removing its unconditional PyO3 dependency and two Python-specific imports/derives. Dependency versions and registry checksums are in Cargo.lock. The crate's LICENSE.md, DISCLAIMER.md and ATTRIBUTIONS.md accompany the binary distribution.

Developers can reproduce a native build from the repository root with Rust 1.91.1.

```sh
bash native/prepare-oat.sh
cargo test --manifest-path native/Cargo.toml --locked
cargo build --manifest-path native/Cargo.toml --locked --release
```

The output is native/target/release/libsimplicial_oat.so on Linux and native/target/release/libsimplicial_oat.dylib on macOS. To test a development build, set SIMPLICIAL_OAT_LIBRARY to the absolute library path before running the Julia suite.
