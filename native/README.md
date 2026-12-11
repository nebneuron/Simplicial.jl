# Native persistence library

Simplicial delegates homology and persistence to [`oat_rust` 0.2.0](https://crates.io/crates/oat_rust/0.2.0),
the Rust engine from the [Open Applied Topology (OAT) developers](https://openappliedtopology.github.io/).
The [project credits](../docs/src/credits.md) give
upstream attribution and citation details.

Simplicial distributes the bridge as a Julia artifact.
[`Artifacts.toml`](../Artifacts.toml) records the platform, archive SHA-256,
and unpacked content hash for each binary. The
[native release](https://github.com/nebneuron/Simplicial.jl/releases/tag/oat-native-0.2.0)
contains archives for Intel and Apple Silicon macOS and for x86-64 and ARM64
Linux with glibc, along with the corresponding source archive.

## Julia and Rust interface

The bridge factors a filtered chain complex with the OAT differential
U-match algorithm. Julia supplies sorted cells and compressed boundary
columns. Rust constructs the transpose, checks the grading and the chain
condition in the selected field, and returns the birth/death cell pairing.
Both sides retain ownership of their allocations.

`simplicial_oat_pairs` uses Boolean coefficients. The
`simplicial_oat_pairs_field_v1` entry point accepts signed integer coefficients
parallel to the boundary indices. A prime modulus up to `2^31 - 1` chooses a
finite field, and modulus zero selects arbitrary-precision rational arithmetic.
Repeated entries add in the selected field. See the
[coefficient field guide](../docs/src/man/homology.md) for the Julia interface.

## Build and test from a checkout

The checkout build uses Rust 1.91.1. From the repository root, run

```sh
bash native/prepare-oat.sh
cargo test --manifest-path native/Cargo.toml --locked
cargo build --manifest-path native/Cargo.toml --locked --release
```

`prepare-oat.sh` checks the published checksum of `oat_rust` 0.2.0, which
corresponds to [upstream commit `b4cd29e`](https://github.com/OpenAppliedTopology/oat_rust/commit/b4cd29e2bed2b21e19d67d559ba42d5d720e8e8d).
It then applies [`oat-python-free.patch`](oat-python-free.patch) to remove
the crate's Python bindings and PyO3 dependency. `Cargo.lock` pins the
remaining dependency versions and registry checksums.

The shared library is in `native/target/release`. To test the locally built
library, run

```sh
julia --project=. -e '
    using Libdl, Pkg
    ENV["SIMPLICIAL_OAT_LIBRARY"] = abspath("native", "target", "release", "libsimplicial_oat." * Libdl.dlext)
    Pkg.instantiate()
    Pkg.test()
'
```

## Release builds and source archive

The [artifact build workflow](../.github/workflows/oat-build.yml) builds and
audits the Linux binaries with BinaryBuilder and builds the macOS binaries
with Cargo on native runners. The macOS jobs also test Julia against each
local build before packaging it. Binary archives include project, upstream,
Rust standard library, and dependency license notices.

The corresponding `SimplicialOAT-source-0.2.0.tar.gz` from the native release
includes the patched upstream source and vendored Cargo dependencies. To
build without network access after extracting it, run the following from the
directory containing `native/` with the Rust toolchain already installed.

```sh
cd native
cargo build --locked --offline --release
cargo test --locked --offline
```
