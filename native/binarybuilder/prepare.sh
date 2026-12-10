#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
bash native/prepare-oat.sh
bash native/collect-notices.sh
mkdir -p native/binarybuilder/bundled/native
rsync -a --exclude=target --exclude=binarybuilder native/ native/binarybuilder/bundled/native/
mkdir -p native/binarybuilder/bundled/native/rust-notices
cp LICENSE.md native/binarybuilder/bundled/native/rust-notices/SIMPLICIAL-LICENSE.md
sysroot=$(rustc --print sysroot)
cp "$sysroot/share/doc/rust/COPYRIGHT-library.html" native/binarybuilder/bundled/native/rust-notices/
mkdir -p native/binarybuilder/bundled/native/.cargo
cargo vendor --locked --manifest-path native/binarybuilder/bundled/native/Cargo.toml native/binarybuilder/bundled/native/dependencies > /dev/null
cat > native/binarybuilder/bundled/native/.cargo/config.toml <<'CONFIG'
[source.crates-io]
replace-with = "vendored-sources"
[source.vendored-sources]
directory = "dependencies"
CONFIG
