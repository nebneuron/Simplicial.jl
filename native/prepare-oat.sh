#!/usr/bin/env bash
# Prepare the pinned native build dependency. End users receive the built artifact.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p vendor
stage=$(mktemp -d vendor/.prepare-XXXXXX)
trap 'rm -rf "$stage"' EXIT
archive=oat_rust-0.2.0.crate
curl --fail --silent --show-error --location --retry 3 "https://static.crates.io/crates/oat_rust/$archive" -o "$stage/$archive"
(cd "$stage" && echo "7c76c913c34075118ecf64a9e9d48a03a58cbcb6ec098dcfc352ee2406f83b9e  $archive" | shasum -a 256 -c -)
tar -xzf "$stage/$archive" -C "$stage"
(cd "$stage/oat_rust-0.2.0" && patch -p1 < ../../../oat-python-free.patch)
rm -rf vendor/oat_rust
mv "$stage/oat_rust-0.2.0" vendor/oat_rust
