#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p notices-extra
fetch() {
    local url="$1" file="$2" digest="$3"
    curl --fail --silent --show-error --location --retry 3 "$url" -o "notices-extra/$file"
    (cd notices-extra && printf '%s  %s\n' "$digest" "$file" | shasum -a 256 -c -)
}
fetch https://raw.githubusercontent.com/zrzka/anes-rs/378ac7461ecac29fde9e10df7b08359d1315a9ad/LICENSE-MIT anes-LICENSE-MIT 23f18e03dc49df91622fe2a76176497404e46ced8a715d9d2b67a7446571cca3
fetch https://raw.githubusercontent.com/zrzka/anes-rs/378ac7461ecac29fde9e10df7b08359d1315a9ad/LICENSE-APACHE anes-LICENSE-APACHE a60eea817514531668d7e00765731449fe14d059d3249e0bc93b36de45f759f2
fetch https://raw.githubusercontent.com/ogham/rust-number-prefix/eb6ebd215d50df1b199737f0356b988bebaedc84/LICENCE number_prefix-LICENCE df8d11b64ecce43b1229cd72745c59513b54ba39f05e3ec7c06780617b7b1fcc
