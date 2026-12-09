#!/usr/bin/env bash
# Build the web version (DESIGN §16) into target/web: cpgisle-web compiled to
# wasm32, its JavaScript bindings (wasm-bindgen) and the page
# (crates/cpgisle-web/www). Serve target/web over HTTP to try it, e.g.
#   python3 -m http.server -d target/web
# WASM_BINDGEN=/path/to/wasm-bindgen overrides the binary on PATH; it must be
# the release pinned in Cargo.toml (`wasm-bindgen = "=X.Y.Z"`).
set -euo pipefail
cd "$(dirname "$0")/.."

bindgen="${WASM_BINDGEN:-wasm-bindgen}"
want=$(sed -n 's/^wasm-bindgen = "=\(.*\)"$/\1/p' Cargo.toml)
have=$("$bindgen" --version | awk '{print $2}')
if [[ "$want" != "$have" ]]; then
  echo "wasm-bindgen $have found, $want needed (Cargo.toml)" >&2
  exit 1
fi

out=target/web
cargo build --release --locked -p cpgisle-web --target wasm32-unknown-unknown
rm -rf "$out"
mkdir -p "$out"
"$bindgen" --target web --no-typescript --out-dir "$out/pkg" \
  target/wasm32-unknown-unknown/release/cpgisle_web.wasm
cp -r crates/cpgisle-web/www/. "$out/"
# Lets Node import the bindings as an ES module (tests/smoke.mjs).
printf '{"type":"module"}\n' > "$out/pkg/package.json"
echo "web app: $out/index.html ($(du -h "$out/pkg/cpgisle_web_bg.wasm" | cut -f1) wasm)"
