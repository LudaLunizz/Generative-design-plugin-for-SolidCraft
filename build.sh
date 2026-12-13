#!/usr/bin/env bash
# Build the plugin component and package it as dist/gen-design-engine-<version>.zip.
# Needs: rustup target wasm32-unknown-unknown, wasm-tools (cargo install wasm-tools --locked).
# DIST_DIR=/some/folder puts the zip there instead of dist/ (tests/run-all.sh does, so a test run
# never overwrites a released zip); SKIP_CHECKS=1 skips cargo test and clippy (run-all runs them itself).
set -euo pipefail
cd "$(dirname "$0")"
export PATH="$HOME/.cargo/bin:$PATH"

version=$(sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml | head -n 1)
dist=${DIST_DIR:-dist}
python3 -I tools/gen_manifest.py
if [ -z "${SKIP_CHECKS:-}" ]; then
  cargo test --quiet
  cargo clippy --all-targets --quiet -- -D warnings
fi
cargo build --release --target wasm32-unknown-unknown --lib --quiet

core=target/wasm32-unknown-unknown/release/generative_design_engine.wasm
stage=target/package/gen-design-engine
rm -rf target/package && mkdir -p "$stage" "$dist"
wasm-tools component new "$core" -o "$stage/plugin.wasm"
wasm-tools validate --features component-model "$stage/plugin.wasm"
# SolidCraft links no WASI: refuse a component that imports anything outside craft:plugin.
if wasm-tools component wit "$stage/plugin.wasm" | grep -E '^\s*import ' | grep -v 'craft:plugin/'; then
  echo "component imports something outside craft:plugin" >&2
  exit 1
fi
# the notices for the crates linked into plugin.wasm, from Cargo.lock (stops on a crate with no MIT option)
python3 -I tools/gen_notices.py
cp plugin.json README.md LICENSE LICENSE-MIT LICENSE-APACHE THIRD-PARTY-NOTICES.txt "$stage/"
# button, menu and option icons that plugin.json names (SolidCraft 0.51+ draws them)
cp -r icons "$stage/icons"
# test cases for `solidcraft-cli plugin test` (SolidCraft 0.47+), one per entry or more
cp -r plugin-tests "$stage/tests"
zip_path="$dist/gen-design-engine-$version.zip"
rm -f "$zip_path"
zip_abs=$(realpath -m "$zip_path")
(cd target/package && zip -qr -X "$zip_abs" gen-design-engine)
# Bare file name, so `sha256sum -c` works in the folder the zip is downloaded to.
(cd "$dist" && sha256sum "$(basename "$zip_path")") | tee "$zip_path.sha256"
