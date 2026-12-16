#!/usr/bin/env bash
# One command that tests the whole plugin, from any terminal, with no Claude session and none of your
# SolidCraft windows involved. Every stage runs on its own, prints PASS / FAIL / SKIP with its
# time, and the first lines of a failing stage are shown at the end. The full output of each
# stage is kept in a log folder.
#
#   tests/run-all.sh            everything (about 5 to 8 minutes)
#   tests/run-all.sh --quick    skip clippy, the GPU-solver check and the end-to-end stage
#   tests/run-all.sh --no-e2e   skip the end-to-end and button stages (no SolidCraft needed)
#   tests/run-all.sh --no-ui    skip only the button stage (cargo xtask ui-test)
#   tests/run-all.sh --keep     keep the scratch folders (logs are always kept)
#
# What it never does: open or talk to your SolidCraft window, show a window on your desktop,
# install anything or touch dist/. The button stage (cargo xtask ui-test) runs a second SolidCraft
# with scratch settings inside a hidden headless GNOME Shell and presses the plugin's buttons
# there. The GPU-solver tests run on Mesa's CPU Vulkan (llvmpipe). It runs at low priority on 10 of
# the CPU threads. Exit status 0 only when no stage failed.
set -uo pipefail
cd "$(dirname "$0")/.."
root=$(pwd)
export PATH="$HOME/.cargo/bin:$PATH"

quick=0 e2e=1 ui=1 keep=0
for a in "$@"; do
  case $a in
    --quick) quick=1 e2e=0 ui=0 ;;
    --no-e2e) e2e=0 ui=0 ;;
    --no-ui) ui=0 ;;
    --keep) keep=1 ;;
    -h|--help) sed -n '2,20p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "unknown option: $a (try --help)" >&2; exit 2 ;;
  esac
done

log=$(mktemp -d /tmp/gde-test-logs.XXXXXX)
scratch=$(mktemp -d /tmp/gde-test-scratch.XXXXXX)
cleanup() { [ "$keep" = 1 ] || rm -rf "$scratch"; }
trap cleanup EXIT

# Same cap as every heavy job here: 10 of the CPU threads (GDE_TEST_CORES=N for fewer), low priority.
cores=${GDE_TEST_CORES:-10}
[[ $cores =~ ^[1-9][0-9]*$ ]] || { echo "GDE_TEST_CORES must be a whole number of 1 or more"; exit 2; }
export CARGO_BUILD_JOBS=$cores RUST_TEST_THREADS=$cores
runner=(nice -n 10)
command -v taskset >/dev/null && runner=(nice -n 10 taskset -c "0-$((cores - 1))")

names=() results=() times=() fails=()
stage() { # stage <name> <command...>   (command runs with stdout+stderr in $log/<n>.log)
  local name=$1; shift
  local n=$(( ${#names[@]} + 1 )) file
  file=$(printf '%s/%02d-%s.log' "$log" "$n" "${name//[^A-Za-z0-9]/-}")
  printf '%-44s' "$name ..."
  local t0=$SECONDS
  if "$@" >"$file" 2>&1; then r=PASS; else r=FAIL; fails+=("$file"); fi
  names+=("$name"); results+=("$r"); times+=("$((SECONDS - t0))")
  printf '%s  (%ss)\n' "$r" "$((SECONDS - t0))"
}
skip() { # skip <name> <why>
  names+=("$1"); results+=("SKIP"); times+=(0)
  printf '%-44sSKIP  (%s)\n' "$1 ..." "$2"
}
need() { for t in "$@"; do command -v "$t" >/dev/null || { echo "missing tool: $t"; return 1; }; done; }

echo "Generative Design Engine $(sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml | head -n 1) at $(git rev-parse --short HEAD 2>/dev/null)$(git diff --quiet 2>/dev/null || echo ' + uncommitted changes')"
echo "logs: $log"
echo

# 1. Tools ----------------------------------------------------------------------------------
stage "tools" need cargo wasm-tools jq zip python3 git
rustup target list --installed 2>/dev/null | grep -q wasm32-unknown-unknown \
  || { echo "rust target wasm32-unknown-unknown missing: rustup target add wasm32-unknown-unknown"; }

# 2. plugin.json, src/schema.rs and the README header are generated from one place; they must
#    already match it (CI diffs them too). The generator rewrites them, so compare hashes.
generated_in_sync() {
  local before after
  before=$(sha256sum plugin.json src/schema.rs README.md)
  cargo xtask manifest >/dev/null || return 1
  after=$(sha256sum plugin.json src/schema.rs README.md)
  [ "$before" = "$after" ] || { echo "generated files were out of date and are rewritten now:"; diff <(echo "$before") <(echo "$after"); return 1; }
}
stage "generated files in sync" generated_in_sync

# 3. Every Rust test: units, the manifest checks, the shipped plugin-tests/*.json on a fake host,
#    the MBB benchmark against the NumPy reference, the solver contracts.
stage "cargo test (all rust tests)" "${runner[@]}" cargo test --workspace --quiet

# 4. Lints as errors, like CI.
if [ $quick = 1 ]; then skip "clippy -D warnings" "--quick"
else stage "clippy -D warnings" "${runner[@]}" cargo clippy --workspace --all-targets --quiet -- -D warnings; fi

# 5. The optional GPU solver: builds, and agrees with the CPU on Mesa's CPU Vulkan (no real GPU).
if [ $quick = 1 ]; then skip "GPU solver vs CPU (llvmpipe)" "--quick"
elif ! ls /usr/share/vulkan/icd.d/lvp_icd* >/dev/null 2>&1; then skip "GPU solver vs CPU (llvmpipe)" "mesa-vulkan-drivers not installed"
else
  gpu_vs_cpu() {
    cargo check --all-targets --features gpu --quiet &&
      GDE_GPU=llvmpipe VK_ICD_FILENAMES=$(ls /usr/share/vulkan/icd.d/lvp_icd*.json | head -n 1) \
        cargo test -p gde-core --features gpu --lib gpu:: --quiet
  }
  stage "GPU solver vs CPU (llvmpipe)" "${runner[@]}" bash -c "$(declare -f gpu_vs_cpu); gpu_vs_cpu"
fi

# 6. The package: wasm component, WIT imports only from craft:plugin, zip. `cargo xtask build` would run the
#    tests again, so skip those; the zip goes to the scratch folder, never to dist/.
stage "wasm component + package" env SKIP_CHECKS=1 DIST_DIR="$scratch/dist" "${runner[@]}" cargo xtask build
pkg=$root/target/package/gen-design-engine

# 7. Headless SolidCraft: what Install would refuse, then the end-to-end run.
if [ $e2e = 0 ]; then
  skip "solidcraft-cli plugin check" "--quick / --no-e2e"
  skip "end to end in SolidCraft (cli-test.sh)" "--quick / --no-e2e"
elif ! command -v solidcraft-cli >/dev/null; then
  skip "solidcraft-cli plugin check" "solidcraft-cli not installed"
  skip "end to end in SolidCraft (cli-test.sh)" "solidcraft-cli not installed"
elif [ ! -f "$pkg/plugin.wasm" ]; then
  skip "solidcraft-cli plugin check" "no package (build stage failed)"
  skip "end to end in SolidCraft (cli-test.sh)" "no package (build stage failed)"
else
  plugin_check() {
    rm -rf "$scratch/check" && mkdir "$scratch/check" && cp -r "$pkg" "$scratch/check/gen-design-engine" &&
      solidcraft-cli plugin check "$scratch/check/gen-design-engine"
  }
  stage "solidcraft-cli plugin check" plugin_check
  # cli-test.sh: every library material through SolidCraft's card check, all 7 entries in the real
  # app, beam theory, undo, refusals, and `plugin test` on the shipped cases (every entry covered).
  stage "end to end in SolidCraft (cli-test.sh)" "${runner[@]}" tests/cli-test.sh
fi

# 8. The buttons in the real app: ribbon groups, menus, every dialog's fields, Cancel, Run with typed
#    values against a direct call, Undo. Hidden display, scratch settings; screenshots in the log folder.
if [ $ui = 0 ]; then skip "buttons in the SolidCraft app (ui-test)" "--quick / --no-e2e / --no-ui"
elif ! command -v solidcraft >/dev/null || ! command -v gnome-shell >/dev/null; then skip "buttons in the SolidCraft app (ui-test)" "solidcraft or gnome-shell not installed"
elif [ ! -f "$pkg/plugin.wasm" ]; then skip "buttons in the SolidCraft app (ui-test)" "no package (build stage failed)"
else stage "buttons in the SolidCraft app (ui-test)" "${runner[@]}" cargo xtask ui-test --package "$pkg" --logs "$log/ui-screenshots"; fi

# 9. Information only: is the plugin installed in SolidCraft the one just built?
installed=$HOME/.local/share/solidcraft/plugins/gen-design-engine/plugin.wasm
if [ -f "$installed" ] && [ -f "$pkg/plugin.wasm" ]; then
  if cmp -s "$installed" "$pkg/plugin.wasm"; then
    echo; echo "installed plugin: identical to this build"
  else
    echo; echo "installed plugin: DIFFERS from this build (installed: $(jq -r .version "$(dirname "$installed")/plugin.json" 2>/dev/null))"
  fi
fi

# Summary ------------------------------------------------------------------------------------
echo
pass=0 fail=0 skipped=0
for i in "${!names[@]}"; do
  case ${results[$i]} in PASS) pass=$((pass+1));; FAIL) fail=$((fail+1));; SKIP) skipped=$((skipped+1));; esac
done
for f in "${fails[@]:-}"; do
  [ -n "$f" ] || continue
  echo "---- FAILED: $(basename "$f") (last 25 lines; full log: $f)"
  tail -n 25 "$f"
  echo
done
echo "$pass passed, $fail failed, $skipped skipped   (logs: $log)"
[ "$fail" = 0 ] && echo "ALL GOOD" || echo "NOT GOOD"
[ "$fail" = 0 ]
