# Contributing

Issues and pull requests are welcome. The [README](README.md) explains what the
plugin does and how to install it; this file is the setup and the exact commands.

## Setup

| Path | What |
|---|---|
| `src/` | the plugin (WebAssembly component): its entries, their parameters and defaults, and the SolidCraft commands they send; also the command-line tools (`src/bin/`), which keep their keys, checks and reports and take their maths from gde-core |
| `crates/gde-core/` | the solver maths on plain numbers (finite elements, multigrid, topology optimisation, outlines, trusses), as SolidCraft keeps its maths in solidcore and only choices in its feature crates. Maths goes here; nothing here reads plugin text or names a SolidCraft command |
| `materials/library.json` | the material library; `plugin.json` is generated from it |
| `tests/` | `manifest.rs` (the manifest and its dialog fields) and `cli-test.sh` (end to end in an installed SolidCraft) |
| `plugin-tests/` | the shipped test cases (`solidcraft-cli plugin test` in the app); `cargo test` also runs each one on a fake host (replies, refusals, same geometry twice; body counts and volumes only in the app). A new entry needs a case here |
| `xtask/src/manifest.rs` (`cargo xtask manifest`) | writes `plugin.json` from the library, `src/schema.rs` (the same field ranges and choices, which the engine checks against; never edit it by hand) and the version + material count in the README header |

You need Rust (stable, 1.85 or newer), the `wasm32-unknown-unknown` target and
`wasm-tools`:

```sh
rustup target add wasm32-unknown-unknown
cargo install wasm-tools --locked
```

## Before you open a pull request

These are what CI runs (`.github/workflows/ci.yml`):

```sh
cargo xtask ci                     # cargo fmt --check, tests, clippy -D warnings, wasm build, package, generated files committed
cargo check --workspace --all-targets --features gpu    # the optional GPU solver still builds
GDE_GPU=llvmpipe cargo test -p gde-core --features gpu --lib gpu::   # GPU solvers against the CPU, on Mesa's CPU Vulkan (mesa-vulkan-drivers)
```

`tests/run-all.sh` runs everything below in one go from any terminal (no SolidCraft
window needed: it uses only the headless `solidcraft-cli`), stage by stage with PASS / FAIL,
at low priority on 10 threads; `--quick` skips clippy, the GPU check and the end-to-end stage.

`tests/cli-test.sh` runs the packaged plugin in an installed SolidCraft
(`solidcraft-cli`); CI cannot, so say in the pull request whether you ran it and
with which SolidCraft version.

## Conventions

- **No `unwrap`, `expect`, `panic` or indexing in non-test library code** (clippy
  denies them; the command-line tools in `src/bin` and the `examples` may allow indexing);
  inputs are treated as hostile. Command-line tools read their options with `src/cli.rs`,
  so an unknown key or a bad value is an error.
- **`cargo deslopfy` reports 0.** Tests may unwrap, expect, panic and index (`clippy.toml`); anything else
  silenced needs a `// lint-allow(rule): reason` that says why.
- **The version is only in `Cargo.toml`.** `cargo xtask manifest` (run by `cargo xtask build`) copies it into `plugin.json` and the README header; CI fails if either was not regenerated.
- **A material value names its source** in `materials/library.json`. Do not add
  values from memory; cite the standard or datasheet.
- **GitHub Actions are pinned to a full commit SHA** with the version in a
  comment; Dependabot proposes updates.

## Developer tools

Not part of the plugin; for measuring and checking the solvers by hand.

| File | What it is for |
|---|---|
| `examples/bench.rs` | Native run of the solver benchmark, to compare with `tests/bench-wasm.sh` |
| `examples/bench_parts.rs` | Time of each solver part on its own (perf is not allowed on this setup) |
| `examples/hole_peak.rs` | Peak stress at a hole against the grid size (Peterson Kt check) |
| `examples/beam_look.rs`, `examples/beam_prof.rs` | Look at and time one `beam` optimisation |
| `crates/gde-core/examples/gpu_probe.rs`, `crates/gde-core/examples/gpu_check.rs` | GPU adapter and GPU-vs-CPU solve check (`--features gpu`) |
| `tests/bench-wasm.sh` | Time and fuel of the benchmark inside the installed SolidCraft; it warms up with one `plugin test` session first, because SolidCraft runs a new build on a slower baseline compiler until an optimised build is cached (compare builds only on the same tier) |
| `cargo xtask beam-script` | `beam_opt`'s `design.json` as a SolidCraft command script (`solidcraft-cli run`) |

## Issues and pull requests

Open an issue first for anything beyond a typo, saying what you want and why.
Work on a branch named `<issue number>-short-name`, and start the pull request
description with `Closes #<number>`. Wait for CI to be green; the maintainer
merges with a rebase, so the history stays linear. Security problems go to
**Security → Report a vulnerability**, not to a public issue (see
[SECURITY.md](SECURITY.md)).

Developed with help from Claude Code; every change is reviewed, tested and
released by the maintainer.
