//! `cargo xtask`: the plugin's build and checks in Rust, as SolidCraft runs its own (`cargo xtask ci`).
//!
//!   cargo xtask manifest        plugin.json, src/schema.rs and the README header from the library
//!   cargo xtask notices [OUT]   THIRD-PARTY-NOTICES.txt from Cargo.lock
//!   cargo xtask build           manifest, tests, clippy, wasm component, notices, dist/*.zip + .sha256
//!   cargo xtask ci              cargo fmt --check, build, and the generated files are committed
//!   cargo xtask beam-script DESIGN.json SCRIPT.json [BODY]   beam_opt's design as a command script
//!   cargo xtask ui-test [--keep] [--only E,E] [--package DIR] [--logs DIR]   the buttons pressed in the real app
//!
//! Needs: wasm-tools (`cargo install wasm-tools --locked`), zip, sha256sum. `DIST_DIR=/some/folder`
//! puts the zip there instead of dist/ (tests/run-all.sh does, so a test run never overwrites a
//! released zip); `SKIP_CHECKS=1` skips cargo test and clippy (run-all runs them itself).

#![recursion_limit = "256"] // the manifest is one large json! literal

mod manifest;
mod notices;
mod ui_test;

use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode};

use serde_json::{Value, json};

const USAGE: &str = "usage: cargo xtask <manifest | notices [OUT] | build | ci | beam-script DESIGN.json SCRIPT.json [BODY] | ui-test [OPTIONS]>";
/// Files the build writes that must be committed (CI fails when they differ).
const GENERATED: &[&str] = &["plugin.json", "src/schema.rs", "README.md", "THIRD-PARTY-NOTICES.txt"];

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let root = match Path::new(env!("CARGO_MANIFEST_DIR")).parent() {
        Some(r) => r.to_path_buf(),
        None => return fail("xtask has no parent folder"),
    };
    let result = match args.first().map(String::as_str) {
        Some("manifest") => manifest::run(&root),
        Some("notices") => notices::run(&root, &args.get(1).map_or_else(|| root.join("THIRD-PARTY-NOTICES.txt"), PathBuf::from)),
        Some("build") => build(&root),
        Some("ci") => ci(&root),
        Some("beam-script") => beam_script(&args[1..]),
        Some("ui-test") => ui_test::run(&root, &args[1..]),
        _ => Err(USAGE.to_string()),
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => fail(&e),
    }
}

fn fail(message: &str) -> ExitCode {
    use std::io::Write;
    let _ = writeln!(std::io::stderr(), "xtask: {message}");
    ExitCode::FAILURE
}

pub(crate) fn read(path: &Path) -> Result<String, String> {
    std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))
}

pub(crate) fn write(path: &Path, text: &str) -> Result<(), String> {
    std::fs::write(path, text).map_err(|e| format!("{}: {e}", path.display()))
}

/// A tool from PATH, with ~/.cargo/bin in front (wasm-tools lives there, often not on PATH).
fn tool(name: &str, root: &Path) -> Command {
    let mut c = Command::new(name);
    if let (Some(home), Some(path)) = (std::env::var_os("HOME"), std::env::var_os("PATH")) {
        let mut dirs = vec![PathBuf::from(home).join(".cargo/bin")];
        dirs.extend(std::env::split_paths(&path));
        if let Ok(p) = std::env::join_paths(dirs) {
            c.env("PATH", p);
        }
    }
    c.current_dir(root);
    c
}

fn cargo(root: &Path) -> Command {
    tool(&std::env::var("CARGO").unwrap_or_else(|_| "cargo".into()), root)
}

fn run(mut c: Command) -> Result<(), String> {
    let status = c.status().map_err(|e| format!("{c:?}: {e}"))?;
    if status.success() { Ok(()) } else { Err(format!("{c:?} failed ({status})")) }
}

fn output(mut c: Command) -> Result<String, String> {
    let out = c.output().map_err(|e| format!("{c:?}: {e}"))?;
    if !out.status.success() {
        return Err(format!("{c:?} failed: {}", String::from_utf8_lossy(&out.stderr)));
    }
    Ok(String::from_utf8_lossy(&out.stdout).into_owned())
}

fn copy_dir(from: &Path, to: &Path) -> Result<(), String> {
    std::fs::create_dir_all(to).map_err(|e| format!("{}: {e}", to.display()))?;
    for entry in std::fs::read_dir(from).map_err(|e| format!("{}: {e}", from.display()))? {
        let entry = entry.map_err(|e| e.to_string())?;
        let target = to.join(entry.file_name());
        if entry.file_type().map_err(|e| e.to_string())?.is_dir() {
            copy_dir(&entry.path(), &target)?;
        } else {
            std::fs::copy(entry.path(), &target).map_err(|e| format!("{}: {e}", target.display()))?;
        }
    }
    Ok(())
}

/// The plugin component, packaged as dist/gen-design-engine-<version>.zip with its .sha256.
fn build(root: &Path) -> Result<(), String> {
    manifest::run(root)?;
    if std::env::var_os("SKIP_CHECKS").is_none() {
        let mut test = cargo(root);
        test.args(["test", "--workspace", "--quiet"]);
        run(test)?;
        let mut clippy = cargo(root);
        clippy.args(["clippy", "--workspace", "--all-targets", "--quiet", "--", "-D", "warnings"]);
        run(clippy)?;
    }
    let mut wasm = cargo(root);
    wasm.args(["build", "--release", "--target", "wasm32-unknown-unknown", "--lib", "--quiet"]);
    run(wasm)?;

    let core = root.join("target/wasm32-unknown-unknown/release/generative_design_engine.wasm");
    let package = root.join("target/package");
    let stage = package.join("gen-design-engine");
    if package.exists() {
        std::fs::remove_dir_all(&package).map_err(|e| format!("{}: {e}", package.display()))?;
    }
    std::fs::create_dir_all(&stage).map_err(|e| format!("{}: {e}", stage.display()))?;
    let component = stage.join("plugin.wasm");
    let mut new = tool("wasm-tools", root);
    new.arg("component").arg("new").arg(&core).arg("-o").arg(&component);
    run(new)?;
    let mut validate = tool("wasm-tools", root);
    validate.args(["validate", "--features", "component-model"]).arg(&component);
    run(validate)?;
    // SolidCraft links no WASI: refuse a component that imports anything outside craft:plugin.
    let mut wit = tool("wasm-tools", root);
    wit.args(["component", "wit"]).arg(&component);
    let foreign: Vec<String> =
        output(wit)?.lines().map(str::trim).filter(|l| l.starts_with("import ") && !l.contains("craft:plugin/")).map(String::from).collect();
    if !foreign.is_empty() {
        return Err(format!("component imports something outside craft:plugin: {}", foreign.join("; ")));
    }
    // the notices for the crates linked into plugin.wasm, from Cargo.lock (stops on a crate with no MIT option)
    notices::run(root, &root.join("THIRD-PARTY-NOTICES.txt"))?;
    for file in ["plugin.json", "README.md", "LICENSE", "LICENSE-MIT", "LICENSE-APACHE", "THIRD-PARTY-NOTICES.txt"] {
        std::fs::copy(root.join(file), stage.join(file)).map_err(|e| format!("{file}: {e}"))?;
    }
    // button, menu and option icons that plugin.json names (SolidCraft 0.51+ draws them)
    copy_dir(&root.join("icons"), &stage.join("icons"))?;
    // test cases for `solidcraft-cli plugin test` (SolidCraft 0.47+), one per entry or more
    copy_dir(&root.join("plugin-tests"), &stage.join("tests"))?;

    let version = read(&root.join("plugin.json")).and_then(|t| serde_json::from_str::<Value>(&t).map_err(|e| e.to_string()))?["version"]
        .as_str()
        .unwrap_or("")
        .to_string();
    let dist = std::env::var_os("DIST_DIR").map_or_else(|| root.join("dist"), |d| root.join(d));
    std::fs::create_dir_all(&dist).map_err(|e| format!("{}: {e}", dist.display()))?;
    let zip_name = format!("gen-design-engine-{version}.zip");
    let zip_path = dist.join(&zip_name);
    if zip_path.exists() {
        std::fs::remove_file(&zip_path).map_err(|e| format!("{}: {e}", zip_path.display()))?;
    }
    let mut zip = tool("zip", &package);
    zip.args(["-qr", "-X"]).arg(&zip_path).arg("gen-design-engine");
    run(zip)?;
    // bare file name, so `sha256sum -c` works in the folder the zip is downloaded to
    let mut sum = tool("sha256sum", &dist);
    sum.arg(&zip_name);
    let line = output(sum)?;
    write(&dist.join(format!("{zip_name}.sha256")), &line)?;
    print!("{line}");
    Ok(())
}

/// What CI runs on every push and pull request: format, the full build, and the generated files
/// committed. The end-to-end tests (tests/run-all.sh) need an installed SolidCraft and run by hand.
fn ci(root: &Path) -> Result<(), String> {
    let mut fmt = cargo(root);
    fmt.args(["fmt", "--all", "--check"]);
    run(fmt)?;
    build(root)?;
    let mut diff = tool("git", root);
    diff.args(["diff", "--exit-code", "--"]).args(GENERATED);
    run(diff).map_err(|_| format!("generated files differ from the commit: run `cargo xtask build` and commit {}", GENERATED.join(", ")))
}

/// beam_opt's design.json as a SolidCraft command script (batch / solidcraft-cli run). The side view
/// is sketched with sketch x = world X (along the beam) and sketch y = world Z (up), and extruded
/// symmetrically about Y = 0 to the plate thickness.
fn beam_script(args: &[String]) -> Result<(), String> {
    let (Some(input), Some(out)) = (args.first(), args.get(1)) else {
        return Err("usage: cargo xtask beam-script DESIGN.json SCRIPT.json [BODY]".into());
    };
    let name = args.get(2).map_or("Beam", String::as_str);
    let d: Value = serde_json::from_str(&read(Path::new(input))?).map_err(|e| format!("{input}: {e}"))?;
    let loops = d["loops"].as_array().ok_or_else(|| format!("{input}: no loops"))?;
    let round2 = |v: &Value| v.as_f64().map(|x| (x * 100.0).round() / 100.0);
    let mut cmds = vec![
        json!({"command": "sketch.create", "params": {"plane": {"origin": [0, 0, 0], "x_dir": [1, 0, 0], "y_dir": [0, 0, 1]}, "name": format!("{name} side view")}}),
    ];
    let mut vertices = 0;
    for lp in loops {
        let points: Vec<Value> = lp.as_array().ok_or("a loop is not a list")?.iter().map(|p| json!([round2(&p[0]), round2(&p[1])])).collect();
        vertices += points.len();
        cmds.push(json!({"command": "sketch.line", "params": {"points": points, "closed": true}}));
    }
    cmds.push(json!({"command": "sketch.finish", "params": {}}));
    cmds.push(json!({"command": "solid.extrude", "params": {"distance": d["thickness"], "direction": "symmetric", "name": name, "body_name": name}}));
    write(Path::new(out), &serde_json::to_string(&cmds).map_err(|e| e.to_string())?)?;
    println!("{} steps, {vertices} vertices", cmds.len());
    Ok(())
}
