//! `cargo xtask notices [OUT]`: writes THIRD-PARTY-NOTICES.txt, the crates compiled into the
//! WebAssembly plugin, from Cargo.lock (SolidCraft's `cargo xtask licences` does the same job for
//! the app).
//!
//! Walks the normal dependencies of the plugin for wasm32-unknown-unknown. Build-only and dev
//! dependencies are left out, and so are proc-macro crates: they run at compile time and are not
//! linked. Each crate is used under MIT, so it must offer MIT. Any other licence (Apache-2.0 alone,
//! an AND expression such as Unicode-3.0) stops it: its licence text then has to be added by hand.

use std::collections::{BTreeSet, HashMap};
use std::path::Path;
use std::process::Command;

use serde_json::Value;

use crate::{read, write};

const PKG: &str = "generative-design-engine";
const TARGET: &str = "wasm32-unknown-unknown";

// The Rust standard library is linked into plugin.wasm but is not in Cargo.lock. These are the parts found in an
// unstripped wasm32 release build (13 Dec 2026, rustc 1.99): core, alloc, std, and the crates std brings in on
// this target. shortcut: written by hand; re-check after a toolchain jump with an unstripped build
// (CARGO_PROFILE_RELEASE_STRIP=false) and `wasm-tools print` for dlmalloc / hashbrown / compiler_builtins names.
const RUST_STD: &str = "RUST STANDARD LIBRARY

The Rust compiler links parts of its standard library into plugin.wasm. They are used under MIT except where
a part's notice says otherwise below; the MIT permission notice at the end of this file applies to them too.

core, alloc, std (MIT OR Apache-2.0, used under MIT)
    Copyright (c) The Rust Project Developers (https://github.com/rust-lang/rust)

hashbrown, as built into std (MIT OR Apache-2.0, used under MIT)
    Copyright (c) 2016 Amanieu d'Antras

dlmalloc, the memory allocator std uses on wasm32 (MIT OR Apache-2.0, used under MIT)
    Copyright (c) Alex Crichton (author in Cargo.toml; the crate's licence file has no copyright line)
    Based on Doug Lea's malloc, which its author released to the public domain.

compiler_builtins (MIT AND Apache-2.0 WITH LLVM-exception)
    Copyright (c) The Rust Project Developers
    Its integer helpers are ported from LLVM compiler-rt (Apache-2.0 WITH LLVM-exception). The LLVM exception
    waives the attribution terms for code compiled into object form, so no further notice is owed for them.

libm, the maths routines inside compiler_builtins (MIT)
    Copyright (c) 2018 Jorge Aparicio
    Portions derived from musl libc: Copyright (c) 2005-2020 Rich Felker, et al.
    The trigonometric, pow and expm1 routines come from FreeBSD msun and carry this notice:

    ====================================================
    Copyright (C) 1993, 2004 by Sun Microsystems, Inc. All rights reserved.

    Developed at SunSoft, a Sun Microsystems, Inc. business.
    Permission to use, copy, modify, and distribute this
    software is freely granted, provided that this notice
    is preserved.
    ====================================================

";

pub fn run(root: &Path, out: &Path) -> Result<(), String> {
    let (root_pkg, crates) = linked_packages(root)?;
    let bad: Vec<String> = crates
        .iter()
        .filter(|p| !offers_mit(str_of(p, "license")))
        .map(|p| format!("{} {} ({})", str_of(p, "name"), str_of(p, "version"), str_of(p, "license")))
        .collect();
    if !bad.is_empty() {
        return Err(format!("no MIT option; add the licence text by hand: {}", bad.join(", ")));
    }
    let mut entries = Vec::new();
    for p in &crates {
        let lines = copyright_lines(p)?;
        let mut entry = format!("{} {} ({}, used under MIT)\n", str_of(p, "name"), str_of(p, "version"), str_of(p, "license"));
        for line in lines {
            entry.push_str(&format!("    {line}\n"));
        }
        entries.push(entry);
    }
    let mit = read(&root.join("LICENSE-MIT"))?;
    let mit = mit.find("Permission is hereby granted").map(|i| &mit[i..]).ok_or("LICENSE-MIT has no permission notice")?;
    let text = format!(
        "THIRD-PARTY NOTICES\n\n\
The WebAssembly plugin ({} {}) is built from the {} crates below.\n\
Each crate is used under the MIT licence, which it offers (alongside other licences where it has them).\n\
The copyright lines below belong to each crate. The MIT permission notice after the list applies to all\n\
of them, and the MIT licence asks that both be kept with every copy.\n\n\
The Rust standard library parts linked into it follow the crate list.\n\n\
The plugin's own code is MIT OR Apache-2.0 (LICENSE-MIT, LICENSE-APACHE). The SolidCraft host and its\n\
runtime are not part of this package.\n\n\
This file is generated from Cargo.lock by `cargo xtask notices` (`cargo xtask build` runs it). Do not edit it by hand.\n\n\
CRATES\n\n{}\n{RUST_STD}MIT LICENSE (permission notice for every crate and library part above)\n\n{mit}",
        str_of(&root_pkg, "name"),
        str_of(&root_pkg, "version"),
        crates.len(),
        entries.join("\n"),
    );
    write(out, &text)?;
    println!("{}: {} crates", out.display(), crates.len());
    Ok(())
}

fn str_of<'a>(v: &'a Value, key: &str) -> &'a str {
    v[key].as_str().unwrap_or("")
}

/// The plugin package and the crates linked into it, sorted by name and version.
fn linked_packages(root: &Path) -> Result<(Value, Vec<Value>), String> {
    let out = Command::new(std::env::var("CARGO").unwrap_or_else(|_| "cargo".into()))
        .args(["metadata", "--format-version", "1", "--locked", "--filter-platform", TARGET])
        .current_dir(root)
        .output()
        .map_err(|e| format!("cargo metadata: {e}"))?;
    if !out.status.success() {
        return Err(format!("cargo metadata failed: {}", String::from_utf8_lossy(&out.stderr)));
    }
    let meta: Value = serde_json::from_slice(&out.stdout).map_err(|e| format!("cargo metadata: {e}"))?;
    let packages = meta["packages"].as_array().ok_or("cargo metadata: no packages")?;
    let by_id: HashMap<&str, &Value> = packages.iter().map(|p| (str_of(p, "id"), p)).collect();
    let nodes: HashMap<&str, &Value> =
        meta["resolve"]["nodes"].as_array().ok_or("cargo metadata: no resolve")?.iter().map(|n| (str_of(n, "id"), n)).collect();
    let root_pkg = packages.iter().find(|p| str_of(p, "name") == PKG).ok_or("cargo metadata: no plugin package")?;
    let (mut seen, mut todo) = (BTreeSet::new(), vec![str_of(root_pkg, "id")]);
    while let Some(id) = todo.pop() {
        let deps = nodes.get(id).and_then(|n| n["deps"].as_array()).ok_or_else(|| format!("cargo metadata: no node {id}"))?;
        for dep in deps {
            let pkg = str_of(dep, "pkg");
            let normal = dep["dep_kinds"].as_array().is_some_and(|k| k.iter().any(|k| k["kind"].is_null()));
            if !normal || seen.contains(pkg) {
                continue;
            }
            let proc_macro = by_id
                .get(pkg)
                .and_then(|p| p["targets"].as_array())
                .is_some_and(|t| t.iter().any(|t| t["kind"].as_array().is_some_and(|k| k.iter().any(|k| k == "proc-macro"))));
            if proc_macro {
                continue;
            }
            seen.insert(pkg);
            todo.push(pkg);
        }
    }
    // a package with no source is ours (crates/gde-core): the plugin's own code, not a third party
    let mut crates: Vec<Value> = seen.iter().filter_map(|id| by_id.get(id)).filter(|p| !p["source"].is_null()).map(|p| (*p).clone()).collect();
    crates.sort_by(|a, b| (str_of(a, "name"), str_of(a, "version")).cmp(&(str_of(b, "name"), str_of(b, "version"))));
    Ok((root_pkg.clone(), crates))
}

/// Whether an SPDX expression (or the old `MIT/Apache-2.0` form) lets us pick MIT alone.
fn offers_mit(licence: &str) -> bool {
    if licence.is_empty() || licence.contains(" AND ") {
        return false;
    }
    licence.split('/').flat_map(|part| part.split(" OR ")).any(|o| o.trim().trim_matches(|c| c == '(' || c == ')' || c == ' ') == "MIT")
}

/// A `copyright` line: the word at the start of the line (any case), then a non-word character or the end.
fn copyright_line(line: &str) -> Option<&str> {
    let t = line.trim();
    let head = t.get(..9)?;
    let next = t[9..].chars().next();
    (head.eq_ignore_ascii_case("copyright") && !next.is_some_and(|c| c.is_alphanumeric() || c == '_')).then_some(t)
}

fn copyright_lines(pkg: &Value) -> Result<Vec<String>, String> {
    let folder = Path::new(str_of(pkg, "manifest_path")).parent().ok_or("crate without a folder")?;
    let mut names: Vec<String> = std::fs::read_dir(folder)
        .map_err(|e| format!("{}: {e}", folder.display()))?
        .filter_map(|e| e.ok().map(|e| e.file_name().to_string_lossy().into_owned()))
        .filter(|n| ["LICENSE", "LICENCE", "COPYING", "NOTICE"].iter().any(|p| n.to_ascii_uppercase().starts_with(p)))
        .collect();
    names.sort();
    let mit: Vec<String> = names.iter().filter(|n| n.to_ascii_uppercase().contains("MIT")).cloned().collect();
    let names = if mit.is_empty() { names } else { mit };
    let mut lines: Vec<String> = Vec::new();
    for name in names {
        let bytes = std::fs::read(folder.join(&name)).map_err(|e| format!("{name}: {e}"))?;
        for line in String::from_utf8_lossy(&bytes).lines().filter_map(copyright_line) {
            // skip the Apache appendix placeholder ("Copyright [yyyy] [name of copyright owner]")
            if !line.contains('[') && !lines.iter().any(|l| l == line) {
                lines.push(line.to_string());
            }
        }
    }
    if lines.is_empty() {
        // the licence file names no holder (MIT needs one): fall back to the Cargo.toml authors
        for author in pkg["authors"].as_array().into_iter().flatten().filter_map(Value::as_str) {
            let name = author.split('<').next().unwrap_or("").trim();
            if !name.is_empty() {
                lines.push(format!("Copyright (c) {name} (author in Cargo.toml; the crate's licence file has no copyright line)"));
            }
        }
    }
    if lines.is_empty() {
        lines.push(format!("Copyright holder not stated by the crate; repository {}", pkg["repository"].as_str().unwrap_or("None")));
    }
    Ok(lines)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mit_must_be_an_option() {
        assert!(offers_mit("MIT OR Apache-2.0"));
        assert!(offers_mit("MIT/Apache-2.0"));
        assert!(offers_mit("(MIT OR Apache-2.0)"));
        assert!(!offers_mit("Apache-2.0"));
        assert!(!offers_mit("(MIT OR Apache-2.0) AND Unicode-3.0"));
        assert!(!offers_mit(""));
    }

    #[test]
    fn copyright_lines_need_the_whole_word() {
        assert_eq!(copyright_line("  Copyright (c) 2016 A"), Some("Copyright (c) 2016 A"));
        assert_eq!(copyright_line("COPYRIGHT"), Some("COPYRIGHT"));
        assert_eq!(copyright_line("Copyrighted work"), None);
        assert_eq!(copyright_line("The copyright holder"), None);
    }
}
