#!/usr/bin/env python3
"""Write THIRD-PARTY-NOTICES.txt: the crates compiled into the WebAssembly plugin, from Cargo.lock.

usage: python3 -I tools/gen_notices.py [OUT]   (default: THIRD-PARTY-NOTICES.txt in the repo root)

Walks the normal dependencies of this package for wasm32-unknown-unknown. Build-only and dev
dependencies are left out, and so are proc-macro crates: they run at compile time and are not linked.
Each crate is used under MIT, so it must offer MIT. Any other licence (Apache-2.0 alone, an AND
expression such as Unicode-3.0) stops the script: its licence text then has to be added by hand.
"""
import json
import os
import re
import subprocess
import sys

PKG = "generative-design-engine"
TARGET = "wasm32-unknown-unknown"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
COPYRIGHT = re.compile(r"^\s*copyright\b.*$", re.IGNORECASE | re.MULTILINE)


def linked_packages():
    meta = json.loads(subprocess.run(
        ["cargo", "metadata", "--format-version", "1", "--locked", "--filter-platform", TARGET],
        cwd=ROOT, check=True, capture_output=True, text=True).stdout)
    by_id = {p["id"]: p for p in meta["packages"]}
    nodes = {n["id"]: n for n in meta["resolve"]["nodes"]}
    root = next(p for p in meta["packages"] if p["name"] == PKG)
    seen, todo = set(), [root["id"]]
    while todo:
        for dep in nodes[todo.pop()]["deps"]:
            if not any(k["kind"] is None for k in dep["dep_kinds"]) or dep["pkg"] in seen:
                continue
            if any("proc-macro" in t["kind"] for t in by_id[dep["pkg"]]["targets"]):
                continue
            seen.add(dep["pkg"])
            todo.append(dep["pkg"])
    crates = sorted((by_id[i] for i in seen), key=lambda p: (p["name"], p["version"]))
    return root, crates


def offers_mit(pkg):
    licence = pkg.get("license") or ""
    if not licence or " AND " in licence:
        return False
    return "MIT" in [o.strip(" ()") for o in re.split(r"\s+OR\s+|/", licence)]


def copyright_lines(pkg):
    folder = os.path.dirname(pkg["manifest_path"])
    names = [n for n in sorted(os.listdir(folder)) if re.match(r"(LICEN[CS]E|COPYING|NOTICE)", n, re.I)]
    names = [n for n in names if "MIT" in n.upper()] or names
    lines = []
    for name in names:
        with open(os.path.join(folder, name), encoding="utf-8", errors="replace") as f:
            for m in COPYRIGHT.finditer(f.read()):
                line = m.group(0).strip()
                if "[" not in line and line not in lines:  # skip the Apache appendix placeholder
                    lines.append(line)
    if not lines:  # the licence file names no holder (MIT needs one): fall back to the Cargo.toml authors
        authors = [re.sub(r"\s*<[^>]*>", "", a).strip() for a in pkg.get("authors") or []]
        lines = [f"Copyright (c) {a} (author in Cargo.toml; the crate's licence file has no copyright line)"
                 for a in authors if a]
    if not lines:
        lines = [f"Copyright holder not stated by the crate; repository {pkg.get('repository')}"]
    return lines


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "THIRD-PARTY-NOTICES.txt")
    root, crates = linked_packages()
    bad = [f"{p['name']} {p['version']} ({p.get('license')})" for p in crates if not offers_mit(p)]
    if bad:
        sys.exit("no MIT option; add the licence text by hand: " + ", ".join(bad))
    entries = []
    for p in crates:
        lines = copyright_lines(p)
        if not lines:
            sys.exit(f"no copyright line in the licence files of {p['name']} {p['version']}")
        entries.append(f"{p['name']} {p['version']} ({p['license']}, used under MIT)\n"
                       + "".join(f"    {line}\n" for line in lines))
    with open(os.path.join(ROOT, "LICENSE-MIT"), encoding="utf-8") as f:
        mit = f.read()
    mit = mit[mit.index("Permission is hereby granted"):]
    text = (
        "THIRD-PARTY NOTICES\n\n"
        f"The WebAssembly plugin ({root['name']} {root['version']}) is built from the {len(crates)} crates below.\n"
        "Each crate is used under the MIT licence, which it offers (alongside other licences where it has them).\n"
        "The copyright lines below belong to each crate. The MIT permission notice after the list applies to all\n"
        "of them, and the MIT licence asks that both be kept with every copy.\n\n"
        "The plugin's own code is MIT OR Apache-2.0 (LICENSE-MIT, LICENSE-APACHE). The SolidCraft host and its\n"
        "runtime are not part of this package.\n\n"
        "This file is generated from Cargo.lock by tools/gen_notices.py (build.sh runs it). Do not edit it by hand.\n\n"
        "CRATES\n\n" + "\n".join(entries) + "\n"
        "MIT LICENSE (permission notice for every crate above)\n\n" + mit
    )
    with open(out, "w", encoding="utf-8") as f:
        f.write(text)
    print(f"{out}: {len(crates)} crates")


if __name__ == "__main__":
    main()
