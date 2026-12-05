//! plugin.json must match the library and stay inside SolidCraft's manifest rules.

use generative_design_engine::library::Library;
use serde_json::Value;

#[expect(clippy::unwrap_used, reason = "test helper: a missing or broken plugin.json must fail the test")]
fn manifest() -> (Value, usize) {
    let text = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/plugin.json")).unwrap();
    (serde_json::from_str(&text).unwrap(), text.len())
}

#[test]
fn material_dropdown_matches_the_library() {
    let (m, _) = manifest();
    let entry = m["runtime"]["entries"].as_array().unwrap().iter().find(|e| e["name"] == "apply-material").unwrap();
    let ids: Vec<&str> =
        entry["input_schema"]["properties"]["material"]["oneOf"].as_array().unwrap().iter().map(|o| o["const"].as_str().unwrap()).collect();
    let lib = Library::builtin().unwrap();
    let lib_ids: Vec<&str> = lib.materials.iter().map(|m| m.id.as_str()).collect();
    assert_eq!(ids, lib_ids, "run python3 -I tools/gen_manifest.py");
}

#[test]
fn manifest_fits_solidcraft_rules() {
    let (m, len) = manifest();
    // SolidCraft 0.45.0 and later accept 64 KiB (16 KiB before)
    assert!(len <= 64 * 1024);
    assert_eq!(m["id"], "gen-design-engine");
    assert_eq!(m["version"], env!("CARGO_PKG_VERSION"), "plugin.json version must equal Cargo.toml's");
    assert!(m["description"].as_str().unwrap().chars().count() <= 240);
    let limits = &m["runtime"]["limits"];
    assert!(limits["deadline_ms"].as_u64().unwrap() <= 30_000);
    assert!(limits["memory_mib"].as_u64().unwrap() <= 128, "stay under the default host ceiling");
    assert!(limits["fuel"].as_u64().unwrap() <= 100_000_000_000);
    for e in m["runtime"]["entries"].as_array().unwrap() {
        let name = e["name"].as_str().unwrap();
        assert!(name.bytes().all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == b'-'));
        let props = e["input_schema"]["properties"].as_object().unwrap();
        if let Some(b) = props.get("bodies") {
            assert_eq!(b["type"], "array", "SolidCraft requires bodies to be a list");
        }
    }
}

#[test]
fn every_entry_is_implemented_and_read_entries_only_read() {
    let (m, _) = manifest();
    for e in m["runtime"]["entries"].as_array().unwrap() {
        let name = e["name"].as_str().unwrap();
        let effect = match name {
            "apply-material" | "bar-bracket" | "optimise-plate" => "edit",
            "material-report" | "materials" | "solver-benchmark" | "stress-check" => "read",
            other => panic!("unknown entry {other}"),
        };
        assert_eq!(e["effect"], effect, "{name}");
    }
}

/// SolidCraft's plugin dialog draws only numbers, whole numbers, checkboxes, dropdowns (enum or
/// oneOf of {const, title}) and text, with a fixed set of keywords; anything else switches Run
/// off (crates/ui-egui/src/plugin_menu.rs, `form`). Every entry here must stay runnable from it.
#[test]
fn every_entry_is_drawable_by_the_gui_dialog() {
    let (m, _) = manifest();
    const ANNOTATIONS: &[&str] = &["type", "title", "description", "default", "unit", "x-unit", "units", "examples", "$comment", "deprecated"];
    for e in m["runtime"]["entries"].as_array().unwrap() {
        let name = e["name"].as_str().unwrap();
        let schema = e["input_schema"].as_object().unwrap();
        for k in ["$ref", "oneOf", "anyOf", "allOf", "if", "not"] {
            assert!(!schema.contains_key(k), "{name}: top-level {k}");
        }
        for (key, p) in schema["properties"].as_object().unwrap() {
            let p = p.as_object().unwrap();
            let kind = p["type"].as_str().unwrap();
            let choice = p.contains_key("enum") || p.contains_key("oneOf");
            let allowed: &[&str] = match (kind, choice) {
                ("number", false) => &["minimum", "maximum", "exclusiveMinimum", "exclusiveMaximum", "multipleOf"],
                ("integer", false) => &["minimum", "maximum", "exclusiveMinimum", "exclusiveMaximum"],
                ("boolean", false) => &[],
                ("string", true) => &["enum", "oneOf"],
                ("string", false) => &["minLength", "maxLength", "format"],
                _ => panic!("{name}.{key}: the dialog cannot draw a {kind}"),
            };
            for k in p.keys() {
                assert!(ANNOTATIONS.contains(&k.as_str()) || allowed.contains(&k.as_str()), "{name}.{key}: keyword {k} switches Run off");
            }
        }
    }
}

/// The README header carries the crate version and the library size (tools/gen_manifest.py writes it;
/// it said "Version 0.9 / 26 materials" for four versions before this test).
#[test]
fn readme_header_matches_the_crate_and_the_library() {
    let readme = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/README.md")).unwrap();
    let count = Library::builtin().unwrap().materials.len();
    let want = format!("Version {}: an engineering **material library** ({count} materials", env!("CARGO_PKG_VERSION"));
    assert_eq!(readme.matches(&want).count(), 1, "README.md must say {want:?}: run python3 -I tools/gen_manifest.py");
}
