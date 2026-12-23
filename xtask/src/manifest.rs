//! `cargo xtask manifest`: writes plugin.json from materials/library.json (the Material dropdowns
//! always match the library), src/schema.rs (the same fields as a Rust table the engine checks
//! against) and the version and material count in the README header. The crate version in
//! Cargo.toml is the one source. CI fails when any of the three was not committed.

use std::path::Path;

use serde_json::{Map, Value, json};

use crate::{read, write};

/// SolidCraft's manifest cap (64 KiB since 0.45.0).
const MAX_MANIFEST_BYTES: usize = 64 * 1024;
const MAX_DESCRIPTION_CHARS: usize = 240;
const README_MARK: &str = ": an engineering **material library** (";

pub fn run(root: &Path) -> Result<(), String> {
    let version = crate_version(&read(&root.join("Cargo.toml"))?)?;
    let lib: Value = serde_json::from_str(&read(&root.join("materials/library.json"))?).map_err(|e| format!("materials/library.json: {e}"))?;
    let materials = lib["materials"].as_array().ok_or("materials/library.json: no materials list")?;
    let one_of: Vec<Value> = materials.iter().map(|m| json!({"const": m["id"], "title": m["name"]})).collect();
    let lib_ids: Vec<&str> = materials.iter().filter_map(|m| m["id"].as_str()).collect();

    let manifest = manifest(&version, &one_of);
    let text = manifest_text(&manifest)?;
    write(&root.join("plugin.json"), &text)?;
    println!("plugin.json: {} bytes, {} materials", text.len(), one_of.len());

    let rows = schema_rows(&manifest, &lib_ids)?;
    let schema = root.join("src/schema.rs");
    write(&schema, &schema_rs(&rows))?;
    // the repo's rustfmt.toml, so `cargo fmt --check` passes on the generated file
    let mut fmt = crate::tool("rustfmt", root);
    fmt.args(["--edition", "2024"]).arg(&schema);
    crate::run(fmt)?;
    println!("src/schema.rs: {} fields", rows.len());

    let readme_path = root.join("README.md");
    let readme = read(&readme_path)?;
    let new = readme_header(&readme, &version, one_of.len())?;
    if new != readme {
        write(&readme_path, &new)?;
        println!("README.md: header now says version {version}, {} materials", one_of.len());
    }
    Ok(())
}

/// The `version` of Cargo.toml's `[package]` table.
fn crate_version(cargo: &str) -> Result<String, String> {
    let package = cargo.split("\n[").find(|t| t.starts_with("[package]") || t.starts_with("package]")).ok_or("no [package] in Cargo.toml")?;
    package
        .lines()
        .filter_map(|l| l.trim().strip_prefix("version"))
        .filter_map(|rest| rest.trim_start().strip_prefix('='))
        .map(|v| v.trim().trim_matches('"').to_string())
        .next()
        .ok_or_else(|| "no [package] version in Cargo.toml".to_string())
}

/// An entry's input schema as SolidCraft (0.51+) draws it: title and icon on its ribbon button,
/// menu row and dialog header, the intro under the header, the fields in the order written here.
fn form(title: &str, intro: &str, icon: &str, properties: Value, required: &[&str]) -> Value {
    let mut schema = Map::new();
    schema.insert("type".into(), json!("object"));
    schema.insert("title".into(), json!(title));
    schema.insert("description".into(), json!(intro));
    schema.insert("x-solidcraft-icon".into(), json!(format!("icons/{icon}.svg")));
    schema.insert("x-solidcraft-field-order".into(), json!("declared"));
    if properties.as_object().is_some_and(|p| p.values().any(|f| f.get("x-solidcraft-section").is_some())) {
        schema.insert("x-solidcraft-sections".into(), json!("collapsible"));
    }
    if !required.is_empty() {
        schema.insert("required".into(), json!(required));
    }
    schema.insert("properties".into(), properties);
    Value::Object(schema)
}

/// `spec` with a section heading drawn above it (it starts the section).
fn heading(title: &str, mut spec: Value) -> Value {
    if let Some(o) = spec.as_object_mut() {
        o.insert("x-solidcraft-section".into(), json!(title));
    }
    spec
}

fn manifest(version: &str, one_of: &[Value]) -> Value {
    let body = json!({"type": "string", "title": "Body", "default": "",
        "description": "A body name; empty means every body in the design (scripts may pass a bodies list instead)"});
    let sides = json!([{"const": "-x", "title": "-X"}, {"const": "+x", "title": "+X"}, {"const": "-y", "title": "-Y"},
        {"const": "+y", "title": "+Y"}, {"const": "-z", "title": "-Z"}, {"const": "+z", "title": "+Z"}]);
    let sf = json!({"type": "number", "title": "Safety factor", "default": 2.0, "minimum": 1.0, "maximum": 10.0,
        "description": "Allowable stress = yield strength (or tensile strength when there is no yield) / safety factor"});
    let custom_only = json!({"field": "load_case", "eq": "custom"});
    let mut body_or_library = vec![json!({"const": "body", "title": "The body's own material"})];
    body_or_library.extend(one_of.iter().cloned());
    let mut commands = [
        "document.inspect",
        "inspect.measure",
        "material.assign",
        "material.create",
        "material.list",
        "model.faces",
        "model.mesh",
        "sketch.create",
        "sketch.finish",
        "sketch.line",
        "sketch.spline.fit_point",
        "solid.box",
        "solid.cylinder",
        "solid.extrude",
        "solid.hole",
        "solid.sphere",
    ];
    commands.sort_unstable();

    let entries = json!([
        {"name": "quick-design", "effect": "edit", "job": true,
         "input_schema": form("Quick design", "Say what it carries and what it is made of. The plugin picks every other value, \
    builds the part and tells you in one line whether it holds.", "quick_design", json!({
            "kind": {"type": "string", "title": "What it is", "default": "wall-bracket", "oneOf": [
                {"const": "wall-bracket", "title": "Wall bracket (a hook: the weight hangs at the tip)", "x-solidcraft-icon": "icons/quick_design.svg"},
                {"const": "shelf", "title": "Shelf bracket (the weight lies along the top)", "x-solidcraft-icon": "icons/shelf.svg"}]},
            "weight_kg": {"type": "number", "title": "Weight it carries", "unit": "kg", "default": 5, "minimum": 0.01, "maximum": 10000,
                          "description": "On this one bracket: a shelf on two brackets gives each half the shelf load"},
            "material": {"type": "string", "title": "Material", "default": "petg-printed", "oneOf": one_of},
            "size_mm": {"type": "number", "title": "Size", "unit": "mm", "default": 150, "minimum": 40, "maximum": 1000,
                        "description": "How far it sticks out from the wall"}}), &[])},
        {"name": "apply-material", "effect": "edit",
         "input_schema": form("Apply material", "Gives a body a library material with its full engineering card (strength, \
    stiffness, density), so its mass and every check use real values.", "apply_material", json!({
            "material": {"type": "string", "title": "Material", "default": "aluminium-6061-t6", "oneOf": one_of,
                         "description": "Creates this material with its engineering card in the design (once) and assigns it"},
            "body": body}), &["material"])},
        {"name": "material-report", "effect": "read",
         "input_schema": form("Material report", "Per body: material, volume, mass, stiffness, strength and the stress it may \
    carry at the safety factor. Changes nothing.", "material_report", json!({"body": body, "safety_factor": sf}), &[])},
        {"name": "materials", "effect": "read",
         "input_schema": form("Material library", "Lists the library's materials with their strength, stiffness and density, \
    and the sources of the values. Changes nothing.", "materials", json!({
            "family": {"type": "string", "title": "Family", "default": "any", "oneOf": [
                {"const": "any", "title": "All materials"}, {"const": "metal", "title": "Metals"},
                {"const": "polymer", "title": "Plastics"}]},
            "safety_factor": sf}), &[])},
        {"name": "stress-check", "effect": "read",
         "input_schema": form("Stress check", "Holds a flat part where you say, pushes where you say, and reports the highest \
    stress, the safety factor (pass or fail), how far it bends and a heat map. Changes nothing.", "stress_check", json!({
            "fixed": heading("Held and loaded", json!({"type": "string", "title": "Fixed faces",
                "description": "Where the part is held: a face name (F1:-x, F2:bore:side:0), its number, or a side (-x, +y ...); several with commas"})),
            "load": {"type": "string", "title": "Load faces", "description": "Where the force acts, as for Fixed faces; the force is spread evenly over them"},
            "force_x": {"type": "number", "title": "Force X", "unit": "N", "default": 0, "minimum": -1000000000, "maximum": 1000000000},
            "force_y": {"type": "number", "title": "Force Y", "unit": "N", "default": -100, "minimum": -1000000000, "maximum": 1000000000},
            "force_z": {"type": "number", "title": "Force Z", "unit": "N", "default": 0, "minimum": -1000000000, "maximum": 1000000000},
            "body": heading("Part", json!({"type": "string", "title": "Body", "default": "", "description": "The body to check; empty when the design has one body"})),
            "material": {"type": "string", "title": "Material", "default": "body", "oneOf": body_or_library},
            "safety_factor": {"type": "number", "title": "Safety factor needed", "default": 2.0, "minimum": 1.0, "maximum": 10.0},
            "plane": {"type": "string", "title": "Plate plane", "default": "auto", "oneOf": [
                {"const": "auto", "title": "Automatic (across the thinnest direction)"},
                {"const": "xy", "title": "XY (thickness along Z)"}, {"const": "xz", "title": "XZ (thickness along Y)"},
                {"const": "yz", "title": "YZ (thickness along X)"}]},
            "cycling": heading("Fatigue", json!({"type": "string", "title": "Fatigue (cycling load)", "default": "none",
                "oneOf": [{"const": "none", "title": "None (static load only)"},
                          {"const": "pulsating", "title": "Pulsating (0 to the full force)"},
                          {"const": "reversed", "title": "Reversed (full force both ways)"}],
                "description": "Goodman check against the material's endurance limit (wrought steels only for now); no fatigue data means no pass"})),
            "resolution": heading("Accuracy", json!({"type": "integer", "title": "Cells along the longer side", "default": 240, "minimum": 10, "maximum": 400})),
            "verify": {"type": "boolean", "title": "Verify with the grid", "default": false,
                       "description": "Also solve at half the resolution (needs 20 cells or more): the reply says converged only when peak stress and displacement settle (5 % / 2 %); else no verdict"},
            "picture": {"type": "boolean", "title": "Text heat map", "default": true}}), &["fixed", "load"])},
        {"name": "flow-check", "effect": "read",
         "input_schema": form("Flow check", "For a flat fluid passage drawn as a part (the body is the fluid): fluid goes in \
    at one side and out at another; reports the pressure loss, the flow rate and a speed map. Slow, viscous flow in 2D. \
    Changes nothing.", "flow_check", json!({
            "inlet": heading("Flow", json!({"type": "string", "title": "Inlet side", "default": "-x", "oneOf": sides,
                "description": "The side of the passage's bounding box where the fluid comes in; the passage must meet it in one opening"})),
            "outlet": {"type": "string", "title": "Outlet side", "default": "+x", "oneOf": sides, "description": "Where the fluid leaves (no back pressure)"},
            "mean_speed": {"type": "number", "title": "Mean inlet speed", "unit": "mm/s", "default": 1.0, "minimum": 0.000001, "maximum": 1000000},
            "viscosity": {"type": "number", "title": "Viscosity", "unit": "Pa·s", "default": 0.1, "minimum": 0.000001, "maximum": 1000000,
                "description": "Dynamic viscosity: water 0.001, light oil about 0.1, honey about 10"},
            "density": {"type": "number", "title": "Density", "unit": "kg/m³", "default": 900, "minimum": 1, "maximum": 30000,
                "description": "Only for the Reynolds number, which says whether slow-flow results hold (below 1)"},
            "body": heading("Part", json!({"type": "string", "title": "Body", "default": "", "description": "The fluid passage; empty when the design has one body"})),
            "plane": {"type": "string", "title": "Passage plane", "default": "auto", "oneOf": [
                {"const": "auto", "title": "Automatic (across the thinnest direction)"},
                {"const": "xy", "title": "XY (depth along Z)"}, {"const": "xz", "title": "XZ (depth along Y)"},
                {"const": "yz", "title": "YZ (depth along X)"}]},
            "resolution": heading("Accuracy", json!({"type": "integer", "title": "Cells along the longer side", "default": 128, "minimum": 10, "maximum": 1024,
                "description": "The grid may have at most 131,072 cells: up to 352 for a square passage, 704 for one four times as long as wide"})),
            "picture": {"type": "boolean", "title": "Text speed map", "default": true}}), &[])},
        {"name": "optimise-plate", "effect": "edit", "job": true,
         "input_schema": form("Optimise plate", "Finds the stiffest (or lightest) shape for a flat plate with the supports and \
    loads you choose, and draws it as a new body. Only the Plate and Supports sections are needed; \
    the rest have working defaults.", "optimise_plate", json!({
            "width_mm": heading("Plate", json!({"type": "number", "title": "Width", "unit": "mm", "default": 200, "minimum": 1, "maximum": 10000,
                "description": "Along X; the fixed edge is at X = 0"})),
            "height_mm": {"type": "number", "title": "Height", "unit": "mm", "default": 100, "minimum": 1, "maximum": 10000,
                          "description": "Along Y; rounded to whole grid cells"},
            "thickness_mm": {"type": "number", "title": "Thickness", "unit": "mm", "default": 10, "minimum": 0.1, "maximum": 1000},
            "material": {"type": "string", "title": "Material", "default": "aluminium-6061-t6", "oneOf": one_of},
            "load_case": heading("Supports and loads", json!({"type": "string", "title": "Load case", "default": "cantilever", "oneOf": [
                {"const": "cantilever", "title": "Cantilever (left edge fixed, load at right middle)", "x-solidcraft-icon": "icons/load_cantilever.svg"},
                {"const": "mbb", "title": "MBB half beam (symmetric, load at top left)", "x-solidcraft-icon": "icons/load_mbb.svg"},
                {"const": "custom", "title": "Custom (from Setup)", "x-solidcraft-icon": "icons/load_custom.svg"}]})),
            // hidden fields are left out of the run; the engine ignores each one in the case that hides it
            "force_n": {"type": "number", "title": "Force", "unit": "N", "default": 500, "minimum": 0.001, "maximum": 1000000000,
                        "description": "Sets the stress level: the deflection and strength estimates, and with goal Lightest also the shape",
                        "x-solidcraft-visible-when": {"not": custom_only}},
            "setup": {"type": "string", "title": "Setup", "default": "", "x-solidcraft-visible-when": custom_only,
                      "description": "mm from the lower-left corner, N and N mm: fixed=left or x0:y0:x1:y1; roller=bottom or x0:y0:x1:y1:y (held that way, slides the other); pin=x:y:d:ring (bolt hole held); load=x:y:fx:fy; line=x0:y0:x1:y1:fx:fy (spread along a line); bearing=x:y:d:ring:fx:fy (pin pushing in a hole); moment=x:y:d:ring:M; keep=x0:y0:x1:y1; hole=x:y:d:ring; | before the next load case in the load lists"},
            "combine": {"type": "string", "title": "Several load cases", "default": "sum", "x-solidcraft-visible-when": custom_only, "oneOf": [
                {"const": "sum", "title": "Sum of the load cases"}, {"const": "worst", "title": "Worst load case"}],
                "description": "Load cases split by | in load=; with goal stiffness: add them up, or make the worst one as stiff as possible"},
            "goal": heading("Goal", json!({"type": "string", "title": "Goal", "default": "stiffness", "oneOf": [
                {"const": "stiffness", "title": "Stiffest at the material share"},
                {"const": "lightest", "title": "Lightest under the stress limit (yield / safety factor)"}],
                "description": "Lightest finds its own material share and keeps the stress of every load case under yield / safety factor"})),
            "volume_share": {"type": "number", "title": "Material share", "default": 0.4, "minimum": 0.1, "maximum": 0.9,
                             "x-solidcraft-visible-when": {"field": "goal", "eq": "stiffness"}},
            "safety_factor": {"type": "number", "title": "Safety factor needed", "default": 2.0, "minimum": 1.0, "maximum": 10.0,
                              "description": "The result's strength estimate is checked against yield (or tensile) / this"},
            "max_deflection_mm": {"type": "number", "title": "Deflection limit", "unit": "mm", "default": 0, "minimum": 0, "maximum": 10000,
                                  "description": "0 = none. Goal Lightest keeps every load case's load-weighted deflection under it; goal Stiffness only checks it"},
            "symmetry": heading("Shape rules", json!({"type": "string", "title": "Symmetry", "default": "none", "oneOf": [
                {"const": "none", "title": "None"}, {"const": "left-right", "title": "Left-right mirror"},
                {"const": "top-bottom", "title": "Top-bottom mirror"}, {"const": "both", "title": "Both"}],
                "description": "The shape stays mirrored whatever the loads"})),
            "build_direction": {"type": "string", "title": "Build direction", "default": "none", "oneOf": [
                {"const": "none", "title": "None (no printing limit)"}, {"const": "up", "title": "Up (baseplate at the bottom edge)"},
                {"const": "down", "title": "Down (baseplate at the top edge)"}, {"const": "left", "title": "Left (baseplate at the right edge)"},
                {"const": "right", "title": "Right (baseplate at the left edge)"}],
                "description": "The way the part grows from its baseplate when printed standing in the sketch plane; no wall then leans more than 45 degrees and nothing floats. Not with a mirror plane across it"},
            "repeat_x": {"type": "integer", "title": "Pattern along the width", "default": 1, "minimum": 1, "maximum": 8,
                         "description": "The shape is made of this many equal sections side by side (1 = no pattern); the cells are adjusted to fit"},
            "repeat_y": {"type": "integer", "title": "Pattern along the height", "default": 1, "minimum": 1, "maximum": 8,
                         "description": "Equal sections stacked along the height (1 = no pattern)"},
            "filter_radius": {"type": "number", "title": "Smallest member (cells)", "default": 2, "minimum": 1, "maximum": 4},
            "round_mm": {"type": "number", "title": "Corner rounding", "unit": "mm", "default": 0, "minimum": 0, "maximum": 10000,
                         "description": "Fillet radius where members meet (0 = none); adds a little material, never thins a member"},
            "cells": heading("Detail and time", json!({"type": "integer", "title": "Cells across the width", "default": 80, "minimum": 20, "maximum": 240,
                "description": "More cells give finer detail and take longer; rounded to a multiple of 4; the whole grid is capped at 30000 cells"})),
            "iterations": {"type": "integer", "title": "Design iterations", "default": 60, "minimum": 10, "maximum": 150},
            "name": heading("Result", json!({"type": "string", "title": "Body name", "default": "Optimised plate"})),
            "compare_materials": {"type": "boolean", "title": "Compare materials", "default": false,
                                  "description": "Also list the drawn shape in every library material: mass, deflection, safety factor, the thickness for the safety factor"}}), &[])},
        {"name": "bar-bracket", "effect": "edit", "job": true,
         "input_schema": form("Bar bracket", "Designs a wall bracket of round bars between a screw plate and a load pad, each bar \
    sized for strength and buckling, and builds it with its screw holes.", "bar_bracket", json!({
            "force_down_n": heading("Load", json!({"type": "number", "title": "Load down", "unit": "N", "default": 50, "minimum": 0, "maximum": 1000000,
                "description": "What hangs on the pad (kg x 9.81)"})),
            "force_side_n": {"type": "number", "title": "Load sideways", "unit": "N", "default": 15, "minimum": 0, "maximum": 1000000,
                             "description": "Checked both ways, together with the down load"},
            "knock": {"type": "number", "title": "Knock factor", "default": 1.5, "minimum": 1, "maximum": 10,
                      "description": "Every force times this, a margin for knocks"},
            "reach_mm": heading("Size", json!({"type": "number", "title": "Reach", "unit": "mm", "default": 150, "minimum": 20, "maximum": 5000,
                "description": "Wall to the far face of the load pad (along X)"})),
            "pad_mm": {"type": "number", "title": "Load pad size", "unit": "mm", "default": 20, "minimum": 2, "maximum": 5000},
            "plate_width_mm": {"type": "number", "title": "Plate width (Y)", "unit": "mm", "default": 80, "minimum": 10, "maximum": 5000},
            "plate_height_mm": {"type": "number", "title": "Plate height (Z)", "unit": "mm", "default": 100, "minimum": 10, "maximum": 5000},
            "plate_thickness_mm": {"type": "number", "title": "Plate thickness", "unit": "mm", "default": 5, "minimum": 1, "maximum": 100},
            "holes": heading("Screw holes", json!({"type": "string", "title": "Screw holes (y:z)", "default": "-6.5:41,-6.5:-41",
                "description": "Hole centres on the plate in mm, y:z with commas; empty for none"})),
            "hole_mm": {"type": "number", "title": "Hole diameter", "unit": "mm", "default": 5.5, "minimum": 0.5, "maximum": 50,
                        "x-solidcraft-enabled-when": {"not": {"field": "holes", "eq": ""}}},
            "sink_mm": {"type": "number", "title": "Countersink diameter", "unit": "mm", "default": 10.4, "minimum": 0.5, "maximum": 100,
                        "x-solidcraft-enabled-when": {"not": {"field": "holes", "eq": ""}}},
            "material": heading("Material", json!({"type": "string", "title": "Material", "default": "petg-printed", "oneOf": one_of})),
            "safety_factor": {"type": "number", "title": "Safety factor", "default": 4, "minimum": 1, "maximum": 10},
            "print": {"type": "string", "title": "Printed layers", "default": "x", "oneOf": [
                {"const": "x", "title": "Stacked along X (plate on the bed)"}, {"const": "y", "title": "Along Y (on its side)"},
                {"const": "z", "title": "Along Z (upright)"}, {"const": "none", "title": "Not printed (same in every direction)"}]},
            "min_diameter_mm": heading("Bars", json!({"type": "number", "title": "Thinnest bar", "unit": "mm", "default": 5, "minimum": 0.5, "maximum": 200})),
            "grid": {"type": "integer", "title": "Nodes per side", "default": 3, "minimum": 2, "maximum": 4},
            "layers": {"type": "integer", "title": "Node layers", "default": 3, "minimum": 1, "maximum": 4},
            "sizing": {"type": "string", "title": "Bar sizing", "default": "gradient", "oneOf": [
                {"const": "gradient", "title": "Gradient (lightest bars that meet strength and buckling; falls back to fully stressed)"},
                {"const": "fsd", "title": "Fully stressed design (each bar to its own force)"}]},
            "name": heading("Result", json!({"type": "string", "title": "Body name", "default": "Bar bracket"}))}), &[])},
        {"name": "optimise-block", "effect": "edit", "job": true,
         "input_schema": form("Optimise block", "Finds the stiffest 3D shape inside a box, held on one face and loaded at one or more points, \
    and builds it as a new body of smooth-sided layers (a coarse first look: model over it or refine it). \
    Only the Box and Support and load sections are needed.", "optimise_block", json!({
            "width_mm": heading("Box", json!({"type": "number", "title": "Width", "unit": "mm", "default": 120, "minimum": 1, "maximum": 10000,
                "description": "Along X, from X = 0"})),
            "depth_mm": {"type": "number", "title": "Depth", "unit": "mm", "default": 40, "minimum": 1, "maximum": 10000, "description": "Along Y, from Y = 0"},
            "height_mm": {"type": "number", "title": "Height", "unit": "mm", "default": 60, "minimum": 1, "maximum": 10000, "description": "Along Z, from Z = 0"},
            "material": {"type": "string", "title": "Material", "default": "aluminium-6061-t6", "oneOf": one_of},
            "fixed_side": heading("Support and load", json!({"type": "string", "title": "Held face", "default": "left", "oneOf": [
                {"const": "left", "title": "Left (X = 0)"}, {"const": "right", "title": "Right (X = width)"},
                {"const": "front", "title": "Front (Y = 0)"}, {"const": "back", "title": "Back (Y = depth)"},
                {"const": "bottom", "title": "Bottom (Z = 0)"}, {"const": "top", "title": "Top (Z = height)"}]})),
            "load_at": {"type": "string", "title": "Load point", "default": "opposite", "oneOf": [
                {"const": "opposite", "title": "Middle of the opposite face"}, {"const": "point", "title": "A point I give"}]},
            "load_x_mm": {"type": "number", "title": "Load point X", "unit": "mm", "default": 120, "minimum": 0, "maximum": 10000, "x-solidcraft-visible-when": {"field": "load_at", "eq": "point"}},
            "load_y_mm": {"type": "number", "title": "Load point Y", "unit": "mm", "default": 20, "minimum": 0, "maximum": 10000, "x-solidcraft-visible-when": {"field": "load_at", "eq": "point"}},
            "load_z_mm": {"type": "number", "title": "Load point Z", "unit": "mm", "default": 30, "minimum": 0, "maximum": 10000, "x-solidcraft-visible-when": {"field": "load_at", "eq": "point"}},
            "force_x_n": {"type": "number", "title": "Force X", "unit": "N", "default": 0, "minimum": -1000000000, "maximum": 1000000000},
            "force_y_n": {"type": "number", "title": "Force Y", "unit": "N", "default": 0, "minimum": -1000000000, "maximum": 1000000000},
            "force_z_n": {"type": "number", "title": "Force Z", "unit": "N", "default": -500, "minimum": -1000000000, "maximum": 1000000000,
                          "description": "The force is spread over the nodes within about one cell of the load point"},
            "more_loads": {"type": "string", "title": "More loads", "default": "", "maxLength": 400,
                           "description": "Up to 3 more loads, each its own load case (the design holds each one on its own): X:Y:Z:FX:FY:FZ in mm and N, split by ; e.g. 60:0:60:0:200:0"},
            "volume_share": heading("Design", json!({"type": "number", "title": "Material share", "default": 0.3, "minimum": 0.05, "maximum": 0.9,
                "description": "Share of the box to keep"})),
            "cells": {"type": "integer", "title": "Cells along the longest side", "default": 24, "minimum": 6, "maximum": 80,
                      "description": "Cube cells; a thin side gets smaller cells (at least 4 from the held face across, 2 the other ways). More cells give finer shapes and take much longer. Inside SolidCraft at most 2,400 cells in all (24 along the default box)"},
            "iterations": {"type": "integer", "title": "Design iterations", "default": 60, "minimum": 10, "maximum": 300,
                           "description": "The most it runs. Inside SolidCraft it plans for fewer when the plugin's fuel pays for fewer (at least 12): about 12 at 24 cells along the default box, 29 at 20"},
            "outside": {"type": "boolean", "title": "Calculate outside SolidCraft", "default": false,
                        "description": "Calculates nothing here: shows the topo3d command for these settings instead. A run too big for one plugin call does the same by itself"},
            "build_plate": {"type": "string", "title": "Printed on", "default": "none", "oneOf": [
                {"const": "none", "title": "None (no printing limit)"},
                {"const": "bottom", "title": "Bottom face (prints upward along Z)"}, {"const": "top", "title": "Top face"},
                {"const": "left", "title": "Left face"}, {"const": "right", "title": "Right face"},
                {"const": "front", "title": "Front face"}, {"const": "back", "title": "Back face"}],
                "description": "The face on the printer's build plate: no wall then leans more than 45 degrees from the print direction and nothing floats"},
            "safety_factor": {"type": "number", "title": "Safety factor needed", "default": 2.0, "minimum": 1.0, "maximum": 10.0},
            "name": {"type": "string", "title": "Body name", "default": "Block design"}}), &[])},
        {"name": "solver-benchmark", "effect": "read",
         "input_schema": form("Solver speed test", "Runs the plate optimiser on a test problem and reports the work it took. \
    A tool for developers; changes nothing.", "solver_benchmark", json!({
            "load": heading("Test problem", json!({"type": "string", "title": "Test case", "default": "cantilever", "oneOf": [
                {"const": "cantilever", "title": "Cantilever (left edge fixed, load at right middle)", "x-solidcraft-icon": "icons/load_cantilever.svg"},
                {"const": "mbb", "title": "MBB beam (half, symmetric)", "x-solidcraft-icon": "icons/load_mbb.svg"}]})),
            "nx": {"type": "integer", "title": "Cells along X", "default": 60, "minimum": 2, "maximum": 2000},
            "ny": {"type": "integer", "title": "Cells along Y", "default": 30, "minimum": 2, "maximum": 2000},
            "iterations": {"type": "integer", "title": "Design iterations", "default": 50, "minimum": 1, "maximum": 1000},
            "volfrac": {"type": "number", "title": "Material share", "default": 0.5, "minimum": 0.05, "maximum": 0.95},
            "rmin": {"type": "number", "title": "Filter radius (cells)", "default": 1.5, "minimum": 1, "maximum": 10},
            "solver": heading("Solver", json!({"type": "string", "title": "Solver", "default": "multigrid", "oneOf": [
                {"const": "multigrid", "title": "Multigrid (fast)"}, {"const": "jacobi", "title": "Jacobi (simple, for comparison)"}]})),
            "cg_tol": {"type": "number", "title": "Solver tolerance", "default": 1e-6, "minimum": 1e-12, "maximum": 0.1},
            "cg_max": {"type": "integer", "title": "Solver step limit", "default": 20000, "minimum": 1, "maximum": 100000},
            "picture": {"type": "boolean", "title": "Text picture of the result", "default": true}}), &[])},
    ]);

    json!({
        "id": "gen-design-engine",
        "name": "Generative Design Engine",
        "version": version,
        "description": "Quick bracket from weight + material, material library (sourced cards), material report, 2D stress check \
    with safety factor, plate and 3D block optimisers, round-bar bracket designer. Third-party plugin, not affiliated with SolidCraft.",
        // icons, ribbon groups, long jobs, dialog headings and conditions need SolidCraft 0.51.0 or newer, and
        // control.usage() (Optimise block reads its fuel) 0.66.0: a host without it cannot load the plugin
        "min_host_version": "0.66.0",
        "capabilities": ["commands@0.2"],
        "runtime": {
            "module": "plugin.wasm",
            "entries": entries,
            "commands": commands,
            // 128 MiB: SolidCraft's default ceiling, so no preference change; the flow check's 131,072 cells need ~80 MB
            "limits": {"fuel": 100_000_000_000_u64, "memory_mib": 128, "deadline_ms": 30000},
            // Model tab › Plugins: three drop-down buttons instead of one button per entry
            "ribbon_groups": [
                {"label": "Generative design", "icon": "icons/gen_design.svg", "entries": ["quick-design", "optimise-plate", "optimise-block", "bar-bracket"]},
                {"label": "Check", "icon": "icons/stress_check.svg", "entries": ["stress-check", "flow-check", "solver-benchmark"]},
                {"label": "Materials", "icon": "icons/materials.svg", "entries": ["apply-material", "material-report", "materials"]},
            ],
        },
    })
}

/// plugin.json's text: pretty, but one line per entry, which keeps the file readable and under
/// the manifest cap (the material dropdown is repeated in several entries).
fn manifest_text(manifest: &Value) -> Result<String, String> {
    let mut shell = manifest.clone();
    let entries = manifest["runtime"]["entries"].as_array().ok_or("no entries")?;
    shell["runtime"]["entries"] = Value::Array((0..entries.len()).map(|k| json!(format!("@@{k}@@"))).collect());
    let mut text = serde_json::to_string_pretty(&shell).map_err(|e| e.to_string())?;
    for (k, e) in entries.iter().enumerate() {
        text = text.replace(&format!("\"@@{k}@@\""), &serde_json::to_string(e).map_err(|e| e.to_string())?);
    }
    text.push('\n');
    let back: Value = serde_json::from_str(&text).map_err(|e| format!("plugin.json is not valid JSON: {e}"))?;
    if &back != manifest {
        return Err("plugin.json does not read back as the manifest".into());
    }
    if text.len() > MAX_MANIFEST_BYTES {
        return Err("plugin.json would exceed SolidCraft's 64 KiB manifest cap".into());
    }
    if manifest["description"].as_str().is_some_and(|d| d.chars().count() > MAX_DESCRIPTION_CHARS) {
        return Err(format!("description over {MAX_DESCRIPTION_CHARS} characters"));
    }
    Ok(text)
}

/// A float as a Rust literal (always with a dot or an exponent).
fn rust_f64(v: f64) -> String {
    let text = format!("{v:?}");
    if text.contains(['.', 'e', 'i', 'N']) { text } else { format!("{text}.0") }
}

fn quoted(words: &[&str]) -> String {
    words.iter().map(|w| format!("{w:?}")).collect::<Vec<_>>().join(", ")
}

/// What a field accepts, as a `schema::Kind` expression.
fn kind(spec: &Value, lib_ids: &[&str]) -> Result<String, String> {
    let choices: Vec<&str> = spec["oneOf"].as_array().map(|a| a.iter().filter_map(|o| o["const"].as_str()).collect()).unwrap_or_default();
    if !choices.is_empty() && lib_ids.iter().all(|id| choices.contains(id)) {
        let extra: Vec<&str> = choices.iter().copied().filter(|c| !lib_ids.contains(c)).collect();
        return Ok(format!("Kind::Material {{ extra: &[{}] }}", quoted(&extra)));
    }
    if !choices.is_empty() {
        return Ok(format!("Kind::Choice(&[{}])", quoted(&choices)));
    }
    let bound = |key: &str, none: &str| spec[key].as_f64().map_or(none.to_string(), rust_f64);
    match spec["type"].as_str() {
        Some("number") => {
            Ok(format!("Kind::Number {{ min: {}, max: {} }}", bound("minimum", "f64::NEG_INFINITY"), bound("maximum", "f64::INFINITY")))
        }
        Some("integer") => match (spec["minimum"].as_i64(), spec["maximum"].as_i64()) {
            (Some(lo), Some(hi)) => Ok(format!("Kind::Integer {{ min: {lo}, max: {hi} }}")),
            _ => Err(format!("integer field without whole-number bounds: {spec}")),
        },
        Some("boolean") => Ok("Kind::Bool".into()),
        Some("string" | "array") => Ok("Kind::Text".into()),
        _ => Err(format!("no schema kind for {spec}")),
    }
}

fn schema_rows(manifest: &Value, lib_ids: &[&str]) -> Result<Vec<String>, String> {
    let mut rows = Vec::new();
    for e in manifest["runtime"]["entries"].as_array().ok_or("no entries")? {
        let entry = e["name"].as_str().ok_or("entry without a name")?;
        for (name, spec) in e["input_schema"]["properties"].as_object().ok_or("entry without properties")? {
            rows.push(format!("    Field {{ entry: {entry:?}, name: {name:?}, kind: {} }},", kind(spec, lib_ids)?));
        }
    }
    Ok(rows)
}

fn schema_rs(rows: &[String]) -> String {
    format!(
        "// @generated by `cargo xtask manifest` (xtask/src/manifest.rs) from the field definitions that also write plugin.json.
// Do not edit: change the generator and run it (`cargo xtask build` does). CI fails when this file is stale.
//! Every entry's input fields with their ranges and choices, exactly as the dialog offers them.

/// What a field accepts.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Kind {{
    /// A finite number from `min` to `max` (either may be infinite: no bound).
    Number {{ min: f64, max: f64 }},
    /// A whole number from `min` to `max`.
    Integer {{ min: i64, max: i64 }},
    /// One of these words.
    Choice(&'static [&'static str]),
    /// A library material id, or one of `extra`.
    Material {{ extra: &'static [&'static str] }},
    /// Free text (checked by the entry).
    Text,
    Bool,
}}

/// One input field of one entry.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Field {{
    pub entry: &'static str,
    pub name: &'static str,
    pub kind: Kind,
}}

/// All fields of all entries, in plugin.json order.
pub const FIELDS: &[Field] = &[
{}
];
",
        rows.join("\n")
    )
}

/// The README header "Version X.Y.Z: an engineering **material library** (N materials" with this
/// version and count; it must appear exactly once (tests/manifest.rs pins it).
fn readme_header(readme: &str, version: &str, count: usize) -> Result<String, String> {
    let err = || "README.md: the header line 'Version X: an engineering **material library** (N materials' must appear exactly once".to_string();
    if readme.matches(README_MARK).count() != 1 {
        return Err(err());
    }
    let mark = readme.find(README_MARK).ok_or_else(err)?;
    let start = readme[..mark].rfind("Version ").ok_or_else(err)?;
    let old_version = &readme[start + "Version ".len()..mark];
    let after = &readme[mark + README_MARK.len()..];
    let digits = after.len() - after.trim_start_matches(|c: char| c.is_ascii_digit()).len();
    if old_version.is_empty()
        || !old_version.chars().all(|c| c.is_ascii_digit() || c == '.')
        || digits == 0
        || !after[digits..].starts_with(" materials")
    {
        return Err(err());
    }
    let tail = &after[digits..];
    Ok(format!("{}Version {version}{README_MARK}{count}{tail}", &readme[..start]))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn readme_header_is_rewritten_once() {
        let text = "# x\nVersion 0.1.0: an engineering **material library** (3 materials, more)\n";
        assert_eq!(readme_header(text, "0.2.0", 5).unwrap(), "# x\nVersion 0.2.0: an engineering **material library** (5 materials, more)\n");
        assert!(readme_header("no header", "0.2.0", 5).is_err());
    }

    #[test]
    fn crate_version_reads_the_package_table() {
        assert_eq!(crate_version("[package]\nname = \"a\"\nversion = \"1.2.3\"\n[dependencies]\nversion = \"9\"\n").unwrap(), "1.2.3");
    }

    #[test]
    fn floats_stay_rust_float_literals() {
        assert_eq!(rust_f64(2.0), "2.0");
        assert_eq!(rust_f64(1e-12), "1e-12");
        assert_eq!(rust_f64(-1e9), "-1000000000.0");
    }
}
