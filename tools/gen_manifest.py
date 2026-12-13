#!/usr/bin/env python3
"""Write plugin.json from materials/library.json, so the Material dropdown always matches the library,
and the version and material count in the README header from Cargo.toml and the library.
Also writes src/schema.rs, the same field definitions as a Rust table the engine checks against.
Run from anywhere: python3 -I tools/gen_manifest.py (CI fails when plugin.json, src/schema.rs or README.md change)"""
import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
# the crate version is the one source; plugin.json and the README follow it
_cargo = (ROOT / "Cargo.toml").read_text(encoding="utf-8")
_m = re.search(r'^\[package\][^\[]*?^version\s*=\s*"([^"]+)"', _cargo, re.M | re.S)
if not _m:
    sys.exit("no [package] version in Cargo.toml")
VERSION = _m.group(1)

lib = json.loads((ROOT / "materials" / "library.json").read_text(encoding="utf-8"))
one_of = [{"const": m["id"], "title": m["name"]} for m in lib["materials"]]
body = {"type": "string", "title": "Body", "default": "",
        "description": "A body name; empty means every body in the design (scripts may pass a bodies list instead)"}
sf = {"type": "number", "title": "Safety factor", "default": 2.0, "minimum": 1.0, "maximum": 10.0,
      "description": "Allowable stress = yield strength (or tensile strength when there is no yield) / safety factor"}


def form(title, intro, icon, properties, required=()):
    """An entry's input schema as SolidCraft (0.51+) draws it: the title and icon on its ribbon button, menu row
    and dialog header, the intro under the header, the fields in the order written here, under foldable headings."""
    schema = {"type": "object", "title": title, "description": intro, "x-solidcraft-icon": f"icons/{icon}.svg",
              "x-solidcraft-field-order": "declared"}
    if any("x-solidcraft-section" in p for p in properties.values()):
        schema["x-solidcraft-sections"] = "collapsible"
    if required:
        schema["required"] = list(required)
    schema["properties"] = properties
    return schema


def heading(title, spec):
    """spec with a section heading drawn above it (it starts the section)."""
    return {**spec, "x-solidcraft-section": title}


custom_only = {"field": "load_case", "eq": "custom"}
manifest = {
    "id": "gen-design-engine",
    "name": "Generative Design Engine",
    "version": VERSION,
    "description": "Quick bracket from weight + material, material library (sourced cards), material report, 2D stress check "
                   "with safety factor, plate and 3D block optimisers, round-bar bracket designer. Third-party plugin, not affiliated with SolidCraft.",
    # icons, ribbon groups, long jobs, dialog headings and conditions all need SolidCraft 0.51.0 or newer
    "min_host_version": "0.51.0",
    "capabilities": ["commands@0.1"],
    "runtime": {
        "module": "plugin.wasm",
        "entries": [
            {"name": "quick-design", "effect": "edit", "job": True,
             "input_schema": form("Quick design", "Say what it carries and what it is made of. The plugin picks every other value, "
                                  "builds the part and tells you in one line whether it holds.", "quick_design", {
                 "kind": {"type": "string", "title": "What it is", "default": "wall-bracket", "oneOf": [
                     {"const": "wall-bracket", "title": "Wall bracket (a hook: the weight hangs at the tip)", "x-solidcraft-icon": "icons/quick_design.svg"},
                     {"const": "shelf", "title": "Shelf bracket (the weight lies along the top)", "x-solidcraft-icon": "icons/shelf.svg"}]},
                 "weight_kg": {"type": "number", "title": "Weight it carries", "unit": "kg", "default": 5, "minimum": 0.01, "maximum": 10000,
                               "description": "On this one bracket: a shelf on two brackets gives each half the shelf load"},
                 "material": {"type": "string", "title": "Material", "default": "petg-printed", "oneOf": one_of},
                 "size_mm": {"type": "number", "title": "Size", "unit": "mm", "default": 150, "minimum": 40, "maximum": 1000,
                             "description": "How far it sticks out from the wall"}})},
            {"name": "apply-material", "effect": "edit",
             "input_schema": form("Apply material", "Gives a body a library material with its full engineering card (strength, "
                                  "stiffness, density), so its mass and every check use real values.", "apply_material", {
                 "material": {"type": "string", "title": "Material", "default": "aluminium-6061-t6", "oneOf": one_of,
                              "description": "Creates this material with its engineering card in the design (once) and assigns it"},
                 "body": body}, required=["material"])},
            {"name": "material-report", "effect": "read",
             "input_schema": form("Material report", "Per body: material, volume, mass, stiffness, strength and the stress it may "
                                  "carry at the safety factor. Changes nothing.", "material_report", {"body": body, "safety_factor": sf})},
            {"name": "materials", "effect": "read",
             "input_schema": form("Material library", "Lists the library's materials with their strength, stiffness and density, "
                                  "and the sources of the values. Changes nothing.", "materials", {
                 "family": {"type": "string", "title": "Family", "default": "any", "oneOf": [
                     {"const": "any", "title": "All materials"}, {"const": "metal", "title": "Metals"},
                     {"const": "polymer", "title": "Plastics"}]},
                 "safety_factor": sf})},
            {"name": "stress-check", "effect": "read",
             "input_schema": form("Stress check", "Holds a flat part where you say, pushes where you say, and reports the highest "
                                  "stress, the safety factor (pass or fail), how far it bends and a heat map. Changes nothing.", "stress_check", {
                 "fixed": heading("Held and loaded", {"type": "string", "title": "Fixed faces",
                           "description": "Where the part is held: a face name (F1:-x, F2:bore:side:0), its number, or a side (-x, +y ...); several with commas"}),
                 "load": {"type": "string", "title": "Load faces", "description": "Where the force acts, as for Fixed faces; the force is spread evenly over them"},
                 "force_x": {"type": "number", "title": "Force X", "unit": "N", "default": 0, "minimum": -1000000000, "maximum": 1000000000},
                 "force_y": {"type": "number", "title": "Force Y", "unit": "N", "default": -100, "minimum": -1000000000, "maximum": 1000000000},
                 "force_z": {"type": "number", "title": "Force Z", "unit": "N", "default": 0, "minimum": -1000000000, "maximum": 1000000000},
                 "body": heading("Part", {"type": "string", "title": "Body", "default": "", "description": "The body to check; empty when the design has one body"}),
                 "material": {"type": "string", "title": "Material", "default": "body", "oneOf":
                     [{"const": "body", "title": "The body's own material"}] + one_of},
                 "safety_factor": {"type": "number", "title": "Safety factor needed", "default": 2.0, "minimum": 1.0, "maximum": 10.0},
                 "plane": {"type": "string", "title": "Plate plane", "default": "auto", "oneOf": [
                     {"const": "auto", "title": "Automatic (across the thinnest direction)"},
                     {"const": "xy", "title": "XY (thickness along Z)"}, {"const": "xz", "title": "XZ (thickness along Y)"},
                     {"const": "yz", "title": "YZ (thickness along X)"}]},
                 "cycling": heading("Fatigue", {"type": "string", "title": "Fatigue (cycling load)", "default": "none",
                             "oneOf": [{"const": "none", "title": "None (static load only)"},
                                       {"const": "pulsating", "title": "Pulsating (0 to the full force)"},
                                       {"const": "reversed", "title": "Reversed (full force both ways)"}],
                             "description": "Goodman check against the material's endurance limit (wrought steels only for now); no fatigue data means no pass"}),
                 "resolution": heading("Accuracy", {"type": "integer", "title": "Cells along the longer side", "default": 240, "minimum": 10, "maximum": 400}),
                 "verify": {"type": "boolean", "title": "Verify with the grid", "default": False,
                            "description": "Also solve at half the resolution (needs 20 cells or more): the reply says converged only when peak stress and displacement settle (5 % / 2 %); else no verdict"},
                 "picture": {"type": "boolean", "title": "Text heat map", "default": True}}, required=["fixed", "load"])},
            {"name": "optimise-plate", "effect": "edit", "job": True,
             "input_schema": form("Optimise plate", "Finds the stiffest (or lightest) shape for a flat plate with the supports and "
                                  "loads you choose, and draws it as a new body. Only the Plate and Supports sections are needed; "
                                  "the rest have working defaults.", "optimise_plate", {
                 "width_mm": heading("Plate", {"type": "number", "title": "Width", "unit": "mm", "default": 200, "minimum": 1, "maximum": 10000,
                              "description": "Along X; the fixed edge is at X = 0"}),
                 "height_mm": {"type": "number", "title": "Height", "unit": "mm", "default": 100, "minimum": 1, "maximum": 10000,
                               "description": "Along Y; rounded to whole grid cells"},
                 "thickness_mm": {"type": "number", "title": "Thickness", "unit": "mm", "default": 10, "minimum": 0.1, "maximum": 1000},
                 "material": {"type": "string", "title": "Material", "default": "aluminium-6061-t6", "oneOf": one_of},
                 "load_case": heading("Supports and loads", {"type": "string", "title": "Load case", "default": "cantilever", "oneOf": [
                     {"const": "cantilever", "title": "Cantilever (left edge fixed, load at right middle)", "x-solidcraft-icon": "icons/load_cantilever.svg"},
                     {"const": "mbb", "title": "MBB half beam (symmetric, load at top left)", "x-solidcraft-icon": "icons/load_mbb.svg"},
                     {"const": "custom", "title": "Custom (from Setup)", "x-solidcraft-icon": "icons/load_custom.svg"}]}),
                 # hidden fields are left out of the run; the engine ignores each one in the case that hides it
                 "force_n": {"type": "number", "title": "Force", "unit": "N", "default": 500, "minimum": 0.001, "maximum": 1000000000,
                             "description": "Sets the stress level: the deflection and strength estimates, and with goal Lightest also the shape",
                             "x-solidcraft-visible-when": {"not": custom_only}},
                 "setup": {"type": "string", "title": "Setup", "default": "", "x-solidcraft-visible-when": custom_only,
                           "description": "mm from the lower-left corner, N and N mm: fixed=left or x0:y0:x1:y1; roller=bottom or x0:y0:x1:y1:y (held that way, slides the other); pin=x:y:d:ring (bolt hole held); load=x:y:fx:fy; line=x0:y0:x1:y1:fx:fy (spread along a line); bearing=x:y:d:ring:fx:fy (pin pushing in a hole); moment=x:y:d:ring:M; keep=x0:y0:x1:y1; hole=x:y:d:ring; | before the next load case in the load lists"},
                 "combine": {"type": "string", "title": "Several load cases", "default": "sum", "x-solidcraft-visible-when": custom_only, "oneOf": [
                     {"const": "sum", "title": "Sum of the load cases"}, {"const": "worst", "title": "Worst load case"}],
                     "description": "Load cases split by | in load=; with goal stiffness: add them up, or make the worst one as stiff as possible"},
                 "goal": heading("Goal", {"type": "string", "title": "Goal", "default": "stiffness", "oneOf": [
                     {"const": "stiffness", "title": "Stiffest at the material share"},
                     {"const": "lightest", "title": "Lightest under the stress limit (yield / safety factor)"}],
                     "description": "Lightest finds its own material share and keeps the stress of every load case under yield / safety factor"}),
                 "volume_share": {"type": "number", "title": "Material share", "default": 0.4, "minimum": 0.1, "maximum": 0.9,
                                  "x-solidcraft-visible-when": {"field": "goal", "eq": "stiffness"}},
                 "safety_factor": {"type": "number", "title": "Safety factor needed", "default": 2.0, "minimum": 1.0, "maximum": 10.0,
                                   "description": "The result's strength estimate is checked against yield (or tensile) / this"},
                 "max_deflection_mm": {"type": "number", "title": "Deflection limit", "unit": "mm", "default": 0, "minimum": 0, "maximum": 10000,
                                       "description": "0 = none. Goal Lightest keeps every load case's load-weighted deflection under it; goal Stiffness only checks it"},
                 "symmetry": heading("Shape rules", {"type": "string", "title": "Symmetry", "default": "none", "oneOf": [
                     {"const": "none", "title": "None"}, {"const": "left-right", "title": "Left-right mirror"},
                     {"const": "top-bottom", "title": "Top-bottom mirror"}, {"const": "both", "title": "Both"}],
                              "description": "The shape stays mirrored whatever the loads"}),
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
                 "cells": heading("Detail and time", {"type": "integer", "title": "Cells across the width", "default": 80, "minimum": 20, "maximum": 240,
                           "description": "More cells give finer detail and take longer; rounded to a multiple of 4; the whole grid is capped at 30000 cells"}),
                 "iterations": {"type": "integer", "title": "Design iterations", "default": 60, "minimum": 10, "maximum": 150},
                 "name": heading("Result", {"type": "string", "title": "Body name", "default": "Optimised plate"}),
                 "compare_materials": {"type": "boolean", "title": "Compare materials", "default": False,
                                       "description": "Also list the drawn shape in every library material: mass, deflection, safety factor, the thickness for the safety factor"}})},
            {"name": "bar-bracket", "effect": "edit", "job": True,
             "input_schema": form("Bar bracket", "Designs a wall bracket of round bars between a screw plate and a load pad, each bar "
                                  "sized for strength and buckling, and builds it with its screw holes.", "bar_bracket", {
                 "force_down_n": heading("Load", {"type": "number", "title": "Load down", "unit": "N", "default": 50, "minimum": 0, "maximum": 1000000,
                                  "description": "What hangs on the pad (kg x 9.81)"}),
                 "force_side_n": {"type": "number", "title": "Load sideways", "unit": "N", "default": 15, "minimum": 0, "maximum": 1000000,
                                  "description": "Checked both ways, together with the down load"},
                 "knock": {"type": "number", "title": "Knock factor", "default": 1.5, "minimum": 1, "maximum": 10,
                           "description": "Every force times this, a margin for knocks"},
                 "reach_mm": heading("Size", {"type": "number", "title": "Reach", "unit": "mm", "default": 150, "minimum": 20, "maximum": 5000,
                              "description": "Wall to the far face of the load pad (along X)"}),
                 "pad_mm": {"type": "number", "title": "Load pad size", "unit": "mm", "default": 20, "minimum": 2, "maximum": 5000},
                 "plate_width_mm": {"type": "number", "title": "Plate width (Y)", "unit": "mm", "default": 80, "minimum": 10, "maximum": 5000},
                 "plate_height_mm": {"type": "number", "title": "Plate height (Z)", "unit": "mm", "default": 100, "minimum": 10, "maximum": 5000},
                 "plate_thickness_mm": {"type": "number", "title": "Plate thickness", "unit": "mm", "default": 5, "minimum": 1, "maximum": 100},
                 "holes": heading("Screw holes", {"type": "string", "title": "Screw holes (y:z)", "default": "-6.5:41,-6.5:-41",
                           "description": "Hole centres on the plate in mm, y:z with commas; empty for none"}),
                 "hole_mm": {"type": "number", "title": "Hole diameter", "unit": "mm", "default": 5.5, "minimum": 0.5, "maximum": 50,
                             "x-solidcraft-enabled-when": {"not": {"field": "holes", "eq": ""}}},
                 "sink_mm": {"type": "number", "title": "Countersink diameter", "unit": "mm", "default": 10.4, "minimum": 0.5, "maximum": 100,
                             "x-solidcraft-enabled-when": {"not": {"field": "holes", "eq": ""}}},
                 "material": heading("Material", {"type": "string", "title": "Material", "default": "petg-printed", "oneOf": one_of}),
                 "safety_factor": {"type": "number", "title": "Safety factor", "default": 4, "minimum": 1, "maximum": 10},
                 "print": {"type": "string", "title": "Printed layers", "default": "x", "oneOf": [
                     {"const": "x", "title": "Stacked along X (plate on the bed)"}, {"const": "y", "title": "Along Y (on its side)"},
                     {"const": "z", "title": "Along Z (upright)"}, {"const": "none", "title": "Not printed (same in every direction)"}]},
                 "min_diameter_mm": heading("Bars", {"type": "number", "title": "Thinnest bar", "unit": "mm", "default": 5, "minimum": 0.5, "maximum": 200}),
                 "grid": {"type": "integer", "title": "Nodes per side", "default": 3, "minimum": 2, "maximum": 4},
                 "layers": {"type": "integer", "title": "Node layers", "default": 3, "minimum": 1, "maximum": 4},
                 "sizing": {"type": "string", "title": "Bar sizing", "default": "gradient", "oneOf": [
                     {"const": "gradient", "title": "Gradient (lightest bars that meet strength and buckling; falls back to fully stressed)"},
                     {"const": "fsd", "title": "Fully stressed design (each bar to its own force)"}]},
                 "name": heading("Result", {"type": "string", "title": "Body name", "default": "Bar bracket"})})},
            {"name": "optimise-block", "effect": "edit", "job": True,
             "input_schema": form("Optimise block", "Finds the stiffest 3D shape inside a box, held on one face and loaded at one or more points, "
                                  "and builds it as a new body of smooth-sided layers (a coarse first look: model over it or refine it). "
                                  "Only the Box and Support and load sections are needed.", "optimise_block", {
                 "width_mm": heading("Box", {"type": "number", "title": "Width", "unit": "mm", "default": 120, "minimum": 1, "maximum": 10000,
                              "description": "Along X, from X = 0"}),
                 "depth_mm": {"type": "number", "title": "Depth", "unit": "mm", "default": 40, "minimum": 1, "maximum": 10000, "description": "Along Y, from Y = 0"},
                 "height_mm": {"type": "number", "title": "Height", "unit": "mm", "default": 60, "minimum": 1, "maximum": 10000, "description": "Along Z, from Z = 0"},
                 "material": {"type": "string", "title": "Material", "default": "aluminium-6061-t6", "oneOf": one_of},
                 "fixed_side": heading("Support and load", {"type": "string", "title": "Held face", "default": "left", "oneOf": [
                     {"const": "left", "title": "Left (X = 0)"}, {"const": "right", "title": "Right (X = width)"},
                     {"const": "front", "title": "Front (Y = 0)"}, {"const": "back", "title": "Back (Y = depth)"},
                     {"const": "bottom", "title": "Bottom (Z = 0)"}, {"const": "top", "title": "Top (Z = height)"}]}),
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
                 "volume_share": heading("Design", {"type": "number", "title": "Material share", "default": 0.3, "minimum": 0.05, "maximum": 0.9,
                                  "description": "Share of the box to keep"}),
                 "cells": {"type": "integer", "title": "Cells along the longest side", "default": 24, "minimum": 6, "maximum": 80,
                           "description": "Cube cells; a thin side gets smaller cells (at least 4 from the held face across, 2 the other ways). More cells give finer shapes and take much longer"},
                 "iterations": {"type": "integer", "title": "Design iterations", "default": 60, "minimum": 10, "maximum": 300},
                 "outside": {"type": "boolean", "title": "Calculate outside SolidCraft", "default": False,
                             "description": "Calculates nothing here: shows the topo3d command for these settings instead. A run too big for one plugin call does the same by itself"},
                 "build_plate": {"type": "string", "title": "Printed on", "default": "none", "oneOf": [
                     {"const": "none", "title": "None (no printing limit)"},
                     {"const": "bottom", "title": "Bottom face (prints upward along Z)"}, {"const": "top", "title": "Top face"},
                     {"const": "left", "title": "Left face"}, {"const": "right", "title": "Right face"},
                     {"const": "front", "title": "Front face"}, {"const": "back", "title": "Back face"}],
                                 "description": "The face on the printer's build plate: no wall then leans more than 45 degrees from the print direction and nothing floats"},
                 "safety_factor": {"type": "number", "title": "Safety factor needed", "default": 2.0, "minimum": 1.0, "maximum": 10.0},
                 "name": {"type": "string", "title": "Body name", "default": "Block design"}})},
            {"name": "solver-benchmark", "effect": "read",
             "input_schema": form("Solver speed test", "Runs the plate optimiser on a test problem and reports the work it took. "
                                  "A tool for developers; changes nothing.", "solver_benchmark", {
                 "load": heading("Test problem", {"type": "string", "title": "Test case", "default": "cantilever", "oneOf": [
                     {"const": "cantilever", "title": "Cantilever (left edge fixed, load at right middle)", "x-solidcraft-icon": "icons/load_cantilever.svg"},
                     {"const": "mbb", "title": "MBB beam (half, symmetric)", "x-solidcraft-icon": "icons/load_mbb.svg"}]}),
                 "nx": {"type": "integer", "title": "Cells along X", "default": 60, "minimum": 2, "maximum": 2000},
                 "ny": {"type": "integer", "title": "Cells along Y", "default": 30, "minimum": 2, "maximum": 2000},
                 "iterations": {"type": "integer", "title": "Design iterations", "default": 50, "minimum": 1, "maximum": 1000},
                 "volfrac": {"type": "number", "title": "Material share", "default": 0.5, "minimum": 0.05, "maximum": 0.95},
                 "rmin": {"type": "number", "title": "Filter radius (cells)", "default": 1.5, "minimum": 1, "maximum": 10},
                 "solver": heading("Solver", {"type": "string", "title": "Solver", "default": "multigrid", "oneOf": [
                     {"const": "multigrid", "title": "Multigrid (fast)"}, {"const": "jacobi", "title": "Jacobi (simple, for comparison)"}]}),
                 "cg_tol": {"type": "number", "title": "Solver tolerance", "default": 1e-6, "minimum": 1e-12, "maximum": 0.1},
                 "cg_max": {"type": "integer", "title": "Solver step limit", "default": 20000, "minimum": 1, "maximum": 100000},
                 "picture": {"type": "boolean", "title": "Text picture of the result", "default": True}})},
        ],
        "commands": sorted(["document.inspect", "inspect.measure", "material.assign", "material.create",
                            "material.list", "model.faces", "model.mesh", "sketch.create", "sketch.finish",
                            "sketch.line", "sketch.spline.fit_point", "solid.box", "solid.cylinder", "solid.extrude",
                            "solid.hole", "solid.sphere"]),
        "limits": {"fuel": 100000000000, "memory_mib": 64, "deadline_ms": 30000},
        # Model tab › Plugins: three drop-down buttons instead of one button per entry
        "ribbon_groups": [
            {"label": "Generative design", "icon": "icons/gen_design.svg", "entries": ["quick-design", "optimise-plate", "optimise-block", "bar-bracket"]},
            {"label": "Check", "icon": "icons/stress_check.svg", "entries": ["stress-check", "solver-benchmark"]},
            {"label": "Materials", "icon": "icons/materials.svg", "entries": ["apply-material", "material-report", "materials"]},
        ],
    },
}
# One line per entry (compact) keeps the file readable and under SolidCraft's manifest cap (64 KiB since
# 0.45.0, 16 KiB before); the material dropdown is repeated in several entries.
entries = manifest["runtime"]["entries"]
manifest["runtime"]["entries"] = [f"@@{k}@@" for k in range(len(entries))]
text = json.dumps(manifest, indent=2, ensure_ascii=False)
for k, e in enumerate(entries):
    text = text.replace(json.dumps(f"@@{k}@@"), json.dumps(e, separators=(",", ":"), ensure_ascii=False))
text += "\n"
manifest["runtime"]["entries"] = entries
json.loads(text)  # must still be valid JSON
if len(text.encode()) > 64 * 1024:
    sys.exit("plugin.json would exceed SolidCraft's 64 KiB manifest cap")
if len(manifest["description"]) > 240:
    sys.exit("description over 240 characters")
(ROOT / "plugin.json").write_text(text, encoding="utf-8")
print(f"plugin.json: {len(text.encode())} bytes, {len(one_of)} materials")

# src/schema.rs: the same field definitions as a Rust table, so the engine checks exactly the ranges and
# choices the dialog offers (tests in engine.rs try every bound; CI fails when this file was not committed).
lib_ids = {m["id"] for m in lib["materials"]}


def rust_f64(v):
    text = repr(float(v))
    return text if ("." in text or "e" in text or "inf" in text) else text + ".0"


def kind(spec):
    choices = [o["const"] for o in spec.get("oneOf", [])]
    if choices and lib_ids <= set(choices):
        extra = [c for c in choices if c not in lib_ids]
        return "Kind::Material { extra: &[" + ", ".join(json.dumps(c) for c in extra) + "] }"
    if choices:
        return "Kind::Choice(&[" + ", ".join(json.dumps(c) for c in choices) + "])"
    t = spec["type"]
    if t == "number":
        lo = rust_f64(spec["minimum"]) if "minimum" in spec else "f64::NEG_INFINITY"
        hi = rust_f64(spec["maximum"]) if "maximum" in spec else "f64::INFINITY"
        return f"Kind::Number {{ min: {lo}, max: {hi} }}"
    if t == "integer":
        return f"Kind::Integer {{ min: {int(spec['minimum'])}, max: {int(spec['maximum'])} }}"
    if t == "boolean":
        return "Kind::Bool"
    if t in ("string", "array"):
        return "Kind::Text"
    sys.exit(f"gen_manifest: no schema kind for {spec}")


rows = []
for e in entries:
    for name, spec in e["input_schema"]["properties"].items():
        rows.append(f"    Field {{ entry: {json.dumps(e['name'])}, name: {json.dumps(name)}, kind: {kind(spec)} }},")
schema_rs = """// @generated by tools/gen_manifest.py from the field definitions that also write plugin.json.
// Do not edit: change the generator and run it (build.sh does). CI fails when this file is stale.
//! Every entry's input fields with their ranges and choices, exactly as the dialog offers them.

/// What a field accepts.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Kind {
    /// A finite number from `min` to `max` (either may be infinite: no bound).
    Number { min: f64, max: f64 },
    /// A whole number from `min` to `max`.
    Integer { min: i64, max: i64 },
    /// One of these words.
    Choice(&'static [&'static str]),
    /// A library material id, or one of `extra`.
    Material { extra: &'static [&'static str] },
    /// Free text (checked by the entry).
    Text,
    Bool,
}

/// One input field of one entry.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Field {
    pub entry: &'static str,
    pub name: &'static str,
    pub kind: Kind,
}

/// All fields of all entries, in plugin.json order.
pub const FIELDS: &[Field] = &[
""" + "\n".join(rows) + """
];
"""
(ROOT / "src" / "schema.rs").write_text(schema_rs, encoding="utf-8")
print(f"src/schema.rs: {len(rows)} fields")

# README header: "Version X.Y.Z: an engineering **material library** (N materials" (tests/manifest.rs pins it)
readme_path = ROOT / "README.md"
readme = readme_path.read_text(encoding="utf-8")
header = re.compile(r"Version [0-9][0-9.]*: an engineering \*\*material library\*\* \(\d+ materials")
if len(header.findall(readme)) != 1:
    sys.exit("README.md: the header line 'Version X: an engineering **material library** (N materials' must appear exactly once")
new = header.sub(f"Version {VERSION}: an engineering **material library** ({len(one_of)} materials", readme)
if new != readme:
    readme_path.write_text(new, encoding="utf-8")
    print(f"README.md: header now says version {VERSION}, {len(one_of)} materials")
