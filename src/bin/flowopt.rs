//! Fluid topology optimisation of a flat part, outside SolidCraft: the passage inside a design space that
//! carries steady flow from the inlet to the outlet with the least pressure loss, filling at most a given
//! share of the space (Borrvall and Petersson's method, `crates/gde-core/src/flowopt.rs`). The design space is
//! a body of a saved design, read through `solidcraft-cli` (on PATH) and put on a grid in its plane as the
//! plugin's flow check does. The inlet and outlet are where the body meets two sides of its bounding box, so
//! short stubs on the body make openings narrower than a side. The passage is checked as `flowcheck` checks
//! a body and drawn into a copy of the design as a new body: a sketch in the body's plane, extruded through
//! its depth.
//!
//! flowopt design=PART.sc [body=NAME] [inlet=-x] [outlet=+x] [volume=0.3] [plane=auto] [resolution=128]
//!         [iterations=200] [mean_speed=1] [viscosity=0.1] [density=900] [out=PART-flowopt.sc] [picture=1]
//!
//!   design      the saved design (.sc); it is only read
//!   body        the design space (default: the design's only body)
//!   inlet       side of the bounding box the fluid comes in: -x, +x, -y, +y, -z, +z; outlet likewise
//!   volume      the largest share of the design space the passage may fill, above 0 and below 1
//!   plane       auto, xy, xz or yz
//!   resolution  cells along the longer side, 10 or more (the grid up to 1,048,576 cells)
//!   iterations  most designs the optimiser tries; it stops sooner once no cell changes by more than 0.01
//!   mean_speed  mean speed across the inlet, mm/s; viscosity Pa·s; density kg/m³: they set the reported
//!               numbers, not the passage (Stokes flow scales with them)
//!   out         the copy of the design with the passage added as the body "Optimised passage"
//!
//! The report (stdout) is JSON: the passage's flow check and the optimiser's run; progress goes to stderr.
//! It runs on one core.

use gde_core::flowcheck::{Input, Limits, Optimised, optimise};
use gde_core::linalg::Stop;
use gde_core::outline::{Piece, Point, Shape, smooth_outlines};
use gde_core::stress2d::PlaneChoice;
use generative_design_engine::cli::{Args, SavedDesign, solidcraft};
use generative_design_engine::engine::{Failure, MAX_STRESS_TRIANGLES, body_mesh, one_body, refusal_text};
use generative_design_engine::note;
use serde_json::{Value, json};
use std::path::Path;

const KEYS: [&str; 13] =
    ["design", "body", "inlet", "outlet", "volume", "plane", "resolution", "iterations", "mean_speed", "viscosity", "density", "out", "picture"];

/// The body the passage becomes in the saved copy.
const PASSAGE: &str = "Optimised passage";

fn main() {
    if let Err(e) = run() {
        note!("flowopt: {e}");
        std::process::exit(2);
    }
}

fn run() -> Result<(), String> {
    let args = Args::parse(std::env::args().skip(1), &KEYS)?;
    let design = args.get("design").cloned().ok_or("design=PART.sc is needed (the saved design)")?;
    if !Path::new(&design).is_file() {
        return Err(format!("{design}: no such file"));
    }
    let out = args.get("out").cloned().unwrap_or_else(|| {
        let path = Path::new(&design);
        let stem = path.file_stem().map_or("design".into(), |s| s.to_string_lossy());
        path.with_file_name(format!("{stem}-flowopt.sc")).to_string_lossy().into_owned()
    });
    if std::fs::canonicalize(&out).ok().is_some_and(|o| std::fs::canonicalize(&design).ok() == Some(o)) {
        return Err(format!("out={out} is the design itself; name another file"));
    }
    let text = |k: &str, d: &str| args.get(k).cloned().unwrap_or_else(|| d.to_string());
    let (inlet, outlet) = (text("inlet", "-x"), text("outlet", "+x"));
    let volume = args.num("volume", 0.3)?;
    if !(volume > 0.0 && volume < 1.0) {
        return Err(format!("volume={volume}: a share above 0 and below 1"));
    }
    let plane = match text("plane", "auto").as_str() {
        "auto" => PlaneChoice::Auto,
        "xy" => PlaneChoice::Xy,
        "xz" => PlaneChoice::Xz,
        "yz" => PlaneChoice::Yz,
        other => return Err(format!("plane={other}: use auto, xy, xz or yz")),
    };
    let resolution = args.count("resolution", 128)?;
    if resolution < 10 {
        return Err(format!("resolution={resolution}: 10 or more"));
    }
    let iterations = args.count("iterations", 200)?;
    let (mean_speed, viscosity, density) = (args.num("mean_speed", 1.0)?, args.num("viscosity", 0.1)?, args.num("density", 900.0)?);
    let picture = args.flag("picture", true)?;

    let t0 = std::time::Instant::now();
    let refused = |f: Failure<String>| match f {
        Failure::Input { field, code, reason, repair } => format!("{field}: {}", refusal_text(code, &reason, &repair)),
        Failure::Host(e) | Failure::Internal(e) => e,
        Failure::Cancelled => "cancelled".into(),
    };
    let mut host = SavedDesign { path: design.clone() };
    note!("Reading the body");
    let (body, row) = one_body(&mut host, args.get("body").map_or("", String::as_str)).map_err(refused)?;
    let (positions, triangles) = body_mesh(&mut host, &body, &row, MAX_STRESS_TRIANGLES).map_err(refused)?;
    note!("Optimising the passage in {body}");
    let input = Input {
        positions: &positions,
        triangles: &triangles,
        plane,
        resolution,
        inlet: &inlet,
        outlet: &outlet,
        viscosity,
        density,
        mean_speed,
        limits: Limits::NATIVE,
    };
    let o = optimise(&input, volume, iterations)?;
    note!("Drawing it into {out}");
    solidcraft(&design, &passage_commands(&o)?, Some(&out)).map_err(|e| format!("saving {out}: {e}"))?;

    let c = &o.check;
    let converged = c.stop == Stop::Converged;
    let mut warnings = c.warnings.clone();
    if !o.settled {
        warnings.push(format!("the optimiser had not settled after {} designs; more iterations may change the passage", o.designs));
    }
    if !converged {
        warnings.push(format!("the passage's flow solve stopped unconverged ({}): its numbers are rough", c.stop.name()));
    }
    let r = |v: f64, digits: i32| (v * 10f64.powi(digits)).round() / 10f64.powi(digits);
    let axis = |k: usize| ["x", "y", "z"].get(k).copied().unwrap_or("?");
    let [a, b, _] = c.axes;
    let flow_rate = c.flow_per_depth * c.depth;
    let report = json!({
        "verdict": format!(
            "Passage over {:.0} % of {body}: pressure loss {:.4} Pa at {flow_rate:.4} mm³/s ({inlet} to {outlet}); saved as {PASSAGE} in {out}",
            100.0 * o.open_share,
            c.pressure_drop
        ),
        "body": body,
        "saved": { "design": out, "body": PASSAGE },
        "volume": volume,
        "open_share": r(o.open_share, 4),
        "pressure_drop_pa": r(c.pressure_drop, 6),
        "flow_rate_mm3_s": r(flow_rate, 6),
        "max_speed_mm_s": r(c.max_speed, 6),
        "reynolds": r(c.reynolds, 4),
        "inlet": { "side": inlet, "width_mm": r(c.inlet_width, 4), "mean_speed_mm_s": r(o.mean_speed, 6), "given_mean_speed_mm_s": mean_speed },
        "outlet": { "side": outlet, "width_mm": r(c.outlet_width, 4) },
        "fluid": { "viscosity_pa_s": viscosity, "density_kg_m3": density },
        "plane": format!("{}{}", axis(a), axis(b)),
        "depth_mm": r(c.depth, 4),
        "grid": { "cells_x": c.nx, "cells_y": c.ny, "cell_mm": r(c.cell, 4), "passage_cells": c.fluid_cells },
        "optimiser": { "designs": o.designs, "settled": o.settled },
        "solver": { "iterations": c.iterations, "converged": converged, "stop": c.stop.name(), "divergence": c.divergence },
        "warnings": warnings,
        "picture": if picture { json!(c.picture) } else { Value::Null },
        "seconds": r(t0.elapsed().as_secs_f64(), 1),
    });
    println!("{}", serde_json::to_string_pretty(&report).unwrap_or_default());
    Ok(())
}

/// SolidCraft commands that draw the passage as a new body: its outline on a sketch in the body's plane at the
/// low end of its depth, extruded through the depth.
fn passage_commands(o: &Optimised) -> Result<Vec<Value>, String> {
    let ([a, b, w], h) = (o.check.axes, o.check.cell);
    // where sketch (x, y) lands (SolidCraft's guide): XY (x, y), XZ (x, -z), YZ (y, z)
    let (plane, flip) = match (a, b) {
        (0, 1) => ("XY", 1.0),
        (0, 2) => ("XZ", -1.0),
        (1, 2) => ("YZ", 1.0),
        _ => return Err(format!("no sketch plane for the axes {a} and {b}")),
    };
    let at = |k: usize| o.origin.get(k).copied().unwrap_or(0.0);
    let r = |v: f64| (v * 1e4).round() / 1e4;
    let xy = |pts: &[Point]| -> Vec<Value> { pts.iter().map(|&(x, y)| json!([r(at(a) + x * h), r(flip * (at(b) + y * h))])).collect() };
    let step = |command: &str, params: Value| json!({ "command": command, "params": params });
    let mut commands = vec![step("sketch.create", json!({ "plane": plane, "offset": r(at(w)), "name": format!("{PASSAGE} outline") }))];
    for outline in smooth_outlines(&o.passage)? {
        match outline.shape {
            Shape::Polygon(p) => commands.push(step("sketch.line", json!({ "points": xy(&p), "closed": true }))),
            Shape::Spline(p) => commands.push(step("sketch.spline.fit_point", json!({ "points": xy(&p), "periodic": true }))),
            Shape::Mixed(pieces) => {
                for piece in pieces {
                    match piece {
                        Piece::Line(p) => commands.push(step("sketch.line", json!({ "points": xy(&p) }))),
                        Piece::Curve(p) => commands.push(step("sketch.spline.fit_point", json!({ "points": xy(&p) }))),
                    }
                }
            }
        }
    }
    commands.push(step("sketch.finish", json!({})));
    commands.push(step("solid.extrude", json!({ "distance": r(o.check.depth), "operation": "new", "body_name": PASSAGE, "name": PASSAGE })));
    Ok(commands)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_passage_is_drawn_where_the_body_is() {
        // a 60 x 20 mm channel 4 mm deep along y, at y 10 to 14: its plane is XZ, where sketch y runs along -z
        let (p, t, _) = gde_core::stress2d::box_mesh([60.0, 4.0, 20.0]);
        let p: Vec<_> = p.iter().map(|v| [v[0], v[1] + 10.0, v[2]]).collect();
        let input = Input {
            positions: &p,
            triangles: &t,
            plane: PlaneChoice::Auto,
            resolution: 30,
            inlet: "-x",
            outlet: "+x",
            viscosity: 0.1,
            density: 900.0,
            mean_speed: 1.0,
            limits: Limits::NATIVE,
        };
        let o = optimise(&input, 0.5, 30).unwrap();
        assert_eq!(o.check.stop, Stop::Converged);
        let c = passage_commands(&o).unwrap();
        assert_eq!((&c[0]["command"], &c[0]["params"]["plane"], &c[0]["params"]["offset"]), (&json!("sketch.create"), &json!("XZ"), &json!(10.0)));
        let extrude = &c[c.len() - 1];
        assert_eq!((&extrude["command"], &extrude["params"]["distance"]), (&json!("solid.extrude"), &json!(4.0)));
        let points: Vec<&Value> = c.iter().filter_map(|s| s["params"]["points"].as_array()).flatten().collect();
        assert!(points.len() > 8);
        for q in points {
            let (x, y) = (q[0].as_f64().unwrap(), q[1].as_f64().unwrap());
            assert!((0.0..=60.0).contains(&x) && (-20.0..=0.0).contains(&y), "{q} is off the body");
        }
    }
}
