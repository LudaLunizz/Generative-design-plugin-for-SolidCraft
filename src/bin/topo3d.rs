//! Coarse 3D topology optimisation of a box, outside SolidCraft (no plugin limits): the same optimiser
//! and the same build steps as the plugin's optimise-block entry, written as a script SolidCraft runs.
//!
//! topo3d size=X:Y:Z [cells=24] [fixed=left] [load=X:Y:Z] [force=FX:FY:FZ] [share=0.3]
//!        [more="X:Y:Z:FX:FY:FZ;..."] [material=aluminium-6061-t6] [iterations=60] [plate=none]
//!        [name="Block design"] [out=DIR]
//!
//!   size      box in mm along x, y, z
//!   cells     cells along the longest side
//!   fixed     held face: left, right (x), front, back (y), bottom, top (z)
//!   load      load point in mm (default: the middle of the face opposite the held one)
//!   force     N along x, y, z (default 0:0:-100)
//!   more      up to 3 more loads, each its own load case: point mm and force N, loads split by ';'
//!   plate     face on the printer's build plate (left ... top): no wall leans more than 45 degrees
//!             from the print direction and nothing floats; none (default) = no printing limit
//!   out       writes script.json (run it with: solidcraft-cli run script.json --save design.sc,
//!             or batch it into an open window): the body as layers with smooth sides;
//!             smooth-script.json + smooth.stl: the body smooth all round (a closed mesh made a
//!             solid of flat facets; the script names the STL by its full path, so keep it there);
//!             density.txt and report.json (default topo3d-out)

use gde_core::topo3d::{check_solid, optimise, solid_cells, unsupported};
use generative_design_engine::block::{SIDES, Spec, build_commands, more_loads};
use generative_design_engine::cli::Args;
use generative_design_engine::library::Library;
use serde_json::json;
use std::time::Instant;

/// Taubin passes on the smooth surface.
const SMOOTH_PASSES: usize = 40;

const KEYS: [&str; 12] = ["size", "cells", "fixed", "load", "force", "more", "share", "material", "iterations", "plate", "name", "out"];

fn main() {
    if let Err(e) = run() {
        generative_design_engine::note!("topo3d: {e}");
        std::process::exit(2);
    }
}

fn three(a: &Args, k: &str) -> Result<Option<[f64; 3]>, String> {
    let Some(text) = a.get(k) else { return Ok(None) };
    match generative_design_engine::cli::numbers(&text.replace(':', ","), 3, k) {
        Err(_) => Err(format!("{k}= needs three numbers, x:y:z")),
        Ok(v) => match v.as_slice() {
            [x, y, z] => Ok(Some([*x, *y, *z])),
            _ => Err(format!("{k}= needs three numbers, x:y:z")),
        },
    }
}

fn run() -> Result<(), String> {
    let args = Args::parse(std::env::args().skip(1), &KEYS)?;
    let size = three(&args, "size")?.ok_or("size=X:Y:Z is needed (mm)")?;
    let fixed = args.get("fixed").cloned().unwrap_or_else(|| "left".into());
    let (_, axis, max) = SIDES.iter().find(|s| s.0 == fixed).copied().ok_or(format!("fixed={fixed}: use left, right, front, back, bottom or top"))?;
    // default load: the middle of the opposite face
    let mut opposite = size.map(|s| 0.5 * s);
    if let (Some(slot), Some(s)) = (opposite.get_mut(axis), size.get(axis)) {
        *slot = if max { 0.0 } else { *s };
    }
    let library = Library::builtin()?;
    let id = args.get("material").cloned().unwrap_or_else(|| "aluminium-6061-t6".into());
    let material = library.find(&id).ok_or(format!("material={id}: not in the library"))?;
    let st = material.strengths();
    let e_gpa = st.young_modulus_gpa.ok_or("the material has no Young's modulus")?;
    let spec = Spec {
        size,
        cells: args.count("cells", 24)?,
        fixed_side: fixed,
        loads: std::iter::once(Ok((three(&args, "load")?.unwrap_or(opposite), three(&args, "force")?.unwrap_or([0.0, 0.0, -100.0]))))
            .chain(more_loads(args.get("more").map_or("", |s| s.as_str())).map_err(|e| format!("more={e}"))?.into_iter().map(Ok))
            .collect::<Result<_, String>>()?,
        share: args.num("share", 0.3)?,
        e_mpa: e_gpa * 1000.0,
        nu: st.poisson_ratio.unwrap_or(0.33),
        iterations: args.count("iterations", 60)?,
        build_plate: args.get("plate").cloned().unwrap_or_else(|| "none".into()),
    };
    let name = args.get("name").cloned().unwrap_or_else(|| "Block design".into());
    let out_dir = std::path::PathBuf::from(args.get("out").cloned().unwrap_or_else(|| "topo3d-out".into()));
    let p = spec.problem()?;
    let [nx, ny, nz] = p.grid.n;
    generative_design_engine::note!("grid {nx} x {ny} x {nz} = {} cells of {:.3} mm", p.grid.cells(), p.grid.h);
    let t0 = Instant::now();
    let outcome = optimise(&p, |i, r| {
        generative_design_engine::note!(
            "it {:3}  compliance {:.5e}  volume {:.3}  change {:.3}  cg {}",
            i + 1,
            r.compliance,
            r.volume,
            r.change,
            r.cg_iterations
        );
        true
    })?;
    let (solid, added) = solid_cells(&p, &outcome);
    let checks = check_solid(&p, &solid)?;
    let cases: Vec<_> = checks.iter().filter_map(|a| a.cases.first()).collect();
    // the worst load case
    let case = cases.iter().copied().max_by(|a, b| a.max_vm_away.total_cmp(&b.max_vm_away)).ok_or("no check result")?;
    let cells = solid.iter().filter(|s| **s).count();
    let strength = st.yield_mpa.or(st.tensile_mpa);
    let (commands, volume) = build_commands(&p.grid, &solid, &outcome.density, &name)?;
    let script: Vec<_> = commands.iter().map(|(c, a)| json!({"command": c, "params": a})).collect();
    std::fs::create_dir_all(&out_dir).map_err(|e| format!("{}: {e}", out_dir.display()))?;
    let write = |f: &str, s: String| std::fs::write(out_dir.join(f), s).map_err(|e| format!("{f}: {e}"));
    write("script.json", serde_json::to_string_pretty(&script).map_err(|e| e.to_string())?)?;
    let mesh = gde_core::mesh3d::smooth_surface(&p.grid, &solid, &outcome.density, (axis, max), SMOOTH_PASSES);
    std::fs::write(out_dir.join("smooth.stl"), mesh.stl()).map_err(|e| format!("smooth.stl: {e}"))?;
    // the smooth build: SolidCraft reads the mesh (its body is named after the file), names it, then makes it a solid (a rename after the convert does not hold)
    let stl = std::fs::canonicalize(out_dir.join("smooth.stl")).map_err(|e| format!("smooth.stl: {e}"))?;
    let smooth_script = json!([
        {"command": "file.insert_mesh", "params": {"path": stl, "name": name}},
        {"command": "body.rename", "params": {"body": "smooth", "name": name}},
        {"command": "mesh.convert", "params": {"body": name}},
    ]);
    write("smooth-script.json", serde_json::to_string_pretty(&smooth_script).map_err(|e| e.to_string())?)?;
    write(
        "density.txt",
        format!("{nx} {ny} {nz} {}\n{}\n", p.grid.h, outcome.density.iter().map(|d| format!("{d:.4}")).collect::<Vec<_>>().join(" ")),
    )?;
    let report = json!({
        "grid": [nx, ny, nz], "cell_mm": p.grid.h, "iterations": outcome.history.len(), "settled": outcome.settled,
        "seconds": t0.elapsed().as_secs_f64(),
        "compliance_first": outcome.history.first().map(|r| r.compliance), "compliance_last": outcome.history.last().map(|r| r.compliance),
        "cells_built": cells, "cells_added_for_edges": added, "volume_mm3": volume,
        "mass_g": st.density_kg_m3.map(|d| volume * d * 1e-6),
        "check": {"peak_mpa_away": case.max_vm_away, "peak_mpa": case.max_vm, "max_move_mm": case.max_disp, "converged": case.converged(),
                  "safety_factor_away": strength.map(|s| s / case.max_vm_away.max(1e-12)), "load_cases": cases.len()},
        "material": material.name, "warnings": outcome.warnings.iter().chain(checks.iter().flat_map(|c| &c.warnings)).collect::<Vec<_>>(),
        "commands": script.len(),
        "overhang": unsupported(&p, &solid).map(|u| json!({"build_plate": spec.build_plate, "limit_deg": 45, "unsupported_cells": u})),
        "smooth": {"triangles": mesh.triangles.len(), "volume_mm3": mesh.volume(), "closed": mesh.is_closed()},
    });
    write("report.json", serde_json::to_string_pretty(&report).map_err(|e| e.to_string())?)?;
    println!("{}", serde_json::to_string_pretty(&report).map_err(|e| e.to_string())?);
    Ok(())
}
