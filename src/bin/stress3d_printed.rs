//! 3D voxel stress check of a PRINTED part: solid walls and top/bottom skins around a lighter infill
//! core, with the layers stacked along z (the part stands on its zmin face when printed).
//!
//! stress3d_printed PART.stl --material ID --fix SIDE --pin AXIS,C1,C2,R --case NAME:FX,FY,FZ[:MX,MY,MZ] ...
//!          [--voxel MM] [--walls 8] [--wall-first 0.42] [--wall-step 0.45] [--top-layers 8]
//!          [--bottom-layers 3] [--layer 0.2] [--infill 0.25] [--infill-exp 1] [--z-tensile MPA (default: the library value)]
//!          [--z-long 10] [--z-modulus GPA] [--density G_CM3 (default: the library value)] [--out DIR]
//!
//! The walls and skins are the full material (stiffness 1); the infill core is a homogenised cell whose
//! stiffness is infill^infill-exp (exp 1 = stretch-dominated, the upper bound; exp 2 = bending-dominated,
//! the lower bound). Stresses in the walls are the material's own; the stress in an infill strut is
//! estimated as the cell average divided by the infill fraction.
//! Stiffness is transversely isotropic (in-layer E from the card, across-layer E from the library or
//! --z-modulus GPa; isotropic when neither is known).
//! Walls also get a Tsai-Wu safety factor over their full stress (layers along z; compression taken
//! equal to tension, layer shear = z/sqrt(3)), next to the separate in-layer and across-layer checks.

#![allow(clippy::indexing_slicing)] // command-line tool: every index below follows a length check

use generative_design_engine::cli::{self, case, ranged, side};
use generative_design_engine::library::Library;
use generative_design_engine::stress3d::{
    LayerStrengths, Region, Setup, across_layers, analyse_with, png, projection, read_stl, transversely_isotropic_d, tsai_wu_ratio, voxelize,
};
use serde_json::json;
use std::time::Instant;

/// For every cell, the distance (in cells, centre to centre) to the nearest cell without material, where
/// everything outside the grid counts as without material; 0 for an empty cell. Exact Euclidean distance
/// transform (Felzenszwalb and Huttenlocher), one pass per axis, so linear in the number of cells.
fn distance_to_void(n: [usize; 3], solid: &[bool]) -> Vec<f64> {
    // padded by one empty cell on every side: every line along an axis then has a 0 to measure from
    let p = n.map(|v| v + 2);
    let at = |i: usize, j: usize, k: usize| (i * p[1] + j) * p[2] + k;
    const FAR: f64 = 1e12; // larger than any squared distance, small enough that FAR + q^2 stays exact
    let mut d = vec![0.0; p[0] * p[1] * p[2]];
    for i in 0..n[0] {
        for j in 0..n[1] {
            for k in 0..n[2] {
                if solid.get((i * n[1] + j) * n[2] + k).copied().unwrap_or(false) {
                    d[at(i + 1, j + 1, k + 1)] = FAR;
                }
            }
        }
    }
    let longest = p.iter().copied().max().unwrap_or(0);
    let (mut line, mut out, mut v, mut z) = (vec![0.0; longest], vec![0.0; longest], vec![0usize; longest], vec![0.0; longest + 1]);
    for axis in 0..3 {
        let (a, b) = match axis {
            0 => (1, 2),
            1 => (0, 2),
            _ => (0, 1),
        };
        for x in 0..p[a] {
            for y in 0..p[b] {
                let index = |q: usize| {
                    let mut ijk = [0; 3];
                    (ijk[axis], ijk[a], ijk[b]) = (q, x, y);
                    at(ijk[0], ijk[1], ijk[2])
                };
                let len = p[axis];
                for q in 0..len {
                    line[q] = d[index(q)];
                }
                // lower envelope of the parabolas f(r) + (q - r)^2
                let mut k = 0;
                v[0] = 0;
                z[0] = f64::NEG_INFINITY;
                z[1] = f64::INFINITY;
                for q in 1..len {
                    let qf = q as f64;
                    // z[0] is minus infinity, so k never drops below 0
                    let s = loop {
                        let r = v[k] as f64;
                        let s = ((line[q] + qf * qf) - (line[v[k]] + r * r)) / (2.0 * qf - 2.0 * r);
                        if s > z[k] {
                            break s;
                        }
                        k -= 1;
                    };
                    k += 1;
                    v[k] = q;
                    z[k] = s;
                    z[k + 1] = f64::INFINITY;
                }
                let mut k = 0;
                for (q, o) in out.iter_mut().enumerate().take(len) {
                    while z[k + 1] < q as f64 {
                        k += 1;
                    }
                    let r = q as f64 - v[k] as f64;
                    *o = r * r + line[v[k]];
                }
                for q in 0..len {
                    d[index(q)] = out[q];
                }
            }
        }
    }
    let mut result = vec![0.0; n[0] * n[1] * n[2]];
    for i in 0..n[0] {
        for j in 0..n[1] {
            for k in 0..n[2] {
                result[(i * n[1] + j) * n[2] + k] = d[at(i + 1, j + 1, k + 1)].sqrt();
            }
        }
    }
    result
}

fn main() {
    if let Err(e) = run() {
        generative_design_engine::note!("stress3d_printed: {e}");
        std::process::exit(2);
    }
}

fn run() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut stl = None;
    let (mut voxel, mut material, mut fix, mut pin, mut out) = (1.5, String::from("pla-printed"), None, None, None);
    let (mut walls, mut wall_first, mut wall_step, mut top_layers, mut bottom_layers, mut layer) = (8.0, 0.42, 0.45, 8.0, 3.0, 0.2);
    let (mut infill, mut infill_exp, mut z_tensile, mut z_long, mut density) = (0.25, 1.0, None, 10.0, None);
    let mut mass_only = false;
    let mut z_modulus: Option<f64> = None;
    let mut multigrid = true;
    let mut cases = Vec::new();
    let mut it = args.iter();
    while let Some(a) = it.next() {
        let mut value = |name: &str| it.next().cloned().ok_or(format!("{name} needs a value"));
        match a.as_str() {
            "--jacobi" => multigrid = false,
            "--voxel" => voxel = ranged(&value("--voxel")?, "--voxel", 0.2, 50.0)?,
            "--material" => material = value("--material")?,
            "--fix" => fix = Some(value("--fix")?),
            "--pin" => pin = Some(value("--pin")?),
            "--out" => out = Some(value("--out")?),
            "--walls" => walls = ranged(&value("--walls")?, "--walls", 1.0, 50.0)?,
            "--wall-first" => wall_first = ranged(&value("--wall-first")?, "--wall-first", 0.05, 5.0)?,
            "--wall-step" => wall_step = ranged(&value("--wall-step")?, "--wall-step", 0.05, 5.0)?,
            "--top-layers" => top_layers = ranged(&value("--top-layers")?, "--top-layers", 0.0, 200.0)?,
            "--bottom-layers" => bottom_layers = ranged(&value("--bottom-layers")?, "--bottom-layers", 0.0, 200.0)?,
            "--layer" => layer = ranged(&value("--layer")?, "--layer", 0.02, 2.0)?,
            "--infill" => infill = ranged(&value("--infill")?, "--infill", 0.01, 1.0)?,
            "--infill-exp" => infill_exp = ranged(&value("--infill-exp")?, "--infill-exp", 1.0, 3.0)?,
            "--z-tensile" => z_tensile = Some(ranged(&value("--z-tensile")?, "--z-tensile", 0.01, 5000.0)?),
            "--z-long" => z_long = ranged(&value("--z-long")?, "--z-long", 0.01, 1000.0)?,
            "--z-modulus" => z_modulus = Some(ranged(&value("--z-modulus")?, "--z-modulus", 0.001, 1000.0)?),
            "--mass-only" => mass_only = true,
            "--density" => density = Some(ranged(&value("--density")?, "--density", 0.01, 25.0)?),
            "--case" => cases.push(case(&value("--case")?)?),
            s if s.starts_with("--") => return Err(format!("unknown option {s}")),
            s if stl.is_some() => return Err(format!("{s}: one STL file only (or an option without --)")),
            s => stl = Some(s.to_string()),
        }
    }
    let stl = stl.ok_or("give an STL file")?;
    if cases.is_empty() && !mass_only {
        return Err("give at least one --case".into());
    }
    if cases.iter().enumerate().any(|(i, c)| cases[..i].iter().any(|d| d.name == c.name)) {
        return Err("--case: every case needs its own name (the heat maps are named after it)".into());
    }
    if !(0.2..=50.0).contains(&voxel) || !(0.01..=1.0).contains(&infill) {
        return Err("--voxel 0.2 to 50 mm; --infill 0.01 to 1".into());
    }
    let library = Library::builtin()?;
    let m = library.find(&material).ok_or(format!("material {material:?} is not in the library"))?;
    let s = m.strengths();
    // g/cm3: --density, else the library's (it was always 1.24, PLA, whatever --material said)
    let density = density.or(m.density_kg_m3().map(|d| d / 1000.0)).ok_or(format!("{material} has no density in the library: give --density"))?;
    let (e_gpa, nu) = (s.young_modulus_gpa.ok_or("material has no stiffness")?, s.poisson_ratio.ok_or("material has no Poisson ratio")?);
    let strength = s.yield_mpa.or(s.tensile_mpa).ok_or("material has no strength")?; // as the library and eso3d
    let z_tensile = match z_tensile.or(s.z_tensile_mpa) {
        Some(z) => z,
        None if mass_only => 0.0, // not used: --mass-only stops before the stress check
        None => return Err(format!("{material} has no across-layer strength in the library: give --z-tensile")),
    };
    // creep only lowers the across-layer strength: a long-term value above the short-term one would read safer
    if !mass_only && z_long > z_tensile {
        generative_design_engine::note!("--z-long {z_long} MPa is above the short-term {z_tensile} MPa: using {z_tensile}");
    }
    let z_long = if mass_only { z_long } else { z_long.min(z_tensile) };
    let fix = fix.unwrap_or_else(|| "zmin".into());
    let (fix_axis, fix_max) = side(&fix)?;
    let pin = pin.unwrap_or_else(|| "x,0,0,1".into());
    let (point, dir, radius) = cli::pin(&pin)?;
    let pa = dir.iter().position(|d| *d == 1.0).unwrap_or(0);

    let t0 = Instant::now();
    // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
    let bytes = std::fs::read(&stl).map_err(|e| format!("{stl}: {e}"))?;
    let (positions, triangles) = read_stl(&bytes)?;
    let (grid, solid) = voxelize(&positions, &triangles, voxel)?;
    let [nx, ny, nz] = grid.n;
    let h = voxel;

    // Walls: material within `wall_mm` of any surface; skins: within top_mm below an upward surface or bottom_mm above a
    // downward one. A cell the wall only partly covers (walls thinner than a voxel) gets the covered fraction of the full
    // stiffness plus the rest as infill (equal-strain mixing along the wall), so thin walls need no thin voxels.
    let wall_mm = wall_first + wall_step * (walls - 1.0);
    let top_mm = top_layers * layer;
    let bottom_mm = bottom_layers * layer;
    let is_solid = |i: i64, j: i64, k: i64| -> bool {
        i >= 0
            && j >= 0
            && k >= 0
            && (i as usize) < nx
            && (j as usize) < ny
            && (k as usize) < nz
            && solid[grid.cell_index(i as usize, j as usize, k as usize)]
    };
    // distance from each cell to the nearest surface: one linear pass, not a cube search per cell
    let void_dist = distance_to_void(grid.n, &solid);
    let up = (top_mm / h).ceil().max(1.0) as i64 + 1;
    let down = (bottom_mm / h).ceil().max(1.0) as i64 + 1;
    let e_core = infill.powf(infill_exp);
    let mut kind = vec![0u8; grid.cells()]; // 0 void, 1 shell (wall or skin covers part of the cell), 2 infill core
    let mut cover = vec![0.0f64; grid.cells()];
    let (mut n_shell, mut n_core) = (0usize, 0usize);
    let mut mass_cm3 = 0.0; // material volume (cm3 of solid plastic)
    let mut total_cm3 = 0.0;
    let cell_cm3 = h.powi(3) / 1000.0;
    for i in 0..nx as i64 {
        for j in 0..ny as i64 {
            for k in 0..nz as i64 {
                if !is_solid(i, j, k) {
                    continue;
                }
                let c = grid.cell_index(i as usize, j as usize, k as usize);
                let dmin = void_dist[c] * h;
                let mut cv = if dmin.is_finite() { ((wall_mm - (dmin - h).max(0.0)) / h).clamp(0.0, 1.0) } else { 0.0 };
                if let Some(s_up) = (1..=up).find(|d| !is_solid(i, j, k + d)) {
                    cv = cv.max(((top_mm - (s_up - 1) as f64 * h) / h).clamp(0.0, 1.0));
                }
                if let Some(s_dn) = (1..=down).find(|d| !is_solid(i, j, k - d)) {
                    cv = cv.max(((bottom_mm - (s_dn - 1) as f64 * h) / h).clamp(0.0, 1.0));
                }
                cover[c] = cv;
                if cv > 0.0 {
                    kind[c] = 1;
                    n_shell += 1;
                } else {
                    kind[c] = 2;
                    n_core += 1;
                }
                total_cm3 += cell_cm3;
                mass_cm3 += cell_cm3 * (cv + (1.0 - cv) * infill);
            }
        }
    }
    let mass = density * mass_cm3;
    generative_design_engine::note!(
        "{stl}: {nx}x{ny}x{nz} voxels of {h} mm; walls {wall_mm:.2} mm, skins {top_mm:.1}/{bottom_mm:.1} mm: {n_shell} shell + {n_core} core voxels; {total_cm3:.0} cm3 total, predicted mass {mass:.1} g (all solid {:.0} g)",
        density * total_cm3
    );
    if mass_only {
        println!(
            "walls {walls} ({wall_mm:.2} mm) infill {:.1}%: predicted mass {mass:.1} g (all solid {:.1} g)",
            infill * 100.0,
            density * total_cm3
        );
        return Ok(());
    }
    let cell_scale: Vec<f64> = cover.iter().map(|cv| cv + (1.0 - cv) * e_core).collect();
    let solid_used: Vec<bool> = kind.iter().map(|k| *k != 0).collect();
    let (v_solid, v_core) = (n_shell as f64 * cell_cm3, n_core as f64 * cell_cm3);

    let fixed = Region::Side { axis: fix_axis, max: fix_max, depth: 0.5 * voxel };
    let load = Region::Ring { point, dir, r_in: radius - 0.5 * voxel, r_out: radius + voxel };
    let setup = Setup {
        grid: &grid,
        solid: &solid_used,
        e_mpa: e_gpa * 1000.0,
        nu,
        fixed: &fixed,
        load: &load,
        cg_tol: 1e-8,
        cg_max: 80_000,
        exclude_layers: 2,
        cell_scale: Some(&cell_scale),
        multigrid,
        contact: None,
    };
    // Stiffer in the layer plane than across it when the library (or --z-modulus, GPa) gives the Z modulus.
    let e3_gpa = z_modulus.or(s.z_young_modulus_gpa).unwrap_or(e_gpa);
    let d = transversely_isotropic_d(e_gpa * 1000.0, e3_gpa * 1000.0, nu, 2)?;
    generative_design_engine::note!(
        "  stiffness: {e_gpa} GPa in the layers, {e3_gpa} GPa across{}",
        if e3_gpa == e_gpa { " (isotropic: no Z modulus)" } else { "" }
    );
    let result = analyse_with(&setup, &d, &cases, |msg| generative_design_engine::note!("  {msg} ..."))?;
    let secs = t0.elapsed().as_secs_f64();

    // Zones left out of the peaks: around the bore (how the load goes in) and at the held face.
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for (c, kd) in kind.iter().enumerate() {
        if *kd != 0 {
            let p = grid.cell_centre(c);
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
    }
    let skip = |p: [f64; 3]| -> bool {
        let rad = (0..3).filter(|k| *k != pa).map(|k| (p[k] - point[k]).powi(2)).sum::<f64>().sqrt();
        let held = if fix_max { hi[fix_axis] - p[fix_axis] } else { p[fix_axis] - lo[fix_axis] };
        rad < radius + 3.0 * h || held < 3.0 * h
    };

    println!(
        "{stl}: {} (E {e_gpa} GPa, in-layer {strength} MPa, across layers {z_tensile} MPa short-term / {z_long} MPa long-term), voxels {h} mm, {secs:.0} s",
        m.name
    );
    println!(
        "walls {walls} ({wall_mm:.2} mm), top {top_layers} / bottom {bottom_layers} layers, infill {:.0}% (core stiffness x{e_core:.4}), predicted mass {mass:.0} g, all solid {:.0} g",
        infill * 100.0,
        density * (v_solid + v_core)
    );
    let mut cases_json = Vec::new();
    for c in &result.cases {
        let (mut wall_vm, mut wall_at) = (0.0f64, [0.0; 3]);
        let (mut wall_sz, mut wall_sz_at) = (0.0f64, [0.0; 3]);
        let (mut wall_ix, mut wall_ix_at) = (0.0f64, [0.0; 3]);
        let (mut core_vm, mut core_at) = (0.0f64, [0.0; 3]);
        let mut core_ix = 0.0f64;
        // Tsai-Wu over the full wall stress (layers along z): the lowest strength ratio, short and long term.
        let (tw_short, tw_long) = (LayerStrengths::from_tension(strength, z_tensile), LayerStrengths::from_tension(strength, z_long.min(strength)));
        let (mut tw_min, mut tw_min_long, mut tw_at) = (f64::INFINITY, f64::INFINITY, [0.0; 3]);
        for (cell, st) in c.stress.iter().enumerate() {
            if kind[cell] == 0 || st[0].is_nan() {
                continue;
            }
            let p = grid.cell_centre(cell);
            if skip(p) {
                continue;
            }
            let f = if kind[cell] == 1 { 1.0 / cell_scale[cell] } else { 1.0 }; // wall material's own stress = cell average / stiffness factor
            let vm = c.vm[cell] * f;
            let ix = across_layers(st, 2) * f; // across-layer demand: tension along z plus the two shears on the layers (shear strength z/sqrt(3))
            if kind[cell] == 1 {
                if vm > wall_vm {
                    wall_vm = vm;
                    wall_at = p;
                }
                if st[2] * f > wall_sz {
                    wall_sz = st[2] * f;
                    wall_sz_at = p;
                }
                if ix > wall_ix {
                    wall_ix = ix;
                    wall_ix_at = p;
                }
                let own = st.map(|v| v * f);
                let r = tsai_wu_ratio(&own, 2, &tw_short);
                if r < tw_min {
                    tw_min = r;
                    tw_at = p;
                }
                tw_min_long = tw_min_long.min(tsai_wu_ratio(&own, 2, &tw_long));
            } else {
                if vm > core_vm {
                    core_vm = vm;
                    core_at = p;
                }
                core_ix = core_ix.max(ix);
            }
        }
        let strut = |v: f64| v / infill;
        let sf = |allow: f64, v: f64| if v > 0.0 { allow / v } else { f64::INFINITY };
        // The weakest link: walls in the layer plane (vm), walls across layers (ix), infill struts (as walls across layers, the cautious reading).
        let sf_wall_vm = sf(strength, wall_vm);
        let sf_wall_ix_short = sf(z_tensile, wall_ix);
        let sf_wall_ix_long = sf(z_long, wall_ix);
        let sf_core_short = sf(z_tensile, strut(core_ix));
        let sf_core_long = sf(z_long, strut(core_ix));
        println!(
            "{:<8} walls Tsai-Wu SF {:.1} short, {:.1} long at ({:.0}, {:.0}, {:.0})",
            c.name, tw_min, tw_min_long, tw_at[0], tw_at[1], tw_at[2]
        );
        println!(
            "{:<8} walls: vm {:.3} MPa (SF {:.1}) at ({:.0}, {:.0}, {:.0}); across layers {:.3} MPa (SF {:.1} short, {:.1} long) at ({:.0}, {:.0}, {:.0}); tension along z {:.3} MPa; infill strut est. {:.2} MPa (SF {:.1} short, {:.1} long); hinge moves {:.3} mm; CG {}",
            c.name,
            wall_vm,
            sf_wall_vm,
            wall_at[0],
            wall_at[1],
            wall_at[2],
            wall_ix,
            sf_wall_ix_short,
            sf_wall_ix_long,
            wall_ix_at[0],
            wall_ix_at[1],
            wall_ix_at[2],
            wall_sz,
            strut(core_ix),
            sf_core_short,
            sf_core_long,
            c.max_disp,
            c.cg_iterations
        );
        cases_json.push(json!({
            "name": c.name, "wall_von_mises_mpa": wall_vm, "wall_von_mises_at_mm": wall_at, "sf_wall_in_layer": sf_wall_vm,
            "wall_across_layer_demand_mpa": wall_ix, "wall_across_layer_at_mm": wall_ix_at, "sf_wall_across_short": sf_wall_ix_short, "sf_wall_across_long": sf_wall_ix_long,
            "sf_wall_tsai_wu_short": tw_min, "sf_wall_tsai_wu_long": tw_min_long, "wall_tsai_wu_at_mm": tw_at,
            "wall_tension_z_mpa": wall_sz, "wall_tension_z_at_mm": wall_sz_at,
            "core_average_von_mises_mpa": core_vm, "core_average_at_mm": core_at, "core_strut_estimate_mpa": strut(core_ix),
            "sf_core_across_short": sf_core_short, "sf_core_across_long": sf_core_long,
            "max_displacement_mm": c.max_disp, "max_displacement_at_mm": c.max_disp_at, "cg_iterations": c.cg_iterations, "converged": c.converged(), "stop": c.stop.name(),
        }));
        if let Some(dir) = &out {
            // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
            std::fs::create_dir_all(dir).map_err(|e| format!("{dir}: {e}"))?;
            let peak = wall_vm.max(core_vm).max(1e-9);
            for (ax, name) in [(0, "along-x"), (1, "along-y"), (2, "along-z")] {
                let (w, hh, rgb) = projection(&grid, &c.vm, ax, peak, 4);
                let path = format!("{dir}/{}-{name}.png", c.name);
                // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
                std::fs::write(&path, png(w, hh, &rgb)).map_err(|e| format!("{path}: {e}"))?;
            }
        }
    }
    for w in &result.warnings {
        println!("warning: {w}");
    }
    if let Some(dir) = &out {
        let report = json!({
            "stl": stl, "voxel_mm": h, "grid": grid.n, "material": m.name, "e_gpa": e_gpa, "nu": nu, "in_layer_strength_mpa": strength,
            "across_layer_short_mpa": z_tensile, "e_in_layers_gpa": e_gpa, "e_across_layers_gpa": e3_gpa, "across_layer_long_mpa": z_long, "walls": walls, "wall_mm": wall_mm, "top_layers": top_layers,
            "bottom_layers": bottom_layers, "layer_mm": layer, "infill": infill, "infill_exp": infill_exp, "core_stiffness_factor": e_core,
            "voxels": {"shell": n_shell, "core": n_core}, "predicted_mass_g": mass, "all_solid_mass_g": density * (v_solid + v_core),
            "fixed": fix, "pin": pin, "cases": cases_json, "warnings": result.warnings, "seconds": secs,
        });
        let path = format!("{dir}/report.json");
        // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
        std::fs::write(&path, serde_json::to_string_pretty(&report).unwrap_or_default()).map_err(|e| format!("{path}: {e}"))?;
        println!("written: {dir}/report.json and {} heat maps", 3 * result.cases.len());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn distance_to_void_matches_brute_force() {
        let n = [7usize, 9, 6];
        // an uneven solid: a block with a notch and a hollow, plus a loose cell
        let solid: Vec<bool> = (0..n[0] * n[1] * n[2])
            .map(|c| {
                let (i, j, k) = (c / (n[1] * n[2]), (c / n[2]) % n[1], c % n[2]);
                (i + 2 * j + 3 * k) % 11 != 0 && !(i == 3 && j == 4 && k == 3) && (j < 7 || i == 0)
            })
            .collect();
        let d = distance_to_void(n, &solid);
        for (c, got) in d.iter().enumerate() {
            let (i, j, k) = ((c / (n[1] * n[2])) as i64, ((c / n[2]) % n[1]) as i64, (c % n[2]) as i64);
            let mut best = f64::INFINITY;
            for a in -1..=n[0] as i64 {
                for b in -1..=n[1] as i64 {
                    for e in -1..=n[2] as i64 {
                        let inside = a >= 0 && b >= 0 && e >= 0 && a < n[0] as i64 && b < n[1] as i64 && e < n[2] as i64;
                        if !inside || !solid[((a as usize) * n[1] + b as usize) * n[2] + e as usize] {
                            best = best.min((((a - i).pow(2) + (b - j).pow(2) + (e - k).pow(2)) as f64).sqrt());
                        }
                    }
                }
            }
            assert!((got - best).abs() < 1e-9, "cell {c}: {got} vs {best}");
        }
    }
}
