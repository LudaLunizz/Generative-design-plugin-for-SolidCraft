//! 3D "take out what is not needed": start from a solid pyramid (frustum) on the wall and repeatedly
//! remove the voxels that carry the least stress (hard-kill ESO), with the real 3D solver in stress3d.
//!
//! eso3d [key=value ...]   (all lengths mm)
//!   reach=150 base_y=80 base_z=100 tip=20   frustum: wall face x=0, tip face x=reach, tip x tip
//!   voxel=2.5  force=50 side=15            tip load: force N down (-Z) and side N along Y
//!   print=x|y|z [z_mpa=30]                 3D printed with the layers stacked along this axis (x: wall plate on the bed,
//!                                          y: on its side, z: upright): a cell counts the larger of von Mises and the
//!                                          across-layer demand x strength / z_mpa (z_mpa: across-layer strength, from the
//!                                          data sheet; known for the printed library plastics). The bars report also
//!                                          compares all three orientations (safety factor, bars that need support).
//!   creep=1 creep_strength=K creep_modulus=M  one more case, "constant": the down force alone (no knock, no side), as it
//!                                          hangs for years: its stress counts / K (long-term strength = K x short-term)
//!                                          and its tip sag x 1/M (long-term modulus = M x short-term). Both from the
//!                                          filament's creep data; there are no defaults (no open data was found)
//!   bars=1 also writes bars-solidcraft.json: the design as editable SolidCraft features (frame or plate, tip pad, every
//!                                          bar a circle swept along a 3D spline, countersunk holes; parameters plate_t,
//!                                          strip and bar<i>_d); run it with `solidcraft-cli run FILE --save X.sc` or the
//!                                          MCP batch {path}. No fillets (add them in SolidCraft)
//!   knot=0                                 tidy the bars: junctions closer than knot mm (not on the plate or the pad) merge
//!                                          into one node at their middle, bars inside it go, bars that become parallel join
//!                                          (volumes added); 0 = off
//!   buckle_k=1                             bars in compression are checked for Euler buckling (round bar, thinnest diameter,
//!                                          effective length buckle_k x length; 1 = pinned ends, on the safe side) and grow
//!                                          when below sf; the constant (creep) case uses the long-term modulus
//!   loads=split knock=1                    split: two cases, down alone and side alone (+Y); real: down and side together,
//!                                          the side load both ways (two cases); knock multiplies every force (a margin for knocks)
//!   back=6 pad=8                           kept solid: wall plate thickness (screws), load pad depth
//!   min_member=5                           no member thinner than this (opening after every round; 0 = off)
//!   holes=y:z,y:z hole=4.5 sink=8.4        countersunk screw holes (diameters, 90 deg countersink) through the wall plate, in the smooth STL
//!   from=DIR blur=2                        only re-smooth DIR/mask.bin (no ESO run); blur passes
//!   target=0.12 step=0.04 sf=4             stop at this share of the frustum, remove 4 % per round, keep SF
//!   material=petg-printed out=DIR
//!   check=FILE.stl [check_voxel=1.25]      only check an STL (same supports, loads, material) on a finer grid, heat maps in out/
//!   bars=1 [blend=3 bar_res=0.75 rounds=4] every pillar of the design (also with from=DIR) becomes a round bar of the same
//!                                          volume between its two ends; checked on check_voxel, bars below sf grow
//!                                          (at most `rounds` times); fillets of `blend` mm, mesh grid bar_res mm
//!   taper=1                                size every point along a bar on its own (thick roots, thin middles), smoothed
//!   size=1                                 bars also get thinner where SF > 1.3 x sf (not below min_member), at most
//!                                          10 % per round; keeps the lightest round that passes (none passes: the closest)
//!   plate=frame [strip=12] hold=screws     wall plate as pads round screws and bar roots joined by strips; held only at the
//!                                          screws (default with a frame; hold=wall glues the whole wall face as before;
//!                                          hold=contact: screws, and the wall face pushes back where the plate presses)
//! check and bars also write CASE-stress.ply (colour per point, for Blender) and CASE-stress-{iso,side,top}.png.
//!   stress_max=strength/sf                 MPa where the pictures turn red, the same for every case and view (so runs with
//!                                          the same value compare directly); the colour bar is labelled in MPa
//!   deform=0                               CASE-deformed-{iso,side,top}.png: the loaded shape, movement magnified this many
//!                                          times (0 = a round factor so the largest movement is ~8 % of the part; give two
//!                                          runs the same value to compare), stress colours, the unloaded shape in grey
//! Stops at the target share or just before the safety factor (away from the load/support zones) drops
//! below sf, and writes DIR/bracket.stl (voxel faces, wall at x=0, Z up), report.txt and heat maps.

#![allow(clippy::indexing_slicing, clippy::cast_precision_loss)] // command-line tool: indices come from the grid itself

use gde_core::eso3d::bars::{
    Bar, bar_mesh, bar_peaks, bars, buckling, kept_boxes, next_strip, overhang_mm, pad_start, plate_frame, profile_axes, resize_buckling,
    spline_points, tidy, weakest,
};
use gde_core::eso3d::mesh::{index, smooth, stl, tris_stl, volume};
use gde_core::eso3d::{arm_near_axis, frustum, joined_to_wall, lowest_cells, open, plate_depth, printed_peak, screw_head, worst_screw_pull};
use gde_core::stress3d::{Analysis, Case, Contact, Grid, Region, Setup, analyse, png, projection, read_stl, voxelize};
use generative_design_engine::cli::Args;
use generative_design_engine::library::Library;
use std::time::Instant;

/// The user's standard screw (the default): countersunk, hole 4.5 mm, countersink 8.4 mm at 90 degrees.
const HOLE_R: f64 = 2.25;
const SINK_R: f64 = 4.2;

/// The bar design as a SolidCraft command script of editable features: parameters (plate_t, strip, bar<i>_d), the
/// frame (a slot or circle per capsule, extruded plate_t from the wall) or the full plate box, the tip pad box,
/// each bar as a circle (diameter bar<i>_d at its start, `scale` to its end) swept along a 3D spline through its
/// centre line, and the countersunk screw holes. No fillets.
#[allow(clippy::too_many_arguments)]
fn sweep_script(
    bars: &[Bar],
    frame: &[([f64; 2], [f64; 2], f64)],
    plate: Option<([f64; 3], [f64; 3])>,
    pad: ([f64; 3], [f64; 3]),
    holes: &[[f64; 2]],
    r: [f64; 2],
    xb: f64,
    strip: f64,
) -> serde_json::Value {
    use serde_json::json;
    let round = |v: f64| (v * 1000.0).round() / 1000.0;
    let pt = |p: [f64; 3]| [round(p[0]), round(p[1]), round(p[2])];
    let mut c = vec![
        json!({"command": "parameters.add", "params": {"name": "plate_t", "expression": format!("{} mm", round(xb)), "comment": "wall plate thickness"}}),
    ];
    if strip > 0.0 {
        c.push(json!({"command": "parameters.add", "params": {"name": "strip", "expression": format!("{} mm", round(strip)), "comment": "frame strip width"}}));
    }
    for (i, b) in bars.iter().enumerate() {
        c.push(json!({"command": "parameters.add", "params": {"name": format!("bar{i}_d"), "expression": format!("{} mm", round(2.0 * b.r[0])), "comment": format!("bar {i} diameter at its start")}}));
    }
    let mut first = true;
    let mut join = |c: &mut Vec<serde_json::Value>, cmd: &str, mut params: serde_json::Value| {
        params["operation"] = json!(if first { "new_body" } else { "join" });
        if first {
            params["body_name"] = json!("Bracket");
        }
        first = false;
        c.push(json!({"command": cmd, "params": params}));
    };
    if let Some((lo, hi)) = plate {
        join(
            &mut c,
            "solid.box",
            json!({"length": round(hi[0] - lo[0]), "width": round(hi[1] - lo[1]), "height": round(hi[2] - lo[2]), "corner": pt(lo), "name": "Wall plate"}),
        );
    }
    for (k, (a, b, rad)) in frame.iter().enumerate() {
        c.push(json!({"command": "sketch.create", "params": {"plane": "YZ", "name": format!("Frame {k}")}}));
        if (a[0] - b[0]).hypot(a[1] - b[1]) < 1e-6 {
            c.push(json!({"command": "sketch.circle.center", "params": {"center": [round(a[0]), round(a[1])], "radius": round(*rad)}}));
        } else {
            c.push(json!({"command": "sketch.slot.center_to_center", "params": {"p0": [round(a[0]), round(a[1])], "p1": [round(b[0]), round(b[1])], "width": "strip", "connect": false}}));
        }
        c.push(json!({"command": "sketch.finish", "params": {}}));
        join(&mut c, "solid.extrude", json!({"sketch": format!("Frame {k}"), "distance": "plate_t", "name": format!("Frame {k}")}));
    }
    join(
        &mut c,
        "solid.box",
        json!({"length": round(pad.1[0] - pad.0[0]), "width": round(pad.1[1] - pad.0[1]), "height": round(pad.1[2] - pad.0[2]), "corner": pt(pad.0), "name": "Tip pad"}),
    );
    for (i, b) in bars.iter().enumerate() {
        let rmax = b.r.iter().copied().fold(0.0, f64::max);
        let fit: Vec<[f64; 3]> = spline_points(&b.pts, rmax).into_iter().map(pt).collect();
        let a0 = b.pts[0];
        // profile plane square to the bar's start
        let (x, y) = profile_axes(a0, b.pts[1.min(b.pts.len() - 1)]);
        let path = format!("Bar {i} path");
        let prof = format!("Bar {i} profile");
        c.push(json!({"command": "sketch.create", "params": {"plane": "XY", "name": path}}));
        c.push(json!({"command": "sketch.options", "params": {"sketch_3d": true}}));
        c.push(json!({"command": "sketch.spline3d", "params": {"points": fit}}));
        c.push(json!({"command": "sketch.finish", "params": {}}));
        c.push(json!({"command": "sketch.create", "params": {"plane": {"origin": pt(a0), "x_dir": pt(x), "y_dir": pt(y)}, "name": prof}}));
        c.push(json!({"command": "sketch.circle.center", "params": {"center": [0.0, 0.0], "radius": format!("bar{i}_d / 2")}}));
        c.push(json!({"command": "sketch.finish", "params": {}}));
        let mut sw = json!({"sketch": prof, "path_sketch": path, "path": ["w1"], "name": format!("Bar {i}")});
        let (r0, r1) = (b.r[0], b.r[b.r.len() - 1]);
        if (r1 - r0).abs() > 1e-3 {
            sw["scale"] = json!(round(r1 / r0));
        }
        join(&mut c, "solid.sweep", sw);
    }
    for (k, [y, z]) in holes.iter().enumerate() {
        c.push(json!({"command": "solid.hole", "params": {"position": [round(xb), round(*y), round(*z)], "direction": [-1.0, 0.0, 0.0], "diameter": round(2.0 * r[0]), "type": "countersink", "cs_diameter": round(2.0 * r[1]), "cs_angle": 90.0, "name": format!("Screw hole {k}")}}));
    }
    json!({"commands": c})
}

/// Writes the stress pictures of a solve to `out` (see gde_core::eso3d::picture::stress_pictures) and
/// returns their legend for the report.
fn stress_pictures(out: &str, pos: &[[f64; 3]], tri: &[[u32; 3]], g: &Grid, an: &Analysis, max: f64, deform: f64) -> Result<String, String> {
    // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
    let mut save = |name: &str, bytes: &[u8]| std::fs::write(format!("{out}/{name}"), bytes).map_err(|e| e.to_string());
    let (k, most) = gde_core::eso3d::picture::stress_pictures(pos, tri, g, an, max, deform, &mut save)?;
    let mut legend = String::new();
    for c in &an.cases {
        legend += &format!(
            "{}: blue 0 MPa -> green -> yellow -> red {max:.2} MPa and above (common scale; peak away from load and supports {:.2} MPa)\n",
            c.name, c.max_vm_away
        );
    }
    legend += &format!("deformed pictures: movement shown {k} times (largest {most:.2} mm shows as {:.0} mm), grey = unloaded shape\n", k * most);
    Ok(legend)
}

/// Prints the solver's warnings for `what` and says whether its numbers can be trusted: every case
/// converged and the wall contact (if any) settled.
fn solver_ok(an: &Analysis, what: &str) -> bool {
    for w in &an.warnings {
        generative_design_engine::note!("  {what}: warning: {w}");
    }
    an.cases.iter().all(|c| c.converged()) && !an.warnings.iter().any(|w| w.contains("did not settle"))
}

fn creep_line(ks: f64, km: f64) -> String {
    format!(
        "Creep: the \"constant\" case is the down force alone, as it hangs for years; its stress is shown / {ks} (long-term strength = {ks} x short-term) and its tip sag / {km} (long-term modulus = {km} x short-term); both factors given by hand\n"
    )
}

const AXES: [&str; 3] = ["x (wall plate on the bed)", "y (on its side)", "z (upright, as mounted)"];

fn print_line(print: Option<usize>, strength: f64, z_mpa: f64) -> String {
    match print {
        Some(a) => format!(
            "Printed: layers stacked along {}; {strength} MPa along the layers, {z_mpa} MPa across them (the stress shown and sized is the larger of von Mises and the across-layer demand x {:.2})",
            AXES[a],
            strength / z_mpa
        ),
        None => "Material taken as equally strong in every direction (print= not set)".into(),
    }
}

/// One solve serves every print direction (the material model is the same in all directions): the safety
/// factor if the layers stacked along x, y or z, and the bars that would need support.
fn orientations(an: &Analysis, bars: &[Bar], strength: f64, ratio: f64, chosen: Option<usize>) -> String {
    let mut t = String::from("Print orientation (same design, same solve; peak away from load and supports):\n");
    for (axis, name) in AXES.iter().enumerate() {
        let peak = printed_peak(an, axis, ratio);
        let over: Vec<(usize, f64)> = bars.iter().enumerate().map(|(i, b)| (i, overhang_mm(b, axis))).filter(|(_, l)| *l > 1.0).collect();
        let list = over.iter().map(|(i, l)| format!("{i} ({l:.0} mm)")).collect::<Vec<_>>().join(", ");
        t += &format!(
            "  layers along {name}: peak {peak:.2} MPa, SF {:.1}; {} of {} bars need support{}{}\n",
            strength / peak.max(1e-12),
            over.len(),
            bars.len(),
            if list.is_empty() { String::new() } else { format!(": {list}") },
            if chosen == Some(axis) { "  <- this run" } else { "" }
        );
    }
    t
}

/// The tip load cases. split: down alone and side alone (+Y), as runs 1-10. real: down and side together, the
/// side load both ways; down alone is left out because (linear) von Mises of a+b or of a-b is never below that
/// of a. knock scales every force.
fn load_cases(kind: &str, force: f64, side: f64, knock: f64) -> Result<Vec<Case>, String> {
    if !(1.0..=10.0).contains(&knock) || !force.is_finite() || !side.is_finite() || force < 0.0 || side < 0.0 {
        return Err("check force, side (0 or more) and knock (1-10)".into());
    }
    let (d, s) = (-force * knock, side * knock);
    let case = |name: &str, f: [f64; 3]| Case { name: name.into(), force: f, moment: [0.0; 3] };
    match kind {
        "split" => Ok(vec![case("down", [0.0, 0.0, d]), case("side", [0.0, s, 0.0])]),
        "real" => Ok(vec![case("down+side", [0.0, s, d]), case("down-side", [0.0, -s, d])]),
        _ => Err(format!("loads={kind}: use split or real")),
    }
}

/// "50 N down / 15 N side" style summary of the cases, for the reports.
fn case_list(cases: &[Case]) -> String {
    cases.iter().map(|c| format!("{} ({:.0} N down, {:+.0} N side)", c.name, -c.force[2], c.force[1])).collect::<Vec<_>>().join(", ")
}

/// "y:z,y:z" (mm on the wall face) -> hole centres; empty -> none.
fn parse_holes(s: &str) -> Result<Vec<[f64; 2]>, String> {
    s.split(',')
        .filter(|t| !t.is_empty())
        .map(|t| {
            let (y, z) = t.split_once(':').ok_or(format!("holes: {t}: use y:z"))?;
            let n = |v: &str| v.parse::<f64>().ok().filter(|x| x.is_finite()).ok_or(format!("holes: {t}: numbers"));
            Ok([n(y)?, n(z)?])
        })
        .collect()
}

/// Every key eso3d takes (the list in the header).
const KEYS: &[&str] = &[
    "back",
    "bar_res",
    "bars",
    "base_y",
    "base_z",
    "blend",
    "blur",
    "buckle_k",
    "check",
    "check_voxel",
    "creep",
    "creep_modulus",
    "creep_strength",
    "deform",
    "force",
    "from",
    "hold",
    "hole",
    "holes",
    "knock",
    "knot",
    "loads",
    "material",
    "min_member",
    "out",
    "pad",
    "plate",
    "print",
    "reach",
    "rounds",
    "sf",
    "side",
    "sink",
    "size",
    "step",
    "stress_max",
    "strip",
    "taper",
    "target",
    "tip",
    "voxel",
    "z_mpa",
];

/// The grid as written next to mask.bin: cells per axis and voxel size.
fn grid_line(g: &Grid) -> String {
    format!("{}x{}x{} cells of {} mm", g.n[0], g.n[1], g.n[2], g.h)
}

fn main() {
    if let Err(e) = run() {
        generative_design_engine::note!("eso3d: {e}");
        std::process::exit(2);
    }
}

fn run() -> Result<(), String> {
    let o = Args::parse(std::env::args().skip(1), KEYS)?;
    let num = |k: &str, d: f64| o.num(k, d);
    let (reach, by, bz, tip, h) = (num("reach", 150.0)?, num("base_y", 80.0)?, num("base_z", 100.0)?, num("tip", 20.0)?, num("voxel", 2.5)?);
    if ![reach, by, bz, tip].iter().all(|v| *v > 0.0 && *v <= 2000.0) {
        return Err("reach, base_y, base_z and tip: above 0, at most 2000 mm".into());
    }
    let (force, side, back, pad) = (num("force", 50.0)?, num("side", 15.0)?, num("back", 6.0)?, num("pad", 8.0)?);
    let (target, step, sf) = (num("target", 0.12)?, num("step", 0.04)?, num("sf", 4.0)?);
    let kmin = (num("min_member", 5.0)? / h).round().max(1.0) as usize;
    if !(0.5..=10.0).contains(&h) || !(0.0..1.0).contains(&target) || !(0.005..=0.3).contains(&step) || tip > by.min(bz) {
        return Err("check voxel (0.5-10), target (0-1), step (0.005-0.3), tip <= base".into());
    }
    let out = match o.get("out") {
        Some(dir) => dir.clone(),
        None => {
            // the default folder is shared by every run without out=: never write over an earlier one
            let dir = "eso3d-out".to_string();
            if std::fs::read_dir(&dir).is_ok_and(|mut d| d.next().is_some()) {
                return Err(format!("{dir} already holds an earlier run; give out=DIR (or move {dir} away)"));
            }
            dir
        }
    };
    let m = Library::builtin()?.find(o.get("material").map_or("petg-printed", String::as_str)).ok_or("material not in the library")?.clone();
    let s = m.strengths();
    let (e_gpa, nu) = (s.young_modulus_gpa.ok_or("no stiffness")?, s.poisson_ratio.ok_or("no Poisson ratio")?);
    let strength = s.yield_mpa.or(s.tensile_mpa).ok_or("no strength")?;
    let stress_max = num("stress_max", strength / sf)?;
    if !(stress_max > 0.0 && stress_max.is_finite()) {
        return Err("stress_max: more than 0 MPa".into());
    }
    let deform = num("deform", 0.0)?;
    if !(deform >= 0.0 && deform.is_finite()) {
        return Err("deform: 0 (auto) or more".into());
    }

    let n = [(reach / h).round() as usize, (by / h).round() as usize, (bz / h).round() as usize];
    if n.iter().any(|v| *v < 2) || n.iter().product::<usize>() > 20_000_000 {
        return Err(format!("the frustum grid {}x{}x{} needs at least 2 cells a side and at most 20 million cells: change voxel=", n[0], n[1], n[2]));
    }
    let (grid, mut solid, keep) = frustum(n, h, [by, bz], tip, back, pad);
    let start = solid.iter().filter(|v| **v).count();
    let cell_cm3 = h.powi(3) / 1000.0;
    generative_design_engine::note!(
        "frustum {}x{}x{} voxels of {h} mm: {start} cells = {:.0} cm3, kept solid {}",
        n[0],
        n[1],
        n[2],
        start as f64 * cell_cm3,
        keep.iter().filter(|v| **v).count()
    );

    let fixed = Region::Side { axis: 0, max: false, depth: 0.5 * h };
    let load = Region::Side { axis: 0, max: true, depth: 0.5 * h };
    let mut cases = load_cases(o.get("loads").map_or("split", String::as_str), force, side, num("knock", 1.0)?)?;
    let creep = o.flag("creep", /* default = */ false)?;
    // shortcut: no built-in creep data (the open PETG creep papers could not be read, 21 Nov 2026); add defaults per material once sourced
    let (ks, km) = if creep {
        let need = |k: &str| if o.contains_key(k) { num(k, 0.0) } else { Err(format!("creep=1 needs {k}= (0-1) from the creep data of {}", m.id)) };
        (need("creep_strength")?, need("creep_modulus")?)
    } else {
        (1.0, 1.0)
    };
    if !(ks > 0.0 && ks <= 1.0 && km > 0.0 && km <= 1.0) {
        return Err("creep_strength and creep_modulus: above 0, at most 1".into());
    }
    if creep {
        cases.push(Case { name: "constant".into(), force: [0.0, 0.0, -force], moment: [0.0; 3] });
    }
    let print = match o.get("print").map(String::as_str) {
        None | Some("none") => None,
        Some(a) => Some(["x", "y", "z"].iter().position(|v| *v == a).ok_or(format!("print={a}: use x, y or z"))?),
    };
    let z_mpa = match o.get("z_mpa") {
        Some(_) => num("z_mpa", 0.0)?,
        None => m.strengths().z_tensile_mpa.unwrap_or(f64::NAN),
    };
    if (print.is_some() || o.contains_key("z_mpa")) && !(z_mpa > 0.0 && z_mpa <= strength) {
        return Err(format!("z_mpa: the across-layer strength of {} (above 0, at most {strength} MPa); give it from the data sheet", m.id));
    }
    let ratio = strength / z_mpa;
    let buckle_k = num("buckle_k", 1.0)?;
    if !(0.5..=2.0).contains(&buckle_k) {
        return Err("buckle_k: 0.5 (both ends fixed) to 2 (one end free)".into());
    }
    // every solve is judged the same way: printed layers, then the constant case on its long-term values
    let layered = |mut an: Analysis, g: &Grid| {
        if let Some(ax) = print {
            an.cases.iter_mut().for_each(|c| c.with_layers(g, ax, ratio));
        }
        for c in an.cases.iter_mut().filter(|c| c.name == "constant") {
            c.vm.iter_mut().for_each(|v| *v /= ks);
            c.stress.iter_mut().flatten().for_each(|v| *v /= ks); // orientations() recomputes from it
            (c.max_vm, c.max_vm_away, c.p99_vm, c.max_disp) = (c.max_vm / ks, c.max_vm_away / ks, c.p99_vm / ks, c.max_disp / km);
        }
        an
    };
    let cv = num("check_voxel", 1.25)?;
    let wall_face = Region::Side { axis: 0, max: false, depth: 0.5 * cv };
    // wall = the wall face pushes back where the plate presses on it (lifts off where it pulls away)
    let analyse_mesh = |pos: &[[f64; 3]], tri: &[[u32; 3]], fixed: &Region, wall: bool| -> Result<(Grid, Vec<bool>, Analysis), String> {
        let (g, sol) = voxelize(pos, tri, cv)?;
        let setup = Setup {
            grid: &g,
            solid: &sol,
            e_mpa: e_gpa * 1000.0,
            nu,
            fixed,
            load: &Region::Side { axis: 0, max: true, depth: 0.5 * cv },
            cg_tol: 1e-8,
            cg_max: 50_000,
            exclude_layers: 2,
            cell_scale: None,
            multigrid: true,
            contact: wall.then_some(Contact { region: &wall_face, axis: 0, push: 1.0 }),
        };
        let an = layered(
            analyse(&setup, &cases, |m| {
                if m.contains("wall contact") {
                    generative_design_engine::note!("  {m}")
                }
            })?,
            &g,
        );
        Ok((g, sol, an))
    };
    if let Some(file) = o.get("check") {
        println!("loads at the tip: {}", case_list(&cases));
        println!("{}", print_line(print, strength, z_mpa));
        if creep {
            print!("{}", creep_line(ks, km));
        }
        // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
        let (pos, tri) = read_stl(&std::fs::read(file).map_err(|e| format!("{file}: {e}"))?)?;
        let (g, sol, fin) = analyse_mesh(&pos, &tri, &wall_face, false)?;
        let cells = sol.iter().filter(|v| **v).count();
        generative_design_engine::note!(
            "{file}: {}x{}x{} voxels of {cv} mm, {cells} cells = {:.1} cm3",
            g.n[0],
            g.n[1],
            g.n[2],
            cells as f64 * cv.powi(3) / 1000.0
        );
        let (reached, tip) = joined_to_wall(&g, &sol);
        generative_design_engine::note!("joined to the wall: {reached} of {cells} cells, {tip} cells of the tip face");
        // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
        std::fs::create_dir_all(&out).map_err(|e| format!("{out}: {e}"))?;
        for c in &fin.cases {
            for (ax, name) in [(0, "x"), (1, "y"), (2, "z")] {
                let (w, hh, rgb) = projection(&g, &c.vm, ax, stress_max, 4);
                // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
                std::fs::write(format!("{out}/{}-along-{name}.png", c.name), png(w, hh, &rgb)).map_err(|e| e.to_string())?;
            }
            println!(
                "{}: peak {:.2} MPa, away from load/support {:.2} MPa (SF {:.1} on {strength} MPa), p99 {:.2}, tip moves {:.3} mm, CG {} converged {}",
                c.name,
                c.max_vm,
                c.max_vm_away,
                strength / c.max_vm_away.max(1e-12),
                c.p99_vm,
                c.max_disp,
                c.cg_iterations,
                c.converged()
            );
        }
        for w in &fin.warnings {
            println!("warning: {w}");
        }
        print!("{}", stress_pictures(&out, &pos, &tri, &g, &fin, stress_max, deform)?);
        return Ok(());
    }
    let t0 = Instant::now();
    let mut prev = solid.clone(); // the design of the round before, for the fall-back
    let mut round = 0;
    let mut last_count = usize::MAX;
    let from = o.get("from").cloned();
    let reason = if let Some(dir) = &from {
        // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
        let bytes = std::fs::read(format!("{dir}/mask.bin")).map_err(|e| format!("{dir}/mask.bin: {e}"))?;
        if bytes.len() != grid.cells() {
            return Err("mask.bin does not fit this grid (same reach/base/tip/voxel needed)".into());
        }
        // the grid it was made on (runs before 22 Nov 2026 have no mask-grid.txt: only the cell count is checked)
        match std::fs::read_to_string(format!("{dir}/mask-grid.txt")) {
            Ok(saved) if saved.trim() != grid_line(&grid) => {
                return Err(format!(
                    "{dir}/mask.bin was made on grid {}, this run is {}: same reach/base/tip/voxel needed",
                    saved.trim(),
                    grid_line(&grid)
                ));
            }
            Ok(_) => {}
            Err(_) => generative_design_engine::note!(
                "{dir}: no mask-grid.txt (an older run): only the cell count is checked; use the same reach/base_y/base_z/voxel"
            ),
        }
        solid = bytes.iter().map(|b| *b != 0).collect();
        "smoothing only".to_string()
    } else {
        loop {
            let setup = Setup {
                grid: &grid,
                solid: &solid,
                e_mpa: e_gpa * 1000.0,
                nu,
                fixed: &fixed,
                load: &load,
                cg_tol: 1e-6,
                cg_max: 20_000,
                exclude_layers: 2,
                cell_scale: None,
                multigrid: true,
                contact: None,
            };
            let r = layered(analyse(&setup, &cases, |_| {})?, &grid);
            let away = r.cases.iter().map(|c| c.max_vm_away).fold(0.0, f64::max);
            let count = r.cases[0].vm.iter().filter(|v| !v.is_nan()).count();
            // no cell far enough from the load and the supports to judge (a coarse grid): the SF would read as infinite
            if (away.is_nan() || away <= 0.0) && count > 0 {
                return Err(format!(
                    "round {round}: no material cell is more than 2 voxel layers away from the load and the supports, so the stress cannot be judged; use a smaller voxel= or a longer reach="
                ));
            }
            let found = if away > 0.0 { strength / away } else { f64::INFINITY };
            let disp = r.cases.iter().map(|c| c.max_disp).fold(0.0, f64::max);
            generative_design_engine::note!(
                "round {round:>3}: {:.1} cm3 ({:.0} %), away peak {away:.2} MPa (SF {found:.1}), tip {disp:.3} mm, CG {}, {:.0} s",
                count as f64 * cell_cm3,
                100.0 * count as f64 / start as f64,
                r.cases[0].cg_iterations,
                t0.elapsed().as_secs_f64()
            );
            if !solver_ok(&r, &format!("round {round}")) {
                if round == 0 {
                    return Err(
                        "round 0: the solver did not converge on the starting block; nothing was removed (raise check_voxel= or voxel=)".into()
                    );
                }
                solid = prev;
                break format!("stopped: round {round} did not converge, kept the one before");
            }
            if found < sf && round == 0 {
                return Err(format!(
                    "round 0: the starting block already has SF {found:.1} < {sf}; nothing can be removed (a larger base_y/base_z, a stronger material or a lower sf=)"
                ));
            }
            if found < sf {
                solid = prev;
                break format!("stopped: this round had SF {found:.1} < {sf}, kept the one before");
            }
            // What the solver kept (loose voxels are NaN) is the new design; this round's result is its analysis.
            for (c, v) in solid.iter_mut().enumerate() {
                *v = !r.cases[0].vm[c].is_nan();
            }
            if round > 0 && count >= last_count {
                break "no progress: every member is at the minimum size".to_string();
            }
            last_count = count;
            if count as f64 / start as f64 <= target {
                break format!("reached the target share {target}");
            }
            let remove = lowest_cells(&r, &solid, &keep, count, start, step, target);
            if remove.is_empty() {
                break "nothing left to remove".into();
            }
            prev = solid.clone();
            for c in remove {
                solid[c] = false;
            }
            if kmin > 1 {
                solid = open(&grid, &solid, kmin);
                for (v, kp) in solid.iter_mut().zip(&keep) {
                    *v |= *kp;
                }
            }
            round += 1;
            if round > 200 {
                break "round limit".into();
            }
        }
    };
    let count = solid.iter().filter(|v| **v).count();
    // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
    std::fs::create_dir_all(&out).map_err(|e| format!("{out}: {e}"))?;
    // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
    std::fs::write(format!("{out}/bracket.stl"), stl(&grid, &solid)).map_err(|e| e.to_string())?;
    // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
    std::fs::write(format!("{out}/mask.bin"), solid.iter().map(|v| u8::from(*v)).collect::<Vec<u8>>()).map_err(|e| e.to_string())?;
    // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
    std::fs::write(format!("{out}/mask-grid.txt"), grid_line(&grid) + "\n").map_err(|e| e.to_string())?;
    let xb = plate_depth(back, h);
    let holes = parse_holes(o.get("holes").map_or("", String::as_str))?;
    let (hr, sr) = (num("hole", 2.0 * HOLE_R)? / 2.0, num("sink", 2.0 * SINK_R)? / 2.0);
    if !(hr > 0.5 && sr > hr) {
        return Err("hole (mm) above 1 and sink (countersink, mm) above hole".into());
    }
    for [y, z] in &holes {
        if xb < sr - hr + 1.0 || y.abs() + sr > 0.5 * by || z.abs() + sr > 0.5 * bz {
            return Err(format!("hole {y}:{z}: needs a plate of at least {:.2} mm (it is {xb}) and the countersink inside the plate", sr - hr + 1.0));
        }
        // the screwdriver goes in along x: no arm within the countersink radius plus 2 mm
        if arm_near_axis(&grid, &solid, &keep, [*y, *z], sr + 2.0) {
            generative_design_engine::note!("warning: hole {y}:{z}: an arm is in the screwdriver's way");
        }
    }
    if !holes.is_empty() {
        let mut txt = format!(
            "Screw pull-out (rigid plate tipping about the edge that presses on the wall; load {} at x = {:.0} mm):\n",
            case_list(&cases),
            n[0] as f64 * h
        );
        // split cases are added as if they came together (on the safe side); real cases already are together
        let split = cases.iter().any(|c| c.name == "side");
        let (fd, fs) = (cases.iter().map(|c| -c.force[2]).fold(0.0, f64::max), cases.iter().map(|c| c.force[1].abs()).fold(0.0, f64::max));
        let shear = (fd * fd + fs * fs).sqrt() / holes.len() as f64;
        let loads: Vec<[f64; 2]> = if split { vec![[fd, fs]] } else { cases.iter().map(|c| [-c.force[2], c.force[1]]).collect() };
        let worst = worst_screw_pull(&holes, 0.5 * n[1] as f64 * h, 0.5 * n[2] as f64 * h, n[0] as f64 * h, &loads);
        for (t, [y, z]) in worst.iter().zip(&holes) {
            let both = t[0] + t[1];
            let (bear, punch) = screw_head(both, [hr, sr], xb);
            txt += &format!(
                "  hole {y}:{z}: pull {:.1} N from the down load, {:.1} N from the side load, {both:.1} N together = {:.1} kg on the wall plug; shear {shear:.1} N; head on the plate: bearing {bear:.1} MPa, punching shear {punch:.2} MPa (SF {:.0} / {:.0} on {strength} MPa)\n",
                t[0],
                t[1],
                both / 9.81,
                strength / bear,
                0.577 * strength / punch
            );
        }
        print!("{txt}");
        // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
        std::fs::write(format!("{out}/screws.txt"), &txt).map_err(|e| e.to_string())?;
    }
    let (tris, thr, vol) = smooth(&grid, &solid, &keep, o.count("blur", 2)?, &holes, [hr, sr], xb);
    // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
    std::fs::write(format!("{out}/bracket-smooth.stl"), tris_stl(&tris)).map_err(|e| e.to_string())?;
    println!("smooth: {} triangles, level {thr:.3}, {:.1} cm3 against {:.1} cm3 as voxels", tris.len(), vol / 1000.0, count as f64 * cell_cm3);
    if o.flag("bars", /* default = */ false)? {
        let (mut list, lost) = bars(&grid, &solid, &keep);
        let arms = (0..grid.cells()).filter(|c| solid[*c] && !keep[*c]).count() as f64 * h.powi(3);
        generative_design_engine::note!("{} pillars from {:.1} cm3 of arms ({:.2} cm3 belongs to none)", list.len(), arms / 1000.0, lost / 1000.0);
        let taper = o.flag("taper", /* default = */ false)?;
        let (blend, res, rounds) = (num("blend", 3.0)?, num("bar_res", 0.75)?, o.count("rounds", 4)?);
        if !(0.2..=h).contains(&res) || !(0.0..=20.0).contains(&blend) {
            return Err(format!("bar_res 0.2-{h} (the voxel), blend 0-20 mm"));
        }
        // the kept pad starts here; plate and pad are not bars, their peaks are where the load and supports go in
        let pad_from = pad_start(&grid, &keep);
        let knot = num("knot", 0.0)?;
        if knot > 0.0 {
            let before = list.len();
            let (tidied, [merged, dropped, joined]) = tidy(std::mem::take(&mut list), knot, xb + h, pad_from - h);
            list = tidied;
            generative_design_engine::note!(
                "knot={knot}: {merged} knots merged, {dropped} bars inside them dropped, {joined} parallel bars joined: {before} -> {} bars",
                list.len()
            );
        }
        let r0: Vec<f64> = list.iter().map(|b| b.r.first().copied().unwrap_or(0.0)).collect();
        let two_way = o.flag("size", /* default = */ false)?;
        let r_min = 0.5 * num("min_member", 5.0)?;
        let frame = o.get("plate").map_or("box", String::as_str);
        let mut strip = match frame {
            "box" => 0.0,
            "frame" => num("strip", 12.0)?,
            _ => return Err("plate: box or frame".into()),
        };
        let hold = o.get("hold").map_or(if strip > 0.0 { "screws" } else { "wall" }, String::as_str);
        let fixed_bars = match hold {
            "wall" => Region::Side { axis: 0, max: false, depth: 0.5 * cv }, // the check voxel: 0.5 * h held more than one node layer when h > cv
            // the material each screw clamps: round its axis out to the countersink plus 1.5 mm, through the plate
            "screws" | "contact" if !holes.is_empty() => Region::Union(
                holes.iter().map(|[y, z]| Region::Cylinder { point: [0.0, *y, *z], dir: [1.0, 0.0, 0.0], r: sr + 1.5, len: xb }).collect(),
            ),
            _ => return Err("hold: wall, screws or contact (both need holes=)".into()),
        };
        if strip > 0.0 && (holes.is_empty() || !(4.0..=40.0).contains(&strip)) {
            return Err("plate=frame needs holes= and strip 4-40 mm".into());
        }
        let mut round = 0;
        type State = (Vec<[[f64; 3]; 3]>, Vec<[f64; 3]>, Vec<[u32; 3]>, Grid, Analysis, Vec<f64>, f64, Vec<Bar>, usize, f64, Vec<(f64, f64, f64)>);
        // no round passing: keep the closest one (highest weakest SF), not simply the last
        let (mut best, mut closest): (Option<State>, Option<(f64, State)>) = (None, None);
        loop {
            let tris = bar_mesh(&grid, &keep, &list, blend, res, &holes, [hr, sr], xb, strip)?;
            let (pos, tri) = index(&tris);
            let (g, sol, an) = analyse_mesh(&pos, &tri, &fixed_bars, hold == "contact")?;
            let solved = solver_ok(&an, &format!("bars round {round}"));
            // each bar's peak along its line, and the plate's away from where it is held (the wall face, or round the screws)
            let near_screw = |p: [f64; 3]| holes.iter().any(|[y, z]| (p[1] - y).hypot(p[2] - z) < sr + 1.5 + 2.0 * cv);
            let held = |p: [f64; 3]| if hold == "wall" { p[0] < 2.0 * cv } else { near_screw(p) };
            let (station, plate_peak) = bar_peaks(&list, &an, &g, &sol, xb, pad_from, cv, &held, hold == "contact");
            let peak: Vec<f64> = station.iter().map(|v| v.iter().copied().fold(0.0, f64::max)).collect();
            let buck = buckling(&list, &an, &g, &sol, e_gpa * 1000.0, km, buckle_k, cv);
            let sf_of = |v: f64| strength / v.max(1e-12);
            let sfs: Vec<String> = an.cases.iter().map(|k| format!("{} SF {:.1}, tip {:.2} mm", k.name, sf_of(k.max_vm_away), k.max_disp)).collect();
            let weak = (0..list.len()).filter(|i| sf_of(peak[*i]) < sf || buck[*i].2 < sf).count();
            // a bar (or the plate) with no measured cell reads as SF infinity: it was not checked, so it cannot pass
            let unmeasured: Vec<usize> = (0..list.len()).filter(|i| peak[*i].is_nan() || peak[*i] <= 0.0).collect();
            let plate_unmeasured = plate_peak.is_nan() || plate_peak <= 0.0;
            if !unmeasured.is_empty() || plate_unmeasured {
                generative_design_engine::note!(
                    "  bars round {round}: no stress measured on {}{}; this round cannot pass (a smaller check_voxel= gives more cells away from the screws and the wall)",
                    if unmeasured.is_empty() { String::new() } else { format!("bar(s) {unmeasured:?}") },
                    if plate_unmeasured { if unmeasured.is_empty() { "the plate" } else { " and the plate" } } else { "" }
                );
            }
            let measured = unmeasured.is_empty() && !plate_unmeasured;
            // well above: the worst point (whole bar), or any point (tapered) with room to get thinner
            let slack = (0..list.len())
                .filter(|i| {
                    let b = &list[*i];
                    if buck[*i].2 < 1.3 * sf {
                        return false; // buckling holds it at this size
                    }
                    if taper {
                        station[*i].iter().zip(&b.r).any(|(pk, r)| *pk > 0.0 && sf_of(*pk) > 1.3 * sf && *r > r_min + 1e-9)
                    } else {
                        sf_of(peak[*i]) > 1.3 * sf && b.rmax() > r_min + 1e-9
                    }
                })
                .count();
            let vol = volume(&tris);
            generative_design_engine::note!(
                "bars round {round}: {:.1} cm3, {}; plate SF {:.1} (strips {strip:.1} mm); {weak} bars below SF {sf}, {slack} well above, {:.0} s",
                vol / 1000.0,
                sfs.join("; "),
                sf_of(plate_peak),
                t0.elapsed().as_secs_f64()
            );
            // the frame's strips are sized too: plate bending stress goes with 1 / width
            let plate_sf = sf_of(plate_peak);
            let plate_off = strip > 0.0 && (plate_sf < sf || (two_way && plate_sf > 1.3 * sf && strip > 8.0));
            // an unconverged (or unmeasured) round never ends the sizing early
            let stop = round >= rounds || (solved && measured && weak == 0 && !plate_off && (!two_way || slack == 0));
            let next_strip = if plate_off { next_strip(strip, sf, plate_sf) } else { strip };
            let next: Vec<Vec<f64>> =
                list.iter().zip(&station).zip(&buck).map(|((b, st), bk)| resize_buckling(b, st, bk.2, sf, strength, two_way, taper, r_min)).collect();
            let w = if solved && measured { weakest(&peak, &buck, plate_peak, strength) } else { 0.0 };
            let state = (tris, pos, tri, g, an, peak, plate_peak, list.clone(), round, strip, buck);
            // a round whose solve did not converge (or whose wall contact did not settle) never counts as passing
            if solved && measured && weak == 0 && sf_of(plate_peak) >= sf && best.as_ref().is_none_or(|b| vol < volume(&b.0)) {
                best = Some(state);
            } else if closest.as_ref().is_none_or(|(c, _)| w > *c) {
                closest = Some((w, state));
            }
            if stop {
                break;
            }
            let (before, strip_before): (Vec<Vec<f64>>, f64) = (list.iter().map(|b| b.r.clone()).collect(), strip);
            strip = next_strip;
            for (b, r) in list.iter_mut().zip(next) {
                b.r = r;
            }
            // a step that changes nothing would repeat the same round
            if round > 0 && list.iter().zip(&before).all(|(b, r)| &b.r == r) && strip == strip_before {
                break;
            }
            round += 1;
        }
        let passed = best.is_some();
        let closest_sf = closest.as_ref().map_or(0.0, |c| c.0);
        let (tris, pos, tri, g, an, peak, plate_peak, list, used, strip, buck) = best.or(closest.map(|c| c.1)).ok_or("no bar round ran")?;
        // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
        std::fs::write(format!("{out}/bars.stl"), tris_stl(&tris)).map_err(|e| e.to_string())?;
        let v = volume(&tris);
        let mut rep = format!(
            "Round bars from {}: {} pillars, each a round bar of its own voxel volume between its ends (fillets {blend} mm); sizing {} to SF {sf}, {round} rounds, kept round {used}{}\n",
            from.as_deref().unwrap_or("this run"),
            list.len(),
            match (two_way, taper) {
                (true, true) => "both ways, point by point along each bar (tapered)",
                (true, false) => "both ways (thinner and thicker)",
                (false, true) => "only thicker, point by point (tapered)",
                _ => "only thicker",
            },
            if passed { " (the lightest that passes)".to_string() } else { format!(" (NONE PASSED: the closest one, weakest SF {closest_sf:.1})") }
        );
        rep += &format!(
            "Wall plate: {}, {xb} mm thick; held {}\n",
            if strip > 0.0 { format!("frame (pads round screws and bar roots, {strip:.1} mm strips)") } else { "full box".into() },
            match hold {
                "wall" => "on the whole wall face",
                "contact" => "at the screws (the material each screw clamps), and the wall pushes back where the plate presses on it (no friction)",
                _ => "only at the screws (the material each screw clamps; no wall contact, so on the safe side)",
            }
        );
        rep += &format!("Loads at the tip: {}\n{}\n", case_list(&cases), print_line(print, strength, z_mpa));
        if creep {
            rep += &creep_line(ks, km);
        }
        for (i, b) in list.iter().enumerate() {
            let (a, z) = (b.pts.first().copied().unwrap_or_default(), b.pts.last().copied().unwrap_or_default());
            rep += &format!(
                "  bar {i:>2}: ({:.0}, {:.0}, {:.0}) -> ({:.0}, {:.0}, {:.0}), {:.0} mm long, pillar {:.2} cm3 -> diameter {:.1} mm; now {:.1} mm at the start, {:.1} at the end, {:.1} thinnest ({:.2} cm3), peak {:.2} MPa (SF {:.1})\n",
                a[0],
                a[1],
                a[2],
                z[0],
                z[1],
                z[2],
                b.length(),
                b.vol / 1000.0,
                2.0 * r0[i],
                2.0 * b.r.first().copied().unwrap_or(0.0),
                2.0 * b.r.last().copied().unwrap_or(0.0),
                2.0 * b.r.iter().copied().fold(f64::INFINITY, f64::min),
                b.volume() / 1000.0,
                peak[i],
                strength / peak[i].max(1e-12)
            );
            let (f, p, bs) = buck[i];
            rep += &if f < 0.0 {
                format!("          pushed {:.1} N along the bar, buckles at {:.0} N (SF {:.1})\n", -f, p, bs)
            } else {
                format!("          pulled {f:.1} N along the bar (no buckling)\n")
            };
        }
        rep += &format!("  plate: peak {plate_peak:.2} MPa (SF {:.1}) away from where it is held\n", strength / plate_peak.max(1e-12));
        for c in &an.cases {
            rep += &format!(
                "{}: away peak {:.2} MPa (SF {:.1} on {strength} MPa), tip moves {:.3} mm (check on {cv} mm voxels){}\n",
                c.name,
                c.max_vm_away,
                strength / c.max_vm_away.max(1e-12),
                c.max_disp,
                if hold == "contact" {
                    format!("; wall pushes on {} nodes (settled in {} solves)", c.contact_nodes, c.contact_rounds)
                } else {
                    String::new()
                }
            );
        }
        rep += "  (a bar's peak counts only material outside the plate and the tip pad; the away peak also counts inside them)\n";
        rep += &format!(
            "bars.stl: {} triangles, {:.1} cm3 = {:.1} g (voxel design {:.1} cm3; arms {:.1} cm3, of which {:.2} in no pillar)\n",
            tris.len(),
            v / 1000.0,
            v / 1000.0 * m.strengths().density_kg_m3.unwrap_or(1270.0) / 1000.0,
            count as f64 * cell_cm3,
            arms / 1000.0,
            lost / 1000.0
        );
        if z_mpa.is_finite() {
            rep += &orientations(&an, &list, strength, ratio, print);
        }
        rep += &stress_pictures(&out, &pos, &tri, &g, &an, stress_max, deform)?;
        // the same design as editable SolidCraft features
        if let [Some(plate_box), Some(pad_box)] = kept_boxes(&grid, &keep) {
            let script = sweep_script(
                &list,
                &plate_frame(&list, &holes, [hr, sr], xb, strip),
                (strip <= 0.0).then_some(plate_box),
                pad_box,
                &holes,
                [hr, sr],
                xb,
                strip,
            );
            // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
            std::fs::write(format!("{out}/bars-solidcraft.json"), serde_json::to_string_pretty(&script).map_err(|e| e.to_string())?)
                .map_err(|e| e.to_string())?;
            rep += "bars-solidcraft.json: the same design as editable SolidCraft features (no fillets): solidcraft-cli run bars-solidcraft.json --save bracket.sc\n";
        }
        // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
        std::fs::write(format!("{out}/bars-report.txt"), &rep).map_err(|e| e.to_string())?;
        print!("{rep}");
        return Ok(());
    }
    if from.is_some() {
        return Ok(());
    }
    // final analysis of exactly what was written
    let setup = Setup {
        grid: &grid,
        solid: &solid,
        e_mpa: e_gpa * 1000.0,
        nu,
        fixed: &fixed,
        load: &load,
        cg_tol: 1e-8,
        cg_max: 50_000,
        exclude_layers: 2,
        cell_scale: None,
        multigrid: true,
        contact: None,
    };
    let fin = layered(analyse(&setup, &cases, |_| {})?, &grid);
    let mut rep = String::new();
    if !solver_ok(&fin, "final check") {
        rep += "WARNING: the final check did not converge; its numbers are not reliable\n";
    }
    for c in &fin.cases {
        for (ax, name) in [(0, "x"), (1, "y"), (2, "z")] {
            let (w, hh, rgb) = projection(&grid, &c.vm, ax, stress_max, 4); // the common scale, as every other picture
            // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
            std::fs::write(format!("{out}/{}-along-{name}.png", c.name), png(w, hh, &rgb)).map_err(|e| e.to_string())?;
        }
        rep += &format!(
            "{}: away peak {:.2} MPa (SF {:.1} on {strength} MPa), p99 {:.2}, tip moves {:.3} mm\n",
            c.name,
            c.max_vm_away,
            strength / c.max_vm_away.max(1e-12),
            c.p99_vm,
            c.max_disp
        );
    }
    rep += &format!(
        "{} cells = {:.1} cm3 = {:.1} g ({:.0} % of the frustum), {reason}, {:.0} s\n",
        count,
        count as f64 * cell_cm3,
        count as f64 * cell_cm3 * m.strengths().density_kg_m3.unwrap_or(1270.0) / 1000.0,
        100.0 * count as f64 / start as f64,
        t0.elapsed().as_secs_f64()
    );
    // lint-allow(flattened-error): this command line tool reports errors as plain text for the user
    std::fs::write(format!("{out}/report.txt"), &rep).map_err(|e| e.to_string())?;
    print!("{rep}");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The keys the parser takes are the keys the header documents.
    #[test]
    fn keys_match_the_header() {
        let src = include_str!("eso3d.rs");
        let mut doc: Vec<&str> = src
            .lines()
            .filter(|l| l.starts_with("//!"))
            .flat_map(|l| l.split(|c: char| !(c.is_ascii_lowercase() || c.is_ascii_digit() || c == '_' || c == '=')))
            .filter_map(|w| w.split_once('=').map(|(k, _)| k).filter(|k| !k.is_empty()))
            .filter(|k| !["key", "x"].contains(k))
            .collect();
        doc.sort_unstable();
        doc.dedup();
        assert_eq!(doc, KEYS);
    }

    #[test]
    fn printed_library_plastics_know_their_z_strength() {
        let lib = Library::builtin().unwrap();
        let z = |id: &str| lib.find(id).unwrap().strengths().z_tensile_mpa;
        assert_eq!(z("petg-printed"), Some(30.0));
        assert_eq!(z("pc-printed"), Some(56.0), "every printed library plastic, not a copy of six");
        assert_eq!(z("steel-s235jr"), None);
    }

    #[test]
    fn sweep_script_has_every_feature() {
        // two bars from the plate to the pad (one tapered), a frame with two screws
        let bar = |a: [f64; 3], m: [f64; 3], b: [f64; 3], r0: f64, r1: f64| Bar { pts: vec![a, m, b], r: vec![r0, 0.5 * (r0 + r1), r1], vol: 0.0 };
        let bars = vec![
            bar([3.0, -26.0, 30.0], [60.0, -15.0, 20.0], [143.0, -5.0, 5.0], 3.0, 3.0),
            bar([3.0, 20.0, -30.0], [70.0, 10.0, -10.0], [143.0, 5.0, -5.0], 4.0, 3.0),
        ];
        let holes = [[-6.5, 41.0], [-6.5, -41.0]];
        let frame = plate_frame(&bars, &holes, [2.75, 5.2], 5.0, 12.0);
        let s = sweep_script(&bars, &frame, None, ([142.5, -10.0, -10.0], [150.0, 10.0, 10.0]), &holes, [2.75, 5.2], 5.0, 12.0);
        let cmds = s["commands"].as_array().unwrap();
        let count = |id: &str| cmds.iter().filter(|c| c["command"] == id).count();
        assert_eq!((count("solid.sweep"), count("solid.hole"), count("solid.extrude"), count("solid.box")), (2, 2, frame.len(), 1));
        assert_eq!(count("parameters.add"), 2 + bars.len());
        let ops: Vec<&str> = cmds.iter().filter_map(|c| c["params"]["operation"].as_str()).collect();
        assert!(ops[0] == "new_body" && ops[1..].iter().all(|o| *o == "join"), "{ops:?}");
        let sweeps: Vec<&serde_json::Value> = cmds.iter().filter(|c| c["command"] == "solid.sweep").collect();
        assert!(sweeps[0]["params"].get("scale").is_none() && (sweeps[1]["params"]["scale"].as_f64().unwrap() - 0.75).abs() < 1e-9, "taper by scale");
        // a copy to try by hand: solidcraft-cli run <tmp>/eso3d-sweep-test.json --save x.sc
        // lint-allow(fixed-temp-path): a known path so the copy can be tried by hand afterwards
        std::fs::write(std::env::temp_dir().join("eso3d-sweep-test.json"), serde_json::to_string_pretty(&s).unwrap()).unwrap();
    }

    #[test]
    fn load_cases_split_real_and_knock() {
        let split = load_cases("split", 50.0, 15.0, 1.0).unwrap();
        assert_eq!(
            split.iter().map(|c| (c.name.as_str(), c.force)).collect::<Vec<_>>(),
            vec![("down", [0.0, 0.0, -50.0]), ("side", [0.0, 15.0, 0.0])]
        );
        let real = load_cases("real", 50.0, 15.0, 2.0).unwrap();
        assert_eq!(
            real.iter().map(|c| (c.name.as_str(), c.force)).collect::<Vec<_>>(),
            vec![("down+side", [0.0, 30.0, -100.0]), ("down-side", [0.0, -30.0, -100.0])]
        );
        assert!(
            load_cases("both", 50.0, 15.0, 1.0).is_err()
                && load_cases("real", 50.0, 15.0, 0.5).is_err()
                && load_cases("real", -1.0, 15.0, 1.0).is_err()
        );
    }

    #[test]
    fn holes_parse_as_y_z_pairs() {
        assert_eq!(parse_holes("-6.5:41,-6.5:-41").unwrap(), vec![[-6.5, 41.0], [-6.5, -41.0]]);
        assert!(parse_holes("1:x").is_err() && parse_holes("3").is_err() && parse_holes("").unwrap().is_empty());
    }
}
