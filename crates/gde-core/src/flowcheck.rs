//! Flow check of a flat fluid passage: the body is the fluid (a channel drawn as a flat part), sampled
//! on a grid in its plane as for the stress check; everything outside it is wall. Steady Stokes flow
//! ([`flow2d`](crate::flow2d)) from one opening on a side of the bounding box to one on another gives
//! the pressure loss, the flow rate and a speed map.
//!
//! 2D: the passage counts as infinitely deep (no friction on its floor and lid) and inertia is left
//! out (Stokes flow, Reynolds number well below 1). Units: mm, mm/s, Pa·s, kg/m³; pressures in Pa.

// cell vectors are nx * ny long and node vectors 2 (nx + 1)(ny + 1), both from the raster's own sizes
#![allow(clippy::indexing_slicing)]

use crate::flow2d::{self, Port, Problem, Settings, Side};
use crate::linalg::Stop;
use crate::stress2d::{P3, PlaneChoice, Raster, rasterise};
use std::collections::VecDeque;

/// Largest grid the plugin entry solves. flow2d's steps stay between about 35 and 80 at any size, so memory sets
/// it: on SolidCraft 0.68, 123,904 cells peaked at 88 MiB of the 128 MiB plugin.json asks for (SolidCraft's
/// default ceiling) and took 1.7 to 2.8 s. Past it, the native `flowcheck` tool runs the same check with
/// [`Limits::NATIVE`].
pub const MAX_CELLS: usize = 131_072;

/// Stop tolerance: the pressure loss is settled to 6 digits long before the residual is (a 400 x 100 mm passage
/// with a 60 mm pin at resolution 256: the same 0.396616 Pa at 1e-5, 1e-6 and 1e-10; 61, 67 and 96 steps).
const TOL: f64 = 1e-6;

/// SolidCraft fuel per MINRES step and cell, set-up included (SolidCraft 0.68 at 123,904 cells: 3,700 to 3,900;
/// 2.2e10 for 47 steps), and the share of the plugin's 1e11 the steps may use (about 145 steps at the largest
/// grid): past it the solve stops as not converged instead of the host killing the call.
const FUEL_PER_CELL_STEP: f64 = 4_200.0;
const FUEL_BUDGET: f64 = 8e10;

/// How far one check may go.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Limits {
    pub max_cells: usize,
    /// SolidCraft fuel the solver steps may use; `None`: no fuel (native), up to flow2d's own step cap.
    pub fuel: Option<f64>,
}

impl Limits {
    /// Inside SolidCraft: 131,072 cells and the steps 8e10 fuel pays for.
    pub const PLUGIN: Limits = Limits { max_cells: MAX_CELLS, fuel: Some(FUEL_BUDGET) };
    /// Outside SolidCraft: flow2d's own caps (1,048,576 cells, a square passage at resolution 1024: 54 steps,
    /// 14 s and 574 MB native).
    pub const NATIVE: Limits = Limits { max_cells: flow2d::MAX_CELLS, fuel: None };
}

pub struct Input<'a> {
    pub positions: &'a [P3],
    pub triangles: &'a [[u32; 3]],
    pub plane: PlaneChoice,
    /// Cells along the longer in-plane side.
    pub resolution: usize,
    /// The inlet and outlet sides of the bounding box: "-x", "+y" ...
    pub inlet: &'a str,
    pub outlet: &'a str,
    /// Dynamic viscosity, Pa·s.
    pub viscosity: f64,
    /// Density, kg/m³ (only for the Reynolds number).
    pub density: f64,
    /// Mean speed across the inlet, mm/s.
    pub mean_speed: f64,
    pub limits: Limits,
}

pub struct Output {
    /// In-plane a, in-plane b, depth w.
    pub axes: [usize; 3],
    pub depth: f64,
    pub cell: f64,
    pub nx: usize,
    pub ny: usize,
    pub fluid_cells: usize,
    pub inlet_width: f64,
    pub outlet_width: f64,
    /// Pressure loss inlet to outlet, Pa.
    pub pressure_drop: f64,
    /// Flow rate through the inlet per mm of depth, mm²/s.
    pub flow_per_depth: f64,
    /// Largest cell speed, mm/s.
    pub max_speed: f64,
    /// ρ U W / μ with the inlet width W.
    pub reynolds: f64,
    pub divergence: f64,
    pub iterations: usize,
    pub stop: Stop,
    pub warnings: Vec<String>,
    /// Speed map, darker = faster.
    pub picture: Vec<String>,
}

/// The grid side a "-x"-style word names, given the in-plane axes `a` and `b`.
fn side(word: &str, a: usize, b: usize, what: &str) -> Result<Side, String> {
    let w = word.trim().to_ascii_lowercase();
    let (sign, axis) = match (w.get(..1), w.get(1..)) {
        (Some(s @ ("-" | "+")), Some(axis @ ("x" | "y" | "z"))) => (s, axis),
        _ => {
            return Err(format!(
                "{what}: expected a side of the bounding box: -x, +x, -y, +y, -z or +z (got {:?})",
                word.chars().take(16).collect::<String>()
            ));
        }
    };
    let k = match axis {
        "x" => 0,
        "y" => 1,
        _ => 2,
    };
    match (sign, k == a, k == b) {
        ("-", true, _) => Ok(Side::Left),
        ("+", true, _) => Ok(Side::Right),
        ("-", _, true) => Ok(Side::Bottom),
        ("+", _, true) => Ok(Side::Top),
        _ => Err(format!("{what}: {w} is a face of the passage's depth, not one of its sides; pick a side in its plane")),
    }
}

/// Cell `k` along `side` (bottom to top, left to right), grid order.
fn edge_cell(nx: usize, ny: usize, side: Side, k: usize) -> usize {
    match side {
        Side::Left => k,
        Side::Right => (nx - 1) * ny + k,
        Side::Bottom => k * ny,
        Side::Top => k * ny + ny - 1,
    }
}

/// The one run of fluid cells along `side` as a port.
fn port(fluid: &[bool], nx: usize, ny: usize, side: Side, what: &str) -> Result<Port, String> {
    let len = if matches!(side, Side::Left | Side::Right) { ny } else { nx };
    let open: Vec<bool> = (0..len).map(|k| fluid[edge_cell(nx, ny, side, k)]).collect();
    let starts: Vec<usize> = (0..len).filter(|&k| open[k] && (k == 0 || !open[k - 1])).collect();
    match starts.as_slice() {
        [] => Err(format!("{what}: the passage does not reach that side")),
        [start] => {
            let cells = open[*start..].iter().take_while(|o| **o).count();
            if cells < 2 {
                return Err(format!("{what}: the opening is only 1 cell wide at this resolution; raise the resolution"));
            }
            Ok(Port { side, start: *start, cells })
        }
        many => Err(format!("{what}: that side has {} separate openings; this check takes one inlet and one outlet", many.len())),
    }
}

/// Whether flow can pass from the inlet's cells to the outlet's: from fluid cell to fluid cell through faces
/// with a node off the walls (a node is free when all four cells around it are fluid; walls hold the rest),
/// so a neck 1 cell wide stops it.
fn connected(fluid: &[bool], nx: usize, ny: usize, inlet: Port, outlet: Port) -> bool {
    let free = |i: usize, j: usize| {
        (1..nx).contains(&i) && (1..ny).contains(&j) && [(i - 1, j - 1), (i, j - 1), (i - 1, j), (i, j)].iter().all(|(a, b)| fluid[a * ny + b])
    };
    let mut target = vec![false; nx * ny];
    (0..outlet.cells).for_each(|k| target[edge_cell(nx, ny, outlet.side, outlet.start + k)] = true);
    let mut seen = vec![false; nx * ny];
    let mut queue: VecDeque<usize> = (0..inlet.cells).map(|k| edge_cell(nx, ny, inlet.side, inlet.start + k)).collect();
    queue.iter().for_each(|c| seen[*c] = true);
    while let Some(c) = queue.pop_front() {
        if target[c] {
            return true;
        }
        let (i, j) = (c / ny, c % ny);
        // each neighbour with the two nodes of the face shared with it
        let next = [
            (i > 0).then(|| (c - ny, (i, j), (i, j + 1))),
            (i + 1 < nx).then(|| (c + ny, (i + 1, j), (i + 1, j + 1))),
            (j > 0).then(|| (c - 1, (i, j), (i + 1, j))),
            (j + 1 < ny).then(|| (c + 1, (i, j + 1), (i + 1, j + 1))),
        ];
        for (n, a, b) in next.into_iter().flatten() {
            if fluid[n] && !seen[n] && (free(a.0, a.1) || free(b.0, b.1)) {
                seen[n] = true;
                queue.push_back(n);
            }
        }
    }
    false
}

/// Runs the check. `Err` carries a message for the user.
pub fn check(input: &Input) -> Result<Output, String> {
    for (name, v) in [("viscosity", input.viscosity), ("density", input.density), ("mean speed", input.mean_speed)] {
        if !(v.is_finite() && v > 0.0) {
            return Err(format!("{name}: expected a positive number"));
        }
    }
    let max_cells = input.limits.max_cells;
    let too_large = || format!("the grid would pass {max_cells} cells; lower the resolution");
    let raster = |resolution: usize| {
        rasterise(input.positions, input.triangles, input.plane, resolution, max_cells)
            .map_err(|e| if e.contains("too large") { too_large() } else { e })
    };
    let mut r = raster(input.resolution)?;
    let [a, b, w] = r.axes;
    let (inlet_side, outlet_side) = (side(input.inlet, a, b, "inlet")?, side(input.outlet, a, b, "outlet")?);
    if inlet_side == outlet_side {
        return Err("the inlet and the outlet are on the same side; this check needs them on two sides".into());
    }
    // The body in whole cells. The multigrid halves the grid down to a cheap direct solve, so each side must be
    // a multiple of m cells (a grid it cannot halve, 724 x 181, took 701 steps against 66): solid cells pad the
    // sides away from the openings, and where the openings face each other the cell size is fitted instead.
    let along = |k: usize, r: &Raster| (((r.hi[k] - r.lo[k]) / r.h).round() as usize).max(2);
    let m = [1, 2, 4, 8, 16, 32, 64]
        .into_iter()
        .find(|m| crate::mg2d::coarsest_is_direct_for(along(a, &r).next_multiple_of(*m), along(b, &r).next_multiple_of(*m)))
        .unwrap_or(64);
    let opening = |side: Side| inlet_side == side || outlet_side == side;
    let through = if opening(Side::Left) && opening(Side::Right) {
        Some(a)
    } else if opening(Side::Bottom) && opening(Side::Top) {
        Some(b)
    } else {
        None
    };
    if let Some(d) = through {
        let n = along(d, &r).next_multiple_of(m);
        if n != along(d, &r) {
            // the longer side gets `resolution` cells; a shorter side d gets round(its length / h), so this lands on n
            let (la, lb) = (r.hi[a] - r.lo[a], r.hi[b] - r.lo[b]);
            let resolution = if (d == a) == (la >= lb) { n } else { (la.max(lb) * n as f64 / la.min(lb)).round() as usize };
            r = raster(resolution)?;
        }
    }
    let (ca, cb) = (along(a, &r), along(b, &r));
    let (nx, ny) = (if through == Some(a) { ca } else { ca.next_multiple_of(m) }, if through == Some(b) { cb } else { cb.next_multiple_of(m) });
    if nx.saturating_mul(ny) > max_cells {
        return Err(too_large());
    }
    let (off_a, off_b) = (if opening(Side::Right) { nx - ca } else { 0 }, if opening(Side::Top) { ny - cb } else { 0 });
    let Raster { thickness, h, ny: full_ny, frac, mut warnings, .. } = r;
    let fluid: Vec<bool> = (0..nx * ny)
        .map(|c| match ((c / ny).checked_sub(off_a), (c % ny).checked_sub(off_b)) {
            (Some(i), Some(j)) if i < ca && j < cb => frac[i * full_ny + j] >= 0.5,
            _ => false,
        })
        .collect();
    let fluid_cells = fluid.iter().filter(|f| **f).count();
    if fluid_cells == 0 {
        return Err("no fluid found in the body's plane; check the plane choice and that the body is closed".into());
    }
    let inlet = port(&fluid, nx, ny, inlet_side, "inlet")?;
    let outlet = port(&fluid, nx, ny, outlet_side, "outlet")?;
    if !connected(&fluid, nx, ny, inlet, outlet) {
        return Err("no fluid path joins the inlet to the outlet at this resolution (a passage must be two grid steps wide to carry flow); if it is open, raise the resolution".into());
    }

    let problem = Problem {
        nx,
        ny,
        h,
        mu: input.viscosity,
        alpha: fluid.iter().map(|f| if *f { 0.0 } else { f64::INFINITY }).collect(),
        inlet,
        inlet_speed: flow2d::parabolic(inlet.cells, input.mean_speed),
        outlet,
        settings: Settings {
            tol: TOL,
            max_iterations: match input.limits.fuel {
                Some(fuel) => ((fuel / (FUEL_PER_CELL_STEP * (nx * ny) as f64)) as usize).clamp(1, 20_000),
                None => flow2d::MAX_ITERATIONS,
            },
        },
    };
    let flow = flow2d::solve(&problem)?;

    let speed = |n: usize| flow.velocity[2 * n].hypot(flow.velocity[2 * n + 1]);
    let cell_speed: Vec<f64> = (0..nx * ny)
        .map(|c| {
            let n0 = (c / ny) * (ny + 1) + c % ny;
            if fluid[c] { (speed(n0) + speed(n0 + 1) + speed(n0 + ny + 1) + speed(n0 + ny + 2)) / 4.0 } else { 0.0 }
        })
        .collect();
    let max_speed = cell_speed.iter().copied().fold(0.0, f64::max);
    let inlet_width = inlet.cells as f64 * h;
    let reynolds = input.density * (input.mean_speed / 1e3) * (inlet_width / 1e3) / input.viscosity;
    if reynolds > 1.0 {
        warnings.push(format!("Reynolds number {reynolds:.2} (above 1): this Stokes check leaves inertia out, so the real pressure loss is higher"));
    }
    if thickness < 4.0 * inlet_width {
        warnings.push(format!(
            "the passage is {thickness:.1} mm deep and its inlet {inlet_width:.1} mm wide: the 2D check counts it as very deep, so a shallow passage loses more pressure than reported"
        ));
    }
    let picture =
        if max_speed > 0.0 { crate::topo2d::ascii(&cell_speed.iter().map(|s| s / max_speed).collect::<Vec<_>>(), nx, ny, 64) } else { Vec::new() };
    Ok(Output {
        axes: [a, b, w],
        depth: thickness,
        cell: h,
        nx,
        ny,
        fluid_cells,
        inlet_width,
        outlet_width: outlet.cells as f64 * h,
        pressure_drop: flow.pressure_drop,
        flow_per_depth: flow.inflow,
        max_speed,
        reynolds,
        divergence: flow.divergence,
        iterations: flow.iterations,
        stop: flow.stop,
        warnings,
        picture,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stress2d::{box_mesh, plate_with_hole_mesh};

    fn input<'a>(positions: &'a [P3], triangles: &'a [[u32; 3]], resolution: usize) -> Input<'a> {
        Input {
            positions,
            triangles,
            plane: PlaneChoice::Auto,
            resolution,
            inlet: "-x",
            outlet: "+x",
            viscosity: 0.1,
            density: 900.0,
            mean_speed: 1.0,
            limits: Limits::PLUGIN,
        }
    }

    #[test]
    fn a_straight_channel_matches_poiseuille() {
        // 100 mm long, 10 mm wide, 5 mm deep: plane xy; 160 cells give h 0.625, so the width is 16 whole cells
        let (p, t, _) = box_mesh([100.0, 10.0, 5.0]);
        let out = check(&input(&p, &t, 160)).unwrap();
        assert_eq!((out.nx, out.ny, out.axes), (160, 16, [0, 1, 2]));
        assert_eq!(out.stop, Stop::Converged);
        // 12 μ U L / W², U the grid's mean speed (the trapezoid flux of the parabola is (1 − 1/n²) of it)
        let open = 12.0 * 0.1 * 1.0 * (1.0 - 1.0 / 256.0) * 100.0 / 100.0;
        assert!((out.pressure_drop / open - 1.0).abs() < 0.01, "{} vs {open}", out.pressure_drop);
        assert!((out.flow_per_depth - 10.0 * (1.0 - 1.0 / 256.0)).abs() < 1e-6, "{}", out.flow_per_depth);
        assert!((1.4..=1.6).contains(&out.max_speed), "{}", out.max_speed);
        assert!(out.warnings.iter().any(|w| w.contains("deep")), "{:?}", out.warnings);
        assert!(!out.picture.is_empty());
    }

    #[test]
    fn a_pin_in_the_channel_raises_the_loss() {
        let (p, t, _) = box_mesh([100.0, 10.0, 5.0]);
        let open = check(&input(&p, &t, 160)).unwrap().pressure_drop;
        let (p, t) = plate_with_hole_mesh([100.0, 10.0, 5.0], [50.0, 5.0], 3.0, 48);
        let pinned = check(&input(&p, &t, 160)).unwrap();
        assert_eq!(pinned.stop, Stop::Converged);
        assert!(pinned.pressure_drop > 1.5 * open, "{} vs {open}", pinned.pressure_drop);
    }

    #[test]
    fn a_neck_one_cell_wide_stops_the_flow() {
        // 8 x 4 cells with fluid in rows 1 and 2: open; with cell (4, 2) solid, the neck at column 4 holds every node
        let (nx, ny) = (8, 4);
        let fluid: Vec<bool> = (0..nx * ny).map(|c| (1..3).contains(&(c % ny))).collect();
        let (inlet, outlet) = (Port { side: Side::Left, start: 1, cells: 2 }, Port { side: Side::Right, start: 1, cells: 2 });
        assert!(connected(&fluid, nx, ny, inlet, outlet));
        let mut necked = fluid.clone();
        necked[4 * ny + 2] = false;
        assert!(!connected(&necked, nx, ny, inlet, outlet));
    }

    #[test]
    fn grids_are_sized_for_the_multigrid() {
        // openings facing each other: 255 cells along a 100 x 37 mm passage cannot be halved to a cheap direct solve,
        // so the cell size is fitted to 256 along it and a wall row pads the top (95 -> 96)
        let (p, t, _) = box_mesh([100.0, 37.0, 5.0]);
        let out = check(&input(&p, &t, 255)).unwrap();
        assert_eq!((out.nx, out.ny, out.stop), (256, 96, Stop::Converged));
        assert!((out.inlet_width - 37.0).abs() < out.cell, "{}", out.inlet_width);
        // an L from -x to +y (legs 20 mm wide): 101 x 77 cells grow to 102 x 78, the extra column on the right and
        // the extra row at the bottom, away from both openings
        let (q, u, _) = box_mesh([80.0, 20.0, 5.0]);
        let (r, v, _) = box_mesh([20.0, 41.0, 5.0]);
        let mut positions = q.clone();
        positions.extend(r.iter().map(|x| [x[0] + 60.0, x[1] + 20.0, x[2]]));
        let mut triangles = u.clone();
        triangles.extend(v.iter().map(|tr| tr.map(|i| i + q.len() as u32)));
        let l = |resolution| check(&Input { outlet: "+y", ..input(&positions, &triangles, resolution) });
        let out = l(101).unwrap();
        assert_eq!((out.nx, out.ny, out.stop), (102, 78, Stop::Converged));
        assert!(
            out.divergence < 1e-4 && (out.inlet_width - 20.0).abs() < out.cell && (out.outlet_width - 20.0).abs() < out.cell,
            "{} {}",
            out.inlet_width,
            out.outlet_width
        );
        let unpadded = l(100).unwrap();
        assert_eq!((unpadded.nx, unpadded.ny), (100, 76));
        assert!((out.pressure_drop / unpadded.pressure_drop - 1.0).abs() < 0.05, "{} vs {}", out.pressure_drop, unpadded.pressure_drop);
    }

    #[test]
    fn bad_sides_and_paths_are_refused() {
        let (p, t, _) = box_mesh([100.0, 10.0, 5.0]);
        let refused = |inlet: &'static str, outlet: &'static str, resolution: usize, wanted: &str| {
            let e = check(&Input { inlet, outlet, ..input(&p, &t, resolution) }).err().unwrap_or_default();
            assert!(e.contains(wanted), "{inlet} {outlet}: {e}");
        };
        refused("-z", "+x", 160, "depth");
        refused("-x", "-x", 160, "same side");
        refused("x", "+x", 160, "expected a side");
        let (big, big_t, _) = box_mesh([100.0, 60.0, 5.0]);
        // the smallest grid (16 x 8 cells) gets a step cap flow2d accepts
        assert_eq!(check(&input(&big, &big_t, 10)).map(|o| o.stop), Ok(Stop::Converged));
        let capped = Limits { max_cells: 16_384, ..Limits::PLUGIN };
        let e = check(&Input { limits: capped, ..input(&big, &big_t, 200) }).err().unwrap_or_default();
        assert!(e.contains("16384 cells"), "{e}");
        // outside SolidCraft the same grid (200 x 120 cells) runs
        let native = check(&Input { limits: Limits::NATIVE, ..input(&big, &big_t, 200) }).unwrap();
        assert_eq!((native.nx * native.ny, native.stop), (24_000, Stop::Converged));
        // two boxes 20 mm apart along x: the inlet reaches one, the outlet the other
        let (q, u, _) = box_mesh([40.0, 10.0, 5.0]);
        let mut positions = q.clone();
        positions.extend(q.iter().map(|v| [v[0] + 60.0, v[1], v[2]]));
        let mut triangles = u.clone();
        triangles.extend(u.iter().map(|tr| tr.map(|i| i + q.len() as u32)));
        let e = check(&input(&positions, &triangles, 160)).err().unwrap_or_default();
        assert!(e.contains("no fluid path"), "{e}");
        let e = check(&Input { viscosity: f64::NAN, ..input(&p, &t, 160) }).err().unwrap_or_default();
        assert!(e.contains("viscosity"), "{e}");
    }
}
