//! Coarse 3D topology optimisation of a box of cubic cells: SIMP with a density filter and optimality
//! criteria, every analysis on the [`crate::stress3d`] solver (multigrid). The result is a blocky solid,
//! made buildable (no cells meeting only at an edge or a corner) and drawn as one sketch + extrude per run
//! of equal layers. Several loads are separate load cases: one solve each, the compliances summed.
//! The filtered densities are sharpened by a smoothed Heaviside step about 0.5 whose
//! steepness doubles every `beta_every` iterations, so the coarse result is close to solid/void.
//! With a build plate set, Langelaar's layer filter ([`crate::overhang`]) sits after the projection, so no
//! wall leans more than 45 degrees from the print direction and nothing floats.

use crate::overhang::Overhang;
use crate::stress3d::{self, Case, Grid, P3, Region, Setup};
use serde_json::{Value, json};

const EMIN: f64 = 1e-9;
/// Largest grid [`Spec::problem`] makes.
pub const MAX_CELLS: usize = 200_000;
const MOVE: f64 = 0.2;
/// Most load cases a problem may have (each one more solve per iteration).
pub const MAX_LOADS: usize = 4;

pub struct Problem {
    /// The design space: the whole grid, origin at the box's lower corner.
    pub grid: Grid,
    /// Share of the free cells' volume to keep (0..1).
    pub volfrac: f64,
    pub penal: f64,
    /// Filter radius in cells.
    pub rmin: f64,
    pub e_mpa: f64,
    pub nu: f64,
    pub fixed: Region,
    /// Load cases, each acting on its own: where (a region) and the force spread over it. The design
    /// is the stiffest for the sum of their compliances.
    pub loads: Vec<(Region, P3)>,
    pub max_iterations: usize,
    /// Stop when no cell's density moves more than this in one iteration (at the final sharpness).
    pub change_tol: f64,
    /// Sharpness of the projection at the end (1 = hardly any), doubled every `beta_every` iterations.
    pub beta_final: f64,
    pub beta_every: usize,
    /// Print in layers along (axis, from its far end): the face on the build plate. None = no limit.
    pub build: Option<(usize, bool)>,
}

/// Smoothed Heaviside about 0.5 (sharpness `beta`): value and slope (as topo2d's).
fn project(v: f64, beta: f64) -> (f64, f64) {
    let eta = 0.5;
    let norm = (beta * eta).tanh() + (beta * (1.0 - eta)).tanh();
    let th = (beta * (v - eta)).tanh();
    (((beta * eta).tanh() + th) / norm, beta * (1.0 - th * th) / norm)
}

pub struct Iteration {
    pub compliance: f64,
    /// Material share of the free cells (filtered densities).
    pub volume: f64,
    pub change: f64,
    pub cg_iterations: usize,
    pub converged: bool,
}

pub struct Outcome {
    /// Filtered (physical) density per cell, in `Grid::cell_index` order.
    pub density: Vec<f64>,
    /// Cells held solid: those touching a load (a load must sit on material).
    pub keep: Vec<bool>,
    pub history: Vec<Iteration>,
    /// The density change fell under `change_tol`.
    pub settled: bool,
    pub cancelled: bool,
    pub warnings: Vec<String>,
}

impl Problem {
    pub fn check(&self) -> Result<(), String> {
        if self.grid.n.iter().any(|n| *n < 2) || !(self.grid.h > 0.0 && self.grid.h.is_finite()) {
            return Err("the grid needs at least 2 cells per side and a positive cell size".into());
        }
        if !(self.volfrac > 0.0 && self.volfrac < 1.0) {
            return Err("the volume share must lie between 0 and 1".into());
        }
        if !(self.rmin >= 1.0 && self.rmin.is_finite() && self.penal >= 1.0 && self.penal.is_finite()) {
            return Err("the filter radius and the penalty must be at least 1".into());
        }
        if self.loads.is_empty() || self.loads.len() > MAX_LOADS {
            return Err(format!("give 1 to {MAX_LOADS} loads"));
        }
        if self.loads.iter().any(|(_, f)| f.iter().all(|f| *f == 0.0) || f.iter().any(|f| !f.is_finite())) {
            return Err("every force must be finite and not zero".into());
        }
        Ok(())
    }
}

/// Cells (in `grid` order) with at least one node in `nodes`.
fn touching(grid: &Grid, nodes: &[bool]) -> Vec<bool> {
    (0..grid.cells()).map(|c| grid.cell_nodes(c).iter().any(|n| nodes.get(*n).copied().unwrap_or(false))).collect()
}

/// Face neighbours of cell `c`.
fn neighbours(grid: &Grid, c: usize) -> impl Iterator<Item = usize> + '_ {
    let ([i, j, k], [nx, ny, nz]) = (grid.cell_ijk(c), grid.n);
    [
        (i > 0).then(|| (i - 1, j, k)),
        (i + 1 < nx).then_some((i + 1, j, k)),
        (j > 0).then(|| (i, j - 1, k)),
        (j + 1 < ny).then_some((i, j + 1, k)),
        (k > 0).then(|| (i, j, k - 1)),
        (k + 1 < nz).then_some((i, j, k + 1)),
    ]
    .into_iter()
    .flatten()
    .map(|(a, b, d)| grid.cell_index(a, b, d))
}

/// Density filter: a cone of radius `r` cells, `out = H x / Hs`.
struct Filter {
    n: [usize; 3],
    stencil: Vec<(i64, i64, i64, f64)>,
    hs: Vec<f64>,
}

impl Filter {
    fn new(n: [usize; 3], r: f64) -> Self {
        let reach = (r.ceil() as i64 - 1).max(0);
        let mut stencil = Vec::new();
        for dx in -reach..=reach {
            for dy in -reach..=reach {
                for dz in -reach..=reach {
                    let w = r - ((dx * dx + dy * dy + dz * dz) as f64).sqrt();
                    if w > 0.0 {
                        stencil.push((dx, dy, dz, w));
                    }
                }
            }
        }
        let mut f = Self { n, stencil, hs: Vec::new() };
        f.hs = f.weighted(&vec![1.0; n.iter().product()]);
        f
    }
    fn weighted(&self, v: &[f64]) -> Vec<f64> {
        let [nx, ny, nz] = self.n.map(|v| v as i64);
        let mut out = vec![0.0; v.len()];
        for (c, o) in out.iter_mut().enumerate() {
            let c = c as i64;
            let (i, j, k) = (c / (ny * nz), (c / nz) % ny, c % nz);
            *o = self
                .stencil
                .iter()
                .filter(|(dx, dy, dz, _)| (0..nx).contains(&(i + dx)) && (0..ny).contains(&(j + dy)) && (0..nz).contains(&(k + dz)))
                .map(|(dx, dy, dz, w)| w * v.get((((i + dx) * ny + j + dy) * nz + k + dz) as usize).copied().unwrap_or(0.0))
                .sum();
        }
        out
    }
    fn forward(&self, x: &[f64]) -> Vec<f64> {
        self.weighted(x).iter().zip(&self.hs).map(|(a, h)| a / h.max(f64::MIN_POSITIVE)).collect()
    }
    /// The chain rule back through the filter (H is symmetric).
    fn backward(&self, g: &[f64]) -> Vec<f64> {
        let scaled: Vec<f64> = g.iter().zip(&self.hs).map(|(a, h)| a / h.max(f64::MIN_POSITIVE)).collect();
        self.weighted(&scaled)
    }
}

/// Runs SIMP. `step` gets each iteration and returns false to stop (cancel).
pub fn optimise(p: &Problem, mut step: impl FnMut(usize, &Iteration) -> bool) -> Result<Outcome, String> {
    p.check()?;
    let grid = &p.grid;
    let cells = grid.cells();
    let pads: Vec<Vec<bool>> = p.loads.iter().map(|(r, _)| touching(grid, &stress3d::nodes_in(r, grid))).collect();
    if !touching(grid, &stress3d::nodes_in(&p.fixed, grid)).contains(&true) {
        return Err("the support touches no cell".into());
    }
    if pads.iter().any(|pad| !pad.contains(&true)) {
        return Err("a load point touches no cell".into());
    }
    let keep: Vec<bool> = (0..cells).map(|c| pads.iter().any(|pad| pad.get(c).copied().unwrap_or(false))).collect();
    let free: Vec<f64> = keep.iter().map(|k| if *k { 0.0 } else { 1.0 }).collect();
    let mut beta = 1.0f64;
    let free_count = free.iter().sum::<f64>();
    if free_count < 1.0 {
        return Err("the load area fills the whole box".into());
    }
    let filter = Filter::new(grid.n, p.rmin);
    let target = p.volfrac * free_count;
    // filtered, then projected densities (kept cells 1) and the projection's slope per cell
    let projected = |x: &[f64], beta: f64| -> (Vec<f64>, Vec<f64>) {
        filter.forward(x).iter().zip(&keep).map(|(v, k)| if *k { (1.0, 0.0) } else { project(*v, beta) }).unzip()
    };
    // the kept cells go through the layer filter too: a load pad with nothing under it prints soft, so the
    // optimiser builds its support (as passive cells they would print solid in mid-air)
    let am = p.build.map(|(axis, reverse)| Overhang::new_3d(grid.n, axis, reverse, Vec::new()));
    let printed = |proj: &[f64]| am.as_ref().map_or_else(|| proj.to_vec(), |a| a.forward(proj));
    // d/d(design) from d/d(printed): back through the layer filter, the projection and the density filter
    let chain = |proj: &[f64], phys: &[f64], slope: &[f64], g: &[f64]| -> Vec<f64> {
        let g = am.as_ref().map_or_else(|| g.to_vec(), |a| a.backward(proj, phys, g));
        filter.backward(&g.iter().zip(slope).map(|(a, s)| a * s).collect::<Vec<_>>())
    };
    let physical = |x: &[f64], beta: f64| -> Vec<f64> { printed(&projected(x, beta).0) };
    let free_volume = |phys: &[f64]| phys.iter().zip(&free).map(|(v, f)| v * f).sum::<f64>();

    let ke = stress3d::brick_stiffness_d(&stress3d::isotropic_d(p.e_mpa, p.nu));
    let solid = vec![true; cells];
    // the kept cells stay 1 in the design too, or the filter would thin their neighbours
    let mut x: Vec<f64> = keep.iter().map(|k| if *k { 1.0 } else { p.volfrac }).collect();
    let mut history = Vec::new();
    let (mut settled, mut cancelled) = (false, false);
    let mut warnings = Vec::new();
    for it in 0..p.max_iterations {
        if p.beta_every > 0 && it > 0 && it % p.beta_every == 0 && beta < p.beta_final {
            beta = (2.0 * beta).min(p.beta_final);
        }
        let (proj, slope) = projected(&x, beta);
        let phys = printed(&proj);
        let rel: Vec<f64> = phys.iter().map(|v| EMIN + (1.0 - EMIN) * v.powf(p.penal)).collect();
        // one solve per load case; the strain energies add up (the sum of the compliances)
        let mut energy = vec![0.0; cells];
        let (mut cg_iterations, mut converged) = (0, true);
        for (region, force) in &p.loads {
            let setup = Setup {
                grid,
                solid: &solid,
                e_mpa: p.e_mpa,
                nu: p.nu,
                fixed: &p.fixed,
                load: region,
                cg_tol: 1e-6,
                cg_max: 3000,
                exclude_layers: 0,
                cell_scale: Some(&rel),
                multigrid: true,
                contact: None,
            };
            let analysis = stress3d::analyse(&setup, &[Case { name: "load".into(), force: *force, moment: [0.0; 3] }], |_| {})?;
            let result = analysis.cases.first().ok_or("the solver returned no result")?;
            cg_iterations += result.cg_iterations;
            converged &= result.converged();
            // element strain energy at full stiffness, h u_e' Ke u_e (the solver scales Ke by h)
            for (c, e) in energy.iter_mut().enumerate() {
                let nodes = grid.cell_nodes(c);
                let ue: [f64; 24] = std::array::from_fn(|i| result.u.get(3 * nodes.get(i / 3).copied().unwrap_or(0) + i % 3).copied().unwrap_or(0.0));
                *e += grid.h * ke.iter().zip(&ue).map(|(row, a)| a * row.iter().zip(&ue).map(|(k, b)| k * b).sum::<f64>()).sum::<f64>();
            }
        }
        let compliance: f64 = rel.iter().zip(&energy).map(|(r, e)| r * e).sum();
        let dc_phys: Vec<f64> =
            phys.iter().zip(&energy).zip(&free).map(|((v, e), f)| -f * p.penal * (1.0 - EMIN) * v.powf(p.penal - 1.0) * e).collect();
        let dc = chain(&proj, &phys, &slope, &dc_phys);
        let dv: Vec<f64> = chain(&proj, &phys, &slope, &free).iter().map(|v| v.max(1e-12)).collect();
        // optimality criteria: bisection on the multiplier so the free volume meets the target
        let ratio: Vec<f64> = dc.iter().zip(&dv).map(|(g, v)| (-g).max(0.0) / v).collect();
        let (mut l1, mut l2) = (0.0, ratio.iter().fold(0.0f64, |m, r| m.max(*r)) * 1e4 + f64::MIN_POSITIVE);
        let update = |lam: f64| -> Vec<f64> {
            x.iter()
                .zip(&ratio)
                .zip(&keep)
                .map(|((xi, r), k)| if *k { 1.0 } else { (xi * (r / lam).sqrt()).clamp((xi - MOVE).max(0.0), (xi + MOVE).min(1.0)) })
                .collect()
        };
        let mut next = update(l2);
        for _ in 0..200 {
            if (l2 - l1) <= 1e-9 * (l1 + l2) {
                break;
            }
            let mid = 0.5 * (l1 + l2);
            next = update(mid);
            let v = free_volume(&physical(&next, beta));
            if v > target { l1 = mid } else { l2 = mid }
        }
        let change = next.iter().zip(&x).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        x = next;
        let volume = free_volume(&physical(&x, beta)) / free_count;
        let row = Iteration { compliance, volume, change, cg_iterations, converged };
        let go_on = step(it, &row);
        history.push(row);
        if !go_on {
            cancelled = true;
            break;
        }
        if beta >= p.beta_final && it >= 10 && change < p.change_tol {
            settled = true;
            break;
        }
    }
    let unconverged = history.iter().filter(|r| !r.converged).count();
    if unconverged > 0 {
        warnings.push(format!("{unconverged} of {} solves stopped before full convergence", history.len()));
    }
    Ok(Outcome { density: physical(&x, beta), keep, history, settled, cancelled, warnings })
}

/// The cells to build: density above 0.5 or kept, only what is joined face to face to the supports,
/// then cells added where two pieces would meet at only an edge or a corner (a body the CAD kernel
/// cannot make). Returns the mask and the number of cells added.
pub fn solid_cells(p: &Problem, out: &Outcome) -> (Vec<bool>, usize) {
    let grid = &p.grid;
    // with a build plate the kept cells only count where the layer filter prints them (a load pad in mid-air would need support)
    let dense: Vec<bool> = out.density.iter().zip(&out.keep).map(|(d, k)| (*k && p.build.is_none()) || *d > 0.5).collect();
    let fixed = touching(grid, &stress3d::nodes_in(&p.fixed, grid));
    // only what joins the held face through shared faces
    let mut solid = vec![false; dense.len()];
    let mut stack: Vec<usize> =
        (0..dense.len()).filter(|c| dense.get(*c).copied().unwrap_or(false) && fixed.get(*c).copied().unwrap_or(false)).collect();
    while let Some(c) = stack.pop() {
        match solid.get_mut(c) {
            Some(r) if !*r => *r = true,
            _ => continue,
        }
        stack.extend(neighbours(grid, c).filter(|n| dense.get(*n).copied().unwrap_or(false)));
    }
    let added = close_edge_and_corner_contacts(grid, &mut solid, p.build);
    (solid, added)
}

/// True when cell `c` sits on the build plate or on a solid cell of the cross under it (always, without a plate).
fn supported(grid: &Grid, build: Option<(usize, bool)>, solid: &[bool], c: usize) -> bool {
    let Some((axis, reverse)) = build else { return true };
    let ijk = grid.cell_ijk(c);
    let (at, len) = (ijk.get(axis).copied().unwrap_or(0), grid.n.get(axis).copied().unwrap_or(1));
    let under = if reverse { (at + 1 < len).then_some(at + 1) } else { at.checked_sub(1) };
    let Some(under) = under else { return true };
    let mut base = ijk;
    if let Some(slot) = base.get_mut(axis) {
        *slot = under;
    }
    // straight under, then one step either way along each axis across the layers
    let step = |k: usize, d: isize| -> Option<[usize; 3]> {
        let mut q = base;
        let v = q.get_mut(k)?;
        *v = v.checked_add_signed(d).filter(|v| *v < grid.n.get(k).copied().unwrap_or(0))?;
        Some(q)
    };
    let across = (0..3).filter(|k| *k != axis).flat_map(|k| [step(k, -1), step(k, 1)]);
    std::iter::once(Some(base)).chain(across).flatten().any(|[i, j, k]| solid.get(grid.cell_index(i, j, k)).copied().unwrap_or(false))
}

/// In every 2 x 2 x 2 block, solid cells that touch only at an edge or the corner (two or more face-joined
/// groups inside the block) get joined by filling an empty cell of the block, one that rests on solid
/// material when printed from `build` if there is such a one, else shored up from below. Only adds material.
fn close_edge_and_corner_contacts(grid: &Grid, solid: &mut [bool], build: Option<(usize, bool)>) -> usize {
    let [nx, ny, nz] = grid.n;
    let mut added = 0;
    for _round in 0..64 {
        let mut changed = false;
        for i in 0..nx.saturating_sub(1) {
            for j in 0..ny.saturating_sub(1) {
                for k in 0..nz.saturating_sub(1) {
                    let block: [usize; 8] = std::array::from_fn(|b| grid.cell_index(i + (b >> 2 & 1), j + (b >> 1 & 1), k + (b & 1)));
                    while let Some(fill) = block_fill(&block, solid, |c, s| supported(grid, build, s, c)) {
                        if let Some(s) = solid.get_mut(fill) {
                            *s = true;
                        }
                        added += 1 + shore_up(grid, build, solid, fill);
                        changed = true;
                    }
                }
            }
        }
        if !changed {
            break;
        }
    }
    added
}

/// Fills the cells straight under `c` (towards the build plate) until it rests on material, so a cell
/// added to close a contact needs no support when printed. Returns the number of cells filled.
fn shore_up(grid: &Grid, build: Option<(usize, bool)>, solid: &mut [bool], mut c: usize) -> usize {
    let Some((axis, reverse)) = build else { return 0 };
    let mut added = 0;
    while !supported(grid, build, solid, c) {
        let mut ijk = grid.cell_ijk(c);
        let len = grid.n.get(axis).copied().unwrap_or(0);
        // supported() holds on the plate layer, so there is always a cell under this one
        let Some(v) = ijk.get_mut(axis) else { break };
        let Some(under) = (if reverse { Some(*v + 1).filter(|u| *u < len) } else { v.checked_sub(1) }) else { break };
        *v = under;
        c = grid.cell_index(ijk[0], ijk[1], ijk[2]);
        if let Some(s) = solid.get_mut(c) {
            *s = true;
        }
        added += 1;
    }
    added
}

/// For one 2 x 2 x 2 block (cells in bit order ijk), the cell to fill when its solid cells form more
/// than one face-joined group: one next to two groups if there is one, else one next to the first group;
/// among those, one `ok` (cell, solid) accepts first.
fn block_fill(block: &[usize; 8], solid: &[bool], ok: impl Fn(usize, &[bool]) -> bool) -> Option<usize> {
    let is = |b: usize| block.get(b).and_then(|c| solid.get(*c)).copied().unwrap_or(false);
    // face neighbours in the block differ in one bit
    let mut group = [usize::MAX; 8];
    let mut groups = 0;
    for start in 0..8 {
        if !is(start) || group.get(start).is_some_and(|g| *g != usize::MAX) {
            continue;
        }
        let mut stack = vec![start];
        while let Some(b) = stack.pop() {
            if let Some(g) = group.get_mut(b)
                && *g == usize::MAX
            {
                *g = groups;
                stack.extend([1usize, 2, 4].map(|bit| b ^ bit).into_iter().filter(|n| is(*n)));
            }
        }
        groups += 1;
    }
    if groups < 2 {
        return None;
    }
    let near = |b: usize| -> Vec<usize> {
        [1usize, 2, 4].map(|bit| b ^ bit).into_iter().filter_map(|n| group.get(n).copied().filter(|g| *g != usize::MAX)).collect()
    };
    let empty: Vec<usize> = (0..8).filter(|b| !is(*b)).collect();
    let joins_two = |b: &&usize| {
        let g = near(**b);
        g.iter().any(|a| g.iter().any(|c| c != a))
    };
    let next_to_first = |b: &&usize| near(**b).contains(&0);
    let fine = |b: &&usize| block.get(**b).is_some_and(|c| ok(*c, solid));
    let pick = empty
        .iter()
        .find(|b| joins_two(b) && fine(b))
        .or_else(|| empty.iter().find(|b| joins_two(b)))
        .or_else(|| empty.iter().find(|b| next_to_first(b) && fine(b)))
        .or_else(|| empty.iter().find(|b| next_to_first(b)))?;
    block.get(*pick).copied()
}

/// SolidCraft commands in order: (command, its params).
pub type Commands = Vec<(&'static str, Value)>;

/// SolidCraft commands that build `solid` as one body `name`, and the volume they build (mm³): per run of
/// equal z layers a sketch on the XY plane at that height and an extrude through the run; the first makes
/// the body, the rest join it. Each layer's outline is smoothed as the plate optimiser's is: it runs where
/// the run's mean `density` crosses 0.5 and becomes curves, straight only along the box's own sides.
pub fn build_commands(grid: &Grid, solid: &[bool], density: &[f64], name: &str) -> Result<(Commands, f64), String> {
    use crate::outline::{Mask, Piece, Point, Shape, smooth_outlines};
    let [nx, ny, nz] = grid.n;
    let layer = |k: usize| -> Vec<bool> {
        (0..nx).flat_map(|i| (0..ny).map(move |j| (i, j))).map(|(i, j)| solid.get(grid.cell_index(i, j, k)).copied().unwrap_or(false)).collect()
    };
    let r = |v: f64| (v * 1e4).round() / 1e4;
    let xy =
        |pts: &[Point]| -> Vec<Value> { pts.iter().map(|&(x, y)| json!([r(grid.origin[0] + x * grid.h), r(grid.origin[1] + y * grid.h)])).collect() };
    let mut commands = Vec::new();
    let mut volume = 0.0;
    let mut k = 0;
    let mut first = true;
    while k < nz {
        let cells = layer(k);
        let mut run = 1;
        while k + run < nz && layer(k + run) == cells {
            run += 1;
        }
        if cells.contains(&true) {
            // the run's mean density, held on the built side of 0.5, so the mask is exactly the built cells
            // and the outline still follows the density between them
            let values: Vec<f64> = (0..nx)
                .flat_map(|i| (0..ny).map(move |j| (i, j)))
                .zip(&cells)
                .map(|((i, j), built)| {
                    let mean = (k..k + run).map(|kk| density.get(grid.cell_index(i, j, kk)).copied().unwrap_or(0.0)).sum::<f64>() / run as f64;
                    if *built { mean.clamp(0.5 + 1e-6, 1.0) } else { mean.clamp(0.0, 0.5 - 1e-6) }
                })
                .collect();
            let mut mask = Mask::from_density(&values, nx, ny, 0.5).ok_or("layer size mismatch")?;
            mask.close_diagonal_contacts()?;
            let loops = smooth_outlines(&mask)?;
            let z0 = grid.origin[2] + k as f64 * grid.h;
            commands.push(("sketch.create", json!({"plane": "XY", "offset": r(z0), "name": format!("{name} layer {}", k + 1)})));
            for outline in &loops {
                volume += outline.area * grid.h * grid.h * run as f64 * grid.h;
                match &outline.shape {
                    Shape::Polygon(p) => commands.push(("sketch.line", json!({"points": xy(p), "closed": true}))),
                    Shape::Spline(p) => commands.push(("sketch.spline.fit_point", json!({"points": xy(p), "periodic": true}))),
                    Shape::Mixed(pieces) => {
                        for piece in pieces {
                            match piece {
                                Piece::Line(p) => commands.push(("sketch.line", json!({"points": xy(p)}))),
                                Piece::Curve(p) => commands.push(("sketch.spline.fit_point", json!({"points": xy(p)}))),
                            }
                        }
                    }
                }
            }
            commands.push(("sketch.finish", json!({})));
            let mut extrude = json!({"distance": r(run as f64 * grid.h), "name": format!("{name} layers {}-{}", k + 1, k + run)});
            if let Some(o) = extrude.as_object_mut() {
                if first {
                    o.insert("operation".into(), json!("new"));
                    o.insert("body_name".into(), json!(name));
                } else {
                    o.insert("operation".into(), json!("join"));
                    // every body it touches: a first layer in separate pieces (two feet on the held face) is
                    // several bodies until a layer above joins them
                    o.insert("all_bodies_touched".into(), json!(true));
                }
            }
            commands.push(("solid.extrude", extrude));
            first = false;
        }
        k += run;
    }
    if first {
        return Err("no material left to build".into());
    }
    Ok((commands, volume))
}

/// Further load cases as text: `X:Y:Z:FX:FY:FZ` (mm, N) per load, loads separated by `;`. Empty = none.
pub fn more_loads(text: &str) -> Result<Vec<(P3, P3)>, String> {
    let items: Vec<&str> = text.split(';').map(str::trim).filter(|i| !i.is_empty()).collect();
    if items.len() >= MAX_LOADS {
        return Err(format!("at most {} more loads", MAX_LOADS - 1));
    }
    items
        .iter()
        .map(|item| {
            let v: Vec<f64> = item
                .split(':')
                .map(|x| x.trim().parse::<f64>().ok().filter(|v| v.is_finite()))
                .collect::<Option<_>>()
                .ok_or(format!("{item:?}: expected X:Y:Z:FX:FY:FZ (mm, N)"))?;
            match v.as_slice() {
                [x, y, z, fx, fy, fz] => Ok(([*x, *y, *z], [*fx, *fy, *fz])),
                _ => Err(format!("{item:?}: expected six numbers X:Y:Z:FX:FY:FZ (mm, N)")),
            }
        })
        .collect()
}

/// The box faces a block can be held on: (name, axis, at the max end).
pub const SIDES: [(&str, usize, bool); 6] =
    [("left", 0, false), ("right", 0, true), ("front", 1, false), ("back", 1, true), ("bottom", 2, false), ("top", 2, true)];

/// What the plugin entry and the command-line tool ask for, in mm, N and MPa.
pub struct Spec {
    /// Box size along x, y, z.
    pub size: P3,
    /// Cells along the longest side (the others get as many as fit, at least 2).
    pub cells: usize,
    /// One of [`SIDES`].
    pub fixed_side: String,
    /// Load cases, each acting on its own: (point, force). A load acts on the patch of nodes within
    /// 1.1 cells of its point.
    pub loads: Vec<(P3, P3)>,
    pub share: f64,
    pub e_mpa: f64,
    pub nu: f64,
    pub iterations: usize,
    /// "none" or one of [`SIDES`]: the face that sits on the printer's build plate.
    pub build_plate: String,
}

impl Spec {
    pub fn problem(&self) -> Result<Problem, String> {
        if self.size.iter().any(|s| !(*s > 0.0 && s.is_finite())) {
            return Err("every side of the box must be a positive size".into());
        }
        let (_, axis, max) = SIDES
            .iter()
            .find(|s| s.0 == self.fixed_side)
            .ok_or(format!("fixed side {:?}: use left, right, front, back, bottom or top", self.fixed_side))?;
        let build = match self.build_plate.as_str() {
            "none" => None,
            plate => Some(
                SIDES
                    .iter()
                    .find(|s| s.0 == plate)
                    .map(|s| (s.1, s.2))
                    .ok_or(format!("build plate {plate:?}: use none, left, right, front, back, bottom or top"))?,
            ),
        };
        let longest = self.size.iter().fold(0.0f64, |m, s| m.max(*s));
        // at least 4 cells from the held face to the opposite one (so a load there is clear of the support), 2 across the others
        let least = |k: usize| if k == *axis { 4.0 } else { 2.0 };
        let h = (0..3).fold(longest / self.cells.max(2) as f64, |h, k| h.min(self.size.get(k).copied().unwrap_or(1.0) / least(k)));
        let n: [usize; 3] = std::array::from_fn(|k| ((self.size.get(k).copied().unwrap_or(0.0) / h).round() as usize).max(least(k) as usize));
        let count = n.iter().product::<usize>();
        if count > MAX_CELLS {
            return Err(format!("{} x {} x {} = {count} cells, more than {MAX_CELLS} (a thin side makes the cells small)", n[0], n[1], n[2]));
        }
        if self.loads.iter().any(|(at, _)| (0..3).any(|k| at.get(k).zip(self.size.get(k)).is_none_or(|(p, s)| !(-1e-9..=s + 1e-9).contains(p)))) {
            return Err("a load point lies outside the box".into());
        }
        let p = Problem {
            grid: Grid { origin: [0.0; 3], h, n },
            volfrac: self.share,
            penal: 3.0,
            rmin: 1.5,
            e_mpa: self.e_mpa,
            nu: self.nu,
            fixed: Region::Side { axis: *axis, max: *max, depth: 0.1 * h },
            loads: self.loads.iter().map(|(at, f)| (Region::Ball { centre: *at, r: 1.1 * h }, *f)).collect(),
            max_iterations: self.iterations,
            change_tol: 0.01,
            beta_final: 16.0,
            beta_every: (self.iterations / 6).max(1),
            build,
        };
        p.check()?;
        let held = touching(&p.grid, &stress3d::nodes_in(&p.fixed, &p.grid));
        if p.loads.iter().any(|(r, _)| held.iter().zip(&touching(&p.grid, &stress3d::nodes_in(r, &p.grid))).any(|(a, b)| *a && *b)) {
            return Err("a load point is on the held side or one cell from it".into());
        }
        Ok(p)
    }
}

/// Built cells with none of the cross of five under them built (they would need support when printed),
/// for a problem with a build plate.
pub fn unsupported(p: &Problem, solid: &[bool]) -> Option<usize> {
    p.build.map(|(axis, reverse)| Overhang::new_3d(p.grid.n, axis, reverse, Vec::new()).unsupported(solid))
}

/// A stress solve of the built cells at full stiffness per load case: the check of the design as drawn.
pub fn check_solid(p: &Problem, solid: &[bool]) -> Result<Vec<stress3d::Analysis>, String> {
    p.loads
        .iter()
        .map(|(region, force)| {
            let setup = Setup {
                grid: &p.grid,
                solid,
                e_mpa: p.e_mpa,
                nu: p.nu,
                fixed: &p.fixed,
                load: region,
                cg_tol: 1e-6,
                cg_max: 5000,
                exclude_layers: 1,
                cell_scale: None,
                multigrid: true,
                contact: None,
            };
            stress3d::analyse(&setup, &[Case { name: "load".into(), force: *force, moment: [0.0; 3] }], |_| {})
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cantilever(n: [usize; 3]) -> Problem {
        let h = 10.0;
        let [nx, ny, nz] = n.map(|v| v as f64 * h);
        Problem {
            grid: Grid { origin: [0.0; 3], h, n },
            volfrac: 0.3,
            penal: 3.0,
            rmin: 1.5,
            e_mpa: 70_000.0,
            nu: 0.3,
            fixed: Region::Side { axis: 0, max: false, depth: 0.1 },
            loads: vec![(Region::Ball { centre: [nx, 0.5 * ny, 0.5 * nz], r: 1.1 * h }, [0.0, 0.0, -100.0])],
            max_iterations: 60,
            change_tol: 0.01,
            beta_final: 16.0,
            beta_every: 10,
            build: None,
        }
    }

    #[test]
    fn a_build_plate_leaves_far_fewer_cells_needing_support() {
        // the cantilever held on its left face, printed from the bottom: the free design hangs its lower chord
        let mut p = cantilever([12, 4, 6]);
        let free = optimise(&p, |_, _| true).unwrap_or_else(|e| unreachable!("{e}"));
        p.build = Some((2, false));
        let loose_free = unsupported(&p, &solid_cells(&p, &free).0).unwrap_or(0);
        let out = optimise(&p, |_, _| true).unwrap_or_else(|e| unreachable!("{e}"));
        let (solid, _) = solid_cells(&p, &out);
        let loose = unsupported(&p, &solid).unwrap_or(usize::MAX);
        assert!(loose == 0 && loose_free > 0, "unsupported cells: free {loose_free}, limited {loose}");
        let vol = out.history.last().map_or(0.0, |r| r.volume);
        assert!((vol - 0.3).abs() < 0.02, "volume {vol}");
        assert!(solid.iter().enumerate().any(|(c, s)| *s && p.grid.cell_ijk(c)[0] == 11), "still reaches the load");
    }

    #[test]
    fn a_second_load_case_gets_its_own_path_to_the_wall() {
        // the tip loaded down, and on its own the middle of the top pushed sideways
        let mut p = cantilever([12, 4, 6]);
        let one = optimise(&p, |_, _| true).unwrap_or_else(|e| unreachable!("{e}"));
        p.loads.push((Region::Ball { centre: [60.0, 0.0, 60.0], r: 11.0 }, [0.0, 100.0, 0.0]));
        let out = optimise(&p, |_, _| true).unwrap_or_else(|e| unreachable!("{e}"));
        let (solid, _) = solid_cells(&p, &out);
        // both load patches are built, so both join the held face
        for (r, _) in &p.loads {
            let pad = touching(&p.grid, &stress3d::nodes_in(r, &p.grid));
            assert!(solid.iter().zip(&pad).any(|(s, k)| *s && *k), "a load patch is not built");
        }
        assert!(one.keep.iter().filter(|k| **k).count() < out.keep.iter().filter(|k| **k).count());
        let vol = out.history.last().map_or(0.0, |r| r.volume);
        assert!((vol - 0.3).abs() < 0.02, "volume {vol}");
        let checks = check_solid(&p, &solid).unwrap_or_else(|e| unreachable!("{e}"));
        assert_eq!(checks.len(), 2);
        assert_eq!(more_loads(" 60:0:60:0:100:0 ; 1:2:3:4:5:6").map(|v| v.len()), Ok(2));
        assert!(
            more_loads("1:2:3").is_err()
                && more_loads("a:2:3:4:5:6").is_err()
                && more_loads("1:1:1:1:1:1;1:1:1:1:1:1;1:1:1:1:1:1;1:1:1:1:1:1").is_err()
        );
        assert_eq!(more_loads("  "), Ok(vec![]));
    }

    #[test]
    fn cantilever_gets_stiffer_and_keeps_the_volume() {
        let p = cantilever([12, 4, 6]);
        let out = optimise(&p, |_, _| true).unwrap_or_else(|e| unreachable!("{e}"));
        let first = out.history.first().map_or(0.0, |r| r.compliance);
        let last = out.history.last().map_or(f64::INFINITY, |r| r.compliance);
        assert!(last < 0.8 * first, "compliance {first} -> {last}");
        let vol = out.history.last().map_or(0.0, |r| r.volume);
        assert!((vol - 0.3).abs() < 0.01, "volume {vol}");
        let (solid, _) = solid_cells(&p, &out);
        // reaches from the wall to the load
        assert!(solid.iter().enumerate().any(|(c, s)| *s && p.grid.cell_ijk(c)[0] == 0));
        assert!(solid.iter().enumerate().any(|(c, s)| *s && p.grid.cell_ijk(c)[0] == 11));
        let (cmds, volume) = build_commands(&p.grid, &solid, &out.density, "B").unwrap_or_else(|e| unreachable!("{e}"));
        assert_eq!(cmds.iter().filter(|c| c.1["operation"] == "new").count(), 1);
        assert!(cmds.iter().any(|c| c.0 == "sketch.spline.fit_point"), "the layers are drawn with curves");
        // smoothing moves the outline less than half a cell, so the volume stays near the cells'
        let cells = solid.iter().filter(|s| **s).count() as f64 * p.grid.h.powi(3);
        assert!((volume / cells - 1.0).abs() < 0.2, "smoothed {volume} vs cells {cells}");
    }

    #[test]
    fn edge_and_corner_contacts_get_filled() {
        let grid = Grid { origin: [0.0; 3], h: 1.0, n: [2, 2, 2] };
        let mut s = vec![false; 8];
        // opposite corners of the block: they meet at one point
        for (c, v) in [(grid.cell_index(0, 0, 0), true), (grid.cell_index(1, 1, 1), true)] {
            if let Some(x) = s.get_mut(c) {
                *x = v;
            }
        }
        let mut printed = s.clone();
        let added = close_edge_and_corner_contacts(&grid, &mut s, None);
        assert_eq!(added, 2, "a face path between opposite corners needs two cells");
        let block: [usize; 8] = std::array::from_fn(|b| b);
        assert_eq!(block_fill(&block, &s, |_, _| true), None);
        // printed from the top, every cell of the path rests on something
        close_edge_and_corner_contacts(&grid, &mut printed, Some((2, true)));
        assert!((0..8).all(|c| !printed[c] || supported(&grid, Some((2, true)), &printed, c)), "{printed:?}");
        // a cell with nothing under it gets a column down to the plate, from either end
        let tall = Grid { origin: [0.0; 3], h: 1.0, n: [1, 1, 4] };
        for (build, top, want) in [((2, false), 3, [true; 4]), ((2, true), 1, [false, true, true, true])] {
            let mut s = vec![false; 4];
            if let Some(x) = s.get_mut(top) {
                *x = true;
            }
            assert_eq!(shore_up(&tall, Some(build), &mut s, top), want.iter().filter(|w| **w).count() - 1);
            assert_eq!(s, want);
        }
    }
}
