//! 2D topology optimisation: linear elastic finite elements on a regular grid (bilinear plane
//! stress quads, unit thickness, square cells of size 1) and the SIMP method (density per cell,
//! stiffness = density^penal, density filter, optimality-criteria update).
//!
//! Written from the textbook formulation: element stiffness by 2x2 Gauss quadrature, the global
//! system solved matrix-free with Jacobi-preconditioned conjugate gradients (no assembled matrix,
//! so memory stays a few vectors long), warm-started from the previous design's displacements.
//!
//! The solver is matrix-free conjugate gradients, preconditioned with Jacobi or a geometric
//! multigrid V-cycle (`mg2d`).
//!
//! Everything is bounded by `Problem::check`; nothing here panics on any input that passes it.

use crate::linalg::{Stop, dot, pcg};
use crate::mg2d::{Cells, Hierarchy, Level, Settings, cell_dofs};
pub use crate::overhang::Build;
use crate::overhang::{Kind, Overhang};

/// One element's 8x8 stiffness for Young's modulus 1, in DOF order
/// (n0x, n0y, n1x, n1y, n2x, n2y, n3x, n3y) with nodes counter-clockwise from bottom-left.
pub fn element_stiffness(nu: f64) -> [[f64; 8]; 8] {
    let c = 1.0 / (1.0 - nu * nu);
    let d = [[c, c * nu, 0.0], [c * nu, c, 0.0], [0.0, 0.0, c * (1.0 - nu) / 2.0]];
    let corners = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
    let g = 1.0 / 3f64.sqrt();
    let mut k = [[0.0; 8]; 8];
    for (gx, gy) in [(-g, -g), (g, -g), (g, g), (-g, g)] {
        // Strain-displacement rows (exx, eyy, gxy), one column per DOF. Unit square:
        // x = (xi + 1) / 2, so d/dx = 2 d/dxi and det J = 1/4.
        let mut b = [[0.0; 8]; 3];
        for (n, (xi, eta)) in corners.iter().enumerate() {
            let dndx = 2.0 * 0.25 * xi * (1.0 + eta * gy);
            let dndy = 2.0 * 0.25 * eta * (1.0 + xi * gx);
            let [bx, by, bxy] = &mut b;
            for (row, col, value) in [(&mut *bx, 2 * n, dndx), (&mut *by, 2 * n + 1, dndy)] {
                if let Some(v) = row.get_mut(col) {
                    *v = value;
                }
            }
            for (col, value) in [(2 * n, dndy), (2 * n + 1, dndx)] {
                if let Some(v) = bxy.get_mut(col) {
                    *v = value;
                }
            }
        }
        // k += B^T D B * weight(1) * det J(1/4)
        let db: Vec<[f64; 8]> = d
            .iter()
            .map(|drow| {
                let mut out = [0.0; 8];
                for (j, o) in out.iter_mut().enumerate() {
                    *o = drow.iter().zip(&b).map(|(dv, brow)| dv * brow.get(j).copied().unwrap_or(0.0)).sum();
                }
                out
            })
            .collect();
        for (i, krow) in k.iter_mut().enumerate() {
            for (j, kv) in krow.iter_mut().enumerate() {
                let s: f64 = b.iter().zip(&db).map(|(brow, dbrow)| brow.get(i).copied().unwrap_or(0.0) * dbrow.get(j).copied().unwrap_or(0.0)).sum();
                *kv += s * 0.25;
            }
        }
    }
    k
}

/// Where the part is held and loaded.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LoadCase {
    /// Left edge fixed, unit load straight down at the middle of the right edge.
    Cantilever,
    /// Half of a simply supported beam (MBB): left edge symmetric (x fixed), bottom-right corner
    /// on a roller (y fixed), unit load down at the top-left corner.
    Mbb,
    /// A cantilever for a long beam: left edge fixed, unit load straight down, spread evenly over
    /// the top-edge nodes of the last `pad` cells (a mass standing on the beam's free end).
    TipPad(usize),
    /// Held nodes, loads and kept or empty cells from [`Problem::custom`].
    Custom,
}

/// A setup drawn by the user: which nodes are held, the forces on nodes and the cells that
/// must stay solid or empty. Nodes are numbered `i * (ny + 1) + j`, cells `i * ny + j`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Custom {
    pub fixed_nodes: Vec<usize>,
    /// (node, force along x, force along y).
    pub loads: Vec<(usize, f64, f64)>,
    pub keep: Vec<usize>,
    pub void: Vec<usize>,
}

#[derive(Clone, Debug)]
pub struct Problem {
    pub nx: usize,
    pub ny: usize,
    pub volfrac: f64,
    pub penal: f64,
    pub rmin: f64,
    pub nu: f64,
    pub load: LoadCase,
    pub max_iterations: usize,
    pub change_tol: f64,
    pub cg_tol: f64,
    pub cg_max: usize,
    pub solver: Solver,
    /// Heaviside projection sharpness reached by the end (0 = off, plain SIMP with a density
    /// filter). With it on, beta starts at 1 and doubles every `beta_every` iterations, which keeps
    /// every member at least about the filter radius wide and the design black and white.
    pub beta_final: f64,
    pub beta_every: usize,
    /// Rows of cells still open at the right-hand end: the design area tapers in a straight line
    /// from `ny` rows at x = 0 to `tip_rows` at the far end; cells above it are void. 0 = no taper.
    pub tip_rows: usize,
    /// Multigrid: coarsen until the banded direct solve of the coarsest grid costs at most this
    /// many multiply-adds (0 = the default, 2 million). A slender grid that cannot halve any
    /// further needs a larger budget, or its coarsest level is only smoothed.
    pub coarse_budget: usize,
    /// Rows of solid cells kept under the load pad (0 = 2). Must be at least as thick as the
    /// thinnest member the cleanup keeps, or the cleanup deletes the pad.
    pub pad_rows: usize,
    /// Used with [`LoadCase::Custom`]; its kept and empty cells apply with any load case.
    pub custom: Custom,
    /// Symmetry planes the design must keep, whatever the loads: across the middle of the width
    /// (left-right mirror) and of the height (top-bottom). Kept and empty cells are not mirrored.
    pub mirror_x: bool,
    pub mirror_y: bool,
    /// Printing limit: the part grows from a baseplate on one edge and nothing may hang over
    /// (45 degrees), see [`crate::overhang`]. `Build::None` leaves the design free.
    pub build: Build,
}

pub const MAX_ELEMENTS: usize = 250_000;

impl Problem {
    pub fn check(&self) -> Result<(), String> {
        let range = |v: f64, lo: f64, hi: f64, name: &str| {
            if v.is_finite() && (lo..=hi).contains(&v) { Ok(()) } else { Err(format!("{name}: expected {lo} to {hi}")) }
        };
        if !(2..=2000).contains(&self.nx) || !(2..=2000).contains(&self.ny) {
            return Err("nx and ny: expected 2 to 2000 cells".into());
        }
        if self.nx.saturating_mul(self.ny) > MAX_ELEMENTS {
            return Err(format!("nx * ny: at most {MAX_ELEMENTS} cells"));
        }
        range(self.volfrac, 0.05, 0.95, "volfrac")?;
        range(self.penal, 1.0, 5.0, "penal")?;
        range(self.rmin, 1.0, 10.0, "rmin")?;
        range(self.nu, 0.0, 0.49, "nu")?;
        range(self.change_tol, 0.0, 1.0, "change_tol")?;
        range(self.cg_tol, 1e-12, 1e-1, "cg_tol")?;
        range(self.beta_final, 0.0, 64.0, "beta_final")?;
        if self.tip_rows > self.ny {
            return Err("tip_rows: at most ny".into());
        }
        if (self.build.along_y() && self.mirror_y) || (self.build.along_x() && self.mirror_x) {
            return Err("build: a symmetry plane across the build direction cannot be printed (the two halves would grow in opposite directions); mirror across it only when the baseplate is on a side edge".into());
        }
        if self.beta_every == 0 {
            return Err("beta_every: expected at least 1".into());
        }
        if !(1..=5000).contains(&self.max_iterations) || !(1..=100_000).contains(&self.cg_max) {
            return Err("max_iterations 1-5000, cg_max 1-100000".into());
        }
        Ok(())
    }

    /// The design rows open in column `i` (all of `ny` without a taper).
    pub fn active_rows(&self, i: usize) -> usize {
        if self.tip_rows == 0 || self.tip_rows >= self.ny {
            return self.ny;
        }
        let rows = self.ny as f64 + (self.tip_rows as f64 - self.ny as f64) * (i as f64 + 0.5) / self.nx as f64;
        (rows.round() as usize).clamp(1, self.ny)
    }

    /// Cells above the tapered design area: void, not design variables.
    pub fn void_cells(&self) -> Vec<usize> {
        let n = self.nx * self.ny;
        let mut kept = vec![false; n];
        for &c in &self.custom.keep {
            if let Some(k) = kept.get_mut(c) {
                *k = true;
            }
        }
        let mut cells: Vec<usize> = (0..self.nx).flat_map(|i| (self.active_rows(i)..self.ny).map(move |j| i * self.ny + j)).collect();
        // A cell both kept and empty stays solid.
        cells.extend(self.custom.void.iter().copied().filter(|&c| c < n && !kept.get(c).copied().unwrap_or(true)));
        cells.sort_unstable();
        cells.dedup();
        cells
    }

    /// Cells the optimiser must keep solid: under the load pad (top two rows), where the weight
    /// bears on the part.
    pub fn passive_cells(&self) -> Vec<usize> {
        let mut cells = match self.load {
            LoadCase::TipPad(pad) => {
                let pad = pad.clamp(1, self.nx);
                let top = self.active_rows(self.nx - 1);
                (self.nx - pad..self.nx).flat_map(|i| (top.saturating_sub(self.pad_rows.max(2))..top).map(move |j| i * self.ny + j)).collect()
            }
            _ => Vec::new(),
        };
        cells.extend(self.custom.keep.iter().copied().filter(|&c| c < self.nx * self.ny));
        cells.sort_unstable();
        cells.dedup();
        cells
    }

    fn nodes_y(&self) -> usize {
        self.ny + 1
    }
    /// Averages `v` (one value per cell) over each cell's mirror images, so an update made from it
    /// is symmetric. Does nothing without a symmetry plane.
    pub fn symmetrise(&self, v: &mut [f64]) {
        if !(self.mirror_x || self.mirror_y) || v.len() != self.nx * self.ny {
            return;
        }
        let (nx, ny) = (self.nx, self.ny);
        let copy = v.to_vec();
        let at = |i: usize, j: usize| copy.get(i * ny + j).copied().unwrap_or(0.0);
        for i in 0..nx {
            for j in 0..ny {
                let (mi, mj) = (nx - 1 - i, ny - 1 - j);
                let mean = match (self.mirror_x, self.mirror_y) {
                    (true, true) => 0.25 * (at(i, j) + at(mi, j) + at(i, mj) + at(mi, mj)),
                    (true, false) => 0.5 * (at(i, j) + at(mi, j)),
                    _ => 0.5 * (at(i, j) + at(i, mj)),
                };
                if let Some(slot) = v.get_mut(i * ny + j) {
                    *slot = mean;
                }
            }
        }
    }

    pub fn ndof(&self) -> usize {
        2 * (self.nx + 1) * (self.ny + 1)
    }
    fn element_dofs(&self, ex: usize, ey: usize) -> [usize; 8] {
        cell_dofs(self.ny, ex, ey)
    }
    /// Fixed DOFs as a mask, and the (unit) load vector.
    pub fn supports_and_load(&self) -> (Vec<bool>, Vec<f64>) {
        let n = self.nodes_y();
        let mut fixed = vec![false; self.ndof()];
        let mut f = vec![0.0; self.ndof()];
        let set = |v: &mut Vec<bool>, d: usize| {
            if let Some(slot) = v.get_mut(d) {
                *slot = true;
            }
        };
        match self.load {
            LoadCase::Cantilever => {
                for j in 0..n {
                    set(&mut fixed, 2 * j);
                    set(&mut fixed, 2 * j + 1);
                }
                if let Some(v) = f.get_mut(2 * (self.nx * n + self.ny / 2) + 1) {
                    *v = -1.0;
                }
            }
            LoadCase::TipPad(pad) => {
                for j in 0..n {
                    set(&mut fixed, 2 * j);
                    set(&mut fixed, 2 * j + 1);
                }
                let pad = pad.clamp(1, self.nx);
                let share = -1.0 / (pad + 1) as f64;
                let top = self.active_rows(self.nx - 1);
                for i in (self.nx - pad)..=self.nx {
                    if let Some(v) = f.get_mut(2 * (i * n + top) + 1) {
                        *v = share;
                    }
                }
            }
            LoadCase::Custom => {
                for &node in &self.custom.fixed_nodes {
                    set(&mut fixed, 2 * node);
                    set(&mut fixed, 2 * node + 1);
                }
                for &(node, fx, fy) in &self.custom.loads {
                    if let Some(v) = f.get_mut(2 * node) {
                        *v += fx;
                    }
                    if let Some(v) = f.get_mut(2 * node + 1) {
                        *v += fy;
                    }
                }
            }
            LoadCase::Mbb => {
                for j in 0..n {
                    set(&mut fixed, 2 * j);
                }
                set(&mut fixed, 2 * (self.nx * n) + 1);
                if let Some(v) = f.get_mut(2 * self.ny + 1) {
                    *v = -1.0;
                }
            }
        }
        (fixed, f)
    }
}

/// Von Mises stress at the centre of every cell for Young's modulus 1, unit thickness and unit
/// cells, from the node movements `u` of [`analyse`] with that modulus. Multiply by
/// (force scale) / (thickness x cell size) for MPa; cells with `solid` false read 0.
pub fn cell_von_mises(p: &Problem, u: &[f64], solid: &[bool]) -> Vec<f64> {
    let c = 1.0 / (1.0 - p.nu * p.nu);
    // B at the centre of the unit square, nodes counter-clockwise from bottom-left (as element_stiffness)
    let (dx, dy) = ([-0.5, 0.5, 0.5, -0.5], [-0.5, -0.5, 0.5, 0.5]);
    let mut out = vec![0.0; p.nx * p.ny];
    for ex in 0..p.nx {
        for ey in 0..p.ny {
            let e = ex * p.ny + ey;
            if !solid.get(e).copied().unwrap_or(false) {
                continue;
            }
            let dofs = cell_dofs(p.ny, ex, ey);
            let (mut exx, mut eyy, mut gxy) = (0.0, 0.0, 0.0);
            for n in 0..4 {
                let ux = dofs.get(2 * n).and_then(|d| u.get(*d)).copied().unwrap_or(0.0);
                let uy = dofs.get(2 * n + 1).and_then(|d| u.get(*d)).copied().unwrap_or(0.0);
                let (bx, by) = (dx.get(n).copied().unwrap_or(0.0), dy.get(n).copied().unwrap_or(0.0));
                exx += bx * ux;
                eyy += by * uy;
                gxy += by * ux + bx * uy;
            }
            let sx = c * (exx + p.nu * eyy);
            let sy = c * (p.nu * exx + eyy);
            let txy = c * (1.0 - p.nu) / 2.0 * gxy;
            if let Some(slot) = out.get_mut(e) {
                *slot = (sx * sx - sx * sy + sy * sy + 3.0 * txy * txy).max(0.0).sqrt();
            }
        }
    }
    out
}

impl Problem {
    /// Cells within two cells of a point load or a point support, where a grid stress grows with
    /// every refinement and means nothing: a node with force, or a held node with no held
    /// neighbour (a held edge or ring is a real support and is not marked).
    pub fn singular_cells(&self) -> Vec<bool> {
        let (fixed, f) = self.supports_and_load();
        let n = self.nodes_y();
        let held = |i: i64, j: i64| -> bool {
            i >= 0 && j >= 0 && i <= self.nx as i64 && j <= self.ny as i64 && {
                let k = 2 * (i as usize * n + j as usize);
                fixed.get(k).copied().unwrap_or(false) || fixed.get(k + 1).copied().unwrap_or(false)
            }
        };
        let mut out = vec![false; self.nx * self.ny];
        for i in 0..=self.nx as i64 {
            for j in 0..=self.ny as i64 {
                let k = 2 * (i as usize * n + j as usize);
                let loaded = f.get(k).copied().unwrap_or(0.0) != 0.0 || f.get(k + 1).copied().unwrap_or(0.0) != 0.0;
                let point_support = held(i, j) && (-1..=1).flat_map(|a| (-1..=1).map(move |b| (a, b))).filter(|&(a, b)| (a, b) != (0, 0) && held(i + a, j + b)).count() == 0;
                if !(loaded || point_support) {
                    continue;
                }
                // cells whose centre is within 2.5 cells of the node
                for ci in (i - 3).max(0)..(i + 3).min(self.nx as i64) {
                    for cj in (j - 3).max(0)..(j + 3).min(self.ny as i64) {
                        let (ddx, ddy) = (ci as f64 + 0.5 - i as f64, cj as f64 + 0.5 - j as f64);
                        if ddx * ddx + ddy * ddy <= 2.5 * 2.5
                            && let Some(slot) = out.get_mut(ci as usize * self.ny + cj as usize)
                        {
                            *slot = true;
                        }
                    }
                }
            }
        }
        out
    }
}

/// How the stiffness system is solved: conjugate gradients with a preconditioner.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Solver {
    /// Diagonal (Jacobi) preconditioner: cheap per step, many steps on fine grids.
    Jacobi,
    /// One geometric multigrid V-cycle per step: a few dozen steps at any grid size.
    Multigrid,
    /// The same multigrid with its V-cycle on the GPU (native builds with the `gpu` feature).
    /// Without the feature, or when no suitable GPU opens, it runs as `Multigrid` on the CPU.
    Gpu,
}

/// Static analysis of one design: displacements and compliance (f . u).
pub struct Analysis {
    pub u: Vec<f64>,
    pub compliance: f64,
    pub cg_iterations: usize,
    /// Why the CG stopped.
    pub stop: Stop,
    /// Multigrid levels used (1 for Jacobi).
    pub levels: usize,
    /// Seconds spent building the preconditioner and in CG (0 without a clock).
    pub setup_s: f64,
    pub solve_s: f64,
}

impl Analysis {
    pub fn converged(&self) -> bool {
        self.stop == Stop::Converged
    }
}

pub fn analyse(p: &Problem, modulus: &[f64], start: Option<Vec<f64>>) -> Analysis {
    analyse_timed(p, modulus, start, &|| 0.0)
}

/// [`analyse`] with a clock (seconds) for the setup/solve split.
pub fn analyse_timed(p: &Problem, modulus: &[f64], start: Option<Vec<f64>>, clock: &dyn Fn() -> f64) -> Analysis {
    let (fixed, f) = p.supports_and_load();
    let system = System { nx: p.nx, ny: p.ny, nu: p.nu, modulus, fixed, load: &f, solver: p.solver, cg_tol: p.cg_tol, cg_max: p.cg_max, coarse_budget: p.coarse_budget };
    solve(&system, start, clock)
}

/// A linear system on the grid: per-cell stiffness factor (E times thickness, or the SIMP
/// modulus), fixed DOFs, and the load vector (DOF order as `mg2d::cell_dofs`).
pub struct System<'a> {
    pub nx: usize,
    pub ny: usize,
    pub nu: f64,
    pub modulus: &'a [f64],
    pub fixed: Vec<bool>,
    pub load: &'a [f64],
    pub solver: Solver,
    pub cg_tol: f64,
    pub cg_max: usize,
    /// As `Problem::coarse_budget`.
    pub coarse_budget: usize,
}

/// Solves K u = f for `system`, warm-started from `start` when it fits.
pub fn solve(s: &System, start: Option<Vec<f64>>, clock: &dyn Fn() -> f64) -> Analysis {
    let t0 = clock();
    let f = s.load;
    let p = s;
    let settings = Settings { coarse_budget: if s.coarse_budget > 0 { s.coarse_budget } else { Settings::default().coarse_budget }, ..Settings::default() };
    #[cfg(feature = "gpu")]
    if p.solver == Solver::Gpu
        && let Some(g) = crate::gpu::solve_shared(s.nx, s.ny, s.nu, s.modulus, &s.fixed, f, start.as_deref(), settings, s.cg_tol, s.cg_max)
    {
        // The GPU judges convergence on the residual before its last update; one matrix product on the
        // CPU checks the u it returns instead (CG does not promise that the last update lowered it).
        let fine = Level { nx: s.nx, ny: s.ny, cells: Cells::Scaled { ke: Box::new(element_stiffness(s.nu)), modulus: s.modulus.to_vec() }, fixed: s.fixed.clone() };
        let mut ku = vec![0.0; f.len()];
        fine.apply(&g.u, &mut ku);
        let free = |v: &mut dyn Iterator<Item = f64>| v.zip(&s.fixed).filter(|(_, fx)| !**fx).map(|(x, _)| x * x).sum::<f64>().sqrt();
        let residual = free(&mut f.iter().zip(&ku).map(|(a, b)| a - b));
        let stop = if residual <= s.cg_tol * free(&mut f.iter().copied()) { Stop::Converged } else { Stop::IterationLimit };
        let t2 = clock();
        let compliance = dot(f, &g.u);
        return Analysis { u: g.u, compliance, cg_iterations: g.iterations, stop, levels: g.levels, setup_s: 0.0, solve_s: t2 - t0 };
    }
    let fine = Level { nx: s.nx, ny: s.ny, cells: Cells::Scaled { ke: Box::new(element_stiffness(s.nu)), modulus: s.modulus.to_vec() }, fixed: s.fixed.clone() };
    let mut u = start.filter(|v| v.len() == f.len()).unwrap_or_else(|| vec![0.0; f.len()]);
    let (cg, levels, t1) = match p.solver {
        Solver::Jacobi => {
            let apply = |x: &[f64], y: &mut [f64]| fine.apply(x, y);
            let inv: Vec<f64> = fine.diagonal().iter().map(|d| 1.0 / d).collect();
            let jacobi = |r: &[f64], z: &mut [f64]| z.iter_mut().zip(r).zip(&inv).for_each(|((z, a), d)| *z = a * d);
            let t1 = clock();
            (pcg(apply, jacobi, f, &mut u, &s.fixed, p.cg_tol, p.cg_max), 1, t1)
        }
        Solver::Multigrid | Solver::Gpu => {
            let h = Hierarchy::new(fine, settings);
            let t1 = clock();
            if let Some(op) = h.fine() {
                let apply = |x: &[f64], y: &mut [f64]| op.apply(x, y);
                let multigrid = |r: &[f64], z: &mut [f64]| z.copy_from_slice(&h.precondition(r));
                (pcg(apply, multigrid, f, &mut u, &s.fixed, p.cg_tol, p.cg_max), h.depth(), t1)
            } else {
                // nothing to solve on (an empty grid): report it as a breakdown, not a success
                (crate::linalg::Cg { iterations: 0, stop: Stop::Breakdown, relative_residual: f64::INFINITY }, 0, t1)
            }
        }
    };
    let t2 = clock();
    let compliance = dot(f, &u);
    Analysis { u, compliance, cg_iterations: cg.iterations, stop: cg.stop, levels, setup_s: t1 - t0, solve_s: t2 - t1 }
}

pub struct Iteration {
    pub compliance: f64,
    pub volume: f64,
    pub change: f64,
    pub cg_iterations: usize,
    /// Why this iteration's stiffness solve stopped.
    pub cg_stop: Stop,
    pub levels: usize,
}

pub struct Outcome {
    pub density: Vec<f64>, // filtered (physical) density per cell, column-major (ex, ey)
    pub history: Vec<Iteration>,
    pub converged: bool,
    pub cancelled: bool,
    /// Seconds per phase over the whole run: preconditioner setup, CG solve, sensitivities,
    /// filter + optimality-criteria update (all 0 without a clock).
    pub phases: Phases,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Phases {
    pub setup_s: f64,
    pub solve_s: f64,
    pub sensitivity_s: f64,
    pub update_s: f64,
}

/// Density filter: a cone of radius `rmin` around each cell, applied as `out = H in / Hs`.
struct Filter {
    nx: usize,
    ny: usize,
    stencil: Vec<(isize, isize, f64)>,
    /// The stencil as (flat index offset, weight) for cells at least `reach` from every edge.
    flat: Vec<(isize, f64)>,
    reach: usize,
    hs: Vec<f64>,
}

impl Filter {
    fn new(nx: usize, ny: usize, r: f64) -> Self {
        let reach = (r.ceil() as usize).saturating_sub(1);
        // The cone's weights, once: (dx, dy, w) for every offset with w > 0.
        let reach_i = reach as isize;
        let mut stencil = Vec::new();
        for dx in -reach_i..=reach_i {
            for dy in -reach_i..=reach_i {
                let w = r - ((dx * dx + dy * dy) as f64).sqrt();
                if w > 0.0 {
                    stencil.push((dx, dy, w));
                }
            }
        }
        let flat = stencil.iter().map(|&(dx, dy, w)| (dx * ny as isize + dy, w)).collect();
        let mut f = Self { nx, ny, stencil, flat, reach, hs: Vec::new() };
        let ones = vec![1.0; nx * ny];
        f.hs = f.weighted(&ones);
        f
    }
    fn weighted(&self, v: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; self.nx * self.ny];
        let (nx, ny) = (self.nx as isize, self.ny as isize);
        let r = self.reach;
        for (i, column) in out.chunks_exact_mut(self.ny.max(1)).enumerate() {
            for (j, o) in column.iter_mut().enumerate() {
                // Interior: every stencil cell exists, so no edge tests (most of the grid).
                if i >= r && i + r < self.nx && j >= r && j + r < self.ny {
                    let base = (i * self.ny + j) as isize;
                    *o = self.flat.iter().map(|&(off, w)| w * v.get((base + off) as usize).copied().unwrap_or(0.0)).sum();
                    continue;
                }
                let (i, j) = (i as isize, j as isize);
                let mut s = 0.0;
                for (dx, dy, w) in &self.stencil {
                    let (k, l) = (i + dx, j + dy);
                    if k >= 0 && k < nx && l >= 0 && l < ny {
                        s += w * v.get((k * ny + l) as usize).copied().unwrap_or(0.0);
                    }
                }
                *o = s;
            }
        }
        out
    }
    /// Filtered densities: H x / Hs.
    fn forward(&self, x: &[f64]) -> Vec<f64> {
        self.weighted(x).iter().zip(&self.hs).map(|(a, h)| a / h.max(f64::MIN_POSITIVE)).collect()
    }
    /// The chain rule through the filter: H (g / Hs). H is symmetric.
    fn backward(&self, g: &[f64]) -> Vec<f64> {
        let scaled: Vec<f64> = g.iter().zip(&self.hs).map(|(a, h)| a / h.max(f64::MIN_POSITIVE)).collect();
        self.weighted(&scaled)
    }
}

/// Runs SIMP. `step` is called after every iteration (iteration index, compliance) and returns
/// false to stop (cancel).
pub fn optimise(p: &Problem, step: impl FnMut(usize, &Iteration) -> bool) -> Outcome {
    optimise_timed(p, &|| 0.0, step)
}

/// Smoothed Heaviside about 0.5 (sharpness `beta`): value and slope.
fn project(v: f64, beta: f64) -> (f64, f64) {
    let eta = 0.5;
    let norm = (beta * eta).tanh() + (beta * (1.0 - eta)).tanh();
    // At beta 64 the slope of a cell far from 0.5 rounds to 0, so its x drifts by the move limit; that is
    // harmless (projected it stays 0 or 1). An exact sech² slope was tried (22 Nov): worse designs.
    let th = (beta * (v - eta)).tanh();
    (((beta * eta).tanh() + th) / norm, beta * (1.0 - th * th) / norm)
}

const E0: f64 = 1.0;
const EMIN: f64 = 1e-9;

/// The fixed parts of SIMP's way from design variables x to stiffness: density filter, projection,
/// void and passive cells, and the layer filter of a build direction. The optimiser and the gradient
/// audit (tests) both go through [`Pipeline::evaluate`].
struct Pipeline {
    ke: [[f64; 8]; 8],
    filter: Filter,
    passive: Vec<usize>,
    void: Vec<usize>,
    am: Option<Overhang>,
    /// Void or passive cells: volume and sensitivities by the general path.
    general: bool,
}

/// One design evaluated: its analysis, the compliance gradient with respect to x (filtered back and
/// symmetrised), and the volume gradient when it is not the linear shortcut (else empty).
struct Evaluation {
    pub analysis: Analysis,
    pub dc: Vec<f64>,
    pub dv: Vec<f64>,
}

impl Pipeline {
    fn new(p: &Problem) -> Pipeline {
        let n = p.nx * p.ny;
        let passive = p.passive_cells();
        let void = p.void_cells();
        // volume and sensitivities by the general path, not the linear shortcut: the shortcut counts passive
        // cells at their filtered density, while stiffness and the reported volume take them as 1
        let general = !void.is_empty() || !passive.is_empty();
        // Printing limit: the layer filter after projection and overrides (void and passive cells are
        // forced inside its sweep too, so a passive pad carries what grows from it).
        let am = (p.build != Build::None).then(|| {
            let mut kind = vec![Kind::Free; n];
            for &i in &void {
                if let Some(k) = kind.get_mut(i) {
                    *k = Kind::Void;
                }
            }
            for &i in &passive {
                if let Some(k) = kind.get_mut(i) {
                    *k = Kind::Passive;
                }
            }
            Overhang::new(p.nx, p.ny, p.build, kind)
        });
        Pipeline { ke: element_stiffness(p.nu), filter: Filter::new(p.nx, p.ny, p.rmin), passive, void, am, general }
    }

    /// The design the cells really hold: projected when beta is on, void and passive cells overridden.
    fn physical(&self, phys: &[f64], beta: f64) -> Vec<f64> {
        let mut d: Vec<f64> = if beta > 0.0 { phys.iter().map(|v| project(*v, beta).0).collect() } else { phys.to_vec() };
        for &i in &self.void {
            if let Some(v) = d.get_mut(i) {
                *v = 0.0;
            }
        }
        for &i in &self.passive {
            if let Some(v) = d.get_mut(i) {
                *v = 1.0;
            }
        }
        d
    }

    /// What gets printed: the physical design, then the layer filter when a build direction is set.
    fn printed(&self, phys: &[f64], beta: f64) -> Vec<f64> {
        let d = self.physical(phys, beta);
        match &self.am {
            Some(a) => a.forward(&d),
            None => d,
        }
    }

    /// Compliance and gradients of the design whose filtered field is `phys`, at penalty `penal` and
    /// projection sharpness `beta` (0 = off). `start` warm-starts the solve.
    #[allow(clippy::too_many_arguments)]
    fn evaluate(&self, p: &Problem, phys: &[f64], penal: f64, beta: f64, start: Option<Vec<f64>>, clock: &dyn Fn() -> f64, phases: &mut Phases) -> Evaluation {
        let n = p.nx * p.ny;
        let (filter, void, passive, am, ke) = (&self.filter, &self.void, &self.passive, &self.am, &self.ke);
        let mut rho: Vec<f64>;
        let sharp = beta > 0.0 || self.general || am.is_some();
        let (mut drho, dv_it): (Vec<f64>, Vec<f64>);
        if beta > 0.0 {
            let pr: Vec<(f64, f64)> = phys.iter().map(|v| project(*v, beta)).collect();
            rho = pr.iter().map(|a| a.0).collect();
            drho = pr.iter().map(|a| a.1).collect();
        } else {
            rho = phys.to_vec();
            drho = vec![1.0; n];
        }
        for &i in void {
            if let Some(v) = rho.get_mut(i) {
                *v = 0.0;
            }
            if let Some(v) = drho.get_mut(i) {
                *v = 0.0;
            }
        }
        for &i in passive {
            if let Some(v) = rho.get_mut(i) {
                *v = 1.0;
            }
            if let Some(v) = drho.get_mut(i) {
                *v = 0.0;
            }
        }
        // the printed density: the design after the layer filter (the same cells without a build direction)
        let printed_rho: Vec<f64> = match am {
            Some(a) => a.forward(&rho),
            None => Vec::new(),
        };
        dv_it = if let Some(a) = am {
            // volume sensitivity through the layer filter: its adjoint applied to ones
            let through = a.backward(&rho, &printed_rho, &vec![1.0; n]);
            let mut d = filter.backward(&through.iter().zip(&drho).map(|(g, r)| g * r).collect::<Vec<f64>>());
            p.symmetrise(&mut d);
            d
        } else if sharp {
            let mut d = filter.backward(&drho);
            p.symmetrise(&mut d);
            d
        } else {
            Vec::new()
        };
        let stiff: &[f64] = if am.is_some() { &printed_rho } else { &rho };
        let mut modulus: Vec<f64> = stiff.iter().map(|d| EMIN + d.powf(penal) * (E0 - EMIN)).collect();
        // A large void area at 1e-9 makes the solve very ill-conditioned (minutes per design);
        // a stiffer void, still a million times softer than the part, solves in a few steps.
        for &i in void {
            if let Some(m) = modulus.get_mut(i) {
                *m = 1e-6;
            }
        }
        let a = analyse_timed(p, &modulus, start, clock);
        phases.setup_s += a.setup_s;
        phases.solve_s += a.solve_s;
        let ts = clock();
        // Element strain energy for E = 1, then the compliance sensitivity.
        let mut dc = vec![0.0; n];
        let mut e = 0;
        for ex in 0..p.nx {
            for ey in 0..p.ny {
                let dofs = p.element_dofs(ex, ey);
                let ue: Vec<f64> = dofs.iter().map(|d| a.u.get(*d).copied().unwrap_or(0.0)).collect();
                let mut ce = 0.0;
                for (row, ui) in ke.iter().zip(&ue) {
                    ce += ui * row.iter().zip(&ue).map(|(k, uj)| k * uj).sum::<f64>();
                }
                let d = stiff.get(e).copied().unwrap_or(0.0);
                // with a build direction the slope is taken with respect to the printed density; the layer
                // filter's adjoint and the projection slope follow below
                let slope = if am.is_some() { 1.0 } else { drho.get(e).copied().unwrap_or(1.0) };
                if let Some(slot) = dc.get_mut(e) {
                    *slot = -penal * d.powf(penal - 1.0) * (E0 - EMIN) * ce * slope;
                }
                e += 1;
            }
        }
        if let Some(a) = am {
            dc = a.backward(&rho, &printed_rho, &dc).iter().zip(&drho).map(|(g, r)| g * r).collect();
        }
        let tu = clock();
        phases.sensitivity_s += tu - ts;
        let mut dc = filter.backward(&dc);
        // symmetric sensitivities and volume weights give a symmetric update of a symmetric design
        p.symmetrise(&mut dc);
        Evaluation { analysis: a, dc, dv: dv_it }
    }
}

/// [`optimise`] with a clock (seconds) for the phase split in `Outcome::phases`.
pub fn optimise_timed(p: &Problem, clock: &dyn Fn() -> f64, mut step: impl FnMut(usize, &Iteration) -> bool) -> Outcome {
    let mut phases = Phases::default();
    let n = p.nx * p.ny;
    let pipe = Pipeline::new(p);
    let (filter, passive, void, am, general) = (&pipe.filter, &pipe.passive, &pipe.void, &pipe.am, pipe.general);
    let n_active = n - void.len();
    let mut x = vec![p.volfrac; n];
    for &i in void {
        if let Some(v) = x.get_mut(i) {
            *v = 0.0;
        }
    }
    for &i in passive {
        if let Some(v) = x.get_mut(i) {
            *v = 1.0;
        }
    }
    let mut phys = filter.forward(&x);
    let mut u: Option<Vec<f64>> = None;
    let mut history = Vec::new();
    let mut converged = false;
    let mut cancelled = false;
    let mut dv = filter.backward(&vec![1.0; n]);
    p.symmetrise(&mut dv);
    // With void or passive cells the filtered volume of the free cells is still linear in x
    // while there is no projection: sum over free cells of (H x)_i / Hs_i plus the passive count.
    let mut free = vec![1.0; n];
    for &i in void.iter().chain(passive) {
        if let Some(v) = free.get_mut(i) {
            *v = 0.0;
        }
    }
    let dv_free = if general {
        let mut d = filter.backward(&free);
        p.symmetrise(&mut d);
        d
    } else {
        Vec::new()
    };
    let n_passive = passive.len() as f64;
    // The volume multiplier of the last iteration: the next bisection starts around it.
    let mut lam_prev: Option<f64> = None;
    let printed = |phys: &[f64], beta: f64| pipe.printed(phys, beta);
    let mut beta = 0.0;
    for it in 0..p.max_iterations {
        // With projection on: the penalty ramps 1 -> p.penal over the first third of the iterations (at most 100)
        // (a convex start that connects a slender design end to end), then beta doubles.
        let penal_ramp = (p.max_iterations / 3).clamp(10, 100);
        let penal = if p.beta_final > 0.0 { (1.0 + (p.penal - 1.0) * it as f64 / penal_ramp as f64).min(p.penal) } else { p.penal };
        beta = if p.beta_final > 0.0 && it >= penal_ramp { (2f64.powi(((it - penal_ramp) / p.beta_every) as i32)).min(p.beta_final) } else { 0.0 };
        let sharp = beta > 0.0 || general || am.is_some();
        let Evaluation { analysis: a, dc, dv: dv_it } = pipe.evaluate(p, &phys, penal, beta, u.take(), clock, &mut phases);
        let tu = clock();
        // Optimality criteria with bisection on the volume multiplier.
        let mv = 0.2;
        let target = p.volfrac * n_active as f64;
        // The design for multiplier `lmid` written to `xnew`, and its volume.
        let design_at = |lmid: f64, xnew: &mut Vec<f64>| -> f64 {
            for i in 0..n {
                let xi = x.get(i).copied().unwrap_or(0.0);
                let dvi = if sharp { dv_it.get(i).copied().unwrap_or(1.0) } else { dv.get(i).copied().unwrap_or(1.0) };
                let ratio = (-dc.get(i).copied().unwrap_or(0.0) / (dvi.max(1e-12) * lmid)).max(0.0);
                let v = (xi * ratio.sqrt()).clamp((xi - mv).max(0.0), (xi + mv).min(1.0));
                if let Some(slot) = xnew.get_mut(i) {
                    *slot = if v.is_finite() { v } else { xi };
                }
            }
            for &i in void {
                if let Some(slot) = xnew.get_mut(i) {
                    *slot = 0.0;
                }
            }
            for &i in passive {
                if let Some(slot) = xnew.get_mut(i) {
                    *slot = 1.0;
                }
            }
            if beta > 0.0 || am.is_some() {
                // Projected, or through the layer filter: not linear in x, one filter pass per trial.
                let f = printed(&filter.forward(xnew), beta);
                f.iter().sum::<f64>()
            } else if general {
                // Linear: the free cells' filtered volume is x . dv_free.
                dot(xnew, &dv_free) + n_passive
            } else {
                // The filtered volume is linear in x: sum_i (H x)_i / Hs_i = x . dv, with dv the
                // filter's backward image of ones. No filter pass needed per bisection step.
                dot(xnew, &dv)
            }
        };
        let mut xnew = x.clone();
        // Bracket: around last iteration's multiplier when there is one (it moves little), widened
        // until the volume crosses the target; else the full range.
        let (mut l1, mut l2) = match lam_prev {
            Some(l) if l.is_finite() && l > 0.0 => (l / 2.0, l * 2.0),
            _ => (0.0, 1e9),
        };
        if l1 > 0.0 {
            let mut k = 0;
            while design_at(l1, &mut xnew) <= target && k < 20 {
                l1 /= 4.0;
                k += 1;
            }
            if k == 20 {
                l1 = 0.0;
            }
            let mut k = 0;
            while design_at(l2, &mut xnew) > target && k < 20 {
                l2 *= 4.0;
                k += 1;
            }
        }
        for _ in 0..200 {
            if (l2 - l1) / (l1 + l2).max(f64::MIN_POSITIVE) <= 1e-4 {
                break;
            }
            let lmid = 0.5 * (l1 + l2);
            if design_at(lmid, &mut xnew) > target { l1 = lmid } else { l2 = lmid }
        }
        let lam = 0.5 * (l1 + l2);
        design_at(lam, &mut xnew);
        lam_prev = Some(lam);
        let change = x.iter().zip(&xnew).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        x = xnew;
        phys = filter.forward(&x);
        phases.update_s += clock() - tu;
        let iteration = Iteration {
            compliance: a.compliance,
            volume: printed(&phys, beta).iter().sum::<f64>() / n_active as f64,
            change,
            cg_iterations: a.cg_iterations,
            cg_stop: a.stop,
            levels: a.levels,
        };
        u = Some(a.u);
        let go_on = step(it, &iteration);
        history.push(iteration);
        if change < p.change_tol && (p.beta_final == 0.0 || beta >= p.beta_final) {
            converged = true;
            break;
        }
        if !go_on {
            cancelled = true;
            break;
        }
    }
    let density = printed(&phys, beta);
    Outcome { density, history, converged, cancelled, phases }
}

/// Profiling aid for the benchmark: runs one part of a design iteration `repeat` times on a
/// mid-way design (density alternating 1 and 0.2), so its fuel can be measured on its own.
pub fn profile_part(p: &Problem, part: &str, repeat: usize) -> Result<serde_json::Value, String> {
    let n = p.nx * p.ny;
    let modulus: Vec<f64> = (0..n).map(|i| if i % 3 == 0 { 0.2f64.powf(p.penal) } else { 1.0 }).collect();
    let (fixed, f) = p.supports_and_load();
    let fine = || Level { nx: p.nx, ny: p.ny, cells: Cells::Scaled { ke: Box::new(element_stiffness(p.nu)), modulus: modulus.clone() }, fixed: fixed.clone() };
    let mut checksum = 0.0;
    match part {
        "apply" => {
            let level = fine();
            let mut y = vec![0.0; f.len()];
            let mut u = f.clone();
            for _ in 0..repeat {
                level.apply(&u, &mut y);
                std::mem::swap(&mut u, &mut y);
            }
            checksum = dot(&u, &u);
        }
        "setup" => {
            for _ in 0..repeat {
                checksum += Hierarchy::new(fine(), Settings::default()).depth() as f64;
            }
        }
        "vcycle" => {
            let h = Hierarchy::new(fine(), Settings::default());
            let mut r = f.clone();
            for _ in 0..repeat {
                r = h.precondition(&r);
            }
            checksum = dot(&r, &r);
        }
        "filter" => {
            let filter = Filter::new(p.nx, p.ny, p.rmin);
            let mut x = vec![p.volfrac; n];
            for _ in 0..repeat {
                x = filter.forward(&x);
            }
            checksum = x.iter().sum();
        }
        _ => return Err("expected apply, setup, vcycle or filter".into()),
    }
    Ok(serde_json::json!({ "part": part, "repeat": repeat, "cells": n, "checksum": checksum }))
}

/// A small picture of a density field: one character per block of cells, darker = more material.
pub fn ascii(density: &[f64], nx: usize, ny: usize, max_cols: usize) -> Vec<String> {
    let step = nx.div_ceil(max_cols.max(1)).max(1);
    let ystep = (step * 2).max(1); // characters are about twice as tall as wide
    let shades = [' ', '.', ':', '+', '#', '@'];
    let mut rows = Vec::new();
    let mut j = ny;
    while j > 0 {
        let j0 = j.saturating_sub(ystep);
        let mut line = String::new();
        let mut i = 0;
        while i < nx {
            let (mut s, mut c) = (0.0, 0usize);
            for a in i..(i + step).min(nx) {
                for b in j0..j {
                    s += density.get(a * ny + b).copied().unwrap_or(0.0);
                    c += 1;
                }
            }
            let v = if c == 0 { 0.0 } else { s / c as f64 };
            let k = ((v * (shades.len() - 1) as f64).round() as usize).min(shades.len() - 1);
            line.push(shades.get(k).copied().unwrap_or(' '));
            i += step;
        }
        rows.push(line);
        j = j0;
    }
    rows
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::indexing_slicing)]
    use super::*;
    use crate::overhang::{Kind, Overhang};

    fn beam(nx: usize, ny: usize) -> Problem {
        Problem {
            nx,
            ny,
            volfrac: 0.5,
            penal: 3.0,
            rmin: 1.5,
            nu: 0.3,
            load: LoadCase::Cantilever,
            max_iterations: 60,
            change_tol: 0.01,
            cg_tol: 1e-8,
            cg_max: 20_000,
            solver: Solver::Multigrid,
            beta_final: 0.0,
            beta_every: 30,
            tip_rows: 0,
            coarse_budget: 0,
            pad_rows: 0,
            custom: Custom::default(),
            mirror_x: false,
            mirror_y: false,
            build: Build::None,
        }
    }

    #[test]
    fn element_stiffness_is_symmetric_with_three_rigid_body_modes() {
        let k = element_stiffness(0.3);
        for (i, row) in k.iter().enumerate() {
            for (j, v) in row.iter().enumerate() {
                assert!((v - k[j][i]).abs() < 1e-12);
            }
        }
        // Translations in x and y and a small rotation give no forces.
        let tx = [1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0];
        let ty = [0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0];
        let rot = [0.0, 0.0, 0.0, 1.0, -1.0, 1.0, -1.0, 0.0]; // (x, y) -> (-y, x)
        for mode in [tx, ty, rot] {
            for row in &k {
                assert!(row.iter().zip(mode).map(|(a, b)| a * b).sum::<f64>().abs() < 1e-12);
            }
        }
    }

    /// A solid cantilever (length 100, depth 10, unit thickness, E = 1, unit tip load) against
    /// beam theory with shear: d = F L^3 / (3 E I) + F L / (k G A). Bilinear quads are a little
    /// too stiff in bending, so they must come out within a few percent, from below.
    #[test]
    fn solid_cantilever_matches_beam_theory() {
        let p = beam(100, 10);
        let modulus = vec![1.0; p.nx * p.ny];
        let a = analyse(&p, &modulus, None);
        assert!(a.converged());
        let (l, h, nu): (f64, f64, f64) = (100.0, 10.0, 0.3);
        let i = h.powi(3) / 12.0;
        let g = 1.0 / (2.0 * (1.0 + nu));
        let expected = l.powi(3) / (3.0 * i) + l / (5.0 / 6.0 * g * h);
        let tip = a.compliance; // unit load: compliance = tip deflection
        let ratio = tip / expected;
        assert!((0.93..=1.01).contains(&ratio), "tip {tip}, theory {expected}, ratio {ratio}");
    }

    /// Nearly incompressible (nu 0.49) with SIMP-like contrast (solid 1, void 1e-9): the multigrid
    /// smoother must stay damped on every level, so multigrid CG converges and beats plain Jacobi CG.
    #[test]
    fn multigrid_converges_at_high_poisson_ratio_and_contrast() {
        let mut p = Problem { nu: 0.49, cg_max: 3000, ..beam(64, 32) };
        // A checkerboard (cells touching only at corners): the fixed damping 0.6 needed 1376 multigrid steps
        // here, more than plain Jacobi's 1087; per-level damping needs about 250.
        let ny = p.ny;
        let modulus: Vec<f64> = (0..p.nx * p.ny).map(|i| if (i / ny + i % ny) % 2 == 0 { 1.0 } else { 1e-9 }).collect();
        p.solver = Solver::Jacobi;
        let jacobi = analyse(&p, &modulus, None);
        p.solver = Solver::Multigrid;
        let mg = analyse(&p, &modulus, None);
        assert!(mg.converged(), "multigrid: {} iterations, not converged", mg.cg_iterations);
        assert!(jacobi.converged() && mg.cg_iterations * 3 < jacobi.cg_iterations, "multigrid {} vs Jacobi {} iterations", mg.cg_iterations, jacobi.cg_iterations);
        assert!((mg.compliance / jacobi.compliance - 1.0).abs() < 1e-4);
    }

    /// SIMP-like contrast for the contract tests: solid 1, void 1e-9, in a pattern of solid
    /// bars and holes that scales with the grid (the same shape at every size).
    fn holed(nx: usize, ny: usize) -> Vec<f64> {
        (0..nx * ny)
            .map(|i| {
                let (x, y) = ((i / ny) as f64 / nx as f64, (i % ny) as f64 / ny as f64);
                let hole = ((x * 8.0).fract() - 0.5).abs() < 0.3 && ((y * 4.0).fract() - 0.5).abs() < 0.3;
                if hole { 1e-9 } else { 1.0 }
            })
            .collect()
    }

    /// Contract: the preconditioner only changes how many steps CG takes, never the answer. Multigrid
    /// and plain Jacobi at a tight tolerance must give the same displacements, on a solid and on a
    /// holed (high-contrast) design.
    #[test]
    fn the_answer_does_not_depend_on_the_preconditioner() {
        for holes in [false, true] {
            let mut p = Problem { cg_tol: 1e-11, cg_max: 20_000, ..beam(48, 24) };
            let modulus = if holes { holed(p.nx, p.ny) } else { vec![1.0; p.nx * p.ny] };
            p.solver = Solver::Jacobi;
            let jacobi = analyse(&p, &modulus, None);
            p.solver = Solver::Multigrid;
            let mg = analyse(&p, &modulus, None);
            assert!(jacobi.converged() && mg.converged(), "holes {holes}: jacobi {:?}, multigrid {:?}", jacobi.stop, mg.stop);
            let scale = jacobi.u.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            let diff = jacobi.u.iter().zip(&mg.u).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
            assert!(diff <= 1e-7 * scale, "holes {holes}: max difference {diff:e} of {scale:e}");
        }
    }

    /// Contract: multigrid CG steps stay flat as the grid is refined (the point of multigrid; Jacobi
    /// grows about linearly with the cells across). Same shape at every size, max over min steps at most
    /// 1.5. The smallest grid is left out: it fits the coarsest-level direct solve (1 step), which would
    /// make the ratio look worse for a reason that says nothing about the cycle.
    #[test]
    fn multigrid_steps_stay_flat_over_a_grid_ladder() {
        for holes in [false, true] {
            let steps: Vec<usize> = [32, 64, 128, 256]
                .iter()
                .map(|&nx| {
                    let p = Problem { solver: Solver::Multigrid, cg_tol: 1e-8, ..beam(nx, nx / 2) };
                    let modulus = if holes { holed(p.nx, p.ny) } else { vec![1.0; p.nx * p.ny] };
                    let a = analyse(&p, &modulus, None);
                    assert!(a.converged(), "{nx}: {:?}", a.stop);
                    a.cg_iterations
                })
                .collect();
            eprintln!("holes {holes}: multigrid CG steps over the ladder {steps:?}");
            let ladder = &steps[1..];
            let (lo, hi) = (ladder.iter().min().unwrap(), ladder.iter().max().unwrap());
            assert!(*hi as f64 <= 1.5 * *lo as f64, "holes {holes}: steps {steps:?}");
        }
    }

    /// Compliance, printed volume and their gradients with respect to x, through the optimiser's own
    /// pipeline (filter, projection, layer filter, solve, adjoint).
    fn evaluate_at(p: &Problem, x: &[f64], penal: f64, beta: f64) -> (f64, f64, Vec<f64>, Vec<f64>) {
        let pipe = Pipeline::new(p);
        let phys = pipe.filter.forward(x);
        let ev = pipe.evaluate(p, &phys, penal, beta, None, &|| 0.0, &mut Phases::default());
        let volume = pipe.printed(&phys, beta).iter().sum::<f64>();
        (ev.analysis.compliance, volume, ev.dc, ev.dv)
    }

    /// Gradient audit: the compliance gradient (and the volume gradient where the optimiser does not use
    /// the linear shortcut) against central finite differences through the same pipeline, on a grey
    /// design, for the plain density filter, with projection, and through the layer filter of a build
    /// direction. Cells are picked across the grid, near the support and the load too. Bound-aware: the
    /// design stays inside 0.2..0.8, so a step of 1e-5 never crosses 0 or 1.
    /// Not proven here: the gradient at x = 0 or 1, the void-cell modulus override (not differentiable
    /// on purpose), or that OC's move limits use it well.
    #[test]
    fn the_gradient_matches_finite_differences() {
        let (nx, ny) = (24, 12);
        let x0: Vec<f64> = (0..nx * ny).map(|i| 0.5 + 0.3 * ((i * 7919 % 101) as f64 / 100.0 - 0.5)).collect();
        let cells = [0, ny / 2, 5 * ny + 3, 11 * ny + 6, 17 * ny + 1, (nx - 1) * ny + ny / 2, (nx - 2) * ny + 2];
        for (name, beta, build) in [("plain", 0.0, Build::None), ("projected", 4.0, Build::None), ("build up", 0.0, Build::Up), ("build left", 2.0, Build::Left)] {
            let p = Problem { cg_tol: 1e-13, cg_max: 20_000, build, ..beam(nx, ny) };
            let (_, _, dc, dv) = evaluate_at(&p, &x0, 3.0, beta);
            let scale = dc.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            for &e in &cells {
                let h = 1e-5;
                let at = |d: f64| {
                    let mut x = x0.clone();
                    x[e] += d;
                    evaluate_at(&p, &x, 3.0, beta)
                };
                let (cp, vp, _, _) = at(h);
                let (cm, vm, _, _) = at(-h);
                let fd = (cp - cm) / (2.0 * h);
                assert!((fd - dc[e]).abs() <= 1e-4 * dc[e].abs() + 1e-6 * scale, "{name}: cell {e}: adjoint {:.6e}, finite difference {fd:.6e}", dc[e]);
                if !dv.is_empty() {
                    let fdv = (vp - vm) / (2.0 * h);
                    assert!((fdv - dv[e]).abs() <= 1e-5 * dv[e].abs().max(1e-3), "{name}: cell {e}: volume gradient {:.6e}, finite difference {fdv:.6e}", dv[e]);
                }
            }
        }
    }

    #[test]
    fn simp_lowers_compliance_and_keeps_the_volume() {
        let p = Problem { max_iterations: 40, ..beam(40, 20) };
        let out = optimise(&p, |_, _| true);
        let first = out.history.first().unwrap().compliance;
        let last = out.history.last().unwrap().compliance;
        assert!(last < first, "{first} -> {last}");
        let vol = out.history.last().unwrap().volume;
        assert!((vol - 0.5).abs() < 0.01, "volume {vol}");
        assert!(out.history.iter().all(|i| i.cg_stop == Stop::Converged));
    }

    #[test]
    fn tapered_design_area_keeps_cells_above_the_taper_void_and_the_pad_solid() {
        let p = Problem { load: LoadCase::TipPad(4), tip_rows: 6, beta_final: 4.0, beta_every: 10, max_iterations: 30, volfrac: 0.4, ..beam(40, 12) };
        assert!(p.check().is_ok());
        assert_eq!(p.active_rows(0), 12);
        assert_eq!(p.active_rows(39), 6);
        let out = optimise(&p, |_, _| true);
        for i in 0..p.nx {
            for j in p.active_rows(i)..p.ny {
                assert_eq!(out.density[i * p.ny + j], 0.0, "cell ({i},{j}) above the taper");
            }
        }
        for &c in &p.passive_cells() {
            assert_eq!(out.density[c], 1.0);
        }
        assert!(out.history.last().unwrap().compliance.is_finite());
        // the reported volume is that of the returned design (void cells at 0), and on target
        let vol = out.history.last().unwrap().volume;
        let active = p.nx * p.ny - p.void_cells().len();
        assert!((vol - out.density.iter().sum::<f64>() / active as f64).abs() < 1e-12, "reported {vol}");
        assert!((vol - 0.4).abs() < 0.01, "volume of the active area {vol}");
    }

    #[test]
    fn load_pad_is_as_thick_as_asked() {
        let p = Problem { load: LoadCase::TipPad(4), pad_rows: 3, ..beam(40, 12) };
        assert_eq!(p.passive_cells().len(), 4 * 3);
        let q = Problem { load: LoadCase::TipPad(4), ..beam(40, 12) };
        assert_eq!(q.passive_cells().len(), 4 * 2, "default is two rows");
    }

    #[test]
    fn cell_stress_matches_beam_theory() {
        // full cantilever, L/h = 5, unit load at the tip: bending stress M y / I at mid-span
        let p = Problem { cg_tol: 1e-10, ..beam(80, 16) };
        let a = analyse(&p, &vec![1.0; 80 * 16], None);
        let vm = cell_von_mises(&p, &a.u, &vec![true; 80 * 16]);
        let expected = 40.0 * 7.5 * 12.0 / 16f64.powi(3); // outer cell centre, y = 7.5 from the axis
        let got = vm[40 * 16 + 15];
        assert!((got / expected - 1.0).abs() < 0.03, "{got} vs {expected}");
        let near = p.singular_cells();
        assert!(near[79 * 16 + 8], "the load point is marked");
        assert!(!near[0], "a held edge is a real support, not a point");
        assert!(!near[40 * 16 + 15]);
    }

    #[test]
    fn symmetry_planes_hold_under_an_unsymmetric_load() {
        // the cantilever is loaded at the right only: a left-right plane forces a mirrored design anyway
        for (mx, my) in [(true, false), (false, true), (true, true)] {
            let p = Problem { max_iterations: 15, mirror_x: mx, mirror_y: my, ..beam(32, 16) };
            let d = optimise(&p, |_, _| true).density;
            for i in 0..32 {
                for j in 0..16 {
                    let v = d[i * 16 + j];
                    if mx {
                        assert!((v - d[(31 - i) * 16 + j]).abs() < 1e-9, "left-right at {i},{j}");
                    }
                    if my {
                        assert!((v - d[i * 16 + 15 - j]).abs() < 1e-9, "top-bottom at {i},{j}");
                    }
                }
            }
        }
    }

    #[test]
    fn mbb_beam_runs() {
        let p = Problem { load: LoadCase::Mbb, max_iterations: 20, ..beam(60, 20) };
        let out = optimise(&p, |_, _| true);
        assert!(out.history.last().unwrap().compliance.is_finite());
        assert_eq!(ascii(&out.density, 60, 20, 30).len(), 5);
    }

    #[test]
    fn custom_setup_matches_the_built_in_cantilever() {
        let a = beam(40, 20);
        let n = a.ny + 1;
        let custom = Custom { fixed_nodes: (0..n).collect(), loads: vec![(a.nx * n + a.ny / 2, 0.0, -1.0)], ..Default::default() };
        let b = Problem { load: LoadCase::Custom, custom, ..beam(40, 20) };
        let m = vec![1.0; 40 * 20];
        let (ca, cb) = (analyse(&a, &m, None).compliance, analyse(&b, &m, None).compliance);
        assert!(ca > 0.0 && (ca - cb).abs() <= 1e-9 * ca, "{ca} vs {cb}");
    }

    #[test]
    fn custom_keep_and_void_cells_hold() {
        let keep: Vec<usize> = (0..20).map(|j| 10 * 20 + j).collect();
        // The last one is also kept, so it stays solid.
        let void = vec![30 * 20 + 5, 30 * 20 + 6, 10 * 20 + 3];
        let p = Problem { custom: Custom { keep: keep.clone(), void: void.clone(), ..Default::default() }, max_iterations: 20, ..beam(40, 20) };
        let out = optimise(&p, |_, _| true);
        for &c in &keep {
            assert_eq!(out.density[c], 1.0, "kept cell {c}");
        }
        assert_eq!(out.density[void[0]], 0.0);
        assert_eq!(out.density[void[1]], 0.0);
    }

    #[test]
    fn every_build_direction_gives_a_self_supporting_design() {
        let free = Problem { max_iterations: 50, volfrac: 0.4, ..beam(40, 20) };
        let reference = optimise(&free, |_, _| true);
        let c_free = reference.history.last().unwrap().compliance;
        let loose_free = Overhang::new(40, 20, Build::Up, vec![Kind::Free; 800]).unsupported(&reference.density.iter().map(|&d| d >= 0.5).collect::<Vec<bool>>());
        assert!(loose_free > 10, "the free design has overhangs to remove: {loose_free}");
        for build in [Build::Up, Build::Down, Build::Left, Build::Right] {
            let p = Problem { build, ..free.clone() };
            let o = optimise(&p, |_, _| true);
            let c = o.history.last().unwrap().compliance;
            assert!(o.history.iter().all(|i| i.compliance.is_finite() && i.compliance > 0.0), "{build:?}: compliance must stay positive (a negative stiffness slipped in)");
            let solid: Vec<bool> = o.density.iter().map(|&d| d >= 0.5).collect();
            let loose = Overhang::new(40, 20, build, vec![Kind::Free; 800]).unsupported(&solid);
            assert!(loose <= 2, "{build:?}: {loose} cells still need support");
            // the limit costs stiffness, but not an order of magnitude on this beam
            assert!(c >= c_free * 0.95 && c < c_free * 3.0, "{build:?}: compliance {c} against {c_free} free");
            let volume: f64 = o.density.iter().sum::<f64>() / 800.0;
            assert!((volume - 0.4).abs() < 0.02, "{build:?}: volume {volume}");
        }
    }

    #[test]
    fn build_direction_keeps_a_tapered_design_with_a_solid_pad_standing() {
        // void cells above the taper and a passive pad at the tip take part in the layer sweep
        let p = Problem { load: LoadCase::TipPad(4), tip_rows: 6, beta_final: 4.0, beta_every: 10, max_iterations: 40, volfrac: 0.4, build: Build::Up, ..beam(40, 12) };
        let o = optimise(&p, |_, _| true);
        assert!(o.history.iter().all(|i| i.compliance.is_finite() && i.compliance > 0.0));
        for c in p.void_cells() {
            assert_eq!(o.density.get(c).copied().unwrap_or(1.0), 0.0, "void cell {c}");
        }
        for c in p.passive_cells() {
            assert_eq!(o.density.get(c).copied().unwrap_or(0.0), 1.0, "pad cell {c}");
        }
    }

    #[test]
    fn a_mirror_plane_across_the_build_direction_is_refused() {
        assert!(Problem { build: Build::Up, mirror_y: true, ..beam(20, 10) }.check().is_err());
        assert!(Problem { build: Build::Right, mirror_x: true, ..beam(20, 10) }.check().is_err());
        assert!(Problem { build: Build::Up, mirror_x: true, ..beam(20, 10) }.check().is_ok(), "left-right mirror along an upward build is fine");
        assert!(Problem { build: Build::None, mirror_x: true, mirror_y: true, ..beam(20, 10) }.check().is_ok());
    }

    #[test]
    fn stop_from_the_callback_is_reported() {
        let p = beam(20, 10);
        let out = optimise(&p, |it, _| it < 2);
        assert!(out.cancelled);
        assert_eq!(out.history.len(), 3);
    }

    #[test]
    fn bad_problems_are_refused() {
        for p in [
            Problem { nx: 1, ..beam(10, 10) },
            Problem { nx: 600, ny: 600, ..beam(10, 10) },
            Problem { volfrac: f64::NAN, ..beam(10, 10) },
            Problem { nu: 0.5, ..beam(10, 10) },
            Problem { cg_max: 0, ..beam(10, 10) },
        ] {
            assert!(p.check().is_err());
        }
        assert!(beam(10, 10).check().is_ok());
    }
}
