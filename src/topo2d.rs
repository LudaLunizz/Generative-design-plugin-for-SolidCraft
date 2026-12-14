//! 2D SIMP topology optimisation on a regular grid of square, bilinear plane-stress (Q4) cells.
//!
//! Clean-room implementation (December 2026), written from the published method only: SIMP with a
//! modified interpolation `E = Emin + rho^p (1 - Emin)` (Bendsøe & Sigmund 2003), a cone density filter
//! and the chain rule through it (Bruns & Tortorelli; Andreassen et al. 2011, method only), the
//! tanh form of the smoothed Heaviside projection about 0.5 with beta continuation (Wang, Lazarov &
//! Sigmund 2011), optimality criteria with a move limit and a bisection on the volume multiplier,
//! MMA (`crate::mma`, Svanberg) for the worst-case and the stress goals, and the p-norm stress measure
//! with qp-relaxation and the adaptive scaling to the true peak of Le et al. (2010).
//!
//! Pipeline from design variables `x` to the density the stiffness sees:
//! `x -> density filter -> section average (pattern) -> projection -> void/solid cells -> layer filter`.
//! Every gradient goes back through the same steps in reverse ([`Pipeline::backward`]).
//!
//! Continuation with the projection on (`beta_final > 0`): over the first third of the run (iterations / 3,
//! 10 to 100) the SIMP penalty rises linearly from 1 to `penal` with a plain density filter; then the
//! projection starts at beta 1 and doubles every `beta_every` iterations. Goal lightest keeps its penalty
//! from the start and raises beta by 1 per step after the same first third.
//!
//! The stiffness system is solved by conjugate gradients with a Jacobi or a geometric multigrid
//! preconditioner (`crate::mg2d`), warm-started from the last design's displacements.
#![allow(clippy::indexing_slicing, clippy::needless_range_loop)] // every per-cell and per-DOF vector is sized nx * ny or ndof by construction

use crate::linalg::{Stop, dot, pcg};
use crate::mg2d::{Cells, Hierarchy, Level, Settings, cell_dofs};
use crate::mma::{Constraints, Mma, Terms};
pub use crate::overhang::Build;
use crate::overhang::{Kind, Overhang};

/// Young's modulus of a void cell (relative to solid): keeps K positive definite.
const EMIN: f64 = 1e-9;
/// Optimality-criteria move limit (largest change of a design variable per iteration).
const MOVE: f64 = 0.2;
/// Goal lightest: qp stress relaxation exponent.
const STRESS_Q: f64 = 0.5;
/// Goal lightest: the stress constraint aims this share of the limit (scaled peak / limit <= this).
const STRESS_AIM: f64 = 0.97;
/// Goal lightest: how often the p-norm is rescaled to the true peak.
const RESCALE_EVERY: usize = 10;
/// Goal lightest: damping of the rescaling, Le et al.'s alpha (0.5 in their paper).
const RESCALE_DAMPING: f64 = 0.5;

/// One element's 8x8 stiffness for Young's modulus 1, in DOF order
/// (n0x, n0y, n1x, n1y, n2x, n2y, n3x, n3y) with nodes counter-clockwise from bottom-left.
pub fn element_stiffness(nu: f64) -> [[f64; 8]; 8] {
    // closed form of the unit square (2x2 Gauss is exact here): K = 1/(1-nu^2) * k[pattern]
    let k = [
        0.5 - nu / 6.0,
        0.125 + nu / 8.0,
        -0.25 - nu / 12.0,
        -0.125 + 3.0 * nu / 8.0,
        -0.25 + nu / 12.0,
        -0.125 - nu / 8.0,
        nu / 6.0,
        0.125 - 3.0 * nu / 8.0,
    ];
    const PATTERN: [[usize; 8]; 8] = [
        [0, 1, 2, 3, 4, 5, 6, 7],
        [1, 0, 7, 6, 5, 4, 3, 2],
        [2, 7, 0, 5, 6, 3, 4, 1],
        [3, 6, 5, 0, 7, 2, 1, 4],
        [4, 5, 6, 7, 0, 1, 2, 3],
        [5, 4, 3, 2, 1, 0, 7, 6],
        [6, 3, 4, 1, 2, 7, 0, 5],
        [7, 2, 1, 4, 3, 6, 5, 0],
    ];
    let s = 1.0 / (1.0 - nu * nu);
    PATTERN.map(|row| row.map(|i| k[i] * s))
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
    /// Single held directions (DOF numbers, `2 * node` for x, `2 * node + 1` for y): rollers, held
    /// one way and free to slide the other.
    pub fixed_dofs: Vec<usize>,
    /// (node, force along x, force along y).
    pub loads: Vec<(usize, f64, f64)>,
    /// Further load cases, each acting on its own (the first case is `loads`).
    pub cases: Vec<Vec<(usize, f64, f64)>>,
    pub keep: Vec<usize>,
    pub void: Vec<usize>,
}

/// What the optimiser aims for.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Goal {
    /// The stiffest part at the material share `volfrac`. With several load cases: the sum of their
    /// compliances (`worst` false, optimality criteria), or the worst of them (`worst` true, MMA in
    /// its min-max form).
    Stiffness { worst: bool },
    /// The least material that keeps the stress of every load case under `limit` (von Mises, in the
    /// grid's units: Young's modulus 1, unit thickness and cells, the load as given). One p-norm
    /// of the relaxed cell stresses per load case (exponent `p_norm`, stress relaxation q = 0.5),
    /// scaled each iteration to the true peak (Le et al. 2010), and MMA. Cells next to a point load
    /// or point support are left out ([`Problem::singular_cells`]). `compliance_limits` (grid units, one per
    /// load case, 0 = none) adds a stiffness constraint per load case: a deflection limit, since a load
    /// case's compliance over its total force is its load-weighted deflection.
    Lightest { limit: f64, p_norm: f64, compliance_limits: [f64; MAX_CASES] },
}

impl Default for Goal {
    fn default() -> Self {
        Goal::Stiffness { worst: false }
    }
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
    /// Pattern repetition: the design is made of this many equal sections along the width
    /// (`repeat_x`) and the height (`repeat_y`), all the same shape (1 = no pattern). The cell counts
    /// must divide by them. Kept and empty cells are not repeated: the design cells share one shape.
    /// It works through the density filter (see [`Filter`]), so every gradient carries it.
    pub repeat_x: usize,
    pub repeat_y: usize,
    /// Printing limit: the part grows from a baseplate on one edge and nothing may hang over
    /// (45 degrees), see [`crate::overhang`]. `Build::None` leaves the design free.
    pub build: Build,
    pub goal: Goal,
}

pub const MAX_ELEMENTS: usize = 250_000;
/// Load cases a custom setup may have.
pub const MAX_CASES: usize = 4;

impl Problem {
    pub fn check(&self) -> Result<(), String> {
        let (nx, ny) = (self.nx, self.ny);
        if nx < 2 || ny < 2 {
            return Err("the grid needs at least 2 cells each way".into());
        }
        if nx.saturating_mul(ny) > MAX_ELEMENTS {
            return Err(format!("{nx} x {ny} cells is more than {MAX_ELEMENTS}"));
        }
        if !(self.volfrac > 0.0 && self.volfrac <= 1.0) {
            return Err("the volume fraction must lie in (0, 1]".into());
        }
        if !(self.penal >= 1.0 && self.penal.is_finite()) {
            return Err("the penalty must be a finite number of at least 1".into());
        }
        if !(self.rmin > 0.0 && self.rmin.is_finite() && self.rmin <= 64.0) {
            return Err("the filter radius must lie in (0, 64] cells".into());
        }
        if !(self.nu > -1.0 && self.nu < 0.5) {
            return Err("Poisson's ratio must lie in (-1, 0.5)".into());
        }
        if !(self.cg_tol > 0.0 && self.cg_tol.is_finite()) || self.cg_max == 0 {
            return Err("the solver tolerance must be positive and the step budget at least 1".into());
        }
        if !(self.change_tol >= 0.0 && self.change_tol.is_finite()) {
            return Err("the change tolerance must be a finite number of at least 0".into());
        }
        if !(self.beta_final >= 0.0 && self.beta_final.is_finite()) || (self.beta_final > 0.0 && self.beta_every == 0) {
            return Err("the projection needs a finite final sharpness and beta_every of at least 1".into());
        }
        if self.tip_rows > ny {
            return Err("tip_rows is more than the grid's rows".into());
        }
        if let LoadCase::TipPad(pad) = self.load
            && !(1..=nx).contains(&pad)
        {
            return Err(format!("the load pad must cover 1 to {nx} cells"));
        }
        if self.load_row() < self.pad_rows() {
            return Err("the load pad is thicker than the rows open under it".into());
        }
        if self.repeat_x == 0 || self.repeat_y == 0 || nx % self.repeat_x != 0 || ny % self.repeat_y != 0 {
            return Err("the cell counts must divide by repeat_x and repeat_y (each at least 1)".into());
        }
        let (nodes, cells) = ((nx + 1) * (ny + 1), nx * ny);
        let c = &self.custom;
        if c.keep.iter().chain(&c.void).any(|&e| e >= cells) {
            return Err("a kept or empty cell lies outside the grid".into());
        }
        if self.load == LoadCase::Custom {
            if c.fixed_nodes.iter().any(|&n| n >= nodes) || c.fixed_dofs.iter().any(|&d| d >= 2 * nodes) {
                return Err("a held node lies outside the grid".into());
            }
            if c.fixed_nodes.is_empty() && c.fixed_dofs.is_empty() {
                return Err("the setup holds no node".into());
            }
            if 1 + c.cases.len() > MAX_CASES {
                return Err(format!("at most {MAX_CASES} load cases"));
            }
            for case in std::iter::once(&c.loads).chain(&c.cases) {
                if case.iter().any(|&(n, fx, fy)| n >= nodes || !fx.is_finite() || !fy.is_finite()) {
                    return Err("a load lies outside the grid or is not a finite force".into());
                }
                if case.iter().all(|&(_, fx, fy)| fx == 0.0 && fy == 0.0) {
                    return Err("a load case has no force".into());
                }
            }
        }
        if let Goal::Lightest { limit, p_norm, compliance_limits } = self.goal
            && (!(limit > 0.0 && limit.is_finite())
                || !(1.0..=64.0).contains(&p_norm)
                || compliance_limits.iter().any(|l| !(*l >= 0.0 && l.is_finite())))
        {
            return Err("goal lightest needs a positive stress limit, a p-norm from 1 to 64 and compliance limits of 0 or more".into());
        }
        Ok(())
    }

    /// The design rows open in column `i` (all of `ny` without a taper).
    pub fn active_rows(&self, i: usize) -> usize {
        if self.tip_rows == 0 || self.nx == 0 {
            return self.ny;
        }
        // the straight line from ny at x = 0 to tip_rows at x = nx, read at the column's centre:
        // a cell is open when its centre lies under the line
        let t = (i as f64 + 0.5) / self.nx as f64;
        let line = self.ny as f64 + (self.tip_rows as f64 - self.ny as f64) * t;
        (line.round() as usize).clamp(self.tip_rows.min(self.ny), self.ny)
    }

    /// Cells above the tapered design area: void, not design variables.
    pub fn void_cells(&self) -> Vec<usize> {
        let mut v: Vec<usize> =
            (0..self.nx).flat_map(|i| (self.active_rows(i)..self.ny).map(move |j| (i, j))).map(|(i, j)| i * self.ny + j).collect();
        v.extend(self.custom.void.iter().copied().filter(|&e| e < self.nx * self.ny));
        v.sort_unstable();
        v.dedup();
        v
    }

    /// Cells the optimiser must keep solid: under the load pad (top two rows), where the weight
    /// bears on the part.
    pub fn passive_cells(&self) -> Vec<usize> {
        let mut v: Vec<usize> = self.custom.keep.iter().copied().filter(|&e| e < self.nx * self.ny).collect();
        if let LoadCase::TipPad(pad) = self.load {
            let top = self.load_row();
            for i in self.nx.saturating_sub(pad)..self.nx {
                for j in top.saturating_sub(self.pad_rows())..top {
                    v.push(i * self.ny + j);
                }
            }
        }
        v.sort_unstable();
        v.dedup();
        v
    }

    fn pad_rows(&self) -> usize {
        if self.pad_rows == 0 { 2 } else { self.pad_rows }
    }

    /// The node row the tip pad's load sits on: the top of the open rows at the free end.
    fn load_row(&self) -> usize {
        if self.tip_rows > 0 { self.tip_rows } else { self.ny }
    }

    /// Mirror images of cell `c` (itself first), 1, 2 or 4 of them.
    fn images(&self, c: usize) -> Vec<usize> {
        let (i, j) = (c / self.ny, c % self.ny);
        let mut out = vec![c];
        if self.mirror_x {
            out.push((self.nx - 1 - i) * self.ny + j);
        }
        if self.mirror_y {
            let n = out.len();
            for k in 0..n {
                let (a, b) = (out[k] / self.ny, out[k] % self.ny);
                out.push(a * self.ny + (self.ny - 1 - b));
            }
        }
        out
    }

    /// Averages `v` (one value per cell) over each cell's mirror images, so an update made from it
    /// is symmetric. Does nothing without a symmetry plane.
    pub fn symmetrise(&self, v: &mut [f64]) {
        if !(self.mirror_x || self.mirror_y) || v.len() != self.nx * self.ny {
            return;
        }
        let orig = v.to_vec();
        for (c, out) in v.iter_mut().enumerate() {
            let im = self.images(c);
            *out = im.iter().map(|&k| orig[k]).sum::<f64>() / im.len() as f64;
        }
    }

    pub fn ndof(&self) -> usize {
        2 * (self.nx + 1) * (self.ny + 1)
    }

    fn node(&self, i: usize, j: usize) -> usize {
        i * (self.ny + 1) + j
    }

    /// Fixed DOFs as a mask, and the (unit) load vector.
    pub fn supports_and_load(&self) -> (Vec<bool>, Vec<f64>) {
        let n = self.ndof();
        let mut fixed = vec![false; n];
        let mut f = vec![0.0; n];
        let mut hold = |d: usize| {
            if let Some(s) = fixed.get_mut(d) {
                *s = true;
            }
        };
        match self.load {
            LoadCase::Cantilever | LoadCase::TipPad(_) => (0..=self.ny).for_each(|j| {
                hold(2 * self.node(0, j));
                hold(2 * self.node(0, j) + 1);
            }),
            LoadCase::Mbb => {
                (0..=self.ny).for_each(|j| hold(2 * self.node(0, j)));
                hold(2 * self.node(self.nx, 0) + 1);
            }
            LoadCase::Custom => {
                for &nd in &self.custom.fixed_nodes {
                    hold(2 * nd);
                    hold(2 * nd + 1);
                }
                self.custom.fixed_dofs.iter().for_each(|&d| hold(d));
            }
        }
        self.add_loads(&mut f, &self.first_case());
        (fixed, f)
    }

    /// The first load case as (node, fx, fy).
    fn first_case(&self) -> Vec<(usize, f64, f64)> {
        match self.load {
            LoadCase::Cantilever => vec![(self.node(self.nx, self.ny / 2), 0.0, -1.0)],
            LoadCase::Mbb => vec![(self.node(0, self.ny), 0.0, -1.0)],
            LoadCase::TipPad(pad) => {
                let pad = pad.clamp(1, self.nx.max(1));
                let share = -1.0 / (pad + 1) as f64;
                (self.nx - pad..=self.nx).map(|i| (self.node(i, self.load_row()), 0.0, share)).collect()
            }
            LoadCase::Custom => self.custom.loads.clone(),
        }
    }

    /// Every load case as (node, fx, fy) lists.
    fn case_lists(&self) -> Vec<Vec<(usize, f64, f64)>> {
        let mut v = vec![self.first_case()];
        if self.load == LoadCase::Custom {
            v.extend(self.custom.cases.iter().cloned());
        }
        v
    }

    fn add_loads(&self, f: &mut [f64], loads: &[(usize, f64, f64)]) {
        for &(nd, fx, fy) in loads {
            if let Some(v) = f.get_mut(2 * nd) {
                *v += fx;
            }
            if let Some(v) = f.get_mut(2 * nd + 1) {
                *v += fy;
            }
        }
    }

    /// The load vector of every load case: the one of [`Problem::supports_and_load`], then the
    /// custom setup's further cases.
    pub fn load_vectors(&self) -> Vec<Vec<f64>> {
        self.case_lists()
            .iter()
            .map(|loads| {
                let mut f = vec![0.0; self.ndof()];
                self.add_loads(&mut f, loads);
                f
            })
            .collect()
    }

    /// Nodes that carry a point load or are a point support: a loaded node with no loaded
    /// neighbour in its load case, or a held node with no held neighbour.
    fn point_nodes(&self) -> Vec<usize> {
        let (nx, ny) = (self.nx, self.ny);
        let neighbours = |nd: usize| {
            let (i, j) = (nd / (ny + 1), nd % (ny + 1));
            [(i > 0).then(|| nd - (ny + 1)), (i < nx).then_some(nd + ny + 1), (j > 0).then(|| nd - 1), (j < ny).then_some(nd + 1)]
                .into_iter()
                .flatten()
        };
        let nodes = (nx + 1) * (ny + 1);
        let mut out = Vec::new();
        for case in self.case_lists() {
            let mut loaded = vec![false; nodes];
            for &(nd, fx, fy) in &case {
                if nd < nodes && (fx != 0.0 || fy != 0.0) {
                    loaded[nd] = true;
                }
            }
            out.extend((0..nodes).filter(|&nd| loaded[nd] && !neighbours(nd).any(|m| loaded[m])));
        }
        let (fixed, _) = self.supports_and_load();
        let held: Vec<bool> = (0..nodes).map(|nd| fixed[2 * nd] || fixed[2 * nd + 1]).collect();
        out.extend((0..nodes).filter(|&nd| held[nd] && !neighbours(nd).any(|m| held[m])));
        out.sort_unstable();
        out.dedup();
        out
    }

    /// Cells whose centre lies within `reach` cells (straight-line distance) of a point node.
    fn cells_near_points(&self, reach: f64) -> Vec<bool> {
        let (nx, ny) = (self.nx, self.ny);
        let mut mark = vec![false; nx * ny];
        for nd in self.point_nodes() {
            let (a, b) = ((nd / (ny + 1)) as f64, (nd % (ny + 1)) as f64);
            for (c, m) in mark.iter_mut().enumerate() {
                let (i, j) = ((c / ny) as f64 + 0.5, (c % ny) as f64 + 0.5);
                if (i - a).hypot(j - b) <= reach + 1e-12 {
                    *m = true;
                }
            }
        }
        mark
    }
}

/// Strain-to-stress at a cell's centre for Young's modulus 1: S = D B (3 x 8), unit square.
fn centre_stress_matrix(nu: f64) -> [[f64; 8]; 3] {
    let dx = [-0.5, 0.5, 0.5, -0.5];
    let dy = [-0.5, -0.5, 0.5, 0.5];
    let mut b = [[0.0; 8]; 3];
    for k in 0..4 {
        b[0][2 * k] = dx[k];
        b[1][2 * k + 1] = dy[k];
        b[2][2 * k] = dy[k];
        b[2][2 * k + 1] = dx[k];
    }
    let s = 1.0 / (1.0 - nu * nu);
    let d = [[s, s * nu, 0.0], [s * nu, s, 0.0], [0.0, 0.0, s * (1.0 - nu) / 2.0]];
    let mut out = [[0.0; 8]; 3];
    for r in 0..3 {
        for c in 0..8 {
            out[r][c] = (0..3).map(|k| d[r][k] * b[k][c]).sum();
        }
    }
    out
}

fn cell_u(u: &[f64], dofs: &[usize; 8]) -> [f64; 8] {
    dofs.map(|d| u.get(d).copied().unwrap_or(0.0))
}

fn von_mises(s: &[f64; 3]) -> f64 {
    (s[0] * s[0] - s[0] * s[1] + s[1] * s[1] + 3.0 * s[2] * s[2]).max(0.0).sqrt()
}

fn stress_of(sm: &[[f64; 8]; 3], ue: &[f64; 8]) -> [f64; 3] {
    sm.map(|row| row.iter().zip(ue).map(|(a, b)| a * b).sum())
}

/// Von Mises stress at the centre of every cell for Young's modulus 1, unit thickness and unit
/// cells, from the node movements `u` of [`analyse`] with that modulus. Multiply by
/// (force scale) / (thickness x cell size) for MPa; cells with `solid` false read 0.
pub fn cell_von_mises(p: &Problem, u: &[f64], solid: &[bool]) -> Vec<f64> {
    let sm = centre_stress_matrix(p.nu);
    (0..p.nx * p.ny)
        .map(|e| {
            if !solid.get(e).copied().unwrap_or(false) {
                return 0.0;
            }
            let ue = cell_u(u, &cell_dofs(p.ny, e / p.ny, e % p.ny));
            von_mises(&stress_of(&sm, &ue))
        })
        .collect()
}

impl Problem {
    /// Cells within two cells of a point load or a point support, where a grid stress grows with
    /// every refinement and means nothing: a node with force, or a held node with no held
    /// neighbour (a held edge or ring is a real support and is not marked).
    pub fn singular_cells(&self) -> Vec<bool> {
        self.cells_near_points(2.5)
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
    let prep = Prepared::new(p, modulus, clock);
    let (_, f) = p.supports_and_load();
    let mut a = prep.solve(&f, start, clock);
    a.setup_s = prep.setup_s;
    a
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
    let prep = Prep::new(s.nx, s.ny, s.nu, s.modulus, s.fixed.clone(), s.solver, s.cg_tol, s.cg_max, s.coarse_budget);
    let setup_s = clock() - t0;
    let mut a = prep.solve(s.load, start, clock);
    a.setup_s = setup_s;
    a
}

/// The preconditioner of one stiffness matrix.
enum Engine {
    Jacobi { level: Level, inv: Vec<f64> },
    Multigrid(Box<Hierarchy>),
}

/// One assembled (matrix-free) stiffness with its preconditioner, ready for several solves.
struct Prep {
    nx: usize,
    ny: usize,
    #[cfg_attr(not(feature = "gpu"), allow(dead_code))]
    nu: f64,
    solver: Solver,
    tol: f64,
    max: usize,
    #[cfg_attr(not(feature = "gpu"), allow(dead_code))]
    settings: Settings,
    engine: Engine,
}

impl Prep {
    #[allow(clippy::too_many_arguments)]
    fn new(nx: usize, ny: usize, nu: f64, modulus: &[f64], fixed: Vec<bool>, solver: Solver, tol: f64, max: usize, budget: usize) -> Prep {
        let mut m = modulus.to_vec();
        m.resize(nx * ny, EMIN);
        let mut fixed = fixed;
        fixed.resize(2 * (nx + 1) * (ny + 1), false);
        let level = Level { nx, ny, cells: Cells::Scaled { ke: Box::new(element_stiffness(nu)), modulus: m }, fixed };
        let defaults = Settings::default();
        let settings = Settings { coarse_budget: if budget == 0 { defaults.coarse_budget } else { budget }, ..defaults };
        let engine = match solver {
            Solver::Jacobi => {
                let inv = level.diagonal().iter().map(|d| 1.0 / d).collect();
                Engine::Jacobi { level, inv }
            }
            Solver::Multigrid | Solver::Gpu => Engine::Multigrid(Box::new(Hierarchy::new(level, settings))),
        };
        Prep { nx, ny, nu, solver, tol, max, settings, engine }
    }

    fn level(&self) -> Option<&Level> {
        match &self.engine {
            Engine::Jacobi { level, .. } => Some(level),
            Engine::Multigrid(h) => h.fine(),
        }
    }

    fn levels(&self) -> usize {
        match &self.engine {
            Engine::Jacobi { .. } => 1,
            Engine::Multigrid(h) => h.depth(),
        }
    }

    fn solve(&self, f: &[f64], start: Option<Vec<f64>>, clock: &dyn Fn() -> f64) -> Analysis {
        let t0 = clock();
        let n = 2 * (self.nx + 1) * (self.ny + 1);
        let Some(level) = self.level() else {
            return Analysis { u: vec![0.0; n], compliance: 0.0, cg_iterations: 0, stop: Stop::Breakdown, levels: 0, setup_s: 0.0, solve_s: 0.0 };
        };
        let mut rhs = f.to_vec();
        rhs.resize(n, 0.0);
        for (v, held) in rhs.iter_mut().zip(&level.fixed) {
            if *held {
                *v = 0.0;
            }
        }
        let mut u = start.filter(|s| s.len() == n).unwrap_or_else(|| vec![0.0; n]);
        #[allow(unused_mut)]
        let mut extra = 0;
        #[cfg(feature = "gpu")]
        if self.solver == Solver::Gpu
            && let Cells::Scaled { modulus, .. } = &level.cells
            && let Some(g) =
                crate::gpu::solve_shared(self.nx, self.ny, self.nu, modulus, &level.fixed, &rhs, Some(&u), self.settings, self.tol, self.max)
            && g.u.len() == n
        {
            // the GPU's answer is checked (and finished if need be) by the CPU CG below
            u = g.u;
            extra = g.iterations;
        }
        let cg = match &self.engine {
            Engine::Jacobi { level, inv } => pcg(
                |x, y| level.apply(x, y),
                |r, z| z.iter_mut().zip(r).zip(inv).for_each(|((z, r), d)| *z = r * d),
                &rhs,
                &mut u,
                &level.fixed,
                self.tol,
                self.max,
            ),
            Engine::Multigrid(h) => pcg(
                |x, y| {
                    if let Some(l) = h.fine() {
                        l.apply(x, y);
                    }
                },
                |r, z| z.copy_from_slice(&h.precondition(r)),
                &rhs,
                &mut u,
                &level.fixed,
                self.tol,
                self.max,
            ),
        };
        let compliance = dot(&rhs, &u);
        let _ = self.solver;
        Analysis { u, compliance, cg_iterations: cg.iterations + extra, stop: cg.stop, levels: self.levels(), setup_s: 0.0, solve_s: clock() - t0 }
    }
}

pub struct Iteration {
    /// The compliance (several load cases: their sum, or the worst with `Goal::Stiffness { worst }`).
    pub compliance: f64,
    /// `Goal::Lightest`: the highest cell stress of any load case over the limit (1 = at the limit),
    /// cells next to point loads and supports left out, or a deflection over its limit when that is
    /// higher; else 0.
    pub stress_ratio: f64,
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
    /// `Goal::Lightest`: designs kept along the way (every 5 iterations over the second half of the run, and
    /// the last), so the caller can check each as drawn and keep the lightest that holds the limit. The run
    /// can end worse than an earlier design (the stress constraint is not convex). Empty for other goals.
    pub snapshots: Vec<Snapshot>,
}

/// One design kept by [`optimise`] with `Goal::Lightest`.
pub struct Snapshot {
    pub iteration: usize,
    /// Material share of the active area (as `Iteration::volume`).
    pub volume: f64,
    /// The optimiser's highest stress over its limit at this design.
    pub stress_ratio: f64,
    /// Physical (printed) density per cell, as `Outcome::density`.
    pub density: Vec<f64>,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Phases {
    pub setup_s: f64,
    pub solve_s: f64,
    pub sensitivity_s: f64,
    pub update_s: f64,
}

/// Runs SIMP. `step` is called after every iteration (iteration index, compliance) and returns
/// false to stop (cancel).
pub fn optimise(p: &Problem, step: impl FnMut(usize, &Iteration) -> bool) -> Outcome {
    optimise_timed(p, &|| 0.0, step)
}

/// One stiffness matrix ready to solve with several right-hand sides: the load cases and the stress
/// adjoints of one design share its multigrid hierarchy (built once per design, not per solve).
pub struct Prepared {
    prep: Prep,
    /// Seconds spent building the preconditioner.
    pub setup_s: f64,
}

impl Prepared {
    pub fn new(p: &Problem, modulus: &[f64], clock: &dyn Fn() -> f64) -> Prepared {
        let t0 = clock();
        let (fixed, _) = p.supports_and_load();
        let prep = Prep::new(p.nx, p.ny, p.nu, modulus, fixed, p.solver, p.cg_tol, p.cg_max, p.coarse_budget);
        Prepared { prep, setup_s: clock() - t0 }
    }

    /// Solves K u = f, warm-started from `start` when it fits. Fixed DOFs of `f` are ignored.
    pub fn solve(&self, f: &[f64], start: Option<Vec<f64>>, clock: &dyn Fn() -> f64) -> Analysis {
        self.prep.solve(f, start, clock)
    }
}

/// Density filter: a cone of radius `rmin` cells over the cell centres, `out = H x / Hs`.
struct Filter {
    nx: usize,
    ny: usize,
    stencil: Vec<(isize, isize, f64)>,
    hs: Vec<f64>,
}

impl Filter {
    fn new(nx: usize, ny: usize, rmin: f64) -> Filter {
        let reach = (rmin.ceil() as isize - 1).max(0);
        let mut stencil = Vec::new();
        for di in -reach..=reach {
            for dj in -reach..=reach {
                let w = rmin - ((di * di + dj * dj) as f64).sqrt();
                if w > 0.0 {
                    stencil.push((di, dj, w));
                }
            }
        }
        let mut f = Filter { nx, ny, stencil, hs: Vec::new() };
        f.hs = f.weighted(&vec![1.0; nx * ny]);
        f
    }

    /// H v (H symmetric).
    fn weighted(&self, v: &[f64]) -> Vec<f64> {
        let (nx, ny) = (self.nx as isize, self.ny as isize);
        let mut out = vec![0.0; v.len()];
        for i in 0..nx {
            for j in 0..ny {
                let mut s = 0.0;
                for &(di, dj, w) in &self.stencil {
                    let (a, b) = (i + di, j + dj);
                    if a >= 0 && a < nx && b >= 0 && b < ny {
                        s += w * v[(a * ny + b) as usize];
                    }
                }
                out[(i * ny + j) as usize] = s;
            }
        }
        out
    }

    fn forward(&self, x: &[f64]) -> Vec<f64> {
        self.weighted(x).iter().zip(&self.hs).map(|(a, h)| a / h).collect()
    }

    /// The chain rule back through the filter: H^T (g / Hs).
    fn backward(&self, g: &[f64]) -> Vec<f64> {
        self.weighted(&g.iter().zip(&self.hs).map(|(a, h)| a / h).collect::<Vec<_>>())
    }
}

/// Smoothed Heaviside about 0.5 (tanh form, sharpness `beta`): value and slope.
fn project(v: f64, beta: f64) -> (f64, f64) {
    if beta <= 0.0 {
        return (v, 1.0);
    }
    let eta = 0.5;
    let norm = (beta * eta).tanh() + (beta * (1.0 - eta)).tanh();
    let th = (beta * (v - eta)).tanh();
    (((beta * eta).tanh() + th) / norm, beta * (1.0 - th * th) / norm)
}

/// The physical density of one design and what the chain rule needs to go back.
struct State {
    proj: Vec<f64>,
    slope: Vec<f64>,
    phys: Vec<f64>,
}

/// Design variables to physical densities, and gradients back.
struct Pipeline {
    filter: Filter,
    kind: Vec<Kind>,
    /// Pattern sections: cells that share one value (empty without a pattern).
    groups: Vec<Vec<usize>>,
    layer: Option<Overhang>,
    active: Vec<bool>,
    active_count: f64,
}

impl Pipeline {
    fn average_groups(&self, v: &mut [f64]) {
        for g in &self.groups {
            let mean = g.iter().map(|&c| v[c]).sum::<f64>() / g.len() as f64;
            g.iter().for_each(|&c| v[c] = mean);
        }
    }

    fn forward(&self, x: &[f64], beta: f64) -> State {
        let mut fil = self.filter.forward(x);
        self.average_groups(&mut fil);
        let (proj, slope): (Vec<f64>, Vec<f64>) = fil
            .iter()
            .zip(&self.kind)
            .map(|(v, k)| match k {
                Kind::Free => project(*v, beta),
                Kind::Void => (0.0, 0.0),
                Kind::Passive => (1.0, 0.0),
            })
            .unzip();
        let phys = self.layer.as_ref().map_or_else(|| proj.clone(), |l| l.forward(&proj));
        State { proj, slope, phys }
    }

    /// d/d(design) from d/d(physical), zero on cells that are not design variables.
    fn backward(&self, s: &State, g: &[f64]) -> Vec<f64> {
        let g = self.layer.as_ref().map_or_else(|| g.to_vec(), |l| l.backward(&s.proj, &s.phys, g));
        let mut g: Vec<f64> = g.iter().zip(&s.slope).map(|(a, b)| a * b).collect();
        self.average_groups(&mut g);
        let mut out = self.filter.backward(&g);
        for (o, k) in out.iter_mut().zip(&self.kind) {
            if *k != Kind::Free {
                *o = 0.0;
            }
        }
        out
    }

    /// Material share of the active (not void) cells.
    fn volume(&self, phys: &[f64]) -> f64 {
        phys.iter().zip(&self.active).filter(|(_, a)| **a).map(|(v, _)| v).sum::<f64>() / self.active_count
    }

    /// d volume / d design.
    fn volume_gradient(&self, s: &State) -> Vec<f64> {
        let g: Vec<f64> = self.active.iter().map(|a| if *a { 1.0 / self.active_count } else { 0.0 }).collect();
        self.backward(s, &g)
    }

    fn linear(&self, beta: f64) -> bool {
        beta <= 0.0 && self.layer.is_none()
    }
}

/// Optimality-criteria update: bisection on the multiplier so the volume of the new design meets
/// `target`; `volume_of` gives the volume of a candidate design.
fn oc_update(x: &[f64], dc: &[f64], dv: &[f64], free: &[bool], target: f64, volume_of: &dyn Fn(&[f64]) -> f64) -> Vec<f64> {
    let ratio: Vec<f64> = dc.iter().zip(dv).map(|(g, v)| (-g).max(0.0) / v.max(1e-12)).collect();
    let update = |lam: f64| -> Vec<f64> {
        x.iter()
            .zip(&ratio)
            .zip(free)
            .map(|((xi, r), f)| if *f { (xi * (r / lam).sqrt()).clamp((xi - MOVE).max(0.0), (xi + MOVE).min(1.0)) } else { *xi })
            .collect()
    };
    let (mut l1, mut l2) = (0.0, ratio.iter().fold(0.0f64, |m, r| m.max(*r)) * 1e4 + f64::MIN_POSITIVE);
    let mut next = update(l2);
    for _ in 0..200 {
        if l2 - l1 <= 1e-9 * (l1 + l2) {
            break;
        }
        let mid = 0.5 * (l1 + l2);
        next = update(mid);
        if volume_of(&next) > target { l1 = mid } else { l2 = mid }
    }
    next
}

/// u_e' K0 u_e per cell.
fn energies(nx: usize, ny: usize, ke: &[[f64; 8]; 8], u: &[f64]) -> Vec<f64> {
    (0..nx * ny)
        .map(|e| {
            let ue = cell_u(u, &cell_dofs(ny, e / ny, e % ny));
            ke.iter().zip(&ue).map(|(row, a)| a * row.iter().zip(&ue).map(|(k, b)| k * b).sum::<f64>()).sum()
        })
        .collect()
}

/// [`optimise`] with a clock (seconds) for the phase split in `Outcome::phases`.
pub fn optimise_timed(p: &Problem, clock: &dyn Fn() -> f64, mut step: impl FnMut(usize, &Iteration) -> bool) -> Outcome {
    let (nx, ny) = (p.nx, p.ny);
    let cells = nx * ny;
    let lightest = matches!(p.goal, Goal::Lightest { .. });
    let worst = matches!(p.goal, Goal::Stiffness { worst: true });

    // cell kinds: void above the taper and the setup's holes, solid under the pad and the setup's keep
    // areas (and, for goal lightest, at the point loads and supports: a small load pad)
    let mut kind = vec![Kind::Free; cells];
    p.void_cells().into_iter().for_each(|e| kind[e] = Kind::Void);
    p.passive_cells().into_iter().for_each(|e| kind[e] = Kind::Passive);
    if lightest {
        for (e, near) in p.singular_cells().into_iter().enumerate() {
            if near && kind[e] == Kind::Free {
                kind[e] = Kind::Passive;
            }
        }
    }
    let free: Vec<bool> = kind.iter().map(|k| *k == Kind::Free).collect();
    let active: Vec<bool> = kind.iter().map(|k| *k != Kind::Void).collect();
    let active_count = active.iter().filter(|a| **a).count().max(1) as f64;
    let groups = if p.repeat_x * p.repeat_y > 1 {
        let (sx, sy) = (nx / p.repeat_x.max(1), ny / p.repeat_y.max(1));
        (0..sx * sy)
            .map(|b| {
                (0..p.repeat_x).flat_map(|a| (0..p.repeat_y).map(move |c| (a, c))).map(|(a, c)| (b / sy + a * sx) * ny + b % sy + c * sy).collect()
            })
            .collect()
    } else {
        Vec::new()
    };
    let layer = (p.build != Build::None).then(|| Overhang::new(nx, ny, p.build, kind.clone()));
    let pipe = Pipeline { filter: Filter::new(nx, ny, p.rmin), kind: kind.clone(), groups, layer, active, active_count };

    let ke = element_stiffness(p.nu);
    let loads = p.load_vectors();
    let ncases = loads.len();
    let mut x: Vec<f64> = kind
        .iter()
        .map(|k| match k {
            Kind::Free => p.volfrac,
            Kind::Void => 0.0,
            Kind::Passive => 1.0,
        })
        .collect();
    let free_idx: Vec<usize> = (0..cells).filter(|&e| free[e]).collect();

    // goal lightest: stress bookkeeping
    let singular = p.singular_cells();
    let counted: Vec<bool> = (0..cells).map(|e| kind[e] != Kind::Void && !singular[e]).collect();
    let sm = centre_stress_matrix(p.nu);
    let mut scale = vec![1.0; ncases];

    let mut mma = (worst || lightest).then(|| Mma::new(free_idx.len(), if lightest { 2 * ncases } else { ncases + 1 }, MOVE));
    let mut starts: Vec<Option<Vec<f64>>> = vec![None; ncases];
    let mut adjoint_starts: Vec<Option<Vec<f64>>> = vec![None; ncases];
    let mut compliance_scale = 0.0f64;
    let mut phases = Phases::default();
    let mut history = Vec::new();
    let mut snapshots = Vec::new();
    let (mut converged, mut cancelled) = (false, false);
    let ramp = (p.max_iterations / 3).clamp(10, 100);
    let mut beta = 0.0f64;
    let half = p.max_iterations / 2;

    for it in 0..p.max_iterations {
        // projection continuation: doubling for the stiffness goals; for goal lightest a linear schedule
        // (+1 every beta_every) that starts after the first third
        let before = beta;
        if p.beta_final > 0.0 {
            if lightest {
                if it >= ramp {
                    beta = (1.0 + ((it - ramp) / p.beta_every.max(1)) as f64).min(p.beta_final);
                }
            } else if it >= ramp {
                // after the penalty ramp: 1, doubled every beta_every iterations
                beta = 2f64.powi(((it - ramp) / p.beta_every.max(1)).min(62) as i32).min(p.beta_final);
            }
        }
        if beta != before
            && let Some(m) = mma.as_mut()
        {
            m.reset();
        }

        let t0 = clock();
        let st = pipe.forward(&x, beta);
        phases.update_s += clock() - t0;
        // continuation with the projection: the penalty rises linearly from 1 over the first third
        // (`ramp`), plain density filter meanwhile; goal lightest keeps its penalty from the start
        let penal = if p.beta_final > 0.0 && !lightest && it < ramp { 1.0 + (p.penal - 1.0) * it as f64 / ramp as f64 } else { p.penal };
        let modulus: Vec<f64> = st.phys.iter().map(|v| EMIN + (1.0 - EMIN) * v.max(0.0).powf(penal)).collect();
        let prepared = Prepared::new(p, &modulus, clock);
        phases.setup_s += prepared.setup_s;
        let t1 = clock();
        let mut solved = Vec::with_capacity(ncases);
        for (k, f) in loads.iter().enumerate() {
            let a = prepared.solve(f, starts[k].take(), clock);
            starts[k] = Some(a.u.clone());
            solved.push(a);
        }
        let mut cg_iterations: usize = solved.iter().map(|a| a.cg_iterations).sum();
        let mut cg_stop = solved.iter().map(|a| a.stop).find(|s| *s != Stop::Converged).unwrap_or(Stop::Converged);
        let levels = prepared.prep.levels();
        phases.solve_s += clock() - t1;

        let t2 = clock();
        let compliances: Vec<f64> = solved.iter().map(|a| a.compliance).collect();
        // d compliance_k / d physical density
        let dphys = |v: f64| penal * (1.0 - EMIN) * v.max(0.0).powf(penal - 1.0);
        let case_energy: Vec<Vec<f64>> = solved.iter().map(|a| energies(nx, ny, &ke, &a.u)).collect();
        let volume = pipe.volume(&st.phys);
        let mut dv = pipe.volume_gradient(&st);
        let mut stress_ratio = 0.0f64;
        let compliance = if worst { compliances.iter().fold(0.0f64, |m, c| m.max(*c)) } else { compliances.iter().sum() };
        phases.sensitivity_s += clock() - t2;

        let change;
        if !worst && !lightest {
            // sum of the compliances, optimality criteria
            let t3 = clock();
            let g: Vec<f64> = (0..cells).map(|e| -dphys(st.phys[e]) * case_energy.iter().map(|en| en[e]).sum::<f64>()).collect();
            let mut dc = pipe.backward(&st, &g);
            let dv_exact = dv.clone();
            p.symmetrise(&mut dc);
            p.symmetrise(&mut dv);
            phases.sensitivity_s += clock() - t3;
            let t4 = clock();
            let target = p.volfrac;
            let next = if pipe.linear(beta) {
                // the volume is linear in x: no need to filter every trial
                let v0 = volume;
                let x0 = x.clone();
                oc_update(&x, &dc, &dv, &free, target, &|c: &[f64]| v0 + c.iter().zip(&x0).zip(&dv_exact).map(|((a, b), d)| (a - b) * d).sum::<f64>())
            } else {
                oc_update(&x, &dc, &dv, &free, target, &|c: &[f64]| pipe.volume(&pipe.forward(c, beta).phys))
            };
            change = next.iter().zip(&x).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
            x = next;
            phases.update_s += clock() - t4;
        } else {
            let t3 = clock();
            let mut values = Vec::new();
            let mut grads: Vec<Vec<f64>> = Vec::new();
            let a0 = 1.0;
            let mut a_terms = Vec::new();
            let mut df0: Vec<f64>;
            let mut move_limit = MOVE;
            if worst {
                // min-max: f0 = 0, a_i = 1 for every case (z is the worst scaled compliance), and the volume
                if compliance_scale <= 0.0 {
                    compliance_scale = compliances.iter().fold(0.0f64, |m, c| m.max(c.abs())).max(f64::MIN_POSITIVE);
                }
                for (k, en) in case_energy.iter().enumerate() {
                    let g: Vec<f64> = (0..cells).map(|e| -dphys(st.phys[e]) * en[e] / compliance_scale).collect();
                    let mut d = pipe.backward(&st, &g);
                    p.symmetrise(&mut d);
                    values.push(compliances[k] / compliance_scale);
                    grads.push(d);
                    a_terms.push(1.0);
                }
                let mut d = dv.iter().map(|v| v / p.volfrac).collect::<Vec<_>>();
                p.symmetrise(&mut d);
                values.push(volume / p.volfrac - 1.0);
                grads.push(d);
                a_terms.push(0.0);
                df0 = vec![0.0; cells];
            } else if let Goal::Lightest { limit, p_norm, compliance_limits } = p.goal {
                p.symmetrise(&mut dv);
                df0 = dv.clone();
                // constraint: scaled p-norm / limit <= STRESS_AIM (3 % under the limit)
                let aim = limit;
                let mut peak_ratio = 0.0f64;
                for (k, a) in solved.iter().enumerate() {
                    // relaxed cell stresses sigma_e = rho^q vm_e (solid stress vm_e)
                    let mut vm = vec![0.0; cells];
                    let mut sig0 = vec![[0.0; 3]; cells];
                    for e in 0..cells {
                        if counted[e] {
                            let s = stress_of(&sm, &cell_u(&a.u, &cell_dofs(ny, e / ny, e % ny)));
                            vm[e] = von_mises(&s);
                            sig0[e] = s;
                        }
                    }
                    let relaxed: Vec<f64> = (0..cells).map(|e| if counted[e] { st.phys[e].max(0.0).powf(STRESS_Q) * vm[e] } else { 0.0 }).collect();
                    let peak = relaxed.iter().fold(0.0f64, |m, v| m.max(*v));
                    peak_ratio = peak_ratio.max(peak / limit);
                    let pn = if peak > 0.0 { peak * relaxed.iter().map(|s| (s / peak).powf(p_norm)).sum::<f64>().powf(1.0 / p_norm) } else { 0.0 };
                    // Le et al.: the scale follows the ratio of true peak to p-norm of the previous iteration,
                    // damped (alpha); refreshed every RESCALE_EVERY iterations, taking effect from the next one
                    if it == 0 && pn > 0.0 {
                        scale[k] = peak / pn;
                    }
                    let c = scale[k] / aim;
                    if it > 0 && it % RESCALE_EVERY == 0 && pn > 0.0 {
                        scale[k] = RESCALE_DAMPING * peak / pn + (1.0 - RESCALE_DAMPING) * scale[k];
                    }
                    let mut g_phys = vec![0.0; cells];
                    let mut rhs = vec![0.0; p.ndof()];
                    if pn > 0.0 {
                        for e in 0..cells {
                            if !counted[e] || vm[e] <= 0.0 {
                                continue;
                            }
                            let rho = st.phys[e].max(1e-9);
                            let w = (relaxed[e] / pn).powf(p_norm - 1.0);
                            g_phys[e] += c * w * STRESS_Q * rho.powf(STRESS_Q - 1.0) * vm[e];
                            // d vm / d u_e = S' V sigma / vm
                            let s = sig0[e];
                            let vs = [s[0] - 0.5 * s[1], s[1] - 0.5 * s[0], 3.0 * s[2]];
                            let coef = c * w * rho.powf(STRESS_Q) / vm[e];
                            for (col, d) in cell_dofs(ny, e / ny, e % ny).iter().enumerate() {
                                rhs[*d] += coef * (0..3).map(|r| sm[r][col] * vs[r]).sum::<f64>();
                            }
                        }
                        let lam = prepared.solve(&rhs, adjoint_starts[k].take(), clock);
                        cg_iterations += lam.cg_iterations;
                        if lam.stop != Stop::Converged && cg_stop == Stop::Converged {
                            cg_stop = lam.stop;
                        }
                        for e in 0..cells {
                            let dofs = cell_dofs(ny, e / ny, e % ny);
                            let (le, ue) = (cell_u(&lam.u, &dofs), cell_u(&a.u, &dofs));
                            let lku: f64 = ke.iter().zip(&le).map(|(row, l)| l * row.iter().zip(&ue).map(|(k, u)| k * u).sum::<f64>()).sum();
                            g_phys[e] -= dphys(st.phys[e]) * lku;
                        }
                        adjoint_starts[k] = Some(lam.u);
                    }
                    let mut d = pipe.backward(&st, &g_phys);
                    p.symmetrise(&mut d);
                    values.push(c * pn - STRESS_AIM);
                    grads.push(d);
                    a_terms.push(0.0);
                    // the deflection limit of this case (0 = none: an inactive constraint)
                    let cl = compliance_limits.get(k).copied().unwrap_or(0.0);
                    if cl > 0.0 {
                        let g: Vec<f64> = (0..cells).map(|e| -dphys(st.phys[e]) * case_energy[k][e] / cl).collect();
                        let mut d = pipe.backward(&st, &g);
                        p.symmetrise(&mut d);
                        values.push(compliances[k] / cl - 1.0);
                        grads.push(d);
                        peak_ratio = peak_ratio.max(compliances[k] / cl);
                    } else {
                        values.push(-1.0);
                        grads.push(vec![0.0; cells]);
                    }
                    a_terms.push(0.0);
                }
                stress_ratio = peak_ratio;
                move_limit = if beta > 0.0 || peak_ratio > 1.2 { 0.02 } else { 0.05 };
            } else {
                df0 = vec![0.0; cells];
            }
            phases.sensitivity_s += clock() - t3;
            let t4 = clock();
            let compact = |v: &[f64]| -> Vec<f64> { free_idx.iter().map(|&e| v[e]).collect() };
            let mut xs = compact(&x);
            let gr: Vec<Vec<f64>> = grads.iter().map(|g| compact(g)).collect();
            let df0c = compact(&df0);
            let m = values.len();
            let (c_terms, d_terms) = (vec![1000.0; m], vec![1.0; m]);
            let (lo, hi) = (vec![0.0; xs.len()], vec![1.0; xs.len()]);
            change = match mma.as_mut() {
                Some(mma) => {
                    mma.move_limit = move_limit;
                    mma.update(
                        &mut xs,
                        &lo,
                        &hi,
                        &df0c,
                        &Constraints { values: &values, gradients: &gr },
                        &Terms { a0, a: &a_terms, c: &c_terms, d: &d_terms },
                    )
                }
                None => 0.0,
            };
            for (&e, v) in free_idx.iter().zip(&xs) {
                x[e] = v.clamp(0.0, 1.0);
            }
            phases.update_s += clock() - t4;
            df0.clear();
        }

        if lightest && ((it >= half && (it - half) % 5 == 0) || it + 1 == p.max_iterations) {
            snapshots.push(Snapshot { iteration: it, volume, stress_ratio, density: st.phys.clone() });
        }
        let row = Iteration { compliance, stress_ratio, volume, change, cg_iterations, cg_stop, levels };
        let go_on = step(it, &row);
        history.push(row);
        if !go_on {
            cancelled = true;
            break;
        }
        if change < p.change_tol && it >= 10 && (p.beta_final <= 0.0 || beta >= p.beta_final) && (!lightest || stress_ratio <= 1.0) {
            converged = true;
            if lightest && snapshots.last().is_none_or(|s| s.iteration != it) {
                snapshots.push(Snapshot { iteration: it, volume, stress_ratio, density: st.phys.clone() });
            }
            break;
        }
    }
    let density = pipe.forward(&x, beta).phys;
    Outcome { density, history, converged, cancelled, phases, snapshots }
}

/// Profiling aid for the benchmark: runs one part of a design iteration `repeat` times on a
/// mid-way design (density alternating 1 and 0.2), so its fuel can be measured on its own.
pub fn profile_part(p: &Problem, part: &str, repeat: usize) -> Result<serde_json::Value, String> {
    p.check()?;
    let modulus: Vec<f64> = (0..p.nx * p.ny).map(|e| if e % 2 == 0 { 1.0 } else { EMIN + (1.0 - EMIN) * 0.2f64.powf(p.penal) }).collect();
    let (fixed, f) = p.supports_and_load();
    let prep = || Prep::new(p.nx, p.ny, p.nu, &modulus, fixed.clone(), Solver::Multigrid, p.cg_tol, p.cg_max, p.coarse_budget);
    let mut levels = 0;
    match part {
        "apply" => {
            let pr = prep();
            let mut y = vec![0.0; f.len()];
            if let Some(l) = pr.level() {
                for _ in 0..repeat {
                    l.apply(&f, &mut y);
                }
            }
            levels = pr.levels();
        }
        "setup" => {
            for _ in 0..repeat {
                levels = prep().levels();
            }
        }
        "vcycle" => {
            let pr = prep();
            if let Engine::Multigrid(h) = &pr.engine {
                for _ in 0..repeat {
                    let _ = h.precondition(&f);
                }
            }
            levels = pr.levels();
        }
        other => return Err(format!("unknown part {other:?}: use apply, setup or vcycle")),
    }
    Ok(serde_json::json!({ "part": part, "repeat": repeat, "elements": p.nx * p.ny, "dofs": p.ndof(), "multigrid_levels": levels }))
}

/// A small picture of a density field: one character per block of cells, darker = more material.
pub fn ascii(density: &[f64], nx: usize, ny: usize, max_cols: usize) -> Vec<String> {
    const SHADES: [char; 10] = [' ', '.', ':', '-', '=', '+', '*', '#', '%', '@'];
    if nx == 0 || ny == 0 || density.len() < nx * ny {
        return Vec::new();
    }
    let b = nx.div_ceil(max_cols.max(1)).max(1);
    (0..ny.div_ceil(b))
        .rev()
        .map(|by| {
            (0..nx.div_ceil(b))
                .map(|bx| {
                    let cells: Vec<f64> =
                        (bx * b..((bx + 1) * b).min(nx)).flat_map(|i| (by * b..((by + 1) * b).min(ny)).map(move |j| density[i * ny + j])).collect();
                    let mean = cells.iter().sum::<f64>() / cells.len().max(1) as f64;
                    SHADES[((mean.clamp(0.0, 1.0) * 9.0).round() as usize).min(9)]
                })
                .collect()
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn base(nx: usize, ny: usize, load: LoadCase, its: usize) -> Problem {
        Problem {
            nx,
            ny,
            volfrac: 0.5,
            penal: 3.0,
            rmin: 1.5,
            nu: 0.3,
            load,
            max_iterations: its,
            change_tol: 0.0,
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
            repeat_x: 1,
            repeat_y: 1,
            build: Build::None,
            goal: Goal::default(),
        }
    }

    /// 2x2 Gauss integration of B' D B over the unit square: an independent check of the closed form.
    fn gauss_stiffness(nu: f64) -> [[f64; 8]; 8] {
        let g = 0.5 / 3f64.sqrt();
        let d = [[1.0, nu, 0.0], [nu, 1.0, 0.0], [0.0, 0.0, (1.0 - nu) / 2.0]].map(|r| r.map(|v| v / (1.0 - nu * nu)));
        let mut k = [[0.0; 8]; 8];
        for (x, y) in [(0.5 - g, 0.5 - g), (0.5 + g, 0.5 - g), (0.5 + g, 0.5 + g), (0.5 - g, 0.5 + g)] {
            let dx = [-(1.0 - y), 1.0 - y, y, -y];
            let dy = [-(1.0 - x), -x, x, 1.0 - x];
            let mut b = [[0.0; 8]; 3];
            for n in 0..4 {
                b[0][2 * n] = dx[n];
                b[1][2 * n + 1] = dy[n];
                b[2][2 * n] = dy[n];
                b[2][2 * n + 1] = dx[n];
            }
            for i in 0..8 {
                for j in 0..8 {
                    let mut s = 0.0;
                    for r in 0..3 {
                        for c in 0..3 {
                            s += b[r][i] * d[r][c] * b[c][j];
                        }
                    }
                    k[i][j] += 0.25 * s;
                }
            }
        }
        k
    }

    #[test]
    fn element_stiffness_is_symmetric_with_three_rigid_modes() {
        for nu in [0.0, 0.3, 0.45] {
            let k = element_stiffness(nu);
            let g = gauss_stiffness(nu);
            for i in 0..8 {
                for j in 0..8 {
                    assert!((k[i][j] - k[j][i]).abs() < 1e-15);
                    assert!((k[i][j] - g[i][j]).abs() < 1e-12, "nu {nu} ({i},{j}): {} vs {}", k[i][j], g[i][j]);
                }
            }
            // node positions (0,0), (1,0), (1,1), (0,1): two translations and a rotation give no force
            let pos = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
            let modes: [[f64; 8]; 3] = [
                [1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0],
                [0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0],
                std::array::from_fn(|d| if d % 2 == 0 { -pos[d / 2].1 } else { pos[d / 2].0 }),
            ];
            for m in modes {
                for row in &k {
                    assert!(row.iter().zip(&m).map(|(a, b)| a * b).sum::<f64>().abs() < 1e-14);
                }
            }
            // and a stretch does give force (rank above 3)
            let stretch = [0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0];
            assert!(k[2].iter().zip(&stretch).map(|(a, b)| a * b).sum::<f64>() > 0.1);
        }
        let k = element_stiffness(0.3);
        assert!((k[0][0] - 0.45 / 0.91).abs() < 1e-15);
    }

    #[test]
    fn filter_keeps_a_uniform_field_and_its_adjoint_is_the_transpose() {
        let f = Filter::new(7, 5, 2.2);
        assert!(f.forward(&[0.4; 35]).iter().all(|v| (v - 0.4).abs() < 1e-14));
        let x: Vec<f64> = (0..35).map(|i| ((i * 37) % 11) as f64 / 11.0).collect();
        let g: Vec<f64> = (0..35).map(|i| ((i * 13) % 7) as f64 - 3.0).collect();
        // <g, F x> = <F^T g, x>
        let a: f64 = g.iter().zip(f.forward(&x)).map(|(a, b)| a * b).sum();
        let b: f64 = f.backward(&g).iter().zip(&x).map(|(a, b)| a * b).sum();
        assert!((a - b).abs() < 1e-12);
        // radius 1 or less: no smoothing at all
        assert_eq!(Filter::new(7, 5, 1.0).forward(&x), x);
    }

    #[test]
    fn oc_meets_the_volume_and_keeps_the_move_limit() {
        let n = 50;
        let x = vec![0.5; n];
        let dc: Vec<f64> = (0..n).map(|i| -((i + 1) as f64).powi(2)).collect();
        let dv = vec![1.0 / n as f64; n];
        let free = vec![true; n];
        let vol = |c: &[f64]| c.iter().sum::<f64>() / n as f64;
        let next = oc_update(&x, &dc, &dv, &free, 0.5, &vol);
        assert!((vol(&next) - 0.5).abs() < 1e-6, "{}", vol(&next));
        assert!(next.iter().zip(&x).all(|(a, b)| (a - b).abs() <= MOVE + 1e-12));
        assert!(next[n - 1] > next[0], "more material where the sensitivity is larger");
        // a fixed cell is left alone
        let mut free = free;
        free[3] = false;
        assert_eq!(oc_update(&x, &dc, &dv, &free, 0.5, &vol)[3], 0.5);
    }

    #[test]
    fn analysis_matches_a_direct_check_of_equilibrium() {
        let p = base(16, 8, LoadCase::Cantilever, 1);
        let modulus = vec![0.125; 128];
        let a = analyse(&p, &modulus, None);
        assert!(a.converged());
        let (fixed, f) = p.supports_and_load();
        let lvl = Level { nx: 16, ny: 8, cells: Cells::Scaled { ke: Box::new(element_stiffness(0.3)), modulus }, fixed: fixed.clone() };
        let mut ku = vec![0.0; f.len()];
        lvl.apply(&a.u, &mut ku);
        let err = ku.iter().zip(&f).zip(&fixed).filter(|(_, h)| !**h).map(|((a, b), _)| (a - b).abs()).fold(0.0, f64::max);
        assert!(err < 1e-6, "{err}");
        // Jacobi gives the same answer
        let mut q = p.clone();
        q.solver = Solver::Jacobi;
        let b = analyse(&q, &vec![0.125; 128], None);
        assert!((a.compliance / b.compliance - 1.0).abs() < 1e-6);
        assert_eq!(b.levels, 1);
    }

    #[test]
    fn mbb_gets_stiffer_and_keeps_the_volume() {
        let out = optimise(&base(30, 10, LoadCase::Mbb, 40), |_, _| true);
        let (first, last) = (out.history[0].compliance, out.history[39].compliance);
        assert!(last < 0.5 * first, "{first} -> {last}");
        assert!((out.history[39].volume - 0.5).abs() < 1e-4);
        assert!(out.history.iter().all(|i| i.cg_stop == Stop::Converged));
        assert!(out.snapshots.is_empty());
        assert_eq!(ascii(&out.density, 30, 10, 15).len(), 5);
    }

    #[test]
    fn mirror_and_pattern_keep_the_design_symmetric_and_repeated() {
        let mut p = base(24, 12, LoadCase::Cantilever, 20);
        p.mirror_y = true;
        p.mirror_x = true;
        let out = optimise(&p, |_, _| true);
        let (nx, ny) = (24, 12);
        for i in 0..nx {
            for j in 0..ny {
                let d = out.density[i * ny + j];
                assert!((d - out.density[(nx - 1 - i) * ny + j]).abs() < 1e-9);
                assert!((d - out.density[i * ny + ny - 1 - j]).abs() < 1e-9);
            }
        }
        let mut q = base(24, 12, LoadCase::Mbb, 20);
        q.repeat_x = 3;
        let out = optimise(&q, |_, _| true);
        for i in 0..8 {
            for j in 0..ny {
                assert!((out.density[i * ny + j] - out.density[(i + 8) * ny + j]).abs() < 1e-12);
                assert!((out.density[i * ny + j] - out.density[(i + 16) * ny + j]).abs() < 1e-12);
            }
        }
        assert!(base(25, 12, LoadCase::Mbb, 1).check().is_ok());
        q.nx = 25;
        assert!(q.check().is_err(), "25 does not divide by 3");
    }

    fn two_cases(nx: usize, ny: usize) -> Custom {
        let node = |i: usize, j: usize| i * (ny + 1) + j;
        Custom {
            fixed_nodes: (0..=ny).map(|j| node(0, j)).collect(),
            loads: vec![(node(nx, ny / 2), 0.0, -1.0)],
            cases: vec![vec![(node(nx, ny), 1.0, 0.0)]],
            ..Custom::default()
        }
    }

    #[test]
    fn custom_loads_and_several_load_cases() {
        let mut p = base(20, 10, LoadCase::Custom, 15);
        p.custom = two_cases(20, 10);
        p.custom.keep = vec![19 * 10 + 9];
        p.custom.void = vec![5 * 10 + 5];
        assert!(p.check().is_ok());
        assert_eq!(p.load_vectors().len(), 2);
        assert_eq!(p.void_cells(), vec![55]);
        assert_eq!(p.passive_cells(), vec![199]);
        let sum = optimise(&p, |_, _| true);
        assert!(sum.density[55] == 0.0 && (sum.density[199] - 1.0).abs() < 1e-12);
        // the reported compliance is the sum of the cases' compliances
        let last = sum.history.last().unwrap();
        assert!((last.volume - 0.5).abs() < 1e-3, "{}", last.volume);
        p.goal = Goal::Stiffness { worst: true };
        let worst = optimise(&p, |_, _| true);
        let w = worst.history.last().unwrap();
        assert!(w.compliance < sum.history.last().unwrap().compliance, "the worst of two is below their sum");
        assert!(w.volume < 0.52, "{}", w.volume);
        let mut bad = p.clone();
        bad.custom.loads = vec![(10_000, 0.0, 1.0)];
        assert!(bad.check().is_err());
        bad.custom = Custom { fixed_nodes: vec![0], loads: vec![(5, 0.0, 0.0)], ..Custom::default() };
        assert!(bad.check().is_err(), "a load case without force");
    }

    #[test]
    fn taper_and_pad_cells() {
        let mut p = base(12, 6, LoadCase::TipPad(3), 1);
        p.tip_rows = 2;
        assert_eq!(p.active_rows(0), 6);
        assert_eq!(p.active_rows(11), 2);
        assert!((0..11).all(|i| p.active_rows(i) >= p.active_rows(i + 1)));
        let void = p.void_cells();
        assert!(void.contains(&(11 * 6 + 5)) && !void.contains(&5));
        // the pad: last 3 columns, the two rows under the load row
        assert_eq!(p.passive_cells(), vec![9 * 6, 9 * 6 + 1, 10 * 6, 10 * 6 + 1, 11 * 6, 11 * 6 + 1]);
        let (_, f) = p.supports_and_load();
        assert!((f.iter().sum::<f64>() + 1.0).abs() < 1e-12);
    }

    #[test]
    fn singular_cells_mark_points_not_edges() {
        let p = base(20, 10, LoadCase::Mbb, 1);
        let s = p.singular_cells();
        // the load at the top-left corner and the roller at the bottom-right are points
        assert!(s[9] && s[19 * 10]);
        // the held left edge is a real support: its middle is not marked
        assert!(!s[5]);
        let c = base(20, 10, LoadCase::Cantilever, 1);
        assert!(c.singular_cells()[19 * 10 + 5] && !c.singular_cells()[5]);
    }

    #[test]
    fn lightest_meets_its_stress_limit() {
        let mut p = base(30, 15, LoadCase::Cantilever, 80);
        p.goal = Goal::Lightest { limit: 1.0, p_norm: 8.0, compliance_limits: [0.0; MAX_CASES] };
        let out = optimise(&p, |_, _| true);
        let last = out.history.last().unwrap();
        assert!(last.stress_ratio < 1.1 && last.stress_ratio > 0.5, "{}", last.stress_ratio);
        assert!(last.volume < 0.95, "{}", last.volume);
        assert!(!out.snapshots.is_empty() && out.snapshots.last().unwrap().iteration == 79);
        assert!(out.snapshots.iter().all(|s| s.iteration >= 40));
    }

    #[test]
    fn cancel_stops_after_the_step_that_says_so() {
        let out = optimise(&base(20, 10, LoadCase::Mbb, 50), |it, _| it < 3);
        assert!(out.cancelled && !out.converged);
        assert_eq!(out.history.len(), 4);
    }

    #[test]
    fn profile_parts_and_bad_part() {
        let p = base(16, 8, LoadCase::Cantilever, 1);
        for part in ["apply", "setup", "vcycle"] {
            assert_eq!(profile_part(&p, part, 2).unwrap()["part"], part);
        }
        assert!(profile_part(&p, "nope", 1).is_err());
    }
}
