//! Steady 2D Stokes–Brinkman flow on a regular grid: the pressure loss of a channel with parts in it,
//! and later the flow model of fluid topology optimisation.
//!
//! Equations: −μΔu + αu + ∇p = 0 and ∇·u = 0 on `nx` x `ny` square cells of size `h`. α is the inverse
//! permeability per cell (Borrvall and Petersson's model): 0 is open fluid, a large value blocks the flow,
//! so a design field needs no remeshing.
//!
//! Elements: bilinear (Q1) velocity at the nodes, numbered as in [`mg2d`](crate::mg2d) (node (i, j) has
//! DOFs 2(i(ny+1)+j) and +1), and one pressure per cell (P0), stabilised by pressure jumps inside 2 x 2
//! macro-elements (Kechkar and Silvester's local jump stabilisation, strength [`STABILISATION`]). Plain Q1–P0
//! has weak checkerboard pressure modes that made the solver steps grow with the grid; the jumps remove them,
//! so the steps stay flat. The price: mass is kept per macro-element, not per cell (a cell trades a little
//! with its macro-element neighbours), and the pressure loss carries an O(h²) error, which on a plate across
//! a channel is smaller than plain Q1–P0's own error at the same grid.
//!
//! Velocity and pressure are solved together: [`minres`] on the symmetric saddle-point system
//! [[A, −Bᵀ], [−B, −C]] (C the jumps), preconditioned by one mg2d V-cycle on A (the viscous and Brinkman
//! terms) and a per-cell pressure scale (Elman, Silvester and Wathen's block preconditioner). Each MINRES step
//! costs one V-cycle; about 35 to 80 steps reach 1e-6 at any grid size.
//!
//! Boundaries: one inlet (a normal speed at each of its nodes), one outlet (do-nothing: no traction, which
//! also sets the pressure level to 0 there), no-slip walls on the rest of the grid edge, and solid cells
//! (α = ∞) with no-slip on their edges. Give walls as solid cells, not as a large finite α: inside a Brinkman
//! wall the pressure obeys a Darcy (Laplace) problem the pressure scale does not fit, and the steps grow
//! with the grid again (a block in a channel, 65,536 cells: 57 steps solid, about 400 with α = 1e4 μ/h²).
//!
//! Units: any consistent set. With lengths in mm, speeds in mm/s, μ in Pa·s and α in Pa·s/mm², pressures
//! come out in Pa (the length unit cancels). Flow rate and dissipation are per unit depth.

// every per-cell and per-DOF vector is sized nx * ny or 2 (nx + 1)(ny + 1) here, after Problem::check
#![allow(clippy::indexing_slicing, clippy::needless_range_loop)]

use crate::linalg::{Stop, minres};
use crate::mg2d::{Cells, Hierarchy, Level, Mat8, Settings as MgSettings, cell_dofs};

/// Largest grid (native only: the plugin entry caps its own). A grid of open fluid and solid cells keeps one
/// shared matrix on its fine level; any 0 < α < ∞ makes it keep a full 8 x 8 matrix per cell (512 B more).
pub const MAX_CELLS: usize = 1 << 20;
/// β of the jump term β h² / μ per macro-element inner edge. On a plate across a channel, 128 cells high, the
/// pressure loss is 0.03 % off the converged value (extrapolated from plain Q1–P0 at 64 to 256 cells high) at
/// 1/8 (0.34 % at 1/16, 1.06 % unstabilised); 1/4 overshoots
/// (−2 % at 32 cells high). Steps barely change between 1/16 and 1/8.
pub const STABILISATION: f64 = 0.125;
pub const MAX_ITERATIONS: usize = 100_000;

/// An edge of the grid.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side {
    /// x = 0
    Left,
    /// x = nx h
    Right,
    /// y = 0
    Bottom,
    /// y = ny h
    Top,
}

/// An opening on one edge: `cells` cell faces from node `start` along the side (bottom to top on the
/// left and right sides, left to right on the bottom and top).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Port {
    pub side: Side,
    pub start: usize,
    pub cells: usize,
}

impl Port {
    /// The opening's nodes, `cells + 1` of them, in order along the side.
    fn nodes(self, nx: usize, ny: usize) -> impl Iterator<Item = usize> {
        let n = ny + 1;
        (self.start..=self.start + self.cells).map(move |k| match self.side {
            Side::Left => k,
            Side::Right => nx * n + k,
            Side::Bottom => k * n,
            Side::Top => k * n + ny,
        })
    }

    /// The grid cells along the opening (grid order `ex * ny + ey`).
    fn cells_along(self, nx: usize, ny: usize) -> impl Iterator<Item = usize> {
        (self.start..self.start + self.cells).map(move |k| match self.side {
            Side::Left => k,
            Side::Right => (nx - 1) * ny + k,
            Side::Bottom => k * ny,
            Side::Top => k * ny + ny - 1,
        })
    }

    /// Unit normal pointing into the grid.
    fn inward(self) -> [f64; 2] {
        match self.side {
            Side::Left => [1.0, 0.0],
            Side::Right => [-1.0, 0.0],
            Side::Bottom => [0.0, 1.0],
            Side::Top => [0.0, -1.0],
        }
    }

    fn side_cells(self, nx: usize, ny: usize) -> usize {
        match self.side {
            Side::Left | Side::Right => ny,
            Side::Bottom | Side::Top => nx,
        }
    }
}

/// Solver settings.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Settings {
    /// Stop when the residual, in the preconditioner's norm, has fallen to this share of its start value.
    pub tol: f64,
    /// MINRES steps at most (each costs one multigrid V-cycle).
    pub max_iterations: usize,
}

impl Default for Settings {
    fn default() -> Self {
        Self { tol: 1e-10, max_iterations: 5_000 }
    }
}

/// A flow problem on an `nx` x `ny` grid.
#[derive(Clone, Debug)]
pub struct Problem {
    pub nx: usize,
    pub ny: usize,
    /// Cell size.
    pub h: f64,
    /// Dynamic viscosity μ.
    pub mu: f64,
    /// Inverse permeability α per cell, grid order `ex * ny + ey`: 0 = open fluid, `f64::INFINITY` = solid
    /// (its nodes are held still and its pressure is 0). The flow needs a path from the inlet to the outlet
    /// through cell faces that have a node off the walls, so at least 2 cells wide.
    pub alpha: Vec<f64>,
    pub inlet: Port,
    /// Normal speed into the grid at each inlet node (`inlet.cells + 1` values); see [`parabolic`].
    pub inlet_speed: Vec<f64>,
    pub outlet: Port,
    pub settings: Settings,
}

/// The solved flow.
#[derive(Clone, Debug)]
pub struct Flow {
    /// Velocity, 2 per node (mg2d numbering).
    pub velocity: Vec<f64>,
    /// Pressure per cell (grid order), 0 at a fully developed outlet and in solid cells.
    pub pressure: Vec<f64>,
    /// Flow rate in through the inlet.
    pub inflow: f64,
    /// Flow rate out through the outlet (equals `inflow` up to the solver tolerance).
    pub outflow: f64,
    /// Power turned into heat: ∫ μ|∇u|² + α|u|².
    pub dissipation: f64,
    /// Dissipation / inflow: the total pressure loss from inlet to outlet (exact for Stokes flow with a
    /// do-nothing outlet), the quantity Borrvall and Petersson minimise.
    pub pressure_drop: f64,
    /// Mean pressure of the cells along the inlet: a cross-check of `pressure_drop` when the inlet flow is
    /// fully developed.
    pub inlet_pressure: f64,
    /// Largest net outflow of a macro-element at the stop, as a share of the flux through one face at the mean
    /// inlet speed (single cells trade up to a few tenths of that inside their macro-element).
    pub divergence: f64,
    /// MINRES steps taken.
    pub iterations: usize,
    /// Converged (residual below `tol`), IterationLimit (out of steps) or Breakdown (NaN or a broken preconditioner).
    pub stop: Stop,
}

/// A parabolic inlet profile over `cells` faces with continuous mean `mean`: one speed per node, 0 at both
/// ends. The grid carries its trapezoid flux, (1 − 1/cells²) of mean × width.
pub fn parabolic(cells: usize, mean: f64) -> Vec<f64> {
    let n = cells.max(1) as f64;
    (0..=cells)
        .map(|k| {
            let s = k as f64 / n;
            6.0 * mean * s * (1.0 - s)
        })
        .collect()
}

/// Flux through an opening with nodal normal speeds `v` and face length `h` (trapezoid, exact for Q1).
fn flux(v: &[f64], h: f64) -> f64 {
    v.windows(2).map(|w| 0.5 * h * (w[0] + w[1])).sum()
}

/// The matrices of a square cell of size `h`: vector Laplacian (free of h in 2D), consistent mass, and
/// the divergence row b (b · u_e = ∫ div u over the cell). 2 x 2 Gauss is exact for all three.
pub fn element_matrices(h: f64) -> (Mat8, Mat8, [f64; 8]) {
    // corners in mg2d's cell order: (0,0), (1,0), (1,1), (0,1)
    const CORNERS: [(bool, bool); 4] = [(false, false), (true, false), (true, true), (false, true)];
    let g = 0.5 / 3f64.sqrt();
    let (mut l, mut m, mut b) = ([[0.0; 8]; 8], [[0.0; 8]; 8], [0.0; 8]);
    for xi in [0.5 - g, 0.5 + g] {
        for eta in [0.5 - g, 0.5 + g] {
            let w = 0.25;
            let shape = CORNERS.map(|(right, up)| {
                let (fx, dx) = if right { (xi, 1.0) } else { (1.0 - xi, -1.0) };
                let (fy, dy) = if up { (eta, 1.0) } else { (1.0 - eta, -1.0) };
                (fx * fy, [dx * fy, fx * dy])
            });
            for (a, (na, ga)) in shape.iter().enumerate() {
                for c in 0..2 {
                    b[2 * a + c] += w * h * ga[c];
                }
                for (bn, (nb, gb)) in shape.iter().enumerate() {
                    let lab = w * (ga[0] * gb[0] + ga[1] * gb[1]);
                    let mab = w * h * h * na * nb;
                    for c in 0..2 {
                        l[2 * a + c][2 * bn + c] += lab;
                        m[2 * a + c][2 * bn + c] += mab;
                    }
                }
            }
        }
    }
    (l, m, b)
}

impl Problem {
    pub fn check(&self) -> Result<(), String> {
        let (nx, ny) = (self.nx, self.ny);
        if nx < 2 || ny < 2 {
            return Err("the grid needs at least 2 cells per side".into());
        }
        if nx.checked_mul(ny).is_none_or(|c| c > MAX_CELLS) {
            return Err(format!("the grid may have at most {MAX_CELLS} cells"));
        }
        if !(self.h > 0.0 && self.h.is_finite() && self.mu > 0.0 && self.mu.is_finite()) {
            return Err("the cell size and the viscosity must be positive numbers".into());
        }
        if self.alpha.len() != nx * ny || self.alpha.iter().any(|a| !(*a >= 0.0)) {
            return Err(format!("give one inverse permeability per cell ({} cells), each 0 or more (infinite: solid)", nx * ny));
        }
        for (name, port) in [("inlet", self.inlet), ("outlet", self.outlet)] {
            if port.cells < 2 || port.start.checked_add(port.cells).is_none_or(|end| end > port.side_cells(nx, ny)) {
                return Err(format!("the {name} must span 2 or more cell faces inside its side"));
            }
        }
        let inlet: Vec<usize> = self.inlet.nodes(nx, ny).collect();
        if self.outlet.nodes(nx, ny).any(|n| inlet.contains(&n)) {
            return Err("the inlet and the outlet must not touch".into());
        }
        if self.inlet_speed.len() != self.inlet.cells + 1 || self.inlet_speed.iter().any(|v| !v.is_finite()) {
            return Err(format!("give one finite inlet speed per inlet node ({} nodes)", self.inlet.cells + 1));
        }
        let q = flux(&self.inlet_speed, self.h);
        if !(q > 0.0 && q.is_finite()) {
            return Err("the inlet speeds must let a finite flow in".into());
        }
        let s = &self.settings;
        if !(s.tol > 0.0 && s.tol < 1.0) {
            return Err("the tolerance must lie between 0 and 1".into());
        }
        if !(1..=MAX_ITERATIONS).contains(&s.max_iterations) {
            return Err(format!("allow 1 to {MAX_ITERATIONS} solver steps"));
        }
        Ok(())
    }
}

/// Solves the flow; `Err` only for a problem that fails [`Problem::check`] or does not fit in floating point.
pub fn solve(p: &Problem) -> Result<Flow, String> {
    p.check()?;
    let (nx, ny, h, mu) = (p.nx, p.ny, p.h, p.mu);
    let (ndof, ncell) = (2 * (nx + 1) * (ny + 1), nx * ny);
    let (l, m, b) = element_matrices(h);
    let cell_matrix = |alpha: f64| -> Mat8 {
        let mut k = [[0.0; 8]; 8];
        for r in 0..8 {
            for c in 0..8 {
                k[r][c] = mu * l[r][c] + alpha * m[r][c];
            }
        }
        k
    };
    let solid: Vec<bool> = p.alpha.iter().map(|a| a.is_infinite()).collect();
    // a solid cell's nodes are all held, so its matrix only needs to be finite
    let cells = if p.alpha.iter().all(|a| *a == 0.0 || a.is_infinite()) {
        Cells::Scaled { ke: Box::new(cell_matrix(0.0)), modulus: vec![1.0; ncell] }
    } else {
        Cells::Full(p.alpha.iter().map(|a| cell_matrix(if a.is_finite() { *a } else { 0.0 })).collect())
    };
    let finite = match &cells {
        Cells::Scaled { ke, .. } => ke.iter().flatten().all(|v| v.is_finite()),
        Cells::Full(all) => all.iter().flatten().flatten().all(|v| v.is_finite()),
    };
    if !finite {
        return Err("the cell size, viscosity or inverse permeability is too large to compute with".into());
    }

    // Walls hold every edge node; the outlet frees its inner nodes; solid cells hold theirs; the inlet holds its
    // given speeds.
    let mut fixed = vec![false; ndof];
    for i in 0..=nx {
        for j in 0..=ny {
            if i == 0 || i == nx || j == 0 || j == ny {
                let n = i * (ny + 1) + j;
                fixed[2 * n] = true;
                fixed[2 * n + 1] = true;
            }
        }
    }
    for n in p.outlet.nodes(nx, ny).skip(1).take(p.outlet.cells - 1) {
        fixed[2 * n] = false;
        fixed[2 * n + 1] = false;
    }
    let dofs_of = |e: usize| cell_dofs(ny, e / ny, e % ny);
    for e in (0..ncell).filter(|e| solid[*e]) {
        for d in dofs_of(e) {
            fixed[d] = true;
        }
    }
    let mut lifted = vec![0.0; ndof];
    let into = p.inlet.inward();
    for (n, v) in p.inlet.nodes(nx, ny).zip(&p.inlet_speed) {
        lifted[2 * n] = v * into[0];
        lifted[2 * n + 1] = v * into[1];
    }

    let mg = Hierarchy::new(Level { nx, ny, cells, fixed: fixed.clone() }, MgSettings::default());
    let Some(k) = mg.fine() else {
        return Err("the multigrid has no fine level".into());
    };
    let net_outflow = |u: &[f64]| -> Vec<f64> { (0..ncell).map(|e| dofs_of(e).iter().zip(&b).map(|(d, bv)| u[*d] * bv).sum()).collect() };
    // The Schur complement B K⁻¹ Bᵀ of a cell scales like h² / μ in open fluid and like h² / (α h²) where the
    // Brinkman term dominates: r / h² below is the inverse, the pressure block's preconditioner.
    let resistance: Vec<f64> = p.alpha.iter().map(|a| if a.is_finite() { mu + a * h * h / 4.0 } else { mu }).collect();
    // Macro-elements: 2 x 2 cells, 3 wide in the last column or row of an odd grid. Jumps couple the fluid cells
    // of one macro-element, scaled like the Schur complement (the weaker of the two cells).
    let group = |i: usize, n: usize| (i / 2).min(n / 2 - 1);
    let mut jumps: Vec<(usize, usize, f64)> = Vec::new();
    for e in (0..ncell).filter(|e| !solid[*e]) {
        let (ex, ey) = (e / ny, e % ny);
        for (next, same) in [(e + ny, ex + 1 < nx && group(ex, nx) == group(ex + 1, nx)), (e + 1, ey + 1 < ny && group(ey, ny) == group(ey + 1, ny))]
        {
            if same && !solid[next] {
                jumps.push((e, next, STABILISATION * h * h / resistance[e].max(resistance[next])));
            }
        }
    }
    // x = (w, p) with u = lifted + w: K w − Bᵀp = −K lifted and −B w − C p = B lifted; rows and columns of held
    // DOFs are left out, so the operator stays symmetric. A solid cell's pressure row is −(h² / μ) p = 0.
    let apply = |x: &[f64], y: &mut [f64]| {
        let (xu, xp) = x.split_at(ndof);
        let (yu, yp) = y.split_at_mut(ndof);
        k.apply(xu, yu);
        for e in 0..ncell {
            let mut out = 0.0;
            for (d, bv) in dofs_of(e).iter().zip(&b) {
                if !fixed[*d] {
                    yu[*d] -= xp[e] * bv;
                    out += xu[*d] * bv;
                }
            }
            yp[e] = -out;
            if solid[e] {
                yp[e] -= xp[e] * h * h / mu;
            }
        }
        for &(a, b, c) in &jumps {
            let j = c * (xp[a] - xp[b]);
            yp[a] -= j;
            yp[b] += j;
        }
    };
    let pressure_scale: Vec<f64> = resistance.iter().map(|r| r / (h * h)).collect();
    let precondition = |r: &[f64], z: &mut [f64]| {
        let (ru, rp) = r.split_at(ndof);
        let (zu, zp) = z.split_at_mut(ndof);
        for ((zi, v), held) in zu.iter_mut().zip(mg.precondition(ru)).zip(&fixed) {
            *zi = if *held { 0.0 } else { v };
        }
        for ((zi, ri), sc) in zp.iter_mut().zip(rp).zip(&pressure_scale) {
            *zi = ri * sc;
        }
    };
    let mut f = vec![0.0; ndof + ncell];
    let (fu, fp) = f.split_at_mut(ndof);
    k.apply(&lifted, fu);
    fu.iter_mut().for_each(|v| *v = -*v);
    for ((fi, d), s) in fp.iter_mut().zip(net_outflow(&lifted)).zip(&solid) {
        *fi = if *s { 0.0 } else { d };
    }
    let mut x = vec![0.0; ndof + ncell];
    let report = minres(apply, precondition, &f, &mut x, p.settings.tol, p.settings.max_iterations);
    let (w, pressure) = x.split_at(ndof);
    let u: Vec<f64> = lifted.iter().zip(w).map(|(a, b)| a + b).collect();
    let inflow = flux(&p.inlet_speed, h);
    let face_flux = inflow / p.inlet.cells as f64; // flux through one face at the mean inlet speed
    let mut groups = vec![0.0; (nx / 2) * (ny / 2)];
    for (e, out) in net_outflow(&u).iter().enumerate() {
        groups[group(e / ny, nx) * (ny / 2) + group(e % ny, ny)] += out;
    }
    let divergence = groups.iter().fold(0.0f64, |a, d| a.max(d.abs())) / face_flux;
    let stop = if divergence.is_finite() { report.stop } else { Stop::Breakdown };

    let mut dissipation = 0.0;
    for ex in 0..nx {
        for ey in 0..ny {
            let e = ex * ny + ey;
            if solid[e] {
                continue;
            }
            let ue = dofs_of(e).map(|d| u[d]);
            for r in 0..8 {
                for c in 0..8 {
                    dissipation += ue[r] * (mu * l[r][c] + p.alpha[e] * m[r][c]) * ue[c];
                }
            }
        }
    }
    let out = p.outlet.inward();
    let outlet_speed: Vec<f64> = p.outlet.nodes(nx, ny).map(|n| -(u[2 * n] * out[0] + u[2 * n + 1] * out[1])).collect();
    let inlet_pressure = p.inlet.cells_along(nx, ny).map(|e| pressure[e]).sum::<f64>() / p.inlet.cells as f64;
    Ok(Flow {
        velocity: u,
        pressure: pressure.to_vec(),
        inflow,
        outflow: flux(&outlet_speed, h),
        dissipation,
        pressure_drop: dissipation / inflow,
        inlet_pressure,
        divergence,
        iterations: report.iterations,
        stop,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A straight channel `len` heights long and 1 high, `ny` cells across, inlet on the left, outlet on the right.
    fn channel(ny: usize, len: usize, alpha: impl Fn(usize, usize) -> f64, inlet_speed: Vec<f64>) -> Problem {
        let nx = len * ny;
        Problem {
            nx,
            ny,
            h: 1.0 / ny as f64,
            mu: 1.0,
            alpha: (0..nx).flat_map(|ex| (0..ny).map(move |ey| (ex, ey))).map(|(ex, ey)| alpha(ex, ey)).collect(),
            inlet: Port { side: Side::Left, start: 0, cells: ny },
            inlet_speed,
            outlet: Port { side: Side::Right, start: 0, cells: ny },
            settings: Settings::default(),
        }
    }

    /// x speed at node (i, j).
    fn ux(f: &Flow, ny: usize, i: usize, j: usize) -> f64 {
        f.velocity[2 * (i * (ny + 1) + j)]
    }

    #[test]
    fn element_matrices_match_the_bilinear_square() {
        let h = 0.3;
        let (l, m, b) = element_matrices(h);
        for r in 0..8 {
            for c in 0..8 {
                assert!((l[r][c] - l[c][r]).abs() < 1e-14 && (m[r][c] - m[c][r]).abs() < 1e-14);
            }
            assert!(l[r].iter().sum::<f64>().abs() < 1e-14, "Laplacian rows sum to 0");
        }
        // scalar Q1 stiffness: 2/3 on the diagonal, −1/6 to a neighbour corner, −1/3 across; mass h²/9 on the diagonal
        assert!((l[0][0] - 2.0 / 3.0).abs() < 1e-14 && (l[0][2] + 1.0 / 6.0).abs() < 1e-14 && (l[0][4] + 1.0 / 3.0).abs() < 1e-14);
        assert!((m[0][0] - h * h / 9.0).abs() < 1e-14);
        for c in 0..2 {
            let total: f64 = (0..4).flat_map(|a| (0..4).map(move |bn| (a, bn))).map(|(a, bn)| m[2 * a + c][2 * bn + c]).sum();
            assert!((total - h * h).abs() < 1e-14, "mass sums to the cell area");
            assert!((0..4).map(|a| b[2 * a + c]).sum::<f64>().abs() < 1e-14);
        }
        assert!(b.iter().all(|v| (v.abs() - h / 2.0).abs() < 1e-14));
    }

    #[test]
    fn poiseuille_flow_converges_at_second_order() {
        // Plain Q1–P0 is exact here; the jump term moves a little mass between the columns of each macro-element
        // (a linear pressure jumps across them), an O(h²) error: Δp 1.6 % low at 8 cells high, 0.1 % at 32.
        let exact = 12.0 * 4.0; // 12 μ U L / H²
        let mut errors = Vec::new();
        for ny in [8, 9, 16, 32] {
            let mut p = channel(ny, 4, |_, _| 0.0, parabolic(ny, 1.0));
            p.settings.tol = 1e-12;
            let f = solve(&p).unwrap();
            assert_eq!(f.stop, Stop::Converged, "ny {ny}: {f:?}");
            assert!(f.divergence < 1e-9 && (f.inflow - f.outflow).abs() < 1e-9 * f.inflow, "ny {ny}: mass {f:?}");
            let i = 2 * ny; // mid-length
            let speed = (0..=ny).map(|j| (ux(&f, ny, i, j) - 6.0 * (j as f64 / ny as f64) * (1.0 - j as f64 / ny as f64)).abs()).fold(0.0, f64::max);
            // the cells along the inlet sit half a cell in: p = Δp (1 − h / 2L)
            let inlet = exact * (1.0 - 0.5 / (4.0 * ny as f64));
            assert!((f.inlet_pressure / inlet - 1.0).abs() < 0.02, "ny {ny}: inlet p {} vs {inlet}", f.inlet_pressure);
            let drop = f.pressure_drop / exact - 1.0;
            assert!(drop.abs() < 0.02 && speed < 0.01, "ny {ny}: Δp off {drop:.2e}, speed off {speed:.2e}");
            println!("Poiseuille ny {ny}: Δp off {drop:.3e}, speed off {speed:.3e}, {} steps", f.iterations);
            if ny != 9 {
                errors.push((drop.abs(), speed));
            }
        }
        for pair in errors.windows(2) {
            let (drop, speed) = ((pair[0].0 / pair[1].0).log2(), (pair[0].1 / pair[1].1).log2());
            assert!(drop > 1.9 && speed > 1.5, "observed orders: Δp {drop}, speed {speed}");
        }
    }

    #[test]
    fn brinkman_channel_matches_the_cosh_profile_at_second_order() {
        // −μu'' + αu = G across a channel 1 high: u = (G/α)(1 − cosh((y − 1/2)/δ) / cosh(1/2δ)), δ = √(μ/α)
        let delta: f64 = 0.25;
        let alpha = 1.0 / (delta * delta);
        let shape = |y: f64| 1.0 - ((y - 0.5) / delta).cosh() / (0.5 / delta).cosh();
        let c = 1.0 / (1.0 - 2.0 * delta * (0.5 / delta).tanh()); // G/α for mean speed 1
        let exact_drop = alpha * c * 4.0; // G L
        let mut errors = Vec::new();
        for ny in [16, 32, 64] {
            let speeds = (0..=ny).map(|j| c * shape(j as f64 / ny as f64)).collect();
            let f = solve(&channel(ny, 4, |_, _| alpha, speeds)).unwrap();
            assert_eq!(f.stop, Stop::Converged, "ny {ny}");
            let i = 2 * ny;
            let err = (0..=ny).map(|j| (ux(&f, ny, i, j) - c * shape(j as f64 / ny as f64)).abs()).fold(0.0, f64::max);
            println!("Brinkman ny {ny}: max error {err:.3e}, Δp {:.6} vs {exact_drop:.6}, {} steps", f.pressure_drop, f.iterations);
            if ny == 32 {
                assert!((f.pressure_drop - exact_drop).abs() < 0.005 * exact_drop);
            }
            errors.push(err);
        }
        for pair in errors.windows(2) {
            let order = (pair[0] / pair[1]).log2();
            assert!((1.7..2.3).contains(&order), "observed order {order}");
        }
    }

    #[test]
    fn a_solid_block_stops_the_flow_through_it_and_keeps_mass() {
        let ny = 16;
        let solid = |ex: usize, ey: usize| (28..36).contains(&ex) && ey < 8;
        let open = solve(&channel(ny, 4, |_, _| 0.0, parabolic(ny, 1.0))).unwrap();
        let blocked = channel(ny, 4, |ex, ey| if solid(ex, ey) { 1e4 * (ny * ny) as f64 } else { 0.0 }, parabolic(ny, 1.0));
        let f = solve(&blocked).unwrap();
        assert_eq!(f.stop, Stop::Converged, "{f:?}");
        assert!(f.divergence < 1e-6, "divergence {}", f.divergence);
        let inside = (29..36).flat_map(|i| (1..8).map(move |j| (i, j))).map(|(i, j)| {
            let n = 2 * (i * (ny + 1) + j);
            f.velocity[n].hypot(f.velocity[n + 1])
        });
        assert!(inside.fold(0.0, f64::max) < 1e-3, "flow through the block");
        assert!((f.inflow - f.outflow).abs() < 1e-6 * f.inflow, "in {} out {}", f.inflow, f.outflow);
        assert!(f.pressure_drop > 1.5 * open.pressure_drop, "the block raises the loss: {} vs {}", f.pressure_drop, open.pressure_drop);
        assert!((f.inlet_pressure - f.pressure_drop).abs() < 0.05 * f.pressure_drop, "inlet p {} vs Δp {}", f.inlet_pressure, f.pressure_drop);
        println!("block: Δp {:.4} (open {:.4}), {} steps", f.pressure_drop, open.pressure_drop, f.iterations);
    }

    #[test]
    fn solid_cells_keep_the_steps_flat_as_the_grid_refines() {
        // A plate across most of the channel as solid cells. Plain Q1–P0 doubled the steps per halving and
        // Brinkman walls still grow them; here they stay flat.
        let mut steps = Vec::new();
        let mut drops = Vec::new();
        for ny in [16, 32, 64] {
            let k = ny / 16;
            let plate = |ex: usize, ey: usize| (31 * k..33 * k).contains(&ex) && ey < 14 * k;
            let mut p = channel(ny, 4, |ex, ey| if plate(ex, ey) { f64::INFINITY } else { 0.0 }, parabolic(ny, 1.0));
            p.settings.tol = 1e-6;
            let f = solve(&p).unwrap();
            assert_eq!(f.stop, Stop::Converged, "ny {ny}");
            assert!(
                f.divergence < 1e-4 && (f.inflow - f.outflow).abs() < 1e-4 * f.inflow,
                "ny {ny}: mass {} {} {}",
                f.divergence,
                f.inflow,
                f.outflow
            );
            for i in 31 * k..=33 * k {
                for j in 0..=14 * k {
                    let n = 2 * (i * (ny + 1) + j);
                    assert_eq!((f.velocity[n], f.velocity[n + 1]), (0.0, 0.0), "ny {ny}: flow at plate node ({i}, {j})");
                }
            }
            assert!(f.pressure.iter().zip(&p.alpha).all(|(pr, a)| a.is_finite() || *pr == 0.0), "ny {ny}");
            println!("plate ny {ny}: Δp {:.3}, {} steps", f.pressure_drop, f.iterations);
            steps.push(f.iterations);
            drops.push(f.pressure_drop);
        }
        assert!(steps[2] <= steps[0] + 10, "steps {steps:?}");
        // the converged loss is about 1776 (estimated from plain Q1–P0 at 64, 128 and 256 cells high): 1.4 % low
        // at 16 cells high, 0.8 % high at 32, 0.2 % at 64 (plain Q1–P0 at 64: 2.9 % high)
        assert!((drops[1] / 1776.0 - 1.0).abs() < 0.015 && (drops[2] / 1776.0 - 1.0).abs() < 0.005, "Δp {drops:?}");
    }

    #[test]
    fn hostile_problems_are_refused_without_a_panic() {
        let good = channel(4, 2, |_, _| 0.0, parabolic(4, 1.0));
        assert!(solve(&good).is_ok());
        let mut cases: Vec<Problem> = Vec::new();
        let mut add = |change: &dyn Fn(&mut Problem)| {
            let mut p = good.clone();
            change(&mut p);
            cases.push(p);
        };
        add(&|p| p.nx = 0);
        add(&|p| p.ny = 1);
        add(&|p| p.nx = usize::MAX);
        add(&|p| p.nx = MAX_CELLS);
        add(&|p| p.h = f64::NAN);
        add(&|p| p.h = -1.0);
        add(&|p| p.h = 1e200);
        add(&|p| p.mu = 0.0);
        add(&|p| p.mu = f64::INFINITY);
        add(&|p| {
            p.alpha.pop();
        });
        add(&|p| p.alpha[3] = f64::NAN);
        add(&|p| p.alpha[3] = -1.0);
        add(&|p| p.outlet.cells = 1);
        add(&|p| p.outlet.start = 3);
        add(&|p| p.outlet.start = usize::MAX);
        add(&|p| p.outlet.side = Side::Left);
        add(&|p| {
            // inlet on the left from the bottom corner, outlet along the bottom from that same corner
            p.inlet.cells = 2;
            p.inlet_speed = parabolic(2, 1.0);
            p.outlet = Port { side: Side::Bottom, start: 0, cells: 2 };
        });
        add(&|p| p.inlet_speed.push(0.0));
        add(&|p| p.inlet_speed[1] = f64::NAN);
        add(&|p| p.inlet_speed = vec![0.0; 5]);
        add(&|p| p.inlet_speed = vec![-1.0; 5]);
        add(&|p| p.inlet_speed = vec![1e308; 5]);
        add(&|p| p.settings.tol = f64::NAN);
        add(&|p| p.settings.tol = 0.0);
        add(&|p| p.settings.tol = 1.0);
        add(&|p| p.settings.max_iterations = 0);
        add(&|p| p.settings.max_iterations = MAX_ITERATIONS + 1);
        for (index, p) in cases.iter().enumerate() {
            assert!(solve(p).is_err(), "case {index} was accepted");
        }
        // a huge but finite α is allowed: it must solve or stop, never panic; an infinite one is a solid cell
        let mut extreme = good.clone();
        extreme.alpha[3] = 1e308;
        assert!(solve(&extreme).is_ok());
        extreme.alpha[3] = f64::INFINITY;
        assert!(solve(&extreme).is_ok_and(|f| f.velocity.iter().all(|v| v.is_finite()) && f.pressure[3] == 0.0));
        // fluid shut in by solid cells (no path to the outlet) cannot take the inflow: a stop, not a panic
        let mut shut = good.clone();
        shut.alpha.iter_mut().skip(2 * 4).take(4).for_each(|a| *a = f64::INFINITY);
        assert!(solve(&shut).is_ok_and(|f| f.stop != Stop::Converged));
        // out of steps is a result, not an error
        let mut short = good.clone();
        short.settings.max_iterations = 1;
        assert_eq!(solve(&short).map(|f| f.stop).ok(), Some(Stop::IterationLimit));
    }
}
