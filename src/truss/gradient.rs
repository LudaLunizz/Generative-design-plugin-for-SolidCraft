//! Gradient-based bar sizing: the lightest areas for a given set of bars, with a strength limit and an
//! Euler buckling limit on every bar under every load case.
//!
//! The fully stressed design in the parent module gives each bar the area its own force needs, round
//! after round. In a truss with more bars than it needs (statically indeterminate) a thinner bar sheds
//! load on its neighbours, and a bar that is pushed gets thicker for buckling, which pulls load to it:
//! the forces depend on all the areas, and the lightest set of areas is not the fully stressed one.
//! This module counts that.
//!
//! Method (sequential convex programming, the CONLIN form of the method of moving asymptotes):
//!
//! * minimise the bar volume sum(L_i a_i) over the areas a_i, a_i between the smallest printable
//!   area and a cap;
//! * for each bar i and load case c three constraints g <= 0, with N the axial force (pulled > 0):
//!   pulled strength `sf lf N / (S a) - 1`, pushed strength `sf lf (-N) / (S a) - 1` and Euler
//!   buckling `4 sf (-N) (kL)^2 / (pi E a^2) - 1` (the cross-section is round, so I = a^2 / 4 pi);
//! * the force sensitivities come from one adjoint solve per bar (`dN_i/da_j = delta_ij N_i / a_i -
//!   E a_i G_ij N_j / (L_i a_j)`, `G = B' K^-1 B`), exact for the pin-jointed truss;
//! * each round replaces every constraint by its convex approximation (linear in a_j where the
//!   derivative is positive, in 1/a_j where it is negative), with move limits, and solves that
//!   subproblem through its dual (a few hundred multipliers, projected gradient ascent);
//! * the lightest iterate that meets every constraint is kept, so the result is never less safe than
//!   the start, and the caller checks it again with the plain truss solve.
//!
//! The areas never go below the floor, which keeps the vanishing-bar singularity (a bar that would
//! shrink to nothing makes a stress constraint unreachable) out of the problem.

#![allow(clippy::needless_range_loop)] // dense numeric loops that index several arrays by one counter

use super::{PI, Spec, layer_factor, norm, sub};

/// A constraint counts as met when it is this close to its limit (an area is within 0.05 % of it).
const FEAS: f64 = 5e-4;
const MAX_ROUNDS: usize = 60;
const MAX_DUAL: usize = 4000;
/// The largest move of an area in one round, as a share of it, and the cap on any area (times the start).
const MOVE: f64 = 0.3;
const CAP: f64 = 8.0;
/// Dual evaluations times constraints times bars, summed over the rounds: the work the plugin allows itself
/// (a plugin call has 30 s in the wasm sandbox, and the build of the bars needs most of it). The best
/// design so far is kept when it runs out.
const WORK_LIMIT: f64 = 4e8;
/// More bars than this (a 4 x 4 grid with four layers and every bar kept) and the fully stressed design stands.
const MAX_BARS: usize = 80;

/// The truss as the optimiser sees it: degrees of freedom, bar geometry, load vectors.
struct Frame<'a> {
    s: &'a Spec,
    n: usize,
    len: Vec<f64>,
    /// Per bar: (degree of freedom, direction cosine with a sign) for the free ends.
    idx: Vec<Vec<(usize, f64)>>,
    lf_pull: Vec<f64>,
    lf_push: Vec<f64>,
    /// Per load case: the force vector.
    loads: Vec<Vec<f64>>,
}

/// Constraints and their derivatives at one set of areas.
struct Analysis {
    /// Axial force per case and bar (N), index `case * bars + bar`.
    #[cfg_attr(not(test), allow(dead_code))]
    force: Vec<f64>,
    /// The constraint values, index `(case * bars + bar) * 3 + kind`.
    g: Vec<f64>,
    /// d g / d area, `g.len()` rows of `bars` columns.
    jac: Vec<f64>,
}

impl<'a> Frame<'a> {
    fn new(s: &'a Spec, nodes: &[[f64; 3]], held: &[bool], tip: usize, pairs: &[(usize, usize)]) -> Option<Self> {
        let mut dof = vec![usize::MAX; nodes.len()];
        let mut n = 0;
        for &(a, b) in pairs {
            for v in [a, b] {
                if !held[v] && dof[v] == usize::MAX {
                    dof[v] = n;
                    n += 3;
                }
            }
        }
        if dof[tip] == usize::MAX {
            return None;
        }
        let (mut len, mut idx, mut lf_pull, mut lf_push) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for &(a, b) in pairs {
            let d = sub(nodes[b], nodes[a]);
            let l = norm(d);
            if !l.is_finite() || l <= 0.0 {
                return None;
            }
            let c = [d[0] / l, d[1] / l, d[2] / l];
            let mut v = Vec::new();
            for (node, sign) in [(a, -1.0), (b, 1.0)] {
                if dof[node] != usize::MAX {
                    for r in 0..3 {
                        v.push((dof[node] + r, sign * c[r]));
                    }
                }
            }
            len.push(l);
            idx.push(v);
            lf_pull.push(layer_factor(s, c, /* pulled = */ true));
            lf_push.push(layer_factor(s, c, /* pulled = */ false));
        }
        let loads = s
            .cases
            .iter()
            .map(|(_, f)| {
                let mut v = vec![0.0; n];
                for r in 0..3 {
                    v[dof[tip] + r] = f[r];
                }
                v
            })
            .collect();
        Some(Self { s, n, len, idx, lf_pull, lf_push, loads })
    }

    fn bars(&self) -> usize {
        self.len.len()
    }

    /// The constraint values and their derivatives with respect to every area. None when the truss
    /// cannot be solved (a mechanism).
    fn analyse(&self, area: &[f64]) -> Option<Analysis> {
        let (n, nb, s) = (self.n, self.bars(), self.s);
        let mut k = vec![0.0; n * n];
        let mut kmax: f64 = 0.0;
        for i in 0..nb {
            let stiff = s.e_mpa * area[i] / self.len[i];
            kmax = kmax.max(stiff);
            for &(p, cp) in &self.idx[i] {
                for &(q, cq) in &self.idx[i] {
                    k[p * n + q] += stiff * cp * cq;
                }
            }
        }
        for i in 0..n {
            k[i * n + i] += 1e-9 * kmax.max(1e-30);
        }
        if !cholesky(&mut k, n) {
            return None;
        }
        // y_j = K^-1 b_j for every bar, and G_ij = b_i . y_j
        let mut y = vec![0.0; nb * n];
        for j in 0..nb {
            let row = &mut y[j * n..(j + 1) * n];
            for &(p, c) in &self.idx[j] {
                row[p] += c;
            }
            chol_solve(&k, n, row);
        }
        let g_ij = |i: usize, j: usize| -> f64 { self.idx[i].iter().map(|&(p, c)| c * y[j * n + p]).sum() };
        let m = self.loads.len() * nb * 3;
        let (mut force, mut g, mut jac) = (vec![0.0; self.loads.len() * nb], vec![0.0; m], vec![0.0; m * nb]);
        for (c, load) in self.loads.iter().enumerate() {
            let mut u = load.clone();
            chol_solve(&k, n, &mut u);
            for i in 0..nb {
                let elong: f64 = self.idx[i].iter().map(|&(p, cc)| cc * u[p]).sum();
                force[c * nb + i] = s.e_mpa * area[i] / self.len[i] * elong;
            }
            for i in 0..nb {
                let ni = force[c * nb + i];
                let kappa = 4.0 * s.sf * (s.buckle_k * self.len[i]).powi(2) / (PI * s.e_mpa);
                let (pull, push) = (s.sf * self.lf_pull[i] / s.strength_mpa, s.sf * self.lf_push[i] / s.strength_mpa);
                let row = (c * nb + i) * 3;
                g[row] = pull * ni / area[i] - 1.0;
                g[row + 1] = -push * ni / area[i] - 1.0;
                g[row + 2] = -kappa * ni / (area[i] * area[i]) - 1.0;
                for j in 0..nb {
                    // d N_i / d a_j
                    let mut dn = -s.e_mpa * area[i] * g_ij(i, j) * force[c * nb + j] / (self.len[i] * area[j]);
                    if i == j {
                        dn += ni / area[i];
                    }
                    // N_i / a_i and N_i / a_i^2 change with a_i too
                    let (d_over_a, d_over_a2) = if i == j {
                        (dn / area[i] - ni / (area[i] * area[i]), dn / (area[i] * area[i]) - 2.0 * ni / area[i].powi(3))
                    } else {
                        (dn / area[i], dn / (area[i] * area[i]))
                    };
                    jac[row * nb + j] = pull * d_over_a;
                    jac[(row + 1) * nb + j] = -push * d_over_a;
                    jac[(row + 2) * nb + j] = -kappa * d_over_a2;
                }
            }
        }
        Some(Analysis { force, g, jac })
    }
}

/// Cholesky factor of a symmetric positive definite matrix, in place (lower triangle). False when it
/// is not positive definite.
fn cholesky(k: &mut [f64], n: usize) -> bool {
    for j in 0..n {
        let mut s = k[j * n + j];
        for p in 0..j {
            s -= k[j * n + p] * k[j * n + p];
        }
        if s <= 0.0 || !s.is_finite() {
            return false;
        }
        let ljj = s.sqrt();
        k[j * n + j] = ljj;
        for i in j + 1..n {
            let mut s = k[i * n + j];
            for p in 0..j {
                s -= k[i * n + p] * k[j * n + p];
            }
            k[i * n + j] = s / ljj;
        }
    }
    true
}

/// Solves K x = b with the factor from [`cholesky`], b replaced by x.
fn chol_solve(l: &[f64], n: usize, b: &mut [f64]) {
    for i in 0..n {
        let mut s = b[i];
        for p in 0..i {
            s -= l[i * n + p] * b[p];
        }
        b[i] = s / l[i * n + i];
    }
    for i in (0..n).rev() {
        let mut s = b[i];
        for p in i + 1..n {
            s -= l[p * n + i] * b[p];
        }
        b[i] = s / l[i * n + i];
    }
}

/// The convex subproblem of one round, in areas relative to the current ones (x = a / a0):
/// minimise `w . x` subject to `c_k + sum_j P_kj x_j + Q_kj / x_j <= 0` and `lo <= x <= hi`.
struct Sub {
    w: Vec<f64>,
    p: Vec<f64>,
    q: Vec<f64>,
    c: Vec<f64>,
    lo: Vec<f64>,
    hi: Vec<f64>,
}

impl Sub {
    /// The dual function at `lam` (to maximise), its gradient (the constraint values at the minimiser)
    /// and the minimiser x.
    fn dual(&self, lam: &[f64], x: &mut [f64], grad: &mut [f64]) -> f64 {
        let nb = self.w.len();
        let mut ps = self.w.clone();
        let mut qs = vec![0.0; nb];
        for (k, l) in lam.iter().enumerate() {
            if *l > 0.0 {
                for j in 0..nb {
                    ps[j] += l * self.p[k * nb + j];
                    qs[j] += l * self.q[k * nb + j];
                }
            }
        }
        // the Lagrangian w.x + lam . (c + P x + Q / x), minimised over x one bar at a time
        let mut value = 0.0;
        for j in 0..nb {
            x[j] = if qs[j] <= 0.0 { self.lo[j] } else { (qs[j] / ps[j]).sqrt().clamp(self.lo[j], self.hi[j]) };
            value += ps[j] * x[j] + qs[j] / x[j];
        }
        for (k, gk) in grad.iter_mut().enumerate() {
            let mut v = self.c[k];
            for j in 0..nb {
                v += self.p[k * nb + j] * x[j] + self.q[k * nb + j] / x[j];
            }
            *gk = v;
            value += lam[k] * self.c[k];
        }
        value
    }

    /// Projected gradient ascent on the dual with Barzilai-Borwein steps and a backtracking check.
    /// Returns the minimiser for the final multipliers and the number of dual evaluations.
    fn solve(&self, lam: &mut [f64]) -> (Vec<f64>, usize) {
        let (nb, m) = (self.w.len(), lam.len());
        let mut x = vec![1.0; nb];
        let mut grad = vec![0.0; m];
        let mut value = self.dual(lam, &mut x, &mut grad);
        let mut evals = 1;
        let mut step = 1.0;
        let mut trial = vec![0.0; m];
        let mut x_trial = x.clone();
        let mut grad_trial = grad.clone();
        for _ in 0..MAX_DUAL {
            // done when every multiplier sits at its optimum: g <= 0 where lam = 0, g = 0 where lam > 0
            let resid = lam.iter().zip(&grad).map(|(l, g)| if *l > 0.0 { g.abs() } else { g.max(0.0) }).fold(0.0, f64::max);
            if resid < 1e-7 {
                break;
            }
            let mut accepted = false;
            for _ in 0..40 {
                for k in 0..m {
                    trial[k] = (lam[k] + step * grad[k]).max(0.0);
                }
                let v = self.dual(&trial, &mut x_trial, &mut grad_trial);
                evals += 1;
                let slope: f64 = (0..m).map(|k| grad[k] * (trial[k] - lam[k])).sum();
                if v >= value + 1e-4 * slope - 1e-14 * value.abs() {
                    accepted = true;
                    let (mut ss, mut sy) = (0.0, 0.0);
                    for k in 0..m {
                        let s = trial[k] - lam[k];
                        ss += s * s;
                        sy += s * (grad[k] - grad_trial[k]);
                    }
                    step = if sy > 1e-30 { (ss / sy).clamp(1e-6, 1e6) } else { (step * 2.0).min(1e6) };
                    lam.copy_from_slice(&trial);
                    x.copy_from_slice(&x_trial);
                    grad.copy_from_slice(&grad_trial);
                    value = v;
                    break;
                }
                step *= 0.5;
            }
            if !accepted {
                break;
            }
        }
        (x, evals)
    }
}

/// Sizes the bars `pairs` (given a fully stressed start that meets the limits) for the least volume.
/// Returns the areas and the rounds used, or None when nothing lighter that meets every limit was found.
pub(super) fn refine(s: &Spec, nodes: &[[f64; 3]], held: &[bool], tip: usize, pairs: &[(usize, usize)], start: &[f64]) -> Option<(Vec<f64>, usize)> {
    let frame = Frame::new(s, nodes, held, tip, pairs)?;
    let nb = frame.bars();
    if nb == 0 || nb > MAX_BARS || start.len() != nb {
        return None;
    }
    let floor = PI * s.d_min * s.d_min / 4.0;
    let cap: Vec<f64> = start.iter().map(|a| (CAP * a).max(floor)).collect();
    let volume = |a: &[f64]| -> f64 { a.iter().zip(&frame.len).map(|(a, l)| a * l).sum() };
    let m = frame.loads.len() * nb * 3;
    let mut a = start.to_vec();
    let mut lam = vec![0.0; m];
    let mut mv = MOVE;
    let mut best: Option<(Vec<f64>, f64)> = None;
    let mut calm = 0;
    let mut rounds = 0;
    let mut last_best_round = 0;
    let mut work = 0.0;
    for round in 0..MAX_ROUNDS {
        rounds = round + 1;
        let an = frame.analyse(&a)?;
        let gmax = an.g.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let v = volume(&a);
        let feasible = gmax <= FEAS;
        if feasible && best.as_ref().is_none_or(|(_, bv)| v < *bv) {
            // a step that gains next to nothing ends the run
            let gain = best.as_ref().map_or(f64::INFINITY, |(_, bv)| (bv - v) / bv);
            calm = if gain < 1e-5 { calm + 1 } else { 0 };
            best = Some((a.clone(), v));
            last_best_round = round;
        } else if round > last_best_round + 10 {
            break;
        }
        mv = if feasible { (mv * 1.15).min(MOVE) } else { mv * 0.6 };
        if calm >= 3 || mv < 0.01 {
            break;
        }
        // the convex subproblem around `a`, in areas relative to a
        let v0 = v;
        let w: Vec<f64> = (0..nb).map(|j| frame.len[j] * a[j] / v0).collect();
        let (mut p, mut q, mut c) = (vec![0.0; m * nb], vec![0.0; m * nb], vec![0.0; m]);
        for k in 0..m {
            let mut shift = an.g[k];
            for j in 0..nb {
                let d = an.jac[k * nb + j] * a[j];
                if d >= 0.0 {
                    p[k * nb + j] = d;
                } else {
                    q[k * nb + j] = -d;
                }
                shift -= d.abs();
            }
            c[k] = shift;
        }
        let lo: Vec<f64> = (0..nb).map(|j| (1.0 - mv).max(floor / a[j]).min(1.0)).collect();
        let hi: Vec<f64> = (0..nb).map(|j| (1.0 + mv).min(cap[j] / a[j]).max(1.0)).collect();
        let (x, evals) = Sub { w, p, q, c, lo, hi }.solve(&mut lam);
        work += evals as f64 * (m * nb) as f64;
        if work > WORK_LIMIT {
            break;
        }
        let next: Vec<f64> = a.iter().zip(&x).map(|(a, x)| a * x).collect();
        if next.iter().zip(&a).all(|(n, o)| (n - o).abs() <= 1e-9 * o) {
            break;
        }
        a = next;
    }
    let (best_a, best_v) = best?;
    (best_v < volume(start) * (1.0 - 1e-6)).then_some((best_a, rounds))
}

#[cfg(test)]
mod tests {
    use super::*;

    type Small = (Spec, Vec<[f64; 3]>, Vec<bool>, usize, Vec<(usize, usize)>);

    /// A small indeterminate truss: three bars from the wall to a tip, one in line with the load.
    fn small(layers: Option<(usize, f64)>) -> Small {
        let s = Spec {
            reach: 100.0,
            plate_w: 80.0,
            plate_h: 100.0,
            plate_t: 5.0,
            pad: 20.0,
            cases: vec![("a".into(), [0.0, 10.0, -80.0]), ("b".into(), [0.0, -10.0, -80.0])],
            e_mpa: 2000.0,
            strength_mpa: 40.0,
            layers,
            sf: 3.0,
            d_min: 2.0,
            buckle_k: 1.0,
            grid: 2,
            layers_n: 1,
            holes: vec![],
            hole_clear: 0.0,
            gradient: true,
        };
        let nodes = vec![[0.0, 0.0, 40.0], [0.0, 30.0, -30.0], [0.0, -30.0, -30.0], [0.0, 0.0, -45.0], [100.0, 0.0, 0.0]];
        let held = vec![true, true, true, true, false];
        let pairs = vec![(0, 4), (1, 4), (2, 4), (3, 4)];
        (s, nodes, held, 4, pairs)
    }

    #[test]
    fn jacobian_matches_finite_differences() {
        for layers in [None, Some((0, 1.6))] {
            let (s, nodes, held, tip, pairs) = small(layers);
            let frame = Frame::new(&s, &nodes, &held, tip, &pairs).unwrap();
            let a0 = vec![12.0, 9.0, 15.0, 7.0];
            let an = frame.analyse(&a0).unwrap();
            let nb = a0.len();
            for j in 0..nb {
                let h = 1e-5 * a0[j];
                let (mut up, mut dn) = (a0.clone(), a0.clone());
                up[j] += h;
                dn[j] -= h;
                let (gu, gd) = (frame.analyse(&up).unwrap().g, frame.analyse(&dn).unwrap().g);
                for k in 0..an.g.len() {
                    let fd = (gu[k] - gd[k]) / (2.0 * h);
                    let tol = 1e-4 * (fd.abs() + an.jac[k * nb + j].abs()) + 1e-9;
                    assert!((fd - an.jac[k * nb + j]).abs() < tol, "constraint {k}, bar {j}: finite difference {fd}, adjoint {}", an.jac[k * nb + j]);
                }
            }
        }
    }

    #[test]
    fn constraints_match_the_sizing_rule() {
        // at the area the fully stressed rule gives for a force, the pushed-buckling constraint is zero
        let (s, nodes, held, tip, pairs) = small(None);
        let frame = Frame::new(&s, &nodes, &held, tip, &pairs).unwrap();
        let a0 = vec![12.0, 9.0, 15.0, 7.0];
        let an = frame.analyse(&a0).unwrap();
        for (c, _) in s.cases.iter().enumerate() {
            for i in 0..pairs.len() {
                let n = an.force[c * pairs.len() + i];
                let l = frame.len[i];
                let need = super::super::needed_area(&s, [1.0, 0.0, 0.0], l, n);
                let worst = an.g[(c * pairs.len() + i) * 3..(c * pairs.len() + i) * 3 + 3].iter().copied().fold(f64::NEG_INFINITY, f64::max);
                // the constraint is met exactly when the area is at least what the rule needs
                assert_eq!(worst <= 1e-12, a0[i] >= need * (1.0 - 1e-12), "bar {i} case {c}: g {worst}, area {} vs needed {need}", a0[i]);
            }
        }
    }

    /// From an oversized start the optimiser must come down to the fully stressed volume or below, and
    /// every limit must hold at the result: it finds the optimum without being handed the answer.
    #[test]
    fn oversized_start_comes_down_to_the_fully_stressed_volume_or_below() {
        for layers in [None, Some((0, 1.6))] {
            let (s, nodes, held, tip, pairs) = small(layers);
            let floor = PI * s.d_min * s.d_min / 4.0;
            let mut fsd = vec![floor; pairs.len()];
            super::super::size(&s, &nodes, &held, tip, &pairs, &mut fsd, floor, 200).unwrap();
            let frame = Frame::new(&s, &nodes, &held, tip, &pairs).unwrap();
            let volume = |a: &[f64]| -> f64 { a.iter().zip(&frame.len).map(|(a, l)| a * l).sum() };
            let start: Vec<f64> = fsd.iter().map(|a| 3.0 * a).collect();
            let (area, rounds) = refine(&s, &nodes, &held, tip, &pairs, &start).expect("lighter than the start");
            assert!(rounds > 1);
            let g = frame.analyse(&area).unwrap().g;
            assert!(g.iter().all(|v| *v <= FEAS), "every limit holds: worst {:?}", g.iter().copied().fold(f64::NEG_INFINITY, f64::max));
            assert!(area.iter().all(|a| *a >= floor * (1.0 - 1e-9)), "never under the floor");
            assert!(volume(&area) <= volume(&fsd) * 1.001, "gradient {} against fully stressed {}", volume(&area), volume(&fsd));
        }
    }

    #[test]
    fn dual_solves_a_tiny_problem() {
        // minimise x1 + x2 subject to 1 / x1 + 1 / x2 <= 2 - 0 (c = -2 + 0): optimum x1 = x2 = 1
        let sub = Sub { w: vec![0.5, 0.5], p: vec![0.0, 0.0], q: vec![1.0, 1.0], c: vec![-2.0], lo: vec![0.2, 0.2], hi: vec![5.0, 5.0] };
        let mut lam = vec![0.0];
        let (x, _) = sub.solve(&mut lam);
        assert!((x[0] - 1.0).abs() < 1e-3 && (x[1] - 1.0).abs() < 1e-3, "{x:?}");
        assert!(lam[0] > 0.0);
    }
}
