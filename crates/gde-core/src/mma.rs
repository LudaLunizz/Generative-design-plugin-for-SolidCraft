//! The Method of Moving Asymptotes (Svanberg 1987; the 2007 form with artificial variables), for a
//! few constraints and many design variables. Written from the published algorithm (Svanberg, "MMA
//! and GCMMA - two methods for nonlinear optimization", 2007): Svanberg's own code is not used.
//!
//! The problem, in Svanberg's form:
//!
//! ```text
//! minimise   f0(x) + a0 z + sum_i (c_i y_i + d_i y_i^2 / 2)
//! subject to f_i(x) - a_i z - y_i <= 0,   xmin <= x <= xmax,   y >= 0, z >= 0
//! ```
//!
//! With a_i = 0 and large c_i this is the plain problem `min f0 s.t. f_i <= 0`. With f0 = 0, a0 = 1,
//! a_i = 1 it minimises `max_i f_i` (the worst case), with no extra design variable.
//!
//! Each call of [`Mma::update`] builds the convex separable model around the current design and
//! solves it with a primal-dual interior point method (Svanberg's `subsolv`). Only a dense
//! (m + 1) x (m + 1) system is solved per Newton step, so the cost per step is O(n m).
#![allow(clippy::indexing_slicing, clippy::needless_range_loop)] // every vector is sized n or m here; update() returns early on any other length

/// Settings and the history MMA keeps between iterations (asymptotes, last two designs).
pub struct Mma {
    n: usize,
    m: usize,
    /// Largest change of a variable per iteration, as a share of its range (the external move limit).
    pub move_limit: f64,
    pub asy_init: f64,
    pub asy_incr: f64,
    pub asy_decr: f64,
    low: Vec<f64>,
    upp: Vec<f64>,
    xold1: Vec<f64>,
    xold2: Vec<f64>,
    iter: usize,
}

/// The constraint side of one MMA call: values f_i(x) and gradients (one row per constraint).
pub struct Constraints<'a> {
    pub values: &'a [f64],
    pub gradients: &'a [Vec<f64>],
}

/// The extra terms of Svanberg's form (see the module notes).
pub struct Terms<'a> {
    pub a0: f64,
    pub a: &'a [f64],
    pub c: &'a [f64],
    pub d: &'a [f64],
}

impl Mma {
    pub fn new(n: usize, m: usize, move_limit: f64) -> Mma {
        Mma {
            n,
            m,
            move_limit,
            asy_init: 0.5,
            asy_incr: 1.2,
            asy_decr: 0.7,
            low: vec![0.0; n],
            upp: vec![1.0; n],
            xold1: Vec::new(),
            xold2: Vec::new(),
            iter: 0,
        }
    }

    /// Forgets the asymptotes and the design history: the next update starts the asymptotes afresh.
    /// Called when a continuation parameter (projection sharpness) changes the problem.
    pub fn reset(&mut self) {
        self.iter = 0;
        self.xold1.clear();
        self.xold2.clear();
    }

    /// One MMA step: `x` is replaced by the solution of the convex model. Returns the largest change
    /// of a variable. Variables must satisfy `xmin < xmax`; keep fixed ones out of `x`.
    #[allow(clippy::too_many_arguments)]
    pub fn update(&mut self, x: &mut [f64], xmin: &[f64], xmax: &[f64], df0dx: &[f64], cons: &Constraints, terms: &Terms) -> f64 {
        let (n, m) = (self.n, self.m);
        if x.len() != n || xmin.len() != n || xmax.len() != n || df0dx.len() != n || cons.values.len() != m || cons.gradients.len() != m {
            return 0.0;
        }
        self.iter += 1;
        let at = |v: &[f64], j: usize| v.get(j).copied().unwrap_or(0.0);
        // Asymptotes.
        let mut low = vec![0.0; n];
        let mut upp = vec![0.0; n];
        for j in 0..n {
            let (xj, range) = (at(x, j), (at(xmax, j) - at(xmin, j)).max(1e-9));
            let (l, u) = if self.iter <= 2 || self.xold2.len() != n {
                (xj - self.asy_init * range, xj + self.asy_init * range)
            } else {
                let (x1, x2) = (at(&self.xold1, j), at(&self.xold2, j));
                let sign = (xj - x1) * (x1 - x2);
                let factor = if sign > 0.0 {
                    self.asy_incr
                } else if sign < 0.0 {
                    self.asy_decr
                } else {
                    1.0
                };
                let l = xj - factor * (x1 - at(&self.low, j));
                let u = xj + factor * (at(&self.upp, j) - x1);
                (l.clamp(xj - 10.0 * range, xj - 0.01 * range), u.clamp(xj + 0.01 * range, xj + 10.0 * range))
            };
            low[j] = l;
            upp[j] = u;
        }
        // Bounds of the subproblem, and the model coefficients.
        let albefa = 0.1;
        let raa0 = 1e-5;
        let mut alfa = vec![0.0; n];
        let mut beta = vec![0.0; n];
        let mut p0 = vec![0.0; n];
        let mut q0 = vec![0.0; n];
        let mut pm = vec![vec![0.0; n]; m];
        let mut qm = vec![vec![0.0; n]; m];
        let mut b = vec![0.0; m];
        for j in 0..n {
            let (xj, lo, hi) = (at(x, j), at(xmin, j), at(xmax, j));
            let range = (hi - lo).max(1e-5);
            alfa[j] = (low[j] + albefa * (xj - low[j])).max(xj - self.move_limit * range).max(lo);
            beta[j] = (upp[j] - albefa * (upp[j] - xj)).min(xj + self.move_limit * range).min(hi);
            let (ux1, xl1) = (upp[j] - xj, xj - low[j]);
            let (ux2, xl2) = (ux1 * ux1, xl1 * xl1);
            let coef = |g: f64| {
                let (p, q) = (g.max(0.0), (-g).max(0.0));
                let pq = 0.001 * (p + q) + raa0 / range;
                ((p + pq) * ux2, (q + pq) * xl2)
            };
            let (p, q) = coef(at(df0dx, j));
            p0[j] = p;
            q0[j] = q;
            for i in 0..m {
                let g = cons.gradients.get(i).map_or(0.0, |r| at(r, j));
                let (p, q) = coef(g);
                pm[i][j] = p;
                qm[i][j] = q;
                b[i] += p / ux1 + q / xl1;
            }
        }
        for i in 0..m {
            b[i] -= at(cons.values, i);
        }
        let sub = Subproblem { n, m, low: &low, upp: &upp, alfa: &alfa, beta: &beta, p0: &p0, q0: &q0, p: &pm, q: &qm, b: &b, terms };
        let xnew = sub.solve();
        self.xold2 = std::mem::replace(&mut self.xold1, x.to_vec());
        self.low = low;
        self.upp = upp;
        let mut change = 0.0f64;
        for (xi, v) in x.iter_mut().zip(xnew) {
            if v.is_finite() {
                change = change.max((v - *xi).abs());
                *xi = v;
            }
        }
        change
    }
}

struct Subproblem<'a> {
    n: usize,
    m: usize,
    low: &'a [f64],
    upp: &'a [f64],
    alfa: &'a [f64],
    beta: &'a [f64],
    p0: &'a [f64],
    q0: &'a [f64],
    p: &'a [Vec<f64>],
    q: &'a [Vec<f64>],
    b: &'a [f64],
    terms: &'a Terms<'a>,
}

/// The primal and dual variables of the subproblem.
#[derive(Clone)]
struct State {
    x: Vec<f64>,
    y: Vec<f64>,
    z: f64,
    lam: Vec<f64>,
    xsi: Vec<f64>,
    eta: Vec<f64>,
    mu: Vec<f64>,
    zet: f64,
    s: Vec<f64>,
}

impl Subproblem<'_> {
    fn c(&self, i: usize) -> f64 {
        self.terms.c.get(i).copied().unwrap_or(1000.0)
    }
    fn d(&self, i: usize) -> f64 {
        self.terms.d.get(i).copied().unwrap_or(1.0)
    }
    fn a(&self, i: usize) -> f64 {
        self.terms.a.get(i).copied().unwrap_or(0.0)
    }

    /// plam_j = p0_j + sum_i lam_i p_ij (and the same for q).
    fn pq_lam(&self, lam: &[f64], j: usize) -> (f64, f64) {
        let mut pl = self.p0[j];
        let mut ql = self.q0[j];
        for i in 0..self.m {
            pl += lam[i] * self.p[i][j];
            ql += lam[i] * self.q[i][j];
        }
        (pl, ql)
    }

    /// The residual of the perturbed KKT conditions at `st` (barrier `epsi`): its 2-norm and max.
    fn residual(&self, st: &State, epsi: f64) -> (f64, f64) {
        let (n, m) = (self.n, self.m);
        let mut sum = 0.0;
        let mut max = 0.0f64;
        let mut add = |v: f64| {
            sum += v * v;
            max = max.max(v.abs());
        };
        let mut gvec = vec![0.0; m];
        for j in 0..n {
            let x = st.x[j];
            let (ux1, xl1) = (self.upp[j] - x, x - self.low[j]);
            let (pl, ql) = self.pq_lam(&st.lam, j);
            add(pl / (ux1 * ux1) - ql / (xl1 * xl1) - st.xsi[j] + st.eta[j]);
            add(st.xsi[j] * (x - self.alfa[j]) - epsi);
            add(st.eta[j] * (self.beta[j] - x) - epsi);
            for i in 0..m {
                gvec[i] += self.p[i][j] / ux1 + self.q[i][j] / xl1;
            }
        }
        let mut alam = 0.0;
        for i in 0..m {
            add(self.c(i) + self.d(i) * st.y[i] - st.mu[i] - st.lam[i]);
            add(gvec[i] - self.a(i) * st.z - st.y[i] + st.s[i] - self.b[i]);
            add(st.mu[i] * st.y[i] - epsi);
            add(st.lam[i] * st.s[i] - epsi);
            alam += self.a(i) * st.lam[i];
        }
        add(self.terms.a0 - st.zet - alam);
        add(st.zet * st.z - epsi);
        (sum.sqrt(), max)
    }

    fn solve(&self) -> Vec<f64> {
        let (n, m) = (self.n, self.m);
        let mut st = State {
            x: (0..n).map(|j| 0.5 * (self.alfa[j] + self.beta[j])).collect(),
            y: vec![1.0; m],
            z: 1.0,
            lam: vec![1.0; m],
            xsi: vec![0.0; n],
            eta: vec![0.0; n],
            mu: (0..m).map(|i| (0.5 * self.c(i)).max(1.0)).collect(),
            zet: 1.0,
            s: vec![1.0; m],
        };
        for j in 0..n {
            st.xsi[j] = (1.0 / (st.x[j] - self.alfa[j])).max(1.0);
            st.eta[j] = (1.0 / (self.beta[j] - st.x[j])).max(1.0);
            if !st.xsi[j].is_finite() || !st.eta[j].is_finite() {
                // a variable with no room (alfa = beta): leave it where it is
                st.xsi[j] = 1.0;
                st.eta[j] = 1.0;
            }
        }
        let epsimin = 1e-7;
        let mut epsi = 1.0;
        while epsi > epsimin {
            let (mut norm, mut rmax) = self.residual(&st, epsi);
            let mut inner = 0;
            while rmax > 0.9 * epsi && inner < 200 {
                inner += 1;
                let Some(step) = self.newton(&st, epsi) else { break };
                // Longest step that keeps every positive variable positive and x inside (alfa, beta).
                let mut stmax = 1.0f64;
                let mut grow = |v: f64, dv: f64| {
                    if v > 0.0 {
                        stmax = stmax.max(-1.01 * dv / v);
                    }
                };
                for j in 0..n {
                    grow(st.x[j] - self.alfa[j], step.x[j]);
                    grow(self.beta[j] - st.x[j], -step.x[j]);
                    grow(st.xsi[j], step.xsi[j]);
                    grow(st.eta[j], step.eta[j]);
                }
                for i in 0..m {
                    grow(st.y[i], step.y[i]);
                    grow(st.lam[i], step.lam[i]);
                    grow(st.mu[i], step.mu[i]);
                    grow(st.s[i], step.s[i]);
                }
                grow(st.z, step.z);
                grow(st.zet, step.zet);
                let mut steg = 1.0 / stmax;
                let old = st.clone();
                let mut tries = 0;
                loop {
                    tries += 1;
                    st = old.clone();
                    let axpy = |a: &mut [f64], d: &[f64]| a.iter_mut().zip(d).for_each(|(a, d)| *a += steg * d);
                    axpy(&mut st.x, &step.x);
                    axpy(&mut st.y, &step.y);
                    axpy(&mut st.lam, &step.lam);
                    axpy(&mut st.xsi, &step.xsi);
                    axpy(&mut st.eta, &step.eta);
                    axpy(&mut st.mu, &step.mu);
                    axpy(&mut st.s, &step.s);
                    st.z += steg * step.z;
                    st.zet += steg * step.zet;
                    let (nn, nm) = self.residual(&st, epsi);
                    if nn <= norm || tries >= 50 {
                        norm = nn;
                        rmax = nm;
                        break;
                    }
                    steg /= 2.0;
                }
            }
            epsi *= 0.1;
        }
        st.x
    }

    /// The Newton direction of the perturbed KKT system (Svanberg's reduction to an (m+1) system).
    fn newton(&self, st: &State, epsi: f64) -> Option<State> {
        let (n, m) = (self.n, self.m);
        let mut delx = vec![0.0; n];
        let mut diagx = vec![0.0; n];
        // GG_ij = p_ij / ux2 - q_ij / xl2
        let mut gg = vec![vec![0.0; n]; m];
        let mut gvec = vec![0.0; m];
        for j in 0..n {
            let x = st.x[j];
            let (ux1, xl1) = (self.upp[j] - x, x - self.low[j]);
            let (ux2, xl2) = (ux1 * ux1, xl1 * xl1);
            let (pl, ql) = self.pq_lam(&st.lam, j);
            let dpsidx = pl / ux2 - ql / xl2;
            delx[j] = dpsidx - epsi / (x - self.alfa[j]) + epsi / (self.beta[j] - x);
            diagx[j] = 2.0 * (pl / (ux2 * ux1) + ql / (xl2 * xl1)) + st.xsi[j] / (x - self.alfa[j]) + st.eta[j] / (self.beta[j] - x);
            for i in 0..m {
                gg[i][j] = self.p[i][j] / ux2 - self.q[i][j] / xl2;
                gvec[i] += self.p[i][j] / ux1 + self.q[i][j] / xl1;
            }
        }
        let mut dely = vec![0.0; m];
        let mut diagy = vec![0.0; m];
        let mut dellam = vec![0.0; m];
        let mut diaglamyi = vec![0.0; m];
        let mut alam = 0.0;
        for i in 0..m {
            dely[i] = self.c(i) + self.d(i) * st.y[i] - st.lam[i] - epsi / st.y[i];
            diagy[i] = self.d(i) + st.mu[i] / st.y[i];
            dellam[i] = gvec[i] - self.a(i) * st.z - st.y[i] - self.b[i] + epsi / st.lam[i];
            diaglamyi[i] = st.s[i] / st.lam[i] + 1.0 / diagy[i];
            alam += self.a(i) * st.lam[i];
        }
        let delz = self.terms.a0 - alam - epsi / st.z;
        // The (m+1) system [Alam a; a' -zet/z] [dlam; dz] = [blam; delz].
        let k = m + 1;
        let mut aa = vec![vec![0.0; k + 1]; k];
        for i in 0..m {
            let mut blam = dellam[i] + dely[i] / diagy[i];
            for j in 0..n {
                blam -= gg[i][j] * delx[j] / diagx[j];
            }
            for l in 0..=i {
                let mut v: f64 = 0.0;
                for j in 0..n {
                    v += gg[i][j] * gg[l][j] / diagx[j];
                }
                aa[i][l] = v;
                aa[l][i] = v;
            }
            aa[i][i] += diaglamyi[i];
            aa[i][m] = self.a(i);
            aa[m][i] = self.a(i);
            aa[i][k] = blam;
        }
        aa[m][m] = -st.zet / st.z;
        aa[m][k] = delz;
        let sol = gauss(aa)?;
        let dlam: Vec<f64> = sol.iter().take(m).copied().collect();
        let dz = sol.get(m).copied().unwrap_or(0.0);
        let mut dx = vec![0.0; n];
        for j in 0..n {
            let mut g = 0.0;
            for i in 0..m {
                g += gg[i][j] * dlam[i];
            }
            dx[j] = -delx[j] / diagx[j] - g / diagx[j];
        }
        let dy: Vec<f64> = (0..m).map(|i| -dely[i] / diagy[i] + dlam[i] / diagy[i]).collect();
        let dxsi: Vec<f64> = (0..n).map(|j| -st.xsi[j] + epsi / (st.x[j] - self.alfa[j]) - st.xsi[j] * dx[j] / (st.x[j] - self.alfa[j])).collect();
        let deta: Vec<f64> = (0..n).map(|j| -st.eta[j] + epsi / (self.beta[j] - st.x[j]) + st.eta[j] * dx[j] / (self.beta[j] - st.x[j])).collect();
        let dmu: Vec<f64> = (0..m).map(|i| -st.mu[i] + epsi / st.y[i] - st.mu[i] * dy[i] / st.y[i]).collect();
        let dzet = -st.zet + epsi / st.z - st.zet * dz / st.z;
        let ds: Vec<f64> = (0..m).map(|i| -st.s[i] + epsi / st.lam[i] - st.s[i] * dlam[i] / st.lam[i]).collect();
        let ok = dx.iter().chain(&dxsi).chain(&deta).all(|v| v.is_finite()) && dz.is_finite();
        ok.then_some(State { x: dx, y: dy, z: dz, lam: dlam, xsi: dxsi, eta: deta, mu: dmu, zet: dzet, s: ds })
    }
}

/// Solves a small dense system given as augmented rows [A | b], with partial pivoting.
fn gauss(mut a: Vec<Vec<f64>>) -> Option<Vec<f64>> {
    let k = a.len();
    for col in 0..k {
        let pivot = (col..k).max_by(|&r, &s| a[r][col].abs().total_cmp(&a[s][col].abs()))?;
        if a[pivot][col].abs() < 1e-300 {
            return None;
        }
        a.swap(col, pivot);
        for r in col + 1..k {
            let f = a[r][col] / a[col][col];
            if f != 0.0 {
                for c in col..=k {
                    let v = a[col][c];
                    a[r][c] -= f * v;
                }
            }
        }
    }
    let mut x = vec![0.0; k];
    for r in (0..k).rev() {
        let mut s = a[r][k];
        for c in r + 1..k {
            s -= a[r][c] * x[c];
        }
        x[r] = s / a[r][r];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Svanberg's classic toy: minimise x1^2 + x2^2 + x3^2 subject to two spheres, from the 2007 note's
    /// example (optimum about (2.0175, 1.7800, 1.2375), f0 = 9.2...). Each constraint is
    /// (x1-5)^2 + (x2-2)^2 + (x3-1)^2 <= 9 and (x1-3)^2 + (x2-4)^2 + (x3-3)^2 <= 9.
    #[test]
    fn solves_the_two_sphere_toy() {
        let mut x = vec![4.0, 3.0, 2.0];
        let (xmin, xmax) = (vec![0.0; 3], vec![5.0; 3]);
        let mut mma = Mma::new(3, 2, 1.0);
        let (a, c, d) = (vec![0.0; 2], vec![1000.0; 2], vec![1.0; 2]);
        for _ in 0..50 {
            let df0: Vec<f64> = x.iter().map(|v| 2.0 * v).collect();
            let s1 = [5.0, 2.0, 1.0];
            let s2 = [3.0, 4.0, 3.0];
            let f = |s: &[f64; 3]| x.iter().zip(s).map(|(v, c)| (v - c) * (v - c)).sum::<f64>() - 9.0;
            let g = |s: &[f64; 3]| x.iter().zip(s).map(|(v, c)| 2.0 * (v - c)).collect::<Vec<f64>>();
            let values = [f(&s1), f(&s2)];
            let gradients = [g(&s1), g(&s2)];
            mma.update(&mut x, &xmin, &xmax, &df0, &Constraints { values: &values, gradients: &gradients }, &Terms { a0: 1.0, a: &a, c: &c, d: &d });
        }
        let want = [2.0175, 1.7800, 1.2375];
        for (v, w) in x.iter().zip(want) {
            assert!((v - w).abs() < 2e-3, "{x:?}");
        }
    }

    /// Min-max with the a_i = 1 setting: the worst of (x - 1)^2 and (x + 1)^2 is least at x = 0.
    #[test]
    fn min_max_meets_in_the_middle() {
        let mut x = vec![0.8];
        let mut mma = Mma::new(1, 2, 0.5);
        for _ in 0..60 {
            let v = x[0];
            let values = [(v - 1.0) * (v - 1.0), (v + 1.0) * (v + 1.0)];
            let gradients = [vec![2.0 * (v - 1.0)], vec![2.0 * (v + 1.0)]];
            mma.update(
                &mut x,
                &[-2.0],
                &[2.0],
                &[0.0],
                &Constraints { values: &values, gradients: &gradients },
                &Terms { a0: 1.0, a: &[1.0, 1.0], c: &[1000.0, 1000.0], d: &[1.0, 1.0] },
            );
        }
        assert!(x[0].abs() < 1e-3, "{x:?}");
    }
}
