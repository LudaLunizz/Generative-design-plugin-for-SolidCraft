//! Method of Moving Asymptotes (MMA) for problems of the form
//!
//! ```text
//! minimise   f0(x) + a0 z + sum_i (c_i y_i + d_i y_i^2 / 2)
//! subject to f_i(x) - a_i z - y_i <= 0,   xmin <= x <= xmax,   y >= 0,   z >= 0
//! ```
//!
//! Clean-room implementation (December 2026), written from the published mathematics only (Svanberg
//! 1987 and his 2007 note, maths and text) and from our own clean-room Python referee
//! (`numericalmma`, whose dual method this ports). No published MMA, GCMMA or CCSA code was looked at
//! or used.
//!
//! Each call builds the convex separable approximation around the current design and solves it through
//! its dual: for multipliers `lam >= 0` the Lagrangian separates, every design variable has a closed-form
//! minimiser on its box, `y` follows from `lam` in closed form and `z` turns into the dual constraint
//! `a . lam <= a0`. The concave dual `max W(lam), lam >= 0, a . lam <= a0` is solved by a primal-dual
//! interior point Newton method in `(lam, nu, z, s)` with `nu` the slacks of `lam >= 0` and `s` the slack
//! of `a . lam <= a0`. Cost per Newton step: O(n m^2) plus one dense (m+1) x (m+1) solve.

/// MMA optimiser state: settings plus what it remembers between calls.
pub struct Mma {
    /// Largest change of a variable per call, as a share of its range.
    pub move_limit: f64,
    /// Asymptote settings (defaults 0.5, 1.2, 0.7).
    pub asy_init: f64,
    pub asy_incr: f64,
    pub asy_decr: f64,
    n: usize,
    m: usize,
    calls: usize,
    /// Input designs of earlier calls, newest first, at most two.
    seen: Vec<Vec<f64>>,
    /// Asymptotes of the previous call.
    below: Vec<f64>,
    above: Vec<f64>,
}

/// Constraint values f_i(x) and their gradients (one row of length n per constraint).
pub struct Constraints<'a> {
    pub values: &'a [f64],
    pub gradients: &'a [Vec<f64>],
}

/// The artificial-variable terms a0, a, c, d.
pub struct Terms<'a> {
    pub a0: f64,
    pub a: &'a [f64],
    pub c: &'a [f64],
    pub d: &'a [f64],
}

impl Mma {
    /// n design variables, m constraints, move limit.
    pub fn new(n: usize, m: usize, move_limit: f64) -> Mma {
        Mma { move_limit, asy_init: 0.5, asy_incr: 1.2, asy_decr: 0.7, n, m, calls: 0, seen: Vec::new(), below: Vec::new(), above: Vec::new() }
    }

    /// Forget the call counter and remembered designs.
    pub fn reset(&mut self) {
        self.calls = 0;
        self.seen.clear();
    }

    /// One step: replaces `x` with the new design, returns max |x_new - x|.
    /// On any length mismatch (x, xmin, xmax, df0dx != n; values, gradients != m) return 0.0, x untouched.
    #[allow(clippy::too_many_arguments)]
    pub fn update(&mut self, x: &mut [f64], xmin: &[f64], xmax: &[f64], df0dx: &[f64], cons: &Constraints, terms: &Terms) -> f64 {
        let (n, m) = (self.n, self.m);
        if [x.len(), xmin.len(), xmax.len(), df0dx.len()].iter().any(|&l| l != n)
            || [cons.values.len(), cons.gradients.len(), terms.a.len(), terms.c.len(), terms.d.len()].iter().any(|&l| l != m)
            || cons.gradients.iter().any(|g| g.len() != n)
        {
            return 0.0;
        }
        self.calls += 1;
        let span: Vec<f64> = xmin.iter().zip(xmax).map(|(lo, hi)| (hi - lo).max(1e-9)).collect();

        // 2. asymptotes
        let (below, above): (Vec<f64>, Vec<f64>) = match (self.seen.first(), self.seen.get(1)) {
            (Some(x1), Some(x2)) if self.calls > 2 && self.below.len() == n && self.above.len() == n => {
                let mut lo = Vec::with_capacity(n);
                let mut hi = Vec::with_capacity(n);
                for (j, &xj) in x.iter().enumerate() {
                    let at = |v: &[f64]| v.get(j).copied().unwrap_or(xj);
                    let (p1, p2, r) = (at(x1), at(x2), at(&span));
                    let trend = (xj - p1) * (p1 - p2);
                    let g = if trend > 0.0 {
                        self.asy_incr
                    } else if trend < 0.0 {
                        self.asy_decr
                    } else {
                        1.0
                    };
                    let l = xj - g * (p1 - at(&self.below));
                    let u = xj + g * (at(&self.above) - p1);
                    lo.push(l.max(xj - 10.0 * r).min(xj - 0.01 * r));
                    hi.push(u.max(xj + 0.01 * r).min(xj + 10.0 * r));
                }
                (lo, hi)
            }
            _ => (
                x.iter().zip(&span).map(|(xj, r)| xj - self.asy_init * r).collect(),
                x.iter().zip(&span).map(|(xj, r)| xj + self.asy_init * r).collect(),
            ),
        };
        self.seen.insert(0, x.to_vec());
        self.seen.truncate(2);
        self.below.clone_from(&below);
        self.above.clone_from(&above);

        // 3. subproblem box
        let r: Vec<f64> = xmin.iter().zip(xmax).map(|(lo, hi)| (hi - lo).max(1e-5)).collect();
        let mut lo = Vec::with_capacity(n);
        let mut hi = Vec::with_capacity(n);
        for (((((&xj, &l), &u), &rj), &mn), &mx) in x.iter().zip(&below).zip(&above).zip(&r).zip(xmin).zip(xmax) {
            lo.push((l + 0.1 * (xj - l)).max(xj - self.move_limit * rj).max(mn));
            hi.push((u - 0.1 * (u - xj)).min(xj + self.move_limit * rj).min(mx));
        }

        // 4. approximation coefficients
        let coeffs = |grad: &[f64]| -> (Vec<f64>, Vec<f64>) {
            let mut p = Vec::with_capacity(n);
            let mut q = Vec::with_capacity(n);
            for ((((&g, &xj), &l), &u), &rj) in grad.iter().zip(x.iter()).zip(&below).zip(&above).zip(&r) {
                let (gp, gm) = (g.max(0.0), (-g).max(0.0));
                let rho = 0.001 * (gp + gm) + 1e-5 / rj;
                p.push((gp + rho) * (u - xj) * (u - xj));
                q.push((gm + rho) * (xj - l) * (xj - l));
            }
            (p, q)
        };
        let (p0, q0) = coeffs(df0dx);
        let (pr, qr): (Vec<Vec<f64>>, Vec<Vec<f64>>) = cons.gradients.iter().map(|g| coeffs(g)).unzip();
        let at_x = |row: &[f64], qrow: &[f64]| -> f64 {
            row.iter().zip(qrow).zip(x.iter()).zip(&below).zip(&above).map(|((((p, q), xj), l), u)| p / (u - xj) + q / (xj - l)).sum()
        };
        let b: Vec<f64> = pr.iter().zip(&qr).zip(cons.values).map(|((p, q), f)| at_x(p, q) - f).collect();

        // shortcut: d_i = 0 (y_i linear) is floored to a tiny d; topo2d always passes d = 1. Upgrade to an
        // explicit lam_i <= c_i bound if exact d = 0 behaviour is ever needed.
        let d: Vec<f64> = terms.d.iter().map(|v| v.max(1e-9)).collect();
        let sub = Sub { p0, q0, p: pr, q: qr, b, below, above, lo, hi, a0: terms.a0, a: terms.a, c: terms.c, d };
        let (t, ..) = sub.solve();
        let mut change = 0.0f64;
        for (xj, tj) in x.iter_mut().zip(t) {
            change = change.max((tj - *xj).abs());
            *xj = tj;
        }
        change
    }
}

/// The convex separable subproblem of one call.
struct Sub<'a> {
    p0: Vec<f64>,
    q0: Vec<f64>,
    p: Vec<Vec<f64>>,
    q: Vec<Vec<f64>>,
    b: Vec<f64>,
    below: Vec<f64>,
    above: Vec<f64>,
    lo: Vec<f64>,
    hi: Vec<f64>,
    a0: f64,
    a: &'a [f64],
    c: &'a [f64],
    d: Vec<f64>,
}

/// Lagrangian minimiser for fixed multipliers plus the pieces the dual gradient and Hessian need.
struct Inner {
    t: Vec<f64>,
    y: Vec<f64>,
    /// Combined coefficients p0 + lam.p and q0 + lam.q.
    pt: Vec<f64>,
    qt: Vec<f64>,
}

impl Sub<'_> {
    fn inner(&self, lam: &[f64]) -> Inner {
        let mut pt = self.p0.clone();
        let mut qt = self.q0.clone();
        for ((l, pr), qr) in lam.iter().zip(&self.p).zip(&self.q) {
            pt.iter_mut().zip(pr).for_each(|(a, v)| *a += l * v);
            qt.iter_mut().zip(qr).for_each(|(a, v)| *a += l * v);
        }
        let t = pt
            .iter()
            .zip(&qt)
            .zip(&self.below)
            .zip(&self.above)
            .zip(self.lo.iter().zip(&self.hi))
            .map(|((((p, q), l), u), (lo, hi))| {
                let (sp, sq) = (p.sqrt(), q.sqrt());
                ((sp * l + sq * u) / (sp + sq)).max(*lo).min(*hi)
            })
            .collect();
        let y = lam.iter().zip(self.c).zip(&self.d).map(|((l, c), d)| ((l - c) / d).max(0.0)).collect();
        Inner { t, y, pt, qt }
    }

    /// Constraint functions g_i(t) of the approximation.
    fn g(&self, t: &[f64]) -> Vec<f64> {
        let iu: Vec<f64> = self.above.iter().zip(t).map(|(u, t)| 1.0 / (u - t)).collect();
        let il: Vec<f64> = self.below.iter().zip(t).map(|(l, t)| 1.0 / (t - l)).collect();
        self.p.iter().zip(&self.q).map(|(p, q)| dot(p, &iu) + dot(q, &il)).collect()
    }

    /// KKT residual of the dual barrier system: [G + nu - z a, a.lam + s - a0, lam nu - mu, z s - mu].
    fn residual(&self, st: &State, mu: f64) -> (Vec<f64>, Inner) {
        let inn = self.inner(&st.lam);
        let gv = self.g(&inn.t);
        let mut r: Vec<f64> =
            gv.iter().zip(&inn.y).zip(&self.b).zip(&st.nu).zip(self.a).map(|((((g, y), b), nu), a)| g - y - b + nu - st.z * a).collect();
        r.push(dot(self.a, &st.lam) + st.s - self.a0);
        r.extend(st.lam.iter().zip(&st.nu).map(|(l, n)| l * n - mu));
        r.push(st.z * st.s - mu);
        (r, inn)
    }

    /// Solve the subproblem; returns (t, y, z, lam).
    fn solve(&self) -> (Vec<f64>, Vec<f64>, f64, Vec<f64>) {
        let m = self.b.len();
        let mut st = State { lam: vec![1.0; m], nu: vec![1.0; m], z: 1.0, s: 1.0 };
        let scale = 1.0 + self.b.iter().chain(std::iter::once(&self.a0)).fold(0.0f64, |acc, v| acc.max(v.abs()));
        let tol = 1e-14 * scale;
        for _ in 0..300 {
            let (r0, _) = self.residual(&st, 0.0);
            if max_abs(&r0) < tol {
                break;
            }
            let mu = 0.1 * (dot(&st.lam, &st.nu) + st.z * st.s) / (m + 1) as f64;
            let (r, inn) = self.residual(&st, mu);
            let Some(step_dir) = self.newton(&st, &r, &inn) else { break };
            let (dlam, dnu, dz, ds) = step_dir;
            // fraction to the boundary
            let mut step = 1.0f64;
            let pairs = st.lam.iter().zip(&dlam).chain(st.nu.iter().zip(&dnu)).chain([(&st.z, &dz), (&st.s, &ds)]);
            for (v, dv) in pairs {
                if *dv < 0.0 {
                    step = step.min(0.995 * -v / dv);
                }
            }
            // backtrack on the residual norm
            let n0 = norm(&r);
            let mut cand;
            loop {
                cand = State {
                    lam: st.lam.iter().zip(&dlam).map(|(v, d)| v + step * d).collect(),
                    nu: st.nu.iter().zip(&dnu).map(|(v, d)| v + step * d).collect(),
                    z: st.z + step * dz,
                    s: st.s + step * ds,
                };
                let (rc, _) = self.residual(&cand, mu);
                if norm(&rc) <= (1.0 - 1e-4 * step) * n0 || step < 1e-12 {
                    break;
                }
                step *= 0.5;
            }
            if step < 1e-12 {
                break; // stalled: keep the last accepted point
            }
            st = cand;
        }
        let inn = self.inner(&st.lam);
        (inn.t, inn.y, st.z, st.lam)
    }

    /// Newton direction (dlam, dnu, dz, ds) of the barrier system after eliminating dnu and ds.
    #[allow(clippy::type_complexity)]
    fn newton(&self, st: &State, r: &[f64], inn: &Inner) -> Option<(Vec<f64>, Vec<f64>, f64, f64)> {
        let m = st.lam.len();
        let (r1, rest) = r.split_at(m);
        let (&r2, rest) = rest.split_first()?;
        let (r3, rest) = rest.split_at(m);
        let &r4 = rest.first()?;
        // dual Hessian -J D^-1 J^T over the free t_j, where J_ij = dg_i/dt_j and D_j the Lagrangian curvature
        let mut wfree = Vec::with_capacity(inn.t.len());
        for (((((&t, &l), &u), (&lo, &hi)), &p), &q) in
            inn.t.iter().zip(&self.below).zip(&self.above).zip(self.lo.iter().zip(&self.hi)).zip(&inn.pt).zip(&inn.qt)
        {
            let (um, tl) = (u - t, t - l);
            let curv = 2.0 * p / (um * um * um) + 2.0 * q / (tl * tl * tl);
            wfree.push(if t > lo && t < hi { (um, tl, 1.0 / curv.sqrt()) } else { (um, tl, 0.0) });
        }
        let jrows: Vec<Vec<f64>> = self
            .p
            .iter()
            .zip(&self.q)
            .map(|(p, q)| p.iter().zip(q).zip(&wfree).map(|((p, q), (um, tl, w))| (p / (um * um) - q / (tl * tl)) * w).collect())
            .collect();
        let mut k: Vec<Vec<f64>> = Vec::with_capacity(m + 1);
        for (i, ji) in jrows.iter().enumerate() {
            let mut row: Vec<f64> = jrows.iter().map(|jk| -dot(ji, jk)).collect();
            let y = inn.y.get(i).copied().unwrap_or(0.0);
            let d = self.d.get(i).copied().unwrap_or(1.0);
            let ratio = st.nu.get(i).copied().unwrap_or(0.0) / st.lam.get(i).copied().unwrap_or(1.0);
            if let Some(v) = row.get_mut(i) {
                *v -= ratio + if y > 0.0 { 1.0 / d } else { 0.0 };
            }
            row.push(-self.a.get(i).copied().unwrap_or(0.0));
            k.push(row);
        }
        let mut last: Vec<f64> = self.a.to_vec();
        last.push(-st.s / st.z);
        k.push(last);
        let mut rhs: Vec<f64> = r1.iter().zip(r3).zip(&st.lam).map(|((r1, r3), l)| -r1 + r3 / l).collect();
        rhs.push(-r2 + r4 / st.z);
        let sol = solve_dense(k, rhs)?;
        let (dlam, dz) = sol.split_at(m);
        let dz = dz.first().copied()?;
        let dnu = r3.iter().zip(&st.nu).zip(dlam).zip(&st.lam).map(|(((r3, nu), dl), l)| (-r3 - nu * dl) / l).collect();
        let ds = (-r4 - st.s * dz) / st.z;
        if !dz.is_finite() || dlam.iter().any(|v| !v.is_finite()) {
            return None;
        }
        Some((dlam.to_vec(), dnu, dz, ds))
    }
}

struct State {
    lam: Vec<f64>,
    nu: Vec<f64>,
    z: f64,
    s: f64,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn norm(v: &[f64]) -> f64 {
    dot(v, v).sqrt()
}

fn max_abs(v: &[f64]) -> f64 {
    v.iter().fold(0.0f64, |a, x| a.max(x.abs()))
}

/// Gaussian elimination with partial pivoting on a small dense system; None if singular.
fn solve_dense(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    let at = |a: &[Vec<f64>], i: usize, j: usize| a.get(i).and_then(|r| r.get(j)).copied().unwrap_or(0.0);
    for k in 0..n {
        let piv = (k..n).max_by(|&i, &j| at(&a, i, k).abs().total_cmp(&at(&a, j, k).abs()))?;
        a.swap(k, piv);
        b.swap(k, piv);
        let (top, rest) = a.split_at_mut(k + 1);
        let prow = top.last()?;
        let pv = prow.get(k).copied()?;
        if pv == 0.0 || !pv.is_finite() {
            return None;
        }
        let bk = b.get(k).copied()?;
        for (row, bi) in rest.iter_mut().zip(b.iter_mut().skip(k + 1)) {
            let f = row.get(k).copied().unwrap_or(0.0) / pv;
            row.iter_mut().zip(prow).skip(k).for_each(|(v, p)| *v -= f * p);
            *bi -= f * bk;
        }
    }
    let mut x = vec![0.0; n];
    for k in (0..n).rev() {
        let row = a.get(k)?;
        let s: f64 = row.iter().zip(&x).skip(k + 1).map(|(r, x)| r * x).sum();
        let v = (b.get(k).copied()? - s) / row.get(k).copied()?;
        *x.get_mut(k)? = v;
    }
    Some(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Runs `iters` calls on a problem given by `eval(x) -> (df0, f, df)`.
    fn run(
        mma: &mut Mma,
        x: &mut [f64],
        lo: &[f64],
        hi: &[f64],
        t: (f64, &[f64], &[f64], &[f64]),
        iters: usize,
        eval: impl Fn(&[f64]) -> (Vec<f64>, Vec<f64>, Vec<Vec<f64>>),
    ) {
        for _ in 0..iters {
            let (g0, f, g) = eval(x);
            mma.update(x, lo, hi, &g0, &Constraints { values: &f, gradients: &g }, &Terms { a0: t.0, a: t.1, c: t.2, d: t.3 });
        }
    }

    #[test]
    fn two_spheres_optimum() {
        let s = [[5.0, 2.0, 1.0], [3.0, 4.0, 3.0]];
        let mut mma = Mma::new(3, 2, 1.0);
        let mut x = vec![4.0, 3.0, 2.0];
        run(&mut mma, &mut x, &[0.0; 3], &[5.0; 3], (1.0, &[0.0; 2], &[1000.0; 2], &[1.0; 2]), 30, |x| {
            let g0 = x.iter().map(|v| 2.0 * v).collect();
            let f = s.iter().map(|s| x.iter().zip(s).map(|(v, c)| (v - c) * (v - c)).sum::<f64>() - 9.0).collect();
            let g = s.iter().map(|s| x.iter().zip(s).map(|(v, c)| 2.0 * (v - c)).collect()).collect();
            (g0, f, g)
        });
        for (v, want) in x.iter().zip([2.0175, 1.7800, 1.2375]) {
            assert!((v - want).abs() < 1e-3, "{x:?}");
        }
    }

    #[test]
    fn min_max_meets_in_the_middle() {
        let mut mma = Mma::new(1, 2, 0.5);
        let mut x = vec![0.8];
        run(&mut mma, &mut x, &[-2.0], &[2.0], (1.0, &[1.0; 2], &[1000.0; 2], &[1.0; 2]), 30, |x| {
            let v = x[0];
            (vec![0.0], vec![(v - 1.0).powi(2), (v + 1.0).powi(2)], vec![vec![2.0 * (v - 1.0)], vec![2.0 * (v + 1.0)]])
        });
        assert!(x[0].abs() < 1e-6, "{x:?}");
    }

    #[test]
    fn length_mismatch_leaves_x() {
        let mut mma = Mma::new(2, 1, 0.5);
        let mut x = vec![0.3, 0.4];
        let ch = mma.update(
            &mut x,
            &[0.0],
            &[1.0, 1.0],
            &[1.0, 1.0],
            &Constraints { values: &[0.0], gradients: &[vec![1.0, 1.0]] },
            &Terms { a0: 1.0, a: &[0.0], c: &[1000.0], d: &[1.0] },
        );
        assert_eq!(ch, 0.0);
        assert_eq!(x, vec![0.3, 0.4]);
        let ch = mma.update(
            &mut x,
            &[0.0; 2],
            &[1.0; 2],
            &[1.0; 2],
            &Constraints { values: &[0.0], gradients: &[vec![1.0]] },
            &Terms { a0: 1.0, a: &[0.0], c: &[1000.0], d: &[1.0] },
        );
        assert_eq!(ch, 0.0);
        assert_eq!(x, vec![0.3, 0.4]);
    }

    #[test]
    fn zero_d_stays_finite() {
        let mut mma = Mma::new(3, 1, 0.5);
        let mut x = vec![0.5; 3];
        run(&mut mma, &mut x, &[0.0; 3], &[1.0; 3], (1.0, &[0.0], &[100.0], &[0.0]), 10, |x| {
            (vec![1.0; 3], vec![10.0 - x.iter().sum::<f64>()], vec![vec![-1.0; 3]])
        });
        // infeasible: y absorbs the violation, so x is pushed to the top of its range
        assert!(x.iter().all(|v| (v - 1.0).abs() < 1e-6), "{x:?}");
    }

    /// Primal KKT conditions of one solved subproblem (min-max type, so z and the a.lam <= a0 bound are active).
    #[test]
    #[allow(clippy::needless_range_loop)]
    fn subproblem_kkt() {
        let n = 40;
        let tgt = |i: usize, j: usize| 0.5 + 0.4 * (1.3 * ((i + 1) * (j + 2)) as f64).sin();
        let below = vec![-0.5; n];
        let above = vec![1.5; n];
        let x = vec![0.5; n];
        let coef = |g: &[f64]| -> (Vec<f64>, Vec<f64>) { g.iter().map(|&g| ((g.max(0.0) + 1e-3) * 1.0, ((-g).max(0.0) + 1e-3) * 1.0)).unzip() };
        let grads: Vec<Vec<f64>> = (0..3).map(|i| (0..n).map(|j| 2.0 * (x[j] - tgt(i, j)) / n as f64).collect()).collect();
        let vals: Vec<f64> = (0..3).map(|i| (0..n).map(|j| (x[j] - tgt(i, j)).powi(2)).sum::<f64>() / n as f64).collect();
        let (p, q): (Vec<_>, Vec<_>) = grads.iter().map(|g| coef(g)).unzip();
        let b: Vec<f64> = p.iter().zip(&q).zip(&vals).map(|((p, q), f)| p.iter().sum::<f64>() + q.iter().sum::<f64>() - f).collect();
        let (a, c) = ([1.0; 3], [1000.0; 3]);
        let sub = Sub {
            p0: vec![1e-5; n],
            q0: vec![1e-5; n],
            p,
            q,
            b,
            below,
            above,
            lo: vec![0.0; n],
            hi: vec![1.0; n],
            a0: 1.0,
            a: &a,
            c: &c,
            d: vec![1.0; 3],
        };
        let (t, y, z, lam) = sub.solve();
        let inn = sub.inner(&lam);
        let mut worst = 0.0f64;
        for j in 0..n {
            let (um, tl) = (sub.above[j] - t[j], t[j] - sub.below[j]);
            let dl = inn.pt[j] / (um * um) - inn.qt[j] / (tl * tl);
            let st = if t[j] <= sub.lo[j] {
                dl.min(0.0)
            } else if t[j] >= sub.hi[j] {
                dl.max(0.0)
            } else {
                dl
            };
            worst = worst.max(st.abs());
        }
        let g = sub.g(&t);
        for i in 0..3 {
            let gi = g[i] - a[i] * z - y[i] - sub.b[i];
            worst = worst.max(gi.max(0.0)).max((lam[i] * gi).abs());
            let gy = c[i] + y[i] - lam[i];
            worst = worst.max(if y[i] > 0.0 { gy.abs() } else { (-gy).max(0.0) });
            assert!(lam[i] >= 0.0);
        }
        let gz = 1.0 - dot(&a, &lam);
        worst = worst.max((-gz).max(0.0)).max((gz * z).abs());
        assert!(z > 0.0, "min-max case should use z: {z}");
        assert!(worst < 1e-10, "KKT residual {worst:e}");
    }
}
