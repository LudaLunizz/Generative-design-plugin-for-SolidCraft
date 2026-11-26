//! The multigrid V-cycle shared by the 2D (`mg2d`) and 3D (`mg3d`) hierarchies.
//!
//! A hierarchy describes its levels through [`Levels`]: level 0 is the fine grid, level
//! `count() - 1` the coarsest, solved by the hierarchy's own direct solver. The cycle is the
//! symmetric one both used before: damped Jacobi sweeps from zero, the residual restricted to the
//! next level, the coarse correction prolonged back, the same sweeps again. Symmetric smoothing
//! keeps the preconditioner symmetric positive definite, which CG needs.
//!
//! What stays per dimension: how levels are stored and built, the transfer operators, the coarsest
//! solver (2D banded Cholesky, 3D dense Cholesky) and the rule for how many levels to build (both
//! stop at a size threshold: 2D on the banded Cholesky's cost, 3D on the free DOFs left).

/// The levels of a multigrid hierarchy, as the V-cycle sees them.
pub trait Levels {
    /// Number of levels, the fine one included (at least 1).
    fn count(&self) -> usize;
    /// y = K u on level `l`.
    fn apply(&self, l: usize, u: &[f64], y: &mut [f64]);
    /// 1 / diagonal of level `l` (1 on held DOFs).
    fn inv_diag(&self, l: usize) -> &[f64];
    /// Jacobi damping of level `l`.
    fn omega(&self, l: usize) -> f64;
    /// Jacobi sweeps before and after the coarse correction.
    fn sweeps(&self) -> usize;
    /// The residual of level `l` carried to level `l + 1` (P^T r).
    fn restrict(&self, l: usize, fine: &[f64]) -> Vec<f64>;
    /// fine += P coarse, from level `l + 1` to level `l`.
    fn prolong_add(&self, l: usize, coarse: &[f64], fine: &mut [f64]);
    /// z = K^-1 r on the coarsest level.
    fn coarsest_solve(&self, r: &[f64]) -> Vec<f64>;
}

/// `sweeps` damped Jacobi sweeps on z at level `l`. From a zero start (`from_zero`) the first sweep is
/// just omega D^-1 r, so it needs no product with K.
pub fn smooth<L: Levels + ?Sized>(h: &L, l: usize, r: &[f64], z: &mut [f64], sweeps: usize, scratch: &mut [f64], from_zero: bool) {
    let inv = h.inv_diag(l);
    let omega = h.omega(l);
    let mut left = sweeps;
    if from_zero && left > 0 {
        for ((zi, ri), di) in z.iter_mut().zip(r).zip(inv) {
            *zi = omega * di * ri;
        }
        left -= 1;
    }
    for _ in 0..left {
        h.apply(l, z, scratch);
        for ((zi, (ri, ki)), di) in z.iter_mut().zip(r.iter().zip(scratch.iter())).zip(inv) {
            *zi += omega * di * (ri - ki);
        }
    }
}

/// z = M^-1 r from level `l` down: one V-cycle from a zero start.
pub fn vcycle<L: Levels + ?Sized>(h: &L, l: usize, r: &[f64]) -> Vec<f64> {
    if l + 1 >= h.count() {
        return h.coarsest_solve(r);
    }
    let n = r.len();
    let mut z = vec![0.0; n];
    let mut scratch = vec![0.0; n];
    smooth(h, l, r, &mut z, h.sweeps(), &mut scratch, true);
    h.apply(l, &z, &mut scratch);
    let residual: Vec<f64> = r.iter().zip(&scratch).map(|(a, b)| a - b).collect();
    let rc = h.restrict(l, &residual);
    let zc = vcycle(h, l + 1, &rc);
    h.prolong_add(l, &zc, &mut z);
    smooth(h, l, r, &mut z, h.sweeps(), &mut scratch, false);
    z
}

/// The largest eigenvalue of D^-1 K on the free DOFs, by `steps` power iterations (with a small
/// margin); the per-level Jacobi damping is a fraction of its inverse.
pub fn largest_eigenvalue(apply: &dyn Fn(&[f64], &mut [f64]), inv: &[f64], fixed: &[bool], steps: usize) -> f64 {
    let mut seed = 0x2545F4914F6CDD1Du64;
    let mut v: Vec<f64> = fixed
        .iter()
        .map(|held| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            if *held { 0.0 } else { (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5 }
        })
        .collect();
    let mut w = vec![0.0f64; fixed.len()];
    let mut lambda = 1.0;
    for _ in 0..steps {
        let norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if norm == 0.0 {
            return 1.0;
        }
        v.iter_mut().for_each(|x| *x /= norm);
        apply(&v, &mut w);
        w.iter_mut().zip(inv).for_each(|(x, d)| *x *= d);
        lambda = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        std::mem::swap(&mut v, &mut w);
    }
    (lambda * 1.05).max(f64::MIN_POSITIVE)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::indexing_slicing)]
    use super::*;

    /// A 1D Poisson hierarchy: n = 2^k - 1 interior points per level, linear interpolation, Galerkin
    /// coarse operators (for 1D Poisson that is the same stencil scaled by 1/2 per level), exact
    /// coarsest solve on a single unknown.
    struct Poisson1d {
        sizes: Vec<usize>,
        inv: Vec<Vec<f64>>,
    }

    impl Poisson1d {
        fn new(levels: usize) -> Self {
            let sizes: Vec<usize> = (0..levels).map(|l| (1usize << (levels - l)) - 1).collect();
            let inv = (0..levels).map(|l| vec![1.0 / (2.0 * Self::scale(l)); sizes[l]]).collect();
            Self { sizes, inv }
        }
        fn scale(l: usize) -> f64 {
            0.5f64.powi(l as i32)
        }
    }

    impl Levels for Poisson1d {
        fn count(&self) -> usize {
            self.sizes.len()
        }
        fn apply(&self, l: usize, u: &[f64], y: &mut [f64]) {
            let s = Self::scale(l);
            let n = u.len();
            for i in 0..n {
                let left = if i > 0 { u[i - 1] } else { 0.0 };
                let right = if i + 1 < n { u[i + 1] } else { 0.0 };
                y[i] = s * (2.0 * u[i] - left - right);
            }
        }
        fn inv_diag(&self, l: usize) -> &[f64] {
            &self.inv[l]
        }
        fn omega(&self, _: usize) -> f64 {
            2.0 / 3.0
        }
        fn sweeps(&self) -> usize {
            2
        }
        fn restrict(&self, l: usize, fine: &[f64]) -> Vec<f64> {
            (0..self.sizes[l + 1]).map(|c| 0.5 * fine[2 * c] + fine[2 * c + 1] + 0.5 * fine[2 * c + 2]).collect()
        }
        fn prolong_add(&self, _: usize, coarse: &[f64], fine: &mut [f64]) {
            for (c, v) in coarse.iter().enumerate() {
                fine[2 * c] += 0.5 * v;
                fine[2 * c + 1] += v;
                fine[2 * c + 2] += 0.5 * v;
            }
        }
        fn coarsest_solve(&self, r: &[f64]) -> Vec<f64> {
            let l = self.sizes.len() - 1;
            r.iter().map(|v| v / (2.0 * Self::scale(l))).collect()
        }
    }

    /// The cycle is a symmetric positive definite preconditioner and a strong one: as a stationary
    /// iteration it cuts the error by a fixed factor per cycle at every size.
    #[test]
    fn the_cycle_is_symmetric_and_contracts_at_every_size() {
        for levels in [3, 5, 7] {
            let h = Poisson1d::new(levels);
            let n = h.sizes[0];
            let x: Vec<f64> = (0..n).map(|i| ((i * 7 % 11) as f64) - 5.0).collect();
            let y: Vec<f64> = (0..n).map(|i| ((i * 3 % 5) as f64) - 2.0).collect();
            let (mx, my) = (vcycle(&h, 0, &x), vcycle(&h, 0, &y));
            let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(p, q)| p * q).sum::<f64>();
            let (l, r) = (dot(&mx, &y), dot(&x, &my));
            assert!((l - r).abs() < 1e-10 * (l.abs() + r.abs()), "{levels} levels: {l} vs {r}");
            assert!(dot(&mx, &x) > 0.0);
            // u <- u + M (f - K u) from 0 towards K^-1 f: the residual must fall at least 5x per cycle
            let f = vec![1.0; n];
            let mut u = vec![0.0; n];
            let mut ku = vec![0.0; n];
            let mut last = dot(&f, &f).sqrt();
            for _ in 0..4 {
                h.apply(0, &u, &mut ku);
                let res: Vec<f64> = f.iter().zip(&ku).map(|(a, b)| a - b).collect();
                let c = vcycle(&h, 0, &res);
                u.iter_mut().zip(&c).for_each(|(a, b)| *a += b);
                h.apply(0, &u, &mut ku);
                let now = f.iter().zip(&ku).map(|(a, b)| (a - b).powi(2)).sum::<f64>().sqrt();
                assert!(now < last / 5.0, "{levels} levels: residual {last} -> {now}");
                last = now;
            }
        }
    }

    #[test]
    fn one_level_is_the_coarsest_solve() {
        let h = Poisson1d::new(1);
        assert_eq!(vcycle(&h, 0, &[4.0]), vec![2.0]);
    }

    #[test]
    fn the_eigenvalue_estimate_bounds_jacobi_on_poisson() {
        // D^-1 K of the 1D Laplacian has eigenvalues below 2
        let h = Poisson1d::new(6);
        let n = h.sizes[0];
        let lambda = largest_eigenvalue(&|u, y| h.apply(0, u, y), &h.inv[0], &vec![false; n], 50);
        assert!((1.9..=2.1).contains(&lambda), "{lambda}");
    }
}
