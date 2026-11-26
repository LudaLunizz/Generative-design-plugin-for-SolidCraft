//! Shared numeric helpers for the 2D and 3D solvers: the slice dot product, one preconditioned
//! conjugate-gradient loop over operator and preconditioner closures, and small 3-vector helpers.
//!
//! The CG returns *why* it stopped ([`Stop`]), so a caller can tell a breakdown (the operator or
//! the preconditioner is not positive definite on the search direction, or produced NaN) from
//! running out of steps.

/// sum of a[k] * b[k], four running sums (the compiler vectorises it; also used by the
/// banded Cholesky of the coarsest 2D level).
#[inline]
pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    let mut acc = [0.0f64; 4];
    let (ca, cb) = (a.chunks_exact(4), b.chunks_exact(4));
    let (ra, rb) = (ca.remainder(), cb.remainder());
    for (x, y) in ca.zip(cb) {
        for ((s, p), q) in acc.iter_mut().zip(x).zip(y) {
            *s += p * q;
        }
    }
    let tail: f64 = ra.iter().zip(rb).map(|(p, q)| p * q).sum();
    (acc[0] + acc[1]) + (acc[2] + acc[3]) + tail
}

/// Why a CG solve stopped.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stop {
    /// The residual fell to the tolerance times the load.
    Converged,
    /// The step budget ran out first.
    IterationLimit,
    /// p . K p was not a positive finite number: the operator (or the preconditioner) is not
    /// positive definite on the search direction, or a NaN or infinity got in.
    Breakdown,
}

impl Stop {
    /// Short name for reports and JSON.
    pub fn name(self) -> &'static str {
        match self {
            Stop::Converged => "converged",
            Stop::IterationLimit => "iteration limit",
            Stop::Breakdown => "breakdown",
        }
    }
}

/// The outcome of one CG solve.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cg {
    pub iterations: usize,
    pub stop: Stop,
    /// |r| / |f| at the stop (r over the free DOFs).
    pub relative_residual: f64,
}

impl Cg {
    pub fn converged(&self) -> bool {
        self.stop == Stop::Converged
    }
}

/// Preconditioned conjugate gradients for K u = f, from the start value in `u`.
///
/// `apply(x, y)` writes y = K x, `precondition(r, z)` writes z = M⁻¹ r. DOFs marked in `fixed`
/// (may be empty) are held at 0: their start value and their residual are zeroed. Stops when
/// |r| <= `tol` |f|, after `max` steps, or on a breakdown.
pub fn pcg<A, M>(apply: A, mut precondition: M, f: &[f64], u: &mut [f64], fixed: &[bool], tol: f64, max: usize) -> Cg
where
    A: Fn(&[f64], &mut [f64]),
    M: FnMut(&[f64], &mut [f64]),
{
    let n = f.len();
    for (v, held) in u.iter_mut().zip(fixed) {
        if *held {
            *v = 0.0;
        }
    }
    let mut r = vec![0.0; n];
    apply(u, &mut r);
    for (ri, fi) in r.iter_mut().zip(f) {
        *ri = fi - *ri;
    }
    for (ri, held) in r.iter_mut().zip(fixed) {
        if *held {
            *ri = 0.0;
        }
    }
    let fnorm = dot(f, f).sqrt().max(f64::MIN_POSITIVE);
    let residual = |r: &[f64]| dot(r, r).sqrt() / fnorm;
    let mut z = vec![0.0; n];
    precondition(&r, &mut z);
    let mut p = z.clone();
    let mut rz = dot(&r, &z);
    let mut q = vec![0.0; n];
    for it in 0..max {
        let rel = residual(&r);
        if rel <= tol {
            return Cg { iterations: it, stop: Stop::Converged, relative_residual: rel };
        }
        apply(&p, &mut q);
        let pq = dot(&p, &q);
        if !(pq.is_finite() && pq > 0.0) {
            return Cg { iterations: it, stop: Stop::Breakdown, relative_residual: rel };
        }
        let alpha = rz / pq;
        for ((ui, pi), (ri, qi)) in u.iter_mut().zip(&p).zip(r.iter_mut().zip(&q)) {
            *ui += alpha * pi;
            *ri -= alpha * qi;
        }
        precondition(&r, &mut z);
        let rz_new = dot(&r, &z);
        let beta = rz_new / rz;
        rz = rz_new;
        for (pi, zi) in p.iter_mut().zip(&z) {
            *pi = zi + beta * *pi;
        }
    }
    let rel = residual(&r);
    let stop = if rel <= tol { Stop::Converged } else { Stop::IterationLimit };
    Cg { iterations: max, stop, relative_residual: rel }
}

/// 3-vector helpers for the truss and the voxel tools.
pub mod v3 {
    pub type V3 = [f64; 3];

    pub fn sub(a: V3, b: V3) -> V3 {
        [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
    }
    pub fn dot(a: V3, b: V3) -> f64 {
        a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    }
    pub fn norm(a: V3) -> f64 {
        dot(a, a).sqrt()
    }
    pub fn dist(a: V3, b: V3) -> f64 {
        norm(sub(a, b))
    }
    pub fn cross(a: V3, b: V3) -> V3 {
        [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::indexing_slicing)]
    use super::*;

    /// 1D Laplacian (tridiagonal 2, -1), n unknowns.
    fn laplace(x: &[f64], y: &mut [f64]) {
        let n = x.len();
        for i in 0..n {
            let left = if i > 0 { x[i - 1] } else { 0.0 };
            let right = if i + 1 < n { x[i + 1] } else { 0.0 };
            y[i] = 2.0 * x[i] - left - right;
        }
    }

    #[test]
    fn dot_matches_the_plain_sum_for_every_tail_length() {
        for n in 0..11 {
            let a: Vec<f64> = (0..n).map(|i| i as f64 + 0.5).collect();
            let b: Vec<f64> = (0..n).map(|i| 1.0 - i as f64 * 0.25).collect();
            let plain: f64 = a.iter().zip(&b).map(|(x, y)| x * y).sum();
            assert!((dot(&a, &b) - plain).abs() < 1e-12, "n = {n}");
        }
    }

    #[test]
    fn cg_solves_a_laplacian_and_says_so() {
        let n = 50;
        let f = vec![1.0; n];
        let mut u = vec![0.0; n];
        let out = pcg(laplace, |r: &[f64], z: &mut [f64]| z.copy_from_slice(r), &f, &mut u, &[], 1e-10, 200);
        assert_eq!(out.stop, Stop::Converged);
        assert!(out.relative_residual <= 1e-10);
        // CG on an n x n SPD system converges in at most n steps (exact arithmetic)
        assert!(out.iterations <= n + 2, "{} steps", out.iterations);
        let mut ku = vec![0.0; n];
        laplace(&u, &mut ku);
        assert!(ku.iter().zip(&f).all(|(a, b)| (a - b).abs() < 1e-7));
    }

    #[test]
    fn cg_reports_an_iteration_limit() {
        let f = vec![1.0; 200];
        let mut u = vec![0.0; 200];
        let out = pcg(laplace, |r: &[f64], z: &mut [f64]| z.copy_from_slice(r), &f, &mut u, &[], 1e-12, 5);
        assert_eq!(out.stop, Stop::IterationLimit);
        assert_eq!(out.iterations, 5);
        assert!(!out.converged());
    }

    #[test]
    fn cg_reports_a_breakdown_on_an_indefinite_operator() {
        let f = vec![1.0; 8];
        let mut u = vec![0.0; 8];
        let negative = |x: &[f64], y: &mut [f64]| y.iter_mut().zip(x).for_each(|(y, x)| *y = -x);
        let out = pcg(negative, |r: &[f64], z: &mut [f64]| z.copy_from_slice(r), &f, &mut u, &[], 1e-10, 50);
        assert_eq!(out.stop, Stop::Breakdown);
        assert_eq!(out.iterations, 0);
    }

    #[test]
    fn cg_holds_fixed_dofs_at_zero() {
        let n = 10;
        let mut fixed = vec![false; n];
        fixed[0] = true;
        // the operator of the held system: identity on the held row, the Laplacian elsewhere
        let held = |x: &[f64], y: &mut [f64]| {
            laplace(x, y);
            y[0] = 0.0;
        };
        let f = vec![1.0; n];
        let mut u = vec![5.0; n];
        let out = pcg(held, |r: &[f64], z: &mut [f64]| z.copy_from_slice(r), &f, &mut u, &fixed, 1e-10, 100);
        assert!(out.converged(), "{out:?}");
        assert_eq!(u[0], 0.0);
    }

    #[test]
    fn vector_helpers() {
        use v3::*;
        assert_eq!(cross([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]), [0.0, 0.0, 1.0]);
        assert_eq!(dist([1.0, 2.0, 3.0], [4.0, 6.0, 3.0]), 5.0);
        assert_eq!(norm(sub([3.0, 4.0, 0.0], [0.0, 0.0, 0.0])), 5.0);
        assert_eq!(dot([1.0, 2.0, 3.0], [4.0, 5.0, 6.0]), 32.0);
    }
}
