//! Overhang (build direction) limit for the 2D density optimiser: a layer-by-layer additive
//! manufacturing filter after Langelaar (Struct. Multidisc. Optim. 54, 2016), the "layer filter"
//! of the 24 Nov 2026 research. The part grows from a baseplate along the build direction; a cell
//! can only be printed as dense as the densest of the three cells under it (the one straight below
//! and its two neighbours), so no wall leans more than 45 degrees from the build direction on the
//! square cells the engine uses, and an island with nothing under it cannot exist.
//!
//! The printed density of a cell is `t = max(0, smin(x, S))` with `S = smax(t below)`, both smooth
//! so the chain has a gradient: `smax` is a P-norm, `smin(a, b) = (a + b - sqrt((a - b)^2 + EPS)) / 2`.
//! `smin` dips below 0 when both inputs are almost 0 (down to -sqrt(EPS) / 2), which would be a
//! negative stiffness, so the printed density is clamped at 0 and the slope is 0 there; it never
//! exceeds `min(x, S)`, so a solid stack prints at 0.995 to 1 (1 - sqrt(EPS) / 2 at worst).
//! [`Overhang::forward`] sweeps the layers upward; [`Overhang::backward`] is its exact adjoint
//! (a sweep downward), so the compliance and volume sensitivities stay exact.
//!
//! Chosen over the gradient-form constraints (Kumar and Fernandez, Qian) because those need a
//! general-constraint optimiser (MMA) the engine does not have, and they do not guarantee a
//! self-supporting part; this one needs no extra constraint, works with the optimality-criteria
//! update, and its sweep is a few operations per cell. Limits: 45 degrees only (changing it needs
//! non-square cells), structured grids only. The same filter works on 3D boxes of cubic cells ([`Overhang::new_3d`]).

/// The direction the part grows from its baseplate. The names are as drawn: `Up` puts the baseplate
/// on the bottom edge of the plate and builds towards the top.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Build {
    /// No limit: the optimiser ignores printing.
    #[default]
    None,
    Up,
    Down,
    Left,
    Right,
}

impl Build {
    pub fn parse(s: &str) -> Option<Build> {
        Some(match s {
            "none" => Build::None,
            "up" => Build::Up,
            "down" => Build::Down,
            "left" => Build::Left,
            "right" => Build::Right,
            _ => return Option::None,
        })
    }
    pub fn name(self) -> &'static str {
        match self {
            Build::None => "none",
            Build::Up => "up",
            Build::Down => "down",
            Build::Left => "left",
            Build::Right => "right",
        }
    }
    /// True for a direction along the plate's height (the mirror plane across it would not be printable).
    pub fn along_y(self) -> bool {
        matches!(self, Build::Up | Build::Down)
    }
    pub fn along_x(self) -> bool {
        matches!(self, Build::Left | Build::Right)
    }
}

/// What a cell is forced to, whatever the design says.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Free,
    /// Always empty.
    Void,
    /// Always solid (counts as printed, and as support for the cells above it).
    Passive,
}

/// Sharpness of the smooth maximum (Langelaar's value).
const P: i32 = 40;
/// Smoothing of the smooth minimum.
const EPS: f64 = 1e-4;

/// Works on a box of cells `n = [nx, ny, nz]` indexed `(i * ny + j) * nz + k` (a plate is `nz = 1`), layers
/// along one axis. In 3D a cell rests on the cross of five under it (straight below and its four face
/// neighbours, Langelaar 2017), so no wall leans more than 45 degrees in any direction; on a plate the cross
/// is the three cells of the 2D filter.
pub struct Overhang {
    n: [usize; 3],
    /// Layers run along this axis...
    axis: usize,
    /// ...from its far end when true.
    reverse: bool,
    kind: Vec<Kind>,
}

impl Overhang {
    /// A plate: `kind` has one entry per cell (column-major `i * ny + j`); `None` build is refused by the callers.
    pub fn new(nx: usize, ny: usize, build: Build, kind: Vec<Kind>) -> Self {
        let (axis, reverse) = match build {
            Build::Up | Build::None => (1, false),
            Build::Down => (1, true),
            Build::Right => (0, false),
            Build::Left => (0, true),
        };
        Self::new_3d([nx, ny, 1], axis, reverse, kind)
    }

    /// A box built in layers along `axis` (0, 1, 2), from its far end when `reverse`.
    pub fn new_3d(n: [usize; 3], axis: usize, reverse: bool, kind: Vec<Kind>) -> Self {
        Self { n, axis: axis.min(2), reverse, kind }
    }

    fn len(&self, k: usize) -> usize {
        self.n.get(k).copied().unwrap_or(1)
    }

    /// The two axes across the layers, (outer, inner): a cell within a layer is `outer index * inner count + inner index`.
    fn across(&self) -> (usize, usize) {
        match self.axis {
            0 => (1, 2),
            1 => (0, 2),
            _ => (0, 1),
        }
    }

    /// (layers, cells per layer).
    fn dims(&self) -> (usize, usize) {
        let (a, b) = self.across();
        (self.len(self.axis), self.len(a) * self.len(b))
    }

    /// Flat index of cell `c` in layer `l`, layer 0 being the one on the baseplate.
    fn at(&self, l: usize, c: usize) -> usize {
        let (a, b) = self.across();
        let mut ijk = [0; 3];
        for (k, v) in [(self.axis, if self.reverse { self.len(self.axis) - 1 - l } else { l }), (a, c / self.len(b)), (b, c % self.len(b))] {
            if let Some(s) = ijk.get_mut(k) {
                *s = v;
            }
        }
        let [i, j, k] = ijk;
        (i * self.len(1) + j) * self.len(2) + k
    }

    fn kind_at(&self, e: usize) -> Kind {
        self.kind.get(e).copied().unwrap_or(Kind::Free)
    }

    /// The cross under (l, c): straight below and the face neighbours of that cell that exist.
    fn below(&self, l: usize, c: usize) -> impl Iterator<Item = usize> + '_ {
        let (a, b) = self.across();
        let (na, nb) = (self.len(a), self.len(b));
        let (ia, ib) = (c / nb, c % nb);
        [Some(c), (ia > 0).then(|| c - nb), (ia + 1 < na).then_some(c + nb), (ib > 0).then(|| c - 1), (ib + 1 < nb).then_some(c + 1)]
            .into_iter()
            .flatten()
            .map(move |k| self.at(l - 1, k))
    }

    /// The smooth maximum of the printed densities under a cell.
    fn support(&self, t: &[f64], l: usize, c: usize) -> f64 {
        let sum: f64 = self.below(l, c).map(|e| t.get(e).copied().unwrap_or(0.0).max(0.0).powi(P)).sum();
        if sum > 1e-300 { sum.powf(1.0 / f64::from(P)) } else { 0.0 }
    }

    /// Printed density of every cell for the design density `rho` (the projected design, void and
    /// passive cells included), by one sweep from the baseplate up.
    pub fn forward(&self, rho: &[f64]) -> Vec<f64> {
        let mut t = vec![0.0; self.n.iter().product()];
        let (layers, per) = self.dims();
        for l in 0..layers {
            for c in 0..per {
                let e = self.at(l, c);
                let v = match self.kind_at(e) {
                    Kind::Void => 0.0,
                    Kind::Passive => 1.0,
                    Kind::Free => {
                        let a = rho.get(e).copied().unwrap_or(0.0);
                        if l == 0 { a } else { smin(a, self.support(&t, l, c)).max(0.0) }
                    }
                };
                if let Some(slot) = t.get_mut(e) {
                    *slot = v;
                }
            }
        }
        t
    }

    /// The adjoint of [`forward`](Self::forward): `g` is d(objective)/d(printed density) for every
    /// cell; the result is d(objective)/d(design density). `t` is `forward(rho)`.
    pub fn backward(&self, rho: &[f64], t: &[f64], g: &[f64]) -> Vec<f64> {
        let mut gt = g.to_vec();
        let mut gx = vec![0.0; self.n.iter().product()];
        let (layers, per) = self.dims();
        for l in (0..layers).rev() {
            for c in 0..per {
                let e = self.at(l, c);
                if self.kind_at(e) != Kind::Free {
                    continue;
                }
                let ge = gt.get(e).copied().unwrap_or(0.0);
                if l == 0 {
                    if let Some(s) = gx.get_mut(e) {
                        *s = ge;
                    }
                    continue;
                }
                let a = rho.get(e).copied().unwrap_or(0.0);
                let s = self.support(t, l, c);
                let r = ((a - s) * (a - s) + EPS).sqrt();
                if smin(a, s) <= 0.0 {
                    continue; // clamped at 0: neither the cell's own density nor its support moves the printed one
                }
                if let Some(slot) = gx.get_mut(e) {
                    *slot = ge * 0.5 * (1.0 - (a - s) / r);
                }
                if s > 1e-12 {
                    let gs = ge * 0.5 * (1.0 + (a - s) / r);
                    let under: Vec<usize> = self.below(l, c).collect();
                    for n in under {
                        let tn = t.get(n).copied().unwrap_or(0.0).max(0.0);
                        if let Some(slot) = gt.get_mut(n) {
                            *slot += gs * (tn / s).powi(P - 1);
                        }
                    }
                }
            }
        }
        gx
    }

    /// Solid cells (of a thresholded design) with nothing solid under them: the cells that would
    /// need support. Layer 0 sits on the baseplate and never counts.
    pub fn unsupported(&self, solid: &[bool]) -> usize {
        let (layers, per) = self.dims();
        let mut count = 0;
        for l in 1..layers {
            for c in 0..per {
                let e = self.at(l, c);
                if solid.get(e).copied().unwrap_or(false) && !self.below(l, c).any(|n| solid.get(n).copied().unwrap_or(false)) {
                    count += 1;
                }
            }
        }
        count
    }
}

fn smin(a: f64, b: f64) -> f64 {
    0.5 * (a + b - ((a - b) * (a - b) + EPS).sqrt())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn free(n: usize) -> Vec<Kind> {
        vec![Kind::Free; n]
    }

    #[test]
    fn a_floating_island_is_not_printed_and_a_wall_is() {
        // 6 wide, 8 tall, build up. Column 1 is a full wall; a block at rows 4-5 of columns 4-5 floats.
        let (nx, ny) = (6, 8);
        let mut rho = vec![0.0; nx * ny];
        for j in 0..ny {
            rho[ny + j] = 1.0;
        }
        for i in 4..6 {
            for j in 4..6 {
                rho[i * ny + j] = 1.0;
            }
        }
        let am = Overhang::new(nx, ny, Build::Up, free(nx * ny));
        let t = am.forward(&rho);
        assert!(t[ny + 7] > 0.95, "the wall stands: {}", t[ny + 7]);
        assert!(t[4 * ny + 4] < 0.05 && t[5 * ny + 5] < 0.05, "the floating block is dropped: {} {}", t[4 * ny + 4], t[5 * ny + 5]);
    }

    #[test]
    fn a_45_degree_slope_prints_and_a_flat_ceiling_does_not() {
        // Build up. A staircase growing one cell sideways per layer (45 degrees) keeps standing;
        // a shelf that jumps two cells sideways does not.
        let (nx, ny) = (10, 6);
        let stair = |step: usize| {
            let mut rho = vec![0.0; nx * ny];
            for j in 0..ny {
                for i in 0..=(1 + step * j).min(nx - 1) {
                    rho[i * ny + j] = 1.0;
                }
            }
            rho
        };
        let am = Overhang::new(nx, ny, Build::Up, free(nx * ny));
        let t1 = am.forward(&stair(1));
        let s1 = t1[3 * ny + 2];
        assert!(s1 > 0.9, "a 45 degree slope prints: {s1}");
        let t2 = am.forward(&stair(2));
        // layer 3 reaches column 7 in the design, but only column 4+1 can stand on layer 2
        assert!(t2[7 * ny + 3] < 0.05, "a 63 degree lean is unprintable: {}", t2[7 * ny + 3]);
    }

    #[test]
    fn every_direction_mirrors_the_others() {
        // The same shape rotated onto each build direction gives the same printed volume.
        let (n, wall) = (8, 3);
        let mut vols = Vec::new();
        for build in [Build::Up, Build::Down, Build::Left, Build::Right] {
            let mut rho = vec![0.0; n * n];
            for i in 0..n {
                for j in 0..n {
                    // a wall one cell thick at the baseplate edge plus a shelf one cell high above it
                    let (l, c) = match build {
                        Build::Up => (j, i),
                        Build::Down => (n - 1 - j, i),
                        Build::Right => (i, j),
                        _ => (n - 1 - i, j),
                    };
                    if c == wall || (l == 6 && (wall..wall + 4).contains(&c)) {
                        rho[i * n + j] = 1.0;
                    }
                }
            }
            let t = Overhang::new(n, n, build, free(n * n)).forward(&rho);
            vols.push(t.iter().sum::<f64>());
        }
        assert!(vols.windows(2).all(|w| (w[0] - w[1]).abs() < 1e-9), "{vols:?}");
    }

    #[test]
    fn passive_cells_support_what_is_above_and_void_cells_do_not() {
        let (nx, ny) = (5, 5);
        let mut kind = free(nx * ny);
        kind[2 * ny + 2] = Kind::Passive; // a solid block in mid-air at the centre
        kind[2 * ny + 1] = Kind::Void;
        let mut rho = vec![0.0; nx * ny];
        rho[2 * ny + 3] = 1.0; // a cell on top of the passive one
        let t = Overhang::new(nx, ny, Build::Up, kind).forward(&rho);
        assert!((t[2 * ny + 2] - 1.0).abs() < 1e-12);
        assert_eq!(t[2 * ny + 1], 0.0);
        assert!(t[2 * ny + 3] > 0.9, "stands on the passive cell: {}", t[2 * ny + 3]);
    }

    #[test]
    fn the_adjoint_matches_finite_differences() {
        // f = sum w_i t_i for fixed weights; compare d f / d rho_k with central differences.
        for build in [Build::Up, Build::Down, Build::Left, Build::Right] {
            let (nx, ny) = (7, 6);
            let mut kind = free(nx * ny);
            kind[3 * ny + 2] = Kind::Void;
            kind[4 * ny + 3] = Kind::Passive;
            let mut seed = 12345u64;
            let mut next = || {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                ((seed >> 33) as f64) / (1u64 << 31) as f64
            };
            let rho: Vec<f64> = (0..nx * ny).map(|_| 0.25 + 0.7 * next()).collect();
            let w: Vec<f64> = (0..nx * ny).map(|_| -next() - 0.1).collect();
            let am = Overhang::new(nx, ny, build, kind);
            let f = |r: &[f64]| am.forward(r).iter().zip(&w).map(|(t, w)| t * w).sum::<f64>();
            let t = am.forward(&rho);
            let g = am.backward(&rho, &t, &w);
            for k in (0..nx * ny).step_by(3) {
                let h = 1e-6;
                let (mut a, mut b) = (rho.clone(), rho.clone());
                a[k] += h;
                b[k] -= h;
                let fd = (f(&a) - f(&b)) / (2.0 * h);
                assert!((fd - g[k]).abs() < 1e-5 * (1.0 + fd.abs()), "{build:?} cell {k}: fd {fd} adjoint {}", g[k]);
            }
        }
    }

    #[test]
    fn the_3d_adjoint_matches_finite_differences_for_every_side() {
        let n = [4, 5, 3];
        let count = 60;
        for (axis, reverse) in [(0, false), (0, true), (1, false), (1, true), (2, false), (2, true)] {
            let mut kind = free(count);
            kind[17] = Kind::Void;
            kind[31] = Kind::Passive;
            let mut seed = 99u64 + axis as u64;
            let mut next = || {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                ((seed >> 33) as f64) / (1u64 << 31) as f64
            };
            let rho: Vec<f64> = (0..count).map(|_| 0.25 + 0.7 * next()).collect();
            let w: Vec<f64> = (0..count).map(|_| -next() - 0.1).collect();
            let am = Overhang::new_3d(n, axis, reverse, kind);
            let f = |r: &[f64]| am.forward(r).iter().zip(&w).map(|(t, w)| t * w).sum::<f64>();
            let g = am.backward(&rho, &am.forward(&rho), &w);
            for k in 0..count {
                let (mut a, mut b) = (rho.clone(), rho.clone());
                a[k] += 1e-6;
                b[k] -= 1e-6;
                let fd = (f(&a) - f(&b)) / 2e-6;
                assert!((fd - g[k]).abs() < 1e-5 * (1.0 + fd.abs()), "axis {axis} {reverse} cell {k}: fd {fd} adjoint {}", g[k]);
            }
        }
    }

    #[test]
    fn in_3d_a_cell_rests_on_the_cross_under_it_not_on_a_diagonal() {
        // 3 x 3 x 2, built up z. The bottom layer is only the corner cell (0, 0, 0).
        let n = [3, 3, 2];
        let idx = |i: usize, j: usize, k: usize| (i * 3 + j) * 2 + k;
        let mut rho = vec![0.0; 18];
        rho[idx(0, 0, 0)] = 1.0;
        rho[idx(1, 0, 1)] = 1.0; // one step along x: 45 degrees, prints
        rho[idx(1, 1, 1)] = 1.0; // one step along the diagonal: 55 degrees, does not
        let t = Overhang::new_3d(n, 2, false, free(18)).forward(&rho);
        assert!(t[idx(1, 0, 1)] > 0.95, "{}", t[idx(1, 0, 1)]);
        assert!(t[idx(1, 1, 1)] < 0.05, "{}", t[idx(1, 1, 1)]);
        // a plate built the same way still uses its three cells
        assert_eq!(
            Overhang::new_3d([3, 2, 1], 1, false, free(6)).forward(&[1.0, 0.0, 0.0, 1.0, 0.0, 0.0])[3],
            Overhang::new(3, 2, Build::Up, free(6)).forward(&[1.0, 0.0, 0.0, 1.0, 0.0, 0.0])[3]
        );
    }

    #[test]
    fn printed_density_stays_between_0_and_the_design() {
        let (nx, ny) = (6, 8);
        for fill in [0.0, 1e-3, 0.02, 0.5, 1.0] {
            let rho = vec![fill; nx * ny];
            for build in [Build::Up, Build::Left] {
                let t = Overhang::new(nx, ny, build, free(nx * ny)).forward(&rho);
                assert!(t.iter().all(|&v| (0.0..=fill + 1e-12).contains(&v)), "{build:?} {fill}: {t:?}");
            }
        }
    }

    #[test]
    fn unsupported_counts_the_cells_that_need_support() {
        let (nx, ny) = (5, 5);
        let mut solid = vec![false; nx * ny];
        for j in 0..3 {
            solid[ny + j] = true; // a wall up to row 2
        }
        solid[2 * ny + 3] = true; // leaning one cell out over the wall's top: supported diagonally
        solid[4 * ny + 3] = true; // two cells away: floating
        let am = Overhang::new(nx, ny, Build::Up, free(nx * ny));
        assert_eq!(am.unsupported(&solid), 1);
        assert_eq!(
            Overhang::new(nx, ny, Build::Down, free(nx * ny)).unsupported(&solid),
            2,
            "from the other side the same shape has more unsupported cells"
        );
    }
}
