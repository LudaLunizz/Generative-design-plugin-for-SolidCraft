//! Additive-manufacturing layer filter: the density a printer can actually lay down.
//!
//! A printer builds the part in layers on a baseplate, and every layer has to rest on the one before it.
//! This filter turns a design density `rho` into a printed density `t`, layer by layer from the plate up:
//! one cell is only as dense as the densest of the cells under it (the cell straight below and its face
//! neighbours in that layer). So a wall may lean at most one cell per layer (45 degrees), and nothing
//! floats: an island with nothing under it prints as void. The "densest of" is a smooth maximum (a P-norm)
//! and the "only as dense as" a smooth minimum, so the filter is differentiable and the optimiser gets
//! exact gradients through [`Overhang::backward`].
//!
//! Written clean-room from the published mathematics (Langelaar 2016, 2D; Langelaar 2017, 3D) and a
//! clean-room Python referee (numericaloverhang); no published filter code or port of it was used.

/// Exponent of the smooth maximum over the support set.
const P: i32 = 40;
/// Smoothing of the minimum of a cell's design density and its support.
const EPS: f64 = 1e-4;
/// Below this the P-norm sum counts as zero (its root would underflow anyway).
const SUM_FLOOR: f64 = 1e-300;
/// Below this the support passes no gradient on (the ratio t_s / S would be meaningless).
const S_FLOOR: f64 = 1e-12;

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

/// Works on a box of cells `n = [nx, ny, nz]` indexed `(i * ny + j) * nz + k` (a plate is `nz = 1`), layers
/// along one axis. In 3D a cell rests on the cross of five under it (straight below and its four face
/// neighbours, Langelaar 2017), so no wall leans more than 45 degrees in any direction; on a plate the cross
/// is the three cells of the 2D filter.
pub struct Overhang {
    n: [usize; 3],
    /// Flat-index step along each axis.
    step: [usize; 3],
    /// Layers run along this axis...
    axis: usize,
    /// ...from its far end when true.
    reverse: bool,
    /// The two axes across the layers.
    across: [usize; 2],
    kind: Vec<Kind>,
}

/// A cell's support set: up to five flat indices in the layer below.
struct Support {
    cells: [usize; 5],
    len: usize,
}

impl Support {
    fn iter(&self) -> impl Iterator<Item = usize> + '_ {
        self.cells.iter().take(self.len).copied()
    }
}

fn smooth_min(a: f64, b: f64) -> f64 {
    (a + b - ((a - b) * (a - b) + EPS).sqrt()) / 2.0
}

fn read(v: &[f64], e: usize) -> f64 {
    v.get(e).copied().unwrap_or(0.0)
}

impl Overhang {
    /// A plate: `kind` has one entry per cell (column-major `i * ny + j`); `None` build is refused by the callers.
    pub fn new(nx: usize, ny: usize, build: Build, kind: Vec<Kind>) -> Self {
        let (axis, reverse) = match build {
            Build::None | Build::Up => (1, false),
            Build::Down => (1, true),
            Build::Right => (0, false),
            Build::Left => (0, true),
        };
        Self::new_3d([nx, ny, 1], axis, reverse, kind)
    }

    /// A box built in layers along `axis` (0, 1, 2), from its far end when `reverse`.
    pub fn new_3d(n: [usize; 3], axis: usize, reverse: bool, kind: Vec<Kind>) -> Self {
        let axis = axis.min(2);
        let across = match axis {
            0 => [1, 2],
            1 => [0, 2],
            _ => [0, 1],
        };
        let [_, ny, nz] = n;
        Self { n, step: [ny.saturating_mul(nz), nz, 1], axis, reverse, across, kind }
    }

    fn len(&self) -> usize {
        self.n.iter().product()
    }

    fn axis_len(&self, a: usize) -> usize {
        self.n.get(a).copied().unwrap_or(0)
    }

    fn axis_step(&self, a: usize) -> usize {
        self.step.get(a).copied().unwrap_or(0)
    }

    fn layers(&self) -> usize {
        self.axis_len(self.axis)
    }

    fn kind_of(&self, e: usize) -> Kind {
        self.kind.get(e).copied().unwrap_or(Kind::Free)
    }

    /// Flat index offset of layer `l` along the build axis.
    fn layer_base(&self, l: usize) -> usize {
        let at = if self.reverse { self.layers() - 1 - l } else { l };
        at * self.axis_step(self.axis)
    }

    /// Every cell of layer `l` with its support set in layer `l - 1` (an empty set on layer 0).
    fn cells(&self, l: usize) -> impl Iterator<Item = (usize, Support)> + '_ {
        let [b, c] = self.across;
        let (nb, nc) = (self.axis_len(b), self.axis_len(c));
        let (sb, sc) = (self.axis_step(b), self.axis_step(c));
        let here = self.layer_base(l);
        let below = (l > 0).then(|| self.layer_base(l - 1));
        (0..nb).flat_map(move |u| (0..nc).map(move |v| (u, v))).map(move |(u, v)| {
            let off = u * sb + v * sc;
            let mut s = Support { cells: [0; 5], len: 0 };
            if let Some(base) = below {
                let mid = base + off;
                let near =
                    [Some(mid), (u > 0).then(|| mid - sb), (u + 1 < nb).then(|| mid + sb), (v > 0).then(|| mid - sc), (v + 1 < nc).then(|| mid + sc)];
                for e in near.into_iter().flatten() {
                    if let Some(slot) = s.cells.get_mut(s.len) {
                        *slot = e;
                        s.len += 1;
                    }
                }
            }
            (here + off, s)
        })
    }

    /// Smooth maximum (P-norm of the non-negative parts) of the printed density over a support set.
    fn support_level(t: &[f64], s: &Support) -> f64 {
        let sum: f64 = s.iter().map(|e| read(t, e).max(0.0).powi(P)).sum();
        if sum > SUM_FLOOR { sum.powf(1.0 / f64::from(P)) } else { 0.0 }
    }

    /// Printed density of every cell for the design density `rho`.
    pub fn forward(&self, rho: &[f64]) -> Vec<f64> {
        let mut t = vec![0.0; self.len()];
        for l in 0..self.layers() {
            for (e, s) in self.cells(l) {
                let value = match self.kind_of(e) {
                    Kind::Void => 0.0,
                    Kind::Passive => 1.0,
                    Kind::Free if l == 0 => read(rho, e),
                    Kind::Free => smooth_min(read(rho, e), Self::support_level(&t, &s)).max(0.0),
                };
                if let Some(slot) = t.get_mut(e) {
                    *slot = value;
                }
            }
        }
        t
    }

    /// The adjoint of [`forward`](Self::forward): `g` is d(objective)/d(printed density) for every
    /// cell; the result is d(objective)/d(design density). `t` is `forward(rho)`.
    pub fn backward(&self, rho: &[f64], t: &[f64], g: &[f64]) -> Vec<f64> {
        let count = self.len();
        // Running adjoint of t: cells of lower layers collect what the layers above hand down.
        let mut acc: Vec<f64> = (0..count).map(|e| read(g, e)).collect();
        let mut gx = vec![0.0; count];
        for l in (0..self.layers()).rev() {
            for (e, s) in self.cells(l) {
                if self.kind_of(e) != Kind::Free {
                    continue;
                }
                let ge = read(&acc, e);
                let a = read(rho, e);
                let level = Self::support_level(t, &s);
                let (own, down) = if l == 0 {
                    (ge, 0.0)
                } else if !(smooth_min(a, level) > 0.0) {
                    continue;
                } else {
                    let slope = (a - level) / ((a - level) * (a - level) + EPS).sqrt();
                    (ge * (1.0 - slope) / 2.0, if level > S_FLOOR { ge * (1.0 + slope) / 2.0 } else { 0.0 })
                };
                if let Some(slot) = gx.get_mut(e) {
                    *slot = own;
                }
                if down != 0.0 {
                    for c in s.iter() {
                        let w = (read(t, c).max(0.0) / level).powi(P - 1);
                        if let Some(slot) = acc.get_mut(c) {
                            *slot += down * w;
                        }
                    }
                }
            }
        }
        gx
    }

    /// Solid cells with nothing solid under them. Layer 0 never counts.
    pub fn unsupported(&self, solid: &[bool]) -> usize {
        let is = |e: usize| solid.get(e).copied().unwrap_or(false);
        (1..self.layers()).map(|l| self.cells(l).filter(|(e, s)| is(*e) && !s.iter().any(is)).count()).sum()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A plate `nx` by `ny` with the listed cells (i, j) at density 1, all others 0.
    fn plate(nx: usize, ny: usize, ones: &[(usize, usize)]) -> Vec<f64> {
        let mut rho = vec![0.0; nx * ny];
        for &(i, j) in ones {
            rho[i * ny + j] = 1.0;
        }
        rho
    }

    fn wobbly(count: usize) -> Vec<f64> {
        (0..count).map(|e| 0.2 + 0.7 * (0.5 + 0.5 * (1.7 * e as f64 + 0.3).sin())).collect()
    }

    /// backward against central differences of sum(g * forward(rho)).
    fn check_adjoint(am: &Overhang, count: usize) {
        let rho = wobbly(count);
        let g: Vec<f64> = (0..count).map(|e| 0.3 + (0.8 * e as f64).cos()).collect();
        let obj = |r: &[f64]| am.forward(r).iter().zip(&g).map(|(t, g)| t * g).sum::<f64>();
        let gx = am.backward(&rho, &am.forward(&rho), &g);
        assert_eq!(gx.len(), count);
        let h = 1e-6;
        for e in 0..count {
            let (mut up, mut dn) = (rho.clone(), rho.clone());
            up[e] += h;
            dn[e] -= h;
            let fd = (obj(&up) - obj(&dn)) / (2.0 * h);
            assert!((fd - gx[e]).abs() <= 1e-6 * (1.0 + fd.abs()), "cell {e}: fd {fd} adjoint {}", gx[e]);
        }
    }

    #[test]
    fn adjoint_matches_finite_differences() {
        for b in [Build::Up, Build::Down, Build::Left, Build::Right] {
            check_adjoint(&Overhang::new(5, 4, b, Vec::new()), 20);
        }
        for axis in 0..3 {
            for reverse in [false, true] {
                let mut kind = vec![Kind::Free; 36];
                kind[7] = Kind::Passive;
                kind[22] = Kind::Void;
                check_adjoint(&Overhang::new_3d([3, 4, 3], axis, reverse, kind), 36);
            }
        }
    }

    #[test]
    fn island_floats_away_wall_prints() {
        let am = Overhang::new(5, 6, Build::Up, Vec::new());
        let t = am.forward(&plate(5, 6, &[(2, 4)]));
        assert!(t[2 * 6 + 4] < 1e-9);
        let wall: Vec<_> = (0..6).map(|j| (2, j)).collect();
        let t = am.forward(&plate(5, 6, &wall));
        assert!((0..6).all(|j| t[2 * 6 + j] > 0.9));
    }

    #[test]
    fn slope_prints_ceiling_does_not() {
        let am = Overhang::new(6, 6, Build::Up, Vec::new());
        let slope: Vec<_> = (0..6).map(|j| (j, j)).collect();
        let t = am.forward(&plate(6, 6, &slope));
        assert!((0..6).all(|j| t[j * 6 + j] > 0.9));
        // a wall at i = 0 under a ceiling at j = 3: the ceiling holds one cell out, not two
        let mut cells: Vec<_> = (0..4).map(|j| (0, j)).collect();
        cells.extend((1..6).map(|i| (i, 3)));
        let t = am.forward(&plate(6, 6, &cells));
        assert!(t[6 + 3] > 0.9);
        assert!((2..6).all(|i| t[i * 6 + 3] < 1e-9));
        assert_eq!(am.unsupported(&plate(6, 6, &cells).iter().map(|&r| r > 0.5).collect::<Vec<_>>()), 4);
    }

    #[test]
    fn box_rests_on_cross_not_diagonal() {
        let am = Overhang::new_3d([3, 3, 2], 2, false, Vec::new());
        let at = |i: usize, j: usize, k: usize| (i * 3 + j) * 2 + k;
        let mut rho = vec![0.0; 18];
        rho[at(0, 1, 0)] = 1.0;
        rho[at(1, 1, 1)] = 1.0;
        assert!(am.forward(&rho)[at(1, 1, 1)] > 0.9);
        let mut rho = vec![0.0; 18];
        rho[at(0, 0, 0)] = 1.0;
        rho[at(1, 1, 1)] = 1.0;
        assert!(am.forward(&rho)[at(1, 1, 1)] < 1e-9);
        let solid: Vec<bool> = rho.iter().map(|&r| r > 0.5).collect();
        assert_eq!(am.unsupported(&solid), 1);
    }

    #[test]
    fn passive_supports_void_does_not() {
        let rho = plate(3, 3, &[(1, 0), (1, 1)]);
        let mut kind = vec![Kind::Free; 9];
        kind[3] = Kind::Passive;
        let t = Overhang::new(3, 3, Build::Up, kind.clone()).forward(&plate(3, 3, &[(1, 1)]));
        assert_eq!(t[3], 1.0);
        assert!(t[4] > 0.9);
        kind[3] = Kind::Void;
        let t = Overhang::new(3, 3, Build::Up, kind).forward(&rho);
        assert_eq!(t[3], 0.0);
        assert!(t[4] < 1e-9);
    }

    #[test]
    fn printed_density_within_design_off_layer_zero() {
        for axis in 0..3 {
            for reverse in [false, true] {
                let am = Overhang::new_3d([4, 3, 5], axis, reverse, Vec::new());
                let rho: Vec<f64> = (0..60).map(|e| (0.5 + 0.5 * (2.3 * e as f64).sin()).powi(3)).collect();
                let t = am.forward(&rho);
                let first = |e: usize| {
                    let c = [e / 15, e / 5 % 3, e % 5][axis];
                    c == if reverse { [4, 3, 5][axis] - 1 } else { 0 }
                };
                for e in 0..60 {
                    if first(e) {
                        assert_eq!(t[e], rho[e]);
                    } else {
                        assert!(t[e] >= 0.0 && t[e] <= rho[e], "cell {e}");
                    }
                }
            }
        }
    }

    #[test]
    fn interface_conventions() {
        // Build::None behaves as Up; axis above 2 as 2
        let rho = wobbly(12);
        assert_eq!(Overhang::new(3, 4, Build::None, Vec::new()).forward(&rho), Overhang::new(3, 4, Build::Up, Vec::new()).forward(&rho));
        assert_eq!(Overhang::new_3d([2, 3, 2], 7, true, Vec::new()).forward(&rho), Overhang::new_3d([2, 3, 2], 2, true, Vec::new()).forward(&rho));
        // short inputs read as 0 / false, short kind as Free
        let am = Overhang::new_3d([2, 3, 2], 1, false, vec![Kind::Passive]);
        let t = am.forward(&rho[..5]);
        let mut padded = rho[..5].to_vec();
        padded.resize(12, 0.0);
        assert_eq!(t, am.forward(&padded));
        assert_eq!(t[0], 1.0);
        assert_eq!(am.backward(&[], &[], &[]).len(), 12);
        assert_eq!(am.backward(&rho[..3], &t[..2], &[1.0]).len(), 12);
        assert_eq!(am.unsupported(&[]), 0);
        assert_eq!(am.unsupported(&[false, false, false, false, true]), 1);
        // zero-length axes give empty results
        for n in [[0, 3, 2], [2, 0, 2], [2, 3, 0]] {
            for axis in 0..3 {
                let am = Overhang::new_3d(n, axis, true, Vec::new());
                assert!(am.forward(&rho).is_empty());
                assert!(am.backward(&rho, &rho, &rho).is_empty());
                assert_eq!(am.unsupported(&[true; 12]), 0);
            }
        }
        assert!(Overhang::new(0, 4, Build::Left, Vec::new()).forward(&rho).is_empty());
    }
}
