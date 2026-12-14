//! Custom plate setup geometry on the plate optimiser's grid: the nodes and cells a support, load, hole or
//! keep box covers, and how a line load, a bearing load or a moment spreads over the nodes. Lengths in mm
//! from the lower-left corner; nodes and cells numbered as [`crate::topo2d`] numbers them (column by
//! column: node `i * (ny + 1) + j`, cell `i * ny + j`).

/// A force on one node: (node, fx, fy), N.
pub type NodeForce = (usize, f64, f64);

/// `nx` x `ny` square cells of `cell` mm.
#[derive(Clone, Copy, Debug)]
pub struct PlateGrid {
    pub nx: usize,
    pub ny: usize,
    pub cell: f64,
}

/// A hole on the grid: its empty cells, its ring of kept cells and the nodes on its rim (a corner of both
/// an empty cell of the hole and a cell outside it).
#[derive(Debug, Default)]
pub struct Hole {
    pub empty: Vec<usize>,
    pub kept: Vec<usize>,
    pub rim: Vec<usize>,
}

impl PlateGrid {
    pub fn width(&self) -> f64 {
        self.nx as f64 * self.cell
    }

    pub fn height(&self) -> f64 {
        self.ny as f64 * self.cell
    }

    /// Whether x:y lies on the plate (edges included).
    pub fn contains(&self, x: f64, y: f64) -> bool {
        (0.0..=self.width()).contains(&x) && (0.0..=self.height()).contains(&y)
    }

    pub fn node(&self, i: usize, j: usize) -> usize {
        i * (self.ny + 1) + j
    }

    /// Where node `nd` is, mm.
    pub fn node_at(&self, nd: usize) -> (f64, f64) {
        ((nd / (self.ny + 1)) as f64 * self.cell, (nd % (self.ny + 1)) as f64 * self.cell)
    }

    /// The node nearest x:y.
    pub fn nearest_node(&self, x: f64, y: f64) -> usize {
        self.node(((x / self.cell).round() as usize).min(self.nx), ((y / self.cell).round() as usize).min(self.ny))
    }

    /// The cells round node (i, j) (up to four).
    fn cells_round(&self, i: usize, j: usize) -> impl Iterator<Item = usize> + '_ {
        [(i.wrapping_sub(1), j.wrapping_sub(1)), (i, j.wrapping_sub(1)), (i.wrapping_sub(1), j), (i, j)]
            .into_iter()
            .filter(|&(a, b)| a < self.nx && b < self.ny)
            .map(|(a, b)| a * self.ny + b)
    }

    /// Cells whose centre passes `test`.
    pub fn cells_where(&self, test: impl Fn(f64, f64) -> bool) -> Vec<usize> {
        let (nx, ny, cell) = (self.nx, self.ny, self.cell);
        (0..nx)
            .flat_map(|i| (0..ny).map(move |j| (i, j)))
            .filter(|&(i, j)| test((i as f64 + 0.5) * cell, (j as f64 + 0.5) * cell))
            .map(|(i, j)| i * ny + j)
            .collect()
    }

    /// The nodes along one edge: x = 0 or the width (`axis` 0), y = 0 or the height (`axis` 1).
    pub fn edge_nodes(&self, axis: usize, max: bool) -> Vec<usize> {
        match (axis, max) {
            (0, false) => (0..=self.ny).map(|j| self.node(0, j)).collect(),
            (0, true) => (0..=self.ny).map(|j| self.node(self.nx, j)).collect(),
            (_, false) => (0..=self.nx).map(|i| self.node(i, 0)).collect(),
            (_, true) => (0..=self.nx).map(|i| self.node(i, self.ny)).collect(),
        }
    }

    /// The nodes in the box with corners ax:ay and bx:by, with half a cell of slack so a box drawn on an
    /// edge catches it.
    pub fn box_nodes(&self, [ax, ay, bx, by]: [f64; 4]) -> Vec<usize> {
        let s = 0.5 * self.cell + 1e-9;
        let (x0, x1, y0, y1) = (ax.min(bx) - s, ax.max(bx) + s, ay.min(by) - s, ay.max(by) + s);
        (0..=self.nx)
            .flat_map(|i| (0..=self.ny).map(move |j| (i, j)))
            .filter(|&(i, j)| (x0..=x1).contains(&(i as f64 * self.cell)) && (y0..=y1).contains(&(j as f64 * self.cell)))
            .map(|(i, j)| self.node(i, j))
            .collect()
    }

    /// The cells whose centre is in the box with corners ax:ay and bx:by.
    pub fn box_cells(&self, [ax, ay, bx, by]: [f64; 4]) -> Vec<usize> {
        let (x0, x1, y0, y1) = (ax.min(bx), ax.max(bx), ay.min(by), ay.max(by));
        self.cells_where(|x, y| (x0..=x1).contains(&x) && (y0..=y1).contains(&y))
    }

    /// A hole of diameter `d` at hx:hy with a kept ring `ring_w` wide round it: its empty cells and ring
    /// cells (no rim).
    pub fn disc(&self, hx: f64, hy: f64, d: f64, ring_w: f64) -> (Vec<usize>, Vec<usize>) {
        let (r, ring) = (d / 2.0, d / 2.0 + ring_w);
        (self.cells_where(|x, y| (x - hx).hypot(y - hy) < r), self.cells_where(|x, y| (r..ring).contains(&(x - hx).hypot(y - hy))))
    }

    /// [`Self::disc`] with the nodes on its rim.
    pub fn hole(&self, hx: f64, hy: f64, d: f64, ring_w: f64) -> Hole {
        let (empty, kept) = self.disc(hx, hy, d, ring_w);
        let set: std::collections::BTreeSet<usize> = empty.iter().copied().collect();
        let mut rim = Vec::new();
        for i in 0..=self.nx {
            for j in 0..=self.ny {
                let around: Vec<usize> = self.cells_round(i, j).collect();
                if around.iter().any(|e| set.contains(e)) && around.iter().any(|e| !set.contains(e)) {
                    rim.push(self.node(i, j));
                }
            }
        }
        Hole { empty, kept, rim }
    }

    /// A force fx:fy spread along the segment a-b: on the nodes within half a cell of it, each taking the
    /// length halfway to its neighbours. Also the cells round those nodes, which stay solid (a load pad:
    /// the load needs material to act on). Both empty when the segment touches no node.
    pub fn line_load(&self, (ax, ay): (f64, f64), (bx, by): (f64, f64), (fx, fy): (f64, f64)) -> (Vec<NodeForce>, Vec<usize>) {
        let (dx, dy) = (bx - ax, by - ay);
        let len = dx.hypot(dy);
        let mut on: Vec<(f64, usize)> = Vec::new();
        for i in 0..=self.nx {
            for j in 0..=self.ny {
                let (px, py) = (i as f64 * self.cell, j as f64 * self.cell);
                let s = if len > 0.0 { (((px - ax) * dx + (py - ay) * dy) / len).clamp(0.0, len) } else { 0.0 };
                let (qx, qy) = if len > 0.0 { (ax + dx * s / len, ay + dy * s / len) } else { (ax, ay) };
                if (px - qx).hypot(py - qy) <= 0.5 * self.cell + 1e-9 {
                    on.push((s, self.node(i, j)));
                }
            }
        }
        on.sort_by(|a, b| a.0.total_cmp(&b.0));
        // the boundaries halfway between neighbours, the segment's ends outside
        let mut bounds: Vec<f64> = vec![0.0];
        bounds.extend(on.windows(2).map(|p| 0.5 * (p.first().map_or(0.0, |a| a.0) + p.get(1).map_or(0.0, |b| b.0))));
        bounds.push(len);
        let mut weights: Vec<f64> =
            bounds.windows(2).map(|b| (b.get(1).copied().unwrap_or(0.0) - b.first().copied().unwrap_or(0.0)).max(0.0)).collect();
        if weights.iter().sum::<f64>() <= 0.0 {
            weights = vec![1.0; on.len()];
        }
        let sum: f64 = weights.iter().sum();
        let mut forces = Vec::new();
        let mut pad = Vec::new();
        for (&(_, nd), wgt) in on.iter().zip(&weights) {
            forces.push((nd, fx * wgt / sum, fy * wgt / sum));
            pad.extend(self.cells_round(nd / (self.ny + 1), nd % (self.ny + 1)));
        }
        (forces, pad)
    }

    /// A pin in the hole at hx:hy pushing with fx:fy: on the half of the rim the force points to, most at
    /// the middle (cosine spread), every node force along the force.
    pub fn bearing_load(&self, rim: &[usize], (hx, hy): (f64, f64), (fx, fy): (f64, f64)) -> Vec<NodeForce> {
        let f = fx.hypot(fy);
        if !(f > 0.0) {
            return Vec::new();
        }
        let weights: Vec<f64> = rim
            .iter()
            .map(|&nd| {
                let (px, py) = self.node_at(nd);
                let (dx, dy) = (px - hx, py - hy);
                let r = dx.hypot(dy).max(f64::MIN_POSITIVE);
                ((dx * fx + dy * fy) / (r * f)).max(0.0)
            })
            .collect();
        let sum: f64 = weights.iter().sum();
        rim.iter()
            .zip(&weights)
            .map(|(&nd, wgt)| (nd, if sum > 0.0 { wgt / sum } else { 1.0 / rim.len() as f64 }))
            .filter(|(_, share)| *share > 0.0)
            .map(|(nd, share)| (nd, fx * share, fy * share))
            .collect()
    }

    /// A turning moment (N mm, counter-clockwise positive) as forces round the rim, about the rim's own
    /// centre, so they add up to the moment and to no net force. None when the rim is too small to turn.
    pub fn moment_load(&self, rim: &[usize], torque: f64) -> Option<Vec<NodeForce>> {
        let pts: Vec<(f64, f64)> = rim.iter().map(|&nd| self.node_at(nd)).collect();
        let n = pts.len() as f64;
        let (cx, cy) = (pts.iter().map(|p| p.0).sum::<f64>() / n, pts.iter().map(|p| p.1).sum::<f64>() / n);
        let s: f64 = pts.iter().map(|(x, y)| (x - cx).powi(2) + (y - cy).powi(2)).sum();
        if !(s > 0.0) {
            return None;
        }
        Some(rim.iter().zip(&pts).map(|(&nd, (x, y))| (nd, -torque * (y - cy) / s, torque * (x - cx) / s)).collect())
    }
}

/// Whether the held nodes and the held degrees of freedom (`2 * node + axis`) keep the plate from sliding
/// or turning: at least one x and one y held, and not all at one node.
pub fn held_enough(fixed_nodes: &[usize], fixed_dofs: &[usize]) -> bool {
    let mut held_x: Vec<usize> = fixed_nodes.to_vec();
    let mut held_y: Vec<usize> = fixed_nodes.to_vec();
    held_x.extend(fixed_dofs.iter().filter(|d| *d % 2 == 0).map(|d| d / 2));
    held_y.extend(fixed_dofs.iter().filter(|d| *d % 2 == 1).map(|d| d / 2));
    let mut all: Vec<usize> = held_x.iter().chain(&held_y).copied().collect();
    all.sort_unstable();
    all.dedup();
    !held_x.is_empty() && !held_y.is_empty() && all.len() >= 2
}

/// The grid for a plate: square cells across the width (at most `cells` of them, fewer so that the whole
/// grid stays within `max_cells`). Both counts are rounded to a multiple of 4 (8 or 16 for tall grids), so
/// the multigrid can halve the grid far enough for a cheap direct solve at the bottom; the height follows
/// to whole cells.
pub fn plate_grid(width: f64, height: f64, cells: usize, max_cells: usize) -> (usize, usize, f64) {
    let ratio = height / width;
    let max_nx = (max_cells as f64 / ratio).sqrt().floor() as usize;
    let nx0 = cells.min(max_nx.max(1));
    let unit = |n: f64| {
        if n <= 160.0 {
            4.0
        } else if n <= 320.0 {
            8.0
        } else {
            16.0
        }
    };
    let snap = |v: f64, u: f64| ((u * (v / u).round()) as usize).max(u as usize);
    let rows = height / (width / nx0 as f64);
    let u = unit(rows.max(nx0 as f64));
    let mut nx = snap(nx0 as f64, u);
    // rounding up can pass the cap: step down a unit until the whole grid fits
    while nx > u as usize && nx * snap(height / (width / nx as f64), u) > max_cells {
        nx -= u as usize;
    }
    let cell = width / nx as f64;
    (nx, snap(height / cell, u), cell)
}

#[cfg(test)]
mod tests {
    use super::*;

    const G: PlateGrid = PlateGrid { nx: 40, ny: 20, cell: 3.0 };

    fn sum(forces: &[NodeForce]) -> (f64, f64) {
        forces.iter().fold((0.0, 0.0), |(x, y), f| (x + f.1, y + f.2))
    }

    #[test]
    fn spread_loads_add_up_to_the_load() {
        let (forces, pad) = G.line_load((30.0, 30.0), (90.0, 30.0), (0.0, -300.0));
        let (fx, fy) = sum(&forces);
        assert!(fx.abs() < 1e-9 && (fy + 300.0).abs() < 1e-9 && !pad.is_empty(), "{fx} {fy}");
        let hole = G.hole(60.0, 30.0, 12.0, 3.0);
        let (fx, fy) = sum(&G.bearing_load(&hole.rim, (60.0, 30.0), (0.0, -200.0)));
        assert!(fx.abs() < 1e-9 && (fy + 200.0).abs() < 1e-9, "{fx} {fy}");
    }

    #[test]
    fn a_moment_has_no_net_force_and_turns_by_the_torque() {
        let hole = G.hole(60.0, 30.0, 12.0, 3.0);
        let forces = G.moment_load(&hole.rim, 5000.0).unwrap();
        let (fx, fy) = sum(&forces);
        let (cx, cy) = hole.rim.iter().map(|&n| G.node_at(n)).fold((0.0, 0.0), |(a, b), (x, y)| (a + x, b + y));
        let (cx, cy) = (cx / hole.rim.len() as f64, cy / hole.rim.len() as f64);
        let turn: f64 = forces.iter().map(|&(n, f_x, f_y)| (G.node_at(n).0 - cx) * f_y - (G.node_at(n).1 - cy) * f_x).sum();
        assert!(fx.abs() < 1e-9 && fy.abs() < 1e-9 && (turn - 5000.0).abs() < 1e-6, "{fx} {fy} {turn}");
        assert!(G.moment_load(&[G.node(3, 3)], 5000.0).is_none(), "one node cannot turn");
    }

    #[test]
    fn rollers_alone_must_hold_both_ways_at_two_places() {
        assert!(!held_enough(&[], &[0, 2]), "x only");
        assert!(!held_enough(&[], &[0, 1]), "one node");
        assert!(held_enough(&[], &[0, 3]));
        assert!(!held_enough(&[5], &[]), "a single held node lets it turn");
        assert!(held_enough(&[5, 6], &[]));
    }
}
