//! 3D "take out what is not needed" for a wall bracket (hard-kill ESO on the 3D solver in stress3d), as the
//! eso3d tool runs it: the starting frustum, the cells each round takes out, the minimum member size, the
//! screws' pull. The meshes, the round bars and the pictures are in the submodules. The tool keeps the
//! keys, defaults, refusals, the order of the rounds and the reports.

#![allow(clippy::indexing_slicing)] // cell indices come from the grid itself

pub mod bars;
pub mod mesh;
pub mod picture;

use crate::stress3d::{Analysis, Grid, printed_stress};

/// The starting block: a frustum on the wall (face x = 0) narrowing from `base` (y, z) to `tip` x `tip` at the
/// far face, on `n` cells of `h` mm centred on y = z = 0. Returns the grid, the solid cells and the cells kept
/// solid: the wall plate (x < `back`) and the load pad (the last `pad` mm).
pub fn frustum(n: [usize; 3], h: f64, base: [f64; 2], tip: f64, back: f64, pad: f64) -> (Grid, Vec<bool>, Vec<bool>) {
    let grid = Grid { origin: [0.0, -0.5 * n[1] as f64 * h, -0.5 * n[2] as f64 * h], h, n };
    let reach = n[0] as f64 * h;
    let (mut solid, mut keep) = (vec![false; grid.cells()], vec![false; grid.cells()]);
    for c in 0..grid.cells() {
        let p = grid.cell_centre(c);
        let t = p[0] / reach; // 0 at the wall, 1 at the tip
        let (hy, hz) = ((base[0] + (tip - base[0]) * t) / 2.0, (base[1] + (tip - base[1]) * t) / 2.0);
        solid[c] = p[1].abs() <= hy && p[2].abs() <= hz;
        keep[c] = solid[c] && (p[0] < back || p[0] > reach - pad);
    }
    (grid, solid, keep)
}

/// One ESO round: the cells to take out, lowest stress first (each cell by its worst case; kept cells never),
/// `step` of the `count` cells there are now, but not below `target` x `start`. Empty: nothing left to take.
pub fn lowest_cells(an: &Analysis, solid: &[bool], keep: &[bool], count: usize, start: usize, step: f64, target: f64) -> Vec<usize> {
    let score: Vec<f64> = (0..solid.len()).map(|c| an.cases.iter().map(|k| k.vm[c]).filter(|v| !v.is_nan()).fold(0.0, f64::max)).collect();
    let mut cand: Vec<usize> = (0..solid.len()).filter(|c| solid[*c] && !keep[*c]).collect();
    cand.sort_by(|a, b| score[*a].total_cmp(&score[*b]));
    let remove = ((count as f64 * step).ceil() as usize).min(((count as f64 - target * start as f64).max(1.0)) as usize).min(cand.len());
    cand.truncate(remove);
    cand
}

/// How many material cells are joined to the wall face (the x = 0 layer) through the material, cells touching
/// by a corner counting as joined, and how many of those lie in the tip layer.
pub fn joined_to_wall(g: &Grid, sol: &[bool]) -> (usize, usize) {
    let mut seen = vec![false; g.cells()];
    let mut stack: Vec<usize> = (0..g.cells()).filter(|c| sol[*c] && g.cell_ijk(*c)[0] == 0).collect();
    for c in &stack {
        seen[*c] = true;
    }
    let (mut reached, mut tip) = (0usize, 0usize);
    while let Some(c) = stack.pop() {
        reached += 1;
        let [i, j, k] = g.cell_ijk(c);
        if i + 1 == g.n[0] {
            tip += 1;
        }
        for (di, dj, dk) in (0..27).map(|q| (q / 9 - 1i64, (q / 3) % 3 - 1i64, q % 3 - 1i64)) {
            let (a, b, d) = (i as i64 + di, j as i64 + dj, k as i64 + dk);
            if a < 0 || b < 0 || d < 0 || a as usize >= g.n[0] || b as usize >= g.n[1] || d as usize >= g.n[2] {
                continue;
            }
            let n = g.cell_index(a as usize, b as usize, d as usize);
            if sol[n] && !seen[n] {
                seen[n] = true;
                stack.push(n);
            }
        }
    }
    (reached, tip)
}

/// Thickness of the kept wall plate: whole voxels, every column whose centre lies within `back` mm.
pub fn plate_depth(back: f64, h: f64) -> f64 {
    (back / h - 0.5).ceil().max(0.0) * h
}

/// Whether an arm (solid, not kept) lies within `clear` mm of the screw axis at y:z (the screwdriver goes in
/// along x); measured from cell centres, so half a voxel is added.
pub fn arm_near_axis(grid: &Grid, solid: &[bool], keep: &[bool], [y, z]: [f64; 2], clear: f64) -> bool {
    (0..grid.cells()).filter(|c| solid[*c] && !keep[*c]).any(|c| {
        let p = grid.cell_centre(c);
        (p[1] - y).hypot(p[2] - z) < clear + 0.5 * grid.h
    })
}

/// The worst pull per screw (from the down load, from the side load) over the given (down, side) tip loads:
/// `screw_tension` for each, per hole the pair with the largest sum.
pub fn worst_screw_pull(holes: &[[f64; 2]], half_y: f64, half_z: f64, reach: f64, loads: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let per_load: Vec<Vec<[f64; 2]>> = loads.iter().map(|[d, s]| screw_tension(holes, half_y, half_z, reach, *d, *s)).collect();
    (0..holes.len()).map(|i| per_load.iter().map(|t| t[i]).max_by(|a, b| (a[0] + a[1]).total_cmp(&(b[0] + b[1]))).unwrap_or([0.0; 2])).collect()
}

/// Stress (MPa) under a countersunk head pulled with `pull` N: the head bears on the countersink ring (hole
/// radius, countersink radius) and would punch a plug its own size through a plate `xb` thick.
pub fn screw_head(pull: f64, [hr, sr]: [f64; 2], xb: f64) -> (f64, f64) {
    (pull / (std::f64::consts::PI * (sr * sr - hr * hr)), pull / (std::f64::consts::PI * 2.0 * sr * xb))
}

/// The peak printed stress away from the load and the supports over every case, with the layers stacked along
/// `axis` (across-layer demand x `ratio`); one solve serves every print direction.
pub fn printed_peak(an: &Analysis, axis: usize, ratio: f64) -> f64 {
    an.cases
        .iter()
        .flat_map(|c| c.stress.iter().zip(&c.near).filter(|(st, near)| st[0].is_finite() && !**near).map(|(st, _)| printed_stress(st, axis, ratio)))
        .fold(0.0, f64::max)
}

/// Opening with a k x k x k block: what no such block fits into (members thinner than k voxels) goes.
pub fn open(grid: &Grid, solid: &[bool], k: usize) -> Vec<bool> {
    let [nx, ny, nz] = grid.n;
    let block = |c: usize, back: bool, test: &dyn Fn(usize) -> bool, all: bool| {
        let [i, j, l] = grid.cell_ijk(c);
        let mut hit = false; // all: every cell must pass; any: one must
        for a in 0..k {
            for b in 0..k {
                for d in 0..k {
                    let off = |v: usize, e: usize, n: usize| if back { v.checked_sub(e).filter(|x| *x < n) } else { Some(v + e).filter(|x| *x < n) };
                    let ok = match (off(i, a, nx), off(j, b, ny), off(l, d, nz)) {
                        (Some(x), Some(y), Some(z)) => test(grid.cell_index(x, y, z)),
                        _ => false,
                    };
                    if all && !ok {
                        return false;
                    }
                    if !all && ok {
                        hit = true;
                    }
                }
            }
        }
        all || hit
    };
    let eroded: Vec<bool> = (0..grid.cells()).map(|c| block(c, false, &|n| solid[n], true)).collect();
    (0..grid.cells()).map(|c| block(c, true, &|n| eroded[n], false)).collect()
}

/// Screw tension (N) per hole for the down and the side case: the plate is taken as rigid and tips about
/// the plate edge that presses on the wall (bottom edge for a down load, the side edge the load points to
/// for a side load); each screw pulls in proportion to its distance from that edge. Load at the tip face.
pub fn screw_tension(holes: &[[f64; 2]], half_y: f64, half_z: f64, reach: f64, down: f64, side: f64) -> Vec<[f64; 2]> {
    let share = |d: &[f64], m: f64| {
        let s: f64 = d.iter().map(|v| v * v).sum();
        d.iter().map(|v| if s > 0.0 { m * v / s } else { f64::INFINITY }).collect::<Vec<f64>>()
    };
    let dz: Vec<f64> = holes.iter().map(|h| h[1] + half_z).collect();
    let dy: Vec<f64> = holes.iter().map(|h| (half_y * side.signum() - h[0]).abs()).collect();
    let (t_down, t_side) = (share(&dz, down.abs() * reach), share(&dy, side.abs() * reach));
    t_down.iter().zip(&t_side).map(|(a, b)| [*a, *b]).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn opening_removes_thin_members_and_keeps_thick_ones() {
        let g = Grid { origin: [0.0; 3], h: 1.0, n: [8, 4, 4] };
        let mut s = vec![false; 128];
        for i in 0..8 {
            s[g.cell_index(i, 0, 0)] = true; // a 1-voxel line
        }
        for i in 0..2 {
            for j in 2..4 {
                for k in 2..4 {
                    s[g.cell_index(i, j, k)] = true; // a 2 x 2 x 2 block
                }
            }
        }
        let o = open(&g, &s, 2);
        assert!(!o[g.cell_index(3, 0, 0)] && o[g.cell_index(1, 3, 3)]);
        assert_eq!(o.iter().filter(|v| **v).count(), 8);
    }

    #[test]
    fn screw_tension_matches_the_lever_by_hand() {
        let t = screw_tension(&[[-6.5, 41.0], [-6.5, -41.0]], 40.0, 50.0, 150.0, 50.0, 15.0);
        let near = |a: f64, b: f64| (a - b).abs() < 0.01;
        assert!(near(t[0][0], 7500.0 * 91.0 / (91.0 * 91.0 + 81.0)) && near(t[1][0], 7500.0 * 9.0 / (91.0 * 91.0 + 81.0)), "{t:?}");
        assert!(near(t[0][1], 2250.0 / 93.0) && near(t[1][1], 2250.0 / 93.0), "{t:?}");
        // a side load the other way tips about the other edge: 33.5 mm instead of 46.5
        assert!(near(screw_tension(&[[-6.5, 0.0]], 40.0, 50.0, 150.0, 0.0, -15.0)[0][1], 2250.0 / 33.5));
    }

    #[test]
    fn frustum_rounds_and_screws() {
        // 10 x 4 x 4 cells of 1 mm, base 4 x 4 narrowing to 2 x 2: the wall layer is full, the tip layer 2 x 2
        let (g, solid, keep) = frustum([10, 4, 4], 1.0, [4.0, 4.0], 2.0, 1.0, 1.0);
        let layer = |i: usize| (0..g.cells()).filter(|c| solid[*c] && g.cell_ijk(*c)[0] == i).count();
        assert_eq!((layer(0), layer(9)), (16, 4));
        assert!((0..g.cells()).all(|c| keep[c] == (solid[c] && [0, 9].contains(&g.cell_ijk(c)[0]))), "plate and pad kept");
        assert_eq!(joined_to_wall(&g, &solid), (solid.iter().filter(|v| **v).count(), 4));
        // the nearest arm cell centre is 0.71 mm from the axis: within 0.3 + half a voxel, not within 0.1 + half
        assert!(arm_near_axis(&g, &solid, &keep, [0.0, 0.0], 0.3) && !arm_near_axis(&g, &solid, &keep, [0.0, 0.0], 0.1));
        // column centres 1.25, 3.75, 6.25 mm
        assert_eq!((plate_depth(6.5, 2.5), plate_depth(6.0, 2.5), plate_depth(0.5, 2.5)), (7.5, 5.0, 0.0));
        // the worst pull per hole over two loads; bearing and punching under a 4.5 / 8.4 mm head on a 5 mm plate
        let holes = [[-6.5, 41.0], [-6.5, -41.0]];
        let one = screw_tension(&holes, 40.0, 50.0, 150.0, 50.0, 15.0);
        assert_eq!(worst_screw_pull(&holes, 40.0, 50.0, 150.0, &[[50.0, 15.0], [10.0, 1.0]]), one);
        let (bear, punch) = screw_head(100.0, [2.25, 4.2], 5.0);
        let pi = std::f64::consts::PI;
        assert!((bear - 100.0 / (pi * (4.2 * 4.2 - 2.25 * 2.25))).abs() < 1e-12 && (punch - 100.0 / (pi * 2.0 * 4.2 * 5.0)).abs() < 1e-12);
    }
}
