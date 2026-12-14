//! A smooth, closed triangle surface around the built cells of a 3D design, for the topo3d tool's
//! smooth build (SolidCraft turns the STL into a solid with `file.insert_mesh` + `mesh.convert`).
//!
//! The field is one value per cell centre (the density, held on the built side of 0.5 so the surface
//! encloses exactly the built cells) with a ring of empty cells around the box, so the surface closes.
//! Marching tetrahedra (six per cube, all split along the same diagonal) gives a closed, manifold
//! surface without the ambiguous cases of marching cubes. The vertices between the held face's cells
//! and the ring are put on the box face and pinned, so that face stays flat; Taubin smoothing
//! (λ 0.5, μ -0.53) rounds the rest without shrinking it.

use crate::stress3d::{Grid, P3};
use std::collections::HashMap;

/// Corners of a cube (bit 0 = x, bit 1 = y, bit 2 = z) and its six tetrahedra around the 0-7 diagonal.
const TETS: [[usize; 4]; 6] = [[0, 1, 3, 7], [0, 3, 2, 7], [0, 2, 6, 7], [0, 6, 4, 7], [0, 4, 5, 7], [0, 5, 1, 7]];
/// Field values are held this far from 0.5, so no surface point sits on a cell centre.
const MARGIN: f64 = 0.02;

pub struct Mesh {
    pub vertices: Vec<P3>,
    pub triangles: Vec<[usize; 3]>,
}

/// The smooth surface of `solid` (built cells of `grid`), following `density`; `held` is the box face
/// kept flat (axis, at the max end), `passes` the Taubin passes.
pub fn smooth_surface(grid: &Grid, solid: &[bool], density: &[f64], held: (usize, bool), passes: usize) -> Mesh {
    let [nx, ny, nz] = grid.n;
    let (px, py, pz) = (nx + 2, ny + 2, nz + 2);
    let point = |a: usize, b: usize, c: usize| (a * py + b) * pz + c;
    // the field on cell centres with a ring of empty cells
    let mut field = vec![0.0; px * py * pz];
    let mut built = vec![false; px * py * pz];
    for i in 0..nx {
        for j in 0..ny {
            for k in 0..nz {
                let c = grid.cell_index(i, j, k);
                let at = point(i + 1, j + 1, k + 1);
                if let (Some(f), Some(b)) = (field.get_mut(at), built.get_mut(at)) {
                    *f = density.get(c).copied().unwrap_or(0.0);
                    *b = solid.get(c).copied().unwrap_or(false);
                }
            }
        }
    }
    // held on the built side of 0.5, so the surface encloses exactly the built cells
    for (f, b) in field.iter_mut().zip(&built) {
        *f = if *b { f.clamp(0.5 + MARGIN, 1.0) } else { f.clamp(0.0, 0.5 - MARGIN) };
    }
    let position = |p: usize| -> P3 {
        let (a, b, c) = (p / (py * pz), (p / pz) % py, p % pz);
        [grid.origin[0] + (a as f64 - 0.5) * grid.h, grid.origin[1] + (b as f64 - 0.5) * grid.h, grid.origin[2] + (c as f64 - 0.5) * grid.h]
    };
    let (axis, at_max) = held;
    let plane = grid.origin.get(axis).copied().unwrap_or(0.0) + if at_max { grid.n.get(axis).copied().unwrap_or(0) as f64 * grid.h } else { 0.0 };
    // a grid point in the ring beyond the held face
    let beyond_held = |p: usize| {
        let ijk = [p / (py * pz), (p / pz) % py, p % pz];
        let last = [px - 1, py - 1, pz - 1];
        match (ijk.get(axis), last.get(axis)) {
            (Some(&v), Some(&l)) => {
                if at_max {
                    v == l
                } else {
                    v == 0
                }
            }
            _ => false,
        }
    };
    let value = |p: usize| field.get(p).copied().unwrap_or(0.0);

    let mut vertices: Vec<P3> = Vec::new();
    let mut pinned: Vec<bool> = Vec::new();
    let mut on_edge: HashMap<(usize, usize), usize> = HashMap::new();
    let mut triangles: Vec<[usize; 3]> = Vec::new();
    let mut vertex = |a: usize, b: usize, vertices: &mut Vec<P3>, pinned: &mut Vec<bool>| -> usize {
        let key = (a.min(b), a.max(b));
        *on_edge.entry(key).or_insert_with(|| {
            let (va, vb) = (value(a), value(b));
            let t = (0.5 - va) / (vb - va);
            let (pa, pb) = (position(a), position(b));
            let mut p = toward(pa, pb, t);
            let pin = beyond_held(a) || beyond_held(b);
            if pin && let Some(x) = p.get_mut(axis) {
                *x = plane;
            }
            vertices.push(p);
            pinned.push(pin);
            vertices.len() - 1
        })
    };
    for a in 0..px - 1 {
        for b in 0..py - 1 {
            for c in 0..pz - 1 {
                let corner: [usize; 8] = std::array::from_fn(|n| point(a + (n & 1), b + ((n >> 1) & 1), c + ((n >> 2) & 1)));
                for tet in TETS {
                    let p: [usize; 4] = tet.map(|t| corner.get(t).copied().unwrap_or(0));
                    let (inside, outside): (Vec<usize>, Vec<usize>) = p.iter().partition(|&&q| value(q) > 0.5);
                    let tris: Vec<[usize; 3]> = match (inside.as_slice(), outside.as_slice()) {
                        ([i], [o1, o2, o3]) | ([o1, o2, o3], [i]) => vec![[
                            vertex(*i, *o1, &mut vertices, &mut pinned),
                            vertex(*i, *o2, &mut vertices, &mut pinned),
                            vertex(*i, *o3, &mut vertices, &mut pinned),
                        ]],
                        ([i1, i2], [o1, o2]) => {
                            let (a1, a2, b1, b2) = (
                                vertex(*i1, *o1, &mut vertices, &mut pinned),
                                vertex(*i1, *o2, &mut vertices, &mut pinned),
                                vertex(*i2, *o2, &mut vertices, &mut pinned),
                                vertex(*i2, *o1, &mut vertices, &mut pinned),
                            );
                            vec![[a1, a2, b1], [a1, b1, b2]]
                        }
                        _ => Vec::new(),
                    };
                    // facing out: away from an inside corner of this tetrahedron
                    let Some(&inner) = inside.first() else { continue };
                    let pin = position(inner);
                    for t in tris {
                        let [v0, v1, v2] = t.map(|v| vertices.get(v).copied().unwrap_or([0.0; 3]));
                        let n = cross(sub(v1, v0), sub(v2, v0));
                        let centre = scale(add(add(v0, v1), v2), 1.0 / 3.0);
                        triangles.push(if dot(n, sub(centre, pin)) >= 0.0 { t } else { [t[0], t[2], t[1]] });
                    }
                }
            }
        }
    }

    // Taubin smoothing over the edge neighbours, pinned vertices fixed
    let mut neighbours: Vec<Vec<usize>> = vec![Vec::new(); vertices.len()];
    for t in &triangles {
        for (x, y) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            for (from, to) in [(x, y), (y, x)] {
                if let Some(list) = neighbours.get_mut(from)
                    && !list.contains(&to)
                {
                    list.push(to);
                }
            }
        }
    }
    for _ in 0..passes {
        for factor in [0.5, -0.53] {
            let moved: Vec<P3> = vertices
                .iter()
                .enumerate()
                .map(|(v, &p)| {
                    let list = neighbours.get(v).map_or(&[][..], Vec::as_slice);
                    if pinned.get(v).copied().unwrap_or(true) || list.is_empty() {
                        return p;
                    }
                    let sum = list.iter().fold([0.0; 3], |acc, &n| add(acc, vertices.get(n).copied().unwrap_or(p)));
                    toward(p, scale(sum, 1.0 / list.len() as f64), factor)
                })
                .collect();
            vertices = moved;
        }
    }
    // smoothing bulges a little past the box sides: hold every point inside the box
    let top: P3 = std::array::from_fn(|i| grid.origin.get(i).copied().unwrap_or(0.0) + grid.n.get(i).copied().unwrap_or(0) as f64 * grid.h);
    for p in &mut vertices {
        for ((x, lo), hi) in p.iter_mut().zip(grid.origin).zip(top) {
            *x = x.clamp(lo, hi);
        }
    }
    Mesh { vertices, triangles }
}

fn add(a: P3, b: P3) -> P3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn scale(a: P3, s: f64) -> P3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
/// `a` moved the fraction `t` of the way to `b`.
fn toward(a: P3, b: P3, t: f64) -> P3 {
    add(a, scale(sub(b, a), t))
}
fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: P3, b: P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

impl Mesh {
    /// Enclosed volume (divergence theorem), positive when the triangles face out.
    pub fn volume(&self) -> f64 {
        self.triangles.iter().map(|t| t.map(|v| self.vertices.get(v).copied().unwrap_or([0.0; 3]))).map(|[a, b, c]| dot(a, cross(b, c)) / 6.0).sum()
    }

    /// Every edge is shared by exactly two triangles, once in each direction.
    pub fn is_closed(&self) -> bool {
        let mut edges: HashMap<(usize, usize), i32> = HashMap::new();
        for t in &self.triangles {
            for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                *edges.entry((a, b)).or_insert(0) += 1;
            }
        }
        edges.iter().all(|(&(a, b), &n)| n == 1 && edges.get(&(b, a)) == Some(&1))
    }

    /// Binary STL, millimetres.
    pub fn stl(&self) -> Vec<u8> {
        let mut out = vec![0u8; 80];
        out.extend_from_slice(&(self.triangles.len() as u32).to_le_bytes());
        for t in &self.triangles {
            let [a, b, c] = t.map(|v| self.vertices.get(v).copied().unwrap_or([0.0; 3]));
            let n = cross(sub(b, a), sub(c, a));
            let len = dot(n, n).sqrt().max(1e-30);
            for p in [n.map(|x| x / len), a, b, c] {
                for x in p {
                    out.extend_from_slice(&(x as f32).to_le_bytes());
                }
            }
            out.extend_from_slice(&[0, 0]);
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_block_of_cells_gives_a_closed_surface_with_a_flat_held_face() {
        let grid = Grid { origin: [0.0; 3], h: 1.0, n: [6, 4, 4] };
        let solid: Vec<bool> = (0..grid.cells())
            .map(|c| grid.cell_ijk(c)[1] >= 1 && grid.cell_ijk(c)[1] <= 2 && grid.cell_ijk(c)[2] >= 1 && grid.cell_ijk(c)[2] <= 2)
            .collect();
        let density: Vec<f64> = solid.iter().map(|s| if *s { 1.0 } else { 0.0 }).collect();
        let mesh = smooth_surface(&grid, &solid, &density, (0, false), 8);
        assert!(mesh.is_closed(), "every edge in two triangles, once each way");
        // a 6 x 2 x 2 bar: rounding takes some off its long edges, not much
        let v = mesh.volume();
        assert!(v > 0.7 * 24.0 && v < 1.05 * 24.0, "volume {v}");
        // the held face (x = 0) is flat and its vertices stay on it
        let on_face = mesh.vertices.iter().filter(|p| p[0].abs() < 1e-12).count();
        assert!(on_face >= 4, "{on_face} vertices on the held face");
        assert!(mesh.vertices.iter().all(|p| p.iter().zip([6.0, 4.0, 4.0]).all(|(x, hi)| (0.0..=hi).contains(x))), "inside the box");
        assert_eq!(mesh.stl().len(), 84 + 50 * mesh.triangles.len());
    }
}
