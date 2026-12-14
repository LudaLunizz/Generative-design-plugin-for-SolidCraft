//! Voxel designs as triangle meshes: the voxel faces as binary STL, the smooth form of the same volume
//! (blurred arms, exact kept plate and pad, countersunk screw holes) by marching tetrahedra, and the
//! helpers the meshers share.

#![allow(clippy::indexing_slicing)] // cell and node indices come from the grid itself

use crate::stress3d::Grid;
use std::collections::HashMap;

/// Binary STL of the voxel faces (wall at x = 0, Z up).
pub fn stl(grid: &Grid, solid: &[bool]) -> Vec<u8> {
    let at = |i: i64, j: i64, k: i64| {
        let ok = i >= 0 && j >= 0 && k >= 0 && (i as usize) < grid.n[0] && (j as usize) < grid.n[1] && (k as usize) < grid.n[2];
        ok && solid[grid.cell_index(i as usize, j as usize, k as usize)]
    };
    // (axis, side, other two axes in the order that winds outward)
    let faces = [(0, 1, 1, 2), (0, -1, 2, 1), (1, 1, 2, 0), (1, -1, 0, 2), (2, 1, 0, 1), (2, -1, 1, 0)];
    let mut tris: Vec<[[f32; 3]; 4]> = Vec::new(); // normal + 3 corners
    for c in (0..grid.cells()).filter(|c| solid[*c]) {
        let [i, j, k] = grid.cell_ijk(c);
        let ijk = [i as i64, j as i64, k as i64];
        for (ax, side, a, b) in faces {
            let mut n = ijk;
            n[ax] += side;
            if at(n[0], n[1], n[2]) {
                continue;
            }
            let base = |du: usize, dv: usize| {
                let mut p = [ijk[0] as f64, ijk[1] as f64, ijk[2] as f64];
                p[ax] += if side > 0 { 1.0 } else { 0.0 };
                p[a] += du as f64;
                p[b] += dv as f64;
                [0, 1, 2].map(|d| (grid.origin[d] + p[d] * grid.h) as f32)
            };
            let mut nor = [0.0f32; 3];
            nor[ax] = side as f32;
            let (p00, p10, p11, p01) = (base(0, 0), base(1, 0), base(1, 1), base(0, 1));
            tris.push([nor, p00, p10, p11]);
            tris.push([nor, p00, p11, p01]);
        }
    }
    let mut out = vec![0u8; 80];
    out.extend((tris.len() as u32).to_le_bytes());
    for t in &tris {
        for v in t {
            for x in v {
                out.extend(x.to_le_bytes());
            }
        }
        out.extend([0u8; 2]);
    }
    out
}

/// Signed distance (approximate inside the cone, exact on the cylinder) to the screw holes through the wall
/// plate (x = 0 to xb, countersink on the front face x = xb); negative inside a hole. Beyond x = xb + lim
/// there is no hole, so the cone never cuts an arm.
pub fn hole_dist(p: [f64; 3], holes: &[[f64; 2]], [hr, sr]: [f64; 2], xb: f64, lim: f64) -> f64 {
    if p[0] > xb + lim {
        return f64::INFINITY;
    }
    holes
        .iter()
        .map(|[y, z]| {
            let rho = ((p[1] - y).powi(2) + (p[2] - z).powi(2)).sqrt();
            (rho - hr).min((rho - sr + xb - p[0]) / std::f64::consts::SQRT_2)
        })
        .fold(f64::INFINITY, f64::min)
}

/// Volume of one countersunk hole through a plate xb thick.
pub fn hole_volume(xb: f64, [hr, sr]: [f64; 2]) -> f64 {
    let hc = sr - hr; // 90 degrees: as deep as the radius grows
    std::f64::consts::PI * (hr * hr * (xb - hc) + hc / 3.0 * (sr * sr + sr * hr + hr * hr))
}

/// The same volume with a round form: the arms (the voxels that are not kept solid) are blurred and their
/// surface cut where the whole shape gives back exactly the voxel volume; the kept wall plate and tip pad stay exact boxes (marching tetrahedra on a grid twice as fine). The wall
/// face (x = 0) and the tip face stay flat: the design is continued one voxel past them, and that skin is
/// pressed flat. Returns triangles, the level used and the volume of the result in mm3.
pub fn smooth(grid: &Grid, solid: &[bool], keep: &[bool], passes: usize, holes: &[[f64; 2]], r: [f64; 2], xb: f64) -> (Vec<[[f64; 3]; 3]>, f64, f64) {
    const M: usize = 4; // empty margin in voxels
    let [nx, ny, nz] = grid.n;
    let d = [nx + 2 * M, ny + 2 * M, nz + 2 * M];
    let at = |i: usize, j: usize, k: usize| d[1] * d[2] * i + d[2] * j + k;
    // x: one voxel of the design continues past each end, then nothing
    let fill = |on: &dyn Fn(usize) -> bool| {
        let mut v = vec![0.0f64; d[0] * d[1] * d[2]];
        for i in 0..d[0] {
            let si = i as i64 - M as i64;
            if si < -1 || si > nx as i64 {
                continue;
            }
            let si = si.clamp(0, nx as i64 - 1) as usize;
            for j in M..M + ny {
                for k in M..M + nz {
                    v[at(i, j, k)] = f64::from(u8::from(on(grid.cell_index(si, j - M, k - M))));
                }
            }
        }
        v
    };
    // Where an arm meets the plate or the pad, the kept cells next to it join the blur, so the arm keeps its
    // full thickness into the plate (without this it fades out one voxel short and the part falls in two).
    let arm = |c: usize| solid[c] && !keep[c];
    let root: Vec<bool> = (0..grid.cells())
        .map(|c| {
            let [i, j, k] = grid.cell_ijk(c);
            keep[c]
                && (0..27).any(|q| {
                    let (a, b, e) = (i as i64 + q / 9 - 1, j as i64 + (q / 3) % 3 - 1, k as i64 + q % 3 - 1);
                    a >= 0
                        && b >= 0
                        && e >= 0
                        && (a as usize) < nx
                        && (b as usize) < ny
                        && (e as usize) < nz
                        && arm(grid.cell_index(a as usize, b as usize, e as usize))
                })
        })
        .collect();
    let mut f = fill(&|c| arm(c) || root[c]);
    let kp = fill(&|c| keep[c]);
    for _ in 0..passes {
        for ax in 0..3 {
            let src = f.clone();
            let stride = [d[1] * d[2], d[2], 1][ax];
            for (idx, v) in f.iter_mut().enumerate() {
                let pos = (idx / stride) % d[ax];
                let lo = if pos > 0 { src[idx - stride] } else { src[idx] };
                let hi = if pos + 1 < d[ax] { src[idx + stride] } else { src[idx] };
                *v = (lo + src[idx] + hi) / 3.0;
            }
        }
    }
    let hf = grid.h / 2.0;
    let fd = [0, 1, 2].map(|a| 2 * (grid.n[a] + 2 * (M - 1)) + 1);
    let o = [0, 1, 2].map(|a| grid.origin[a] - (M - 1) as f64 * grid.h);
    let sample = |arr: &[f64], a: usize, b: usize, c: usize| {
        let w = [a, b, c].map(|v| v as f64 * 0.5 + 0.5); // coarse index space: fine node 0 sits half a cell inside the array
        let i0 = [0, 1, 2].map(|q| (w[q].floor() as usize).min(d[q] - 2));
        let t = [0, 1, 2].map(|q| w[q] - i0[q] as f64);
        let mut acc = 0.0;
        for corner in 0..8 {
            let (dx, dy, dz) = (corner & 1, (corner >> 1) & 1, (corner >> 2) & 1);
            let wt = [dx, dy, dz].iter().zip(&t).fold(1.0, |acc, (bit, tt)| acc * if *bit == 1 { *tt } else { 1.0 - tt });
            acc += wt * arr[at(i0[0] + dx, i0[1] + dy, i0[2] + dz)];
        }
        acc
    };
    let nidx = |a: usize, b: usize, c: usize| (a * fd[1] + b) * fd[2] + c;
    // fa: the blurred arms; fp: the kept plate and pad, 0.5 exactly on their faces
    let (mut fa, mut fp) = (vec![0.0f64; fd[0] * fd[1] * fd[2]], vec![0.0f64; fd[0] * fd[1] * fd[2]]);
    for a in 0..fd[0] {
        for b in 0..fd[1] {
            for c in 0..fd[2] {
                fa[nidx(a, b, c)] = sample(&f, a, b, c);
                fp[nidx(a, b, c)] = sample(&kp, a, b, c);
            }
        }
    }
    let pos = |a: usize, b: usize, c: usize| [o[0] + a as f64 * hf, o[1] + b as f64 * hf, o[2] + c as f64 * hf];
    let mut hd = vec![f64::INFINITY; fa.len()];
    if !holes.is_empty() {
        for a in 0..fd[0] {
            for b in 0..fd[1] {
                for c in 0..fd[2] {
                    hd[nidx(a, b, c)] = hole_dist(pos(a, b, c), holes, r, xb, hf);
                }
            }
        }
    }
    let reach = nx as f64 * grid.h;
    let want = solid.iter().filter(|v| **v).count() as f64 * grid.h.powi(3) - holes.len() as f64 * hole_volume(xb, r);
    let inside_nodes = |thr: f64| {
        let mut n = 0usize;
        for a in 0..fd[0] {
            let x = o[0] + a as f64 * hf;
            if x < 0.0 || x > reach {
                continue;
            }
            // the layers on the wall and tip faces count half: a node there owns half a cell
            let r = a * fd[1] * fd[2]..(a + 1) * fd[1] * fd[2];
            let layer =
                fa[r.clone()].iter().zip(&fp[r.clone()]).zip(&hd[r]).filter(|((av, pv), d)| (**av >= thr || **pv >= 0.5) && **d >= 0.0).count();
            n += if x < 0.5 * hf || x > reach - 0.5 * hf { layer } else { 2 * layer };
        }
        0.5 * n as f64 * hf.powi(3)
    };
    // Counting nodes only estimates the volume of the cut surface, so the target is corrected by the real volume a few times.
    let build = |want: f64| {
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            if inside_nodes(mid) > want { lo = mid } else { hi = mid }
        }
        let thr = 0.5 * (lo + hi);
        // The plate field is bent so that its 0.5 face lands exactly on the level.
        // The holes: linear in their distance with the level on the hole wall, so the cut lands on the true circle.
        let field: Vec<f64> = fa
            .iter()
            .zip(&fp)
            .zip(&hd)
            .map(|((av, pv), d)| av.max(if *pv >= 0.5 { thr + (pv - 0.5) * 2.0 * (1.0 - thr) } else { pv * 2.0 * thr }).min(thr + d / hf))
            .collect();
        let mut tris = march(&field, fd, &pos, thr);
        for p in tris.iter_mut().flatten() {
            p[0] = p[0].clamp(0.0, reach);
        }
        finish(&mut tris, holes, r, xb);
        let vol = volume(&tris);
        (tris, thr, vol)
    };
    let (mut target, mut res) = (want, build(want));
    for _ in 0..3 {
        target *= want / res.2;
        res = build(target);
    }
    res
}

/// Marching tetrahedra over a node field on a regular grid (`fd` nodes per axis, node position from `pos`):
/// the surface where the field crosses `thr`, wound outward (inside = field >= thr).
pub fn march(field: &[f64], fd: [usize; 3], pos: &dyn Fn(usize, usize, usize) -> [f64; 3], thr: f64) -> Vec<[[f64; 3]; 3]> {
    let nidx = |a: usize, b: usize, c: usize| (a * fd[1] + b) * fd[2] + c;
    // Six tetrahedra per cell around the diagonal 0-7.
    let tets = [[0, 1, 3, 7], [0, 3, 2, 7], [0, 2, 6, 7], [0, 6, 4, 7], [0, 4, 5, 7], [0, 5, 1, 7]];
    let mut tris = Vec::new();
    for a in 0..fd[0] - 1 {
        for b in 0..fd[1] - 1 {
            for c in 0..fd[2] - 1 {
                let corner: [(usize, usize, usize); 8] = std::array::from_fn(|q| (a + (q & 1), b + ((q >> 1) & 1), c + ((q >> 2) & 1)));
                for tet in tets {
                    let v: [(usize, usize, usize); 4] = tet.map(|q| corner[q]);
                    let inn: Vec<bool> = v.iter().map(|p| field[nidx(p.0, p.1, p.2)] >= thr).collect();
                    let k = inn.iter().filter(|x| **x).count();
                    if k == 0 || k == 4 {
                        continue;
                    }
                    // The crossing on the edge between two nodes; the same two nodes always give the same point.
                    let edge = |p: (usize, usize, usize), q: (usize, usize, usize)| {
                        let (p, q) = if nidx(p.0, p.1, p.2) < nidx(q.0, q.1, q.2) { (p, q) } else { (q, p) };
                        let (fp, fq) = (field[nidx(p.0, p.1, p.2)], field[nidx(q.0, q.1, q.2)]);
                        let t = (fp - thr) / (fp - fq);
                        let (pp, pq) = (pos(p.0, p.1, p.2), pos(q.0, q.1, q.2));
                        [0, 1, 2].map(|x| pp[x] + t * (pq[x] - pp[x]))
                    };
                    let ins: Vec<usize> = (0..4).filter(|q| inn[*q]).collect();
                    let out: Vec<usize> = (0..4).filter(|q| !inn[*q]).collect();
                    let centroid = |ix: &[usize]| {
                        let mut c3 = [0.0; 3];
                        for q in ix {
                            let p = pos(v[*q].0, v[*q].1, v[*q].2);
                            for x in 0..3 {
                                c3[x] += p[x] / ix.len() as f64;
                            }
                        }
                        c3
                    };
                    let dir = {
                        let (ci, co) = (centroid(&ins), centroid(&out));
                        [0, 1, 2].map(|x| co[x] - ci[x])
                    };
                    let polys: Vec<[[f64; 3]; 3]> = match k {
                        1 | 3 => {
                            let (one, rest) = if k == 1 { (ins[0], &out) } else { (out[0], &ins) };
                            vec![[edge(v[one], v[rest[0]]), edge(v[one], v[rest[1]]), edge(v[one], v[rest[2]])]]
                        }
                        _ => {
                            let (e0, e1, e2, e3) =
                                (edge(v[ins[0]], v[out[0]]), edge(v[ins[0]], v[out[1]]), edge(v[ins[1]], v[out[1]]), edge(v[ins[1]], v[out[0]]));
                            vec![[e0, e1, e2], [e0, e2, e3]]
                        }
                    };
                    for mut t in polys {
                        let (u, w) = ([0, 1, 2].map(|x| t[1][x] - t[0][x]), [0, 1, 2].map(|x| t[2][x] - t[0][x]));
                        let n = [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]];
                        if n[0] * dir[0] + n[1] * dir[1] + n[2] * dir[2] < 0.0 {
                            t.swap(1, 2);
                        }
                        tris.push(t);
                    }
                }
            }
        }
    }
    tris
}

/// Puts corners that fell inside a screw hole back on its wall and drops triangles pressed flat to nothing.
pub fn finish(tris: &mut Vec<[[f64; 3]; 3]>, holes: &[[f64; 2]], r: [f64; 2], xb: f64) {
    // Linear crossings fall a little inside a round hole (about 0.1 mm here): put those corners on the hole wall.
    for p in tris.iter_mut().flatten().filter(|p| p[0] <= xb + 1e-9) {
        for [y, z] in holes {
            let (dy, dz) = (p[1] - y, p[2] - z);
            let (rho, want) = (dy.hypot(dz), r[0].max(r[1] - (xb - p[0])));
            if rho > 1e-9 && rho < want {
                (p[1], p[2]) = (y + dy * want / rho, z + dz * want / rho);
            }
        }
    }
    // Triangles pressed flat to nothing (the skin past the wall and tip faces) are dropped.
    tris.retain(|t| {
        let (u, w) = ([0, 1, 2].map(|x| t[1][x] - t[0][x]), [0, 1, 2].map(|x| t[2][x] - t[0][x]));
        let n = [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]];
        n.iter().map(|v| v * v).sum::<f64>() > 1e-12
    });
}

pub fn volume(tris: &[[[f64; 3]; 3]]) -> f64 {
    tris.iter()
        .map(|t| {
            (t[0][0] * (t[1][1] * t[2][2] - t[1][2] * t[2][1]) - t[0][1] * (t[1][0] * t[2][2] - t[1][2] * t[2][0])
                + t[0][2] * (t[1][0] * t[2][1] - t[1][1] * t[2][0]))
                / 6.0
        })
        .sum::<f64>()
}

/// Binary STL of triangles (normals from the winding).
pub fn tris_stl(tris: &[[[f64; 3]; 3]]) -> Vec<u8> {
    let mut out = vec![0u8; 80];
    out.extend((tris.len() as u32).to_le_bytes());
    for t in tris {
        let (u, w) = ([0, 1, 2].map(|x| t[1][x] - t[0][x]), [0, 1, 2].map(|x| t[2][x] - t[0][x]));
        let n = [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]];
        let len = n.iter().map(|v| v * v).sum::<f64>().sqrt().max(f64::MIN_POSITIVE);
        for v in [n.map(|x| x / len), t[0], t[1], t[2]] {
            for x in v {
                out.extend((x as f32).to_le_bytes());
            }
        }
        out.extend([0u8; 2]);
    }
    out
}

/// One point per corner position (the mesher gives a shared edge the same point both times).
pub fn index(tris: &[[[f64; 3]; 3]]) -> (Vec<[f64; 3]>, Vec<[u32; 3]>) {
    let mut at: HashMap<[u64; 3], u32> = HashMap::new();
    let mut pos = Vec::new();
    let tri = tris
        .iter()
        .map(|t| {
            t.map(|p| {
                *at.entry(p.map(f64::to_bits)).or_insert_with(|| {
                    pos.push(p);
                    pos.len() as u32 - 1
                })
            })
        })
        .collect();
    (pos, tri)
}
#[cfg(test)]
mod tests {
    use super::*;
    // the user's standard screw, as eso3d's defaults
    const HOLE_R: f64 = 2.25;
    const SINK_R: f64 = 4.2;

    #[test]
    fn one_cell_has_twelve_triangles() {
        let g = Grid { origin: [0.0; 3], h: 1.0, n: [1, 1, 1] };
        let b = stl(&g, &[true]);
        assert_eq!(u32::from_le_bytes(b[80..84].try_into().unwrap()), 12);
        assert_eq!(b.len(), 84 + 12 * 50);
    }

    #[test]
    fn smooth_keeps_the_volume_and_the_flat_faces() {
        let g = Grid { origin: [0.0, -3.0, -3.0], h: 1.0, n: [6, 6, 6] };
        let (tris, _, vol) = smooth(&g, &vec![true; 216], &vec![false; 216], 2, &[], [HOLE_R, SINK_R], 0.0);
        assert!((vol - 216.0).abs() < 0.05 * 216.0, "volume {vol}");
        assert!(tris.iter().flatten().all(|p| (0.0..=6.0).contains(&p[0])));
        // a kept block stays an exact block
        let (tris, _, vol) = smooth(&g, &vec![true; 216], &vec![true; 216], 2, &[], [HOLE_R, SINK_R], 0.0);
        assert!((vol - 216.0).abs() < 0.03 * 216.0, "kept volume {vol}"); // the edges lose a little
        assert!(tris.iter().flatten().all(|p| p[1].abs() <= 3.001 && p[2].abs() <= 3.001));
    }

    #[test]
    fn screw_hole_is_round_and_takes_its_own_volume() {
        // a 5 mm wall plate (kept) on a 10 mm grid: its front face is free, as on the bracket
        let g = Grid { origin: [0.0, -6.0, -6.0], h: 1.0, n: [10, 12, 12] };
        let plate: Vec<bool> = (0..g.cells()).map(|c| g.cell_ijk(c)[0] < 5).collect();
        let (_, _, plain) = smooth(&g, &plate, &plate, 2, &[], [HOLE_R, SINK_R], 5.0);
        let (tris, _, holed) = smooth(&g, &plate, &plate, 2, &[[0.0, 0.0]], [HOLE_R, SINK_R], 5.0);
        let hv = hole_volume(5.0, [HOLE_R, SINK_R]);
        assert!(((plain - holed) - hv).abs() < 0.08 * hv, "removed {} against {hv}", plain - holed);
        // on the straight part of the hole every corner lies on the 4.5 mm circle
        let wall: Vec<f64> = tris.iter().flatten().filter(|p| p[0] > 0.5 && p[0] < 2.5).map(|p| p[1].hypot(p[2])).filter(|r| *r < 3.5).collect();
        assert!(!wall.is_empty() && wall.iter().all(|r| (r - HOLE_R).abs() < 0.05), "{wall:?}");
        // and no corner anywhere inside the hole, the wall face included
        let inside: Vec<&[f64; 3]> = tris.iter().flatten().filter(|p| p[1].hypot(p[2]) < HOLE_R - 1e-9).collect();
        assert!(inside.is_empty(), "{inside:?}");
    }
}
