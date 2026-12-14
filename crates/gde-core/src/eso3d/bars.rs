//! Round bars from a voxel design: the arms thinned to lines, every pillar a round bar of its own volume,
//! knots tidied, each bar checked for strength and Euler buckling and sized, and the bar design meshed
//! with fillets.

#![allow(clippy::indexing_slicing)] // cell, point and bar indices come from the grid and the bars built here

use super::mesh::{finish, hole_dist, march};
use crate::linalg::v3::{cross, dist, dot, sub};
use crate::stress3d::{Analysis, Grid};

/// The 26 neighbour offsets.
fn n26() -> impl Iterator<Item = [i64; 3]> {
    (0..27i64).filter(|q| *q != 13).map(|q| [q / 9 - 1, (q / 3) % 3 - 1, q % 3 - 1])
}

fn step(grid: &Grid, c: usize, d: [i64; 3]) -> Option<usize> {
    let ijk = grid.cell_ijk(c);
    let mut o = [0usize; 3];
    for a in 0..3 {
        let v = ijk[a] as i64 + d[a];
        if v < 0 || v as usize >= grid.n[a] {
            return None;
        }
        o[a] = v as usize;
    }
    Some(grid.cell_index(o[0], o[1], o[2]))
}

/// Removing the centre of this 3x3x3 block (index 9a + 3b + c) changes no topology: the solid around it is one
/// 26-connected piece and the empty space next to it one 6-connected piece (Bertrand and Malandain's test).
fn simple(nb: &[bool; 27]) -> bool {
    let d = |q: usize| [q / 9, (q / 3) % 3, q % 3].map(|v| v as i64 - 1);
    let far = |q: usize| d(q).iter().map(|v| v.abs()).sum::<i64>();
    let gap = |q: usize, r: usize| {
        let (a, b) = (d(q), d(r));
        [0, 1, 2].map(|i| (a[i] - b[i]).abs())
    };
    // pieces of `member` (cells joined by `touch`) that hold at least one cell where `counts`
    let pieces = |member: &dyn Fn(usize) -> bool, touch: &dyn Fn(usize, usize) -> bool, counts: &dyn Fn(usize) -> bool| {
        let (mut seen, mut n) = ([false; 27], 0);
        for s in 0..27 {
            if !member(s) || seen[s] {
                continue;
            }
            seen[s] = true;
            let (mut stack, mut hit) = (vec![s], false);
            while let Some(q) = stack.pop() {
                hit |= counts(q);
                let next: Vec<usize> = (0..27).filter(|r| member(*r) && !seen[*r] && touch(q, *r)).collect();
                for r in next {
                    seen[r] = true;
                    stack.push(r);
                }
            }
            n += usize::from(hit);
        }
        n
    };
    pieces(&|q| q != 13 && nb[q], &|q, r| gap(q, r).iter().all(|v| *v <= 1), &|_| true) == 1
        && pieces(&|q| q != 13 && !nb[q] && far(q) <= 2, &|q, r| gap(q, r).iter().sum::<i64>() == 1, &|q| far(q) == 1) == 1
}

/// Thins the arms (solid, not kept) to lines, one layer from each of the six sides in turn, taking only voxels
/// whose removal changes no topology. No line ends are kept, so what stays is what holds the kept plate and pad
/// together (the load paths and the loops between them); loose ends shrink away.
fn skeleton(grid: &Grid, solid: &[bool], keep: &[bool]) -> Vec<bool> {
    let mut s = solid.to_vec();
    loop {
        let mut changed = false;
        for dir in [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]] {
            let border: Vec<usize> = (0..grid.cells()).filter(|c| s[*c] && !keep[*c] && !step(grid, *c, dir).is_some_and(|n| s[n])).collect();
            for c in border {
                let nb: [bool; 27] = std::array::from_fn(|q| {
                    let q = q as i64;
                    q == 13 || step(grid, c, [q / 9 - 1, (q / 3) % 3 - 1, q % 3 - 1]).is_some_and(|n| s[n])
                });
                if simple(&nb) {
                    s[c] = false;
                    changed = true;
                }
            }
        }
        if !changed {
            return s;
        }
    }
}

/// Distance from p to the segment a-b.
fn seg_dist(p: [f64; 3], a: [f64; 3], b: [f64; 3]) -> f64 {
    let (ab, ap) = (sub(b, a), sub(p, a));
    let t = if dot(ab, ab) > 0.0 { (dot(ap, ab) / dot(ab, ab)).clamp(0.0, 1.0) } else { 0.0 };
    let q = sub(ap, ab.map(|v| v * t));
    dot(q, q).sqrt()
}

/// Douglas-Peucker: the fewest points that stay within `tol` of the line.
fn simplify(p: &[[f64; 3]], tol: f64) -> Vec<[f64; 3]> {
    let (Some(a), Some(b)) = (p.first(), p.last()) else { return Vec::new() };
    let worst = (1..p.len().saturating_sub(1)).map(|i| (i, seg_dist(p[i], *a, *b))).max_by(|x, y| x.1.total_cmp(&y.1));
    match worst {
        Some((k, d)) if d > tol => {
            let mut left = simplify(&p[..=k], tol);
            left.pop();
            left.extend(simplify(&p[k..], tol));
            left
        }
        _ if p.len() == 1 => vec![*a],
        _ => vec![*a, *b],
    }
}

/// Chaikin corner cutting, `passes` times: every bend becomes a smooth arc, the two ends stay where they are.
fn round_bends(p: &[[f64; 3]], passes: usize) -> Vec<[f64; 3]> {
    let mut p = p.to_vec();
    for _ in 0..passes {
        if p.len() < 3 {
            break;
        }
        let mut q = vec![p[0]];
        for w in p.windows(2) {
            let at = |t: f64| [0, 1, 2].map(|k| w[0][k] + t * (w[1][k] - w[0][k]));
            q.extend([at(0.25), at(0.75)]);
        }
        // the cut next to each end would move the end: keep the true ends instead
        q.remove(1);
        q.pop();
        q.extend(p.last().copied());
        p = q;
    }
    p
}

/// One round bar: straight pieces through `pts`, radius `r`, carrying the volume `vol` (mm3) of its pillar.
#[derive(Clone, Debug)]
pub struct Bar {
    pub pts: Vec<[f64; 3]>,
    pub vol: f64,
    /// radius at every point of `pts` (all the same until the bar is tapered)
    pub r: Vec<f64>,
}

/// Signed distance to a cone with round ends: sphere r1 at a, sphere r2 at b, their common tangent cone
/// between (Inigo Quilez' round cone). One sphere inside the other: the bigger sphere.
pub fn round_cone(p: [f64; 3], a: [f64; 3], b: [f64; 3], r1: f64, r2: f64) -> f64 {
    let ba = sub(b, a);
    let l2 = dot(ba, ba);
    let rr = r1 - r2;
    let a2 = l2 - rr * rr;
    let pa = sub(p, a);
    if a2 <= 1e-12 {
        let pb = sub(p, b);
        return (dot(pa, pa).sqrt() - r1).min(dot(pb, pb).sqrt() - r2);
    }
    let y = dot(pa, ba);
    let z = y - l2;
    let q = sub(pa.map(|v| v * l2), ba.map(|v| v * y));
    let x2 = dot(q, q);
    let (y2, z2) = (y * y * l2, z * z * l2);
    let k = rr.signum() * rr * rr * x2;
    if z.signum() * a2 * z2 > k {
        return (x2 + z2).sqrt() / l2 - r2;
    }
    if y.signum() * a2 * y2 < k {
        return (x2 + y2).sqrt() / l2 - r1;
    }
    ((x2 * a2 / l2).sqrt() + y * rr) / l2 - r1
}

impl Bar {
    pub fn length(&self) -> f64 {
        self.pts.windows(2).map(|w| dot(sub(w[1], w[0]), sub(w[1], w[0])).sqrt()).sum()
    }
    /// Signed distance to the bar's surface, and the point of `pts` nearest to where it is measured.
    pub fn near(&self, p: [f64; 3]) -> (f64, usize) {
        let mut best = (f64::INFINITY, 0);
        for i in 0..self.pts.len().saturating_sub(1) {
            let d = round_cone(p, self.pts[i], self.pts[i + 1], self.r[i], self.r[i + 1]);
            if d < best.0 {
                let ab = sub(self.pts[i + 1], self.pts[i]);
                let t = dot(sub(p, self.pts[i]), ab) / dot(ab, ab).max(1e-12);
                best = (d, if t < 0.5 { i } else { i + 1 });
            }
        }
        if self.pts.len() == 1 {
            let q = sub(p, self.pts[0]);
            best = (dot(q, q).sqrt() - self.r[0], 0);
        }
        best
    }
    /// Where along the bar (mm from its start) a point lies, and the bar's direction there: the segment nearest
    /// to the point (distance to the segment as a line piece).
    pub fn along(&self, p: [f64; 3]) -> (f64, [f64; 3]) {
        let (mut best, mut s0, mut out) = (f64::INFINITY, 0.0, (0.0, [1.0, 0.0, 0.0]));
        for w in self.pts.windows(2) {
            let ab = sub(w[1], w[0]);
            let l = dot(ab, ab).sqrt().max(1e-12);
            let t = (dot(sub(p, w[0]), ab) / (l * l)).clamp(0.0, 1.0);
            let q = sub(p, [w[0][0] + t * ab[0], w[0][1] + t * ab[1], w[0][2] + t * ab[2]]);
            let d = dot(q, q);
            if d < best {
                (best, out) = (d, (s0 + t * l, [ab[0] / l, ab[1] / l, ab[2] / l]));
            }
            s0 += l;
        }
        out
    }
    pub fn rmin(&self) -> f64 {
        self.r.iter().copied().fold(f64::INFINITY, f64::min)
    }
    pub fn rmax(&self) -> f64 {
        self.r.iter().copied().fold(0.0, f64::max)
    }
    /// Volume of the cone pieces (overlaps at the bends counted twice, a little).
    pub fn volume(&self) -> f64 {
        (0..self.pts.len().saturating_sub(1))
            .map(|i| {
                let l = dot(sub(self.pts[i + 1], self.pts[i]), sub(self.pts[i + 1], self.pts[i])).sqrt();
                std::f64::consts::PI * l * (self.r[i] * self.r[i] + self.r[i] * self.r[i + 1] + self.r[i + 1] * self.r[i + 1]) / 3.0
            })
            .sum()
    }
}

/// Tidies the knots: bar ends between the plate (x < x_lo) and the pad (x > x_hi) that lie closer than `knot`
/// (chained) become one node at the middle of their distinct positions; each bar's line is dragged along,
/// fading to nothing at its other end. Bars with both ends in one node go; bars between the same two nodes (or
/// the same node and the same fixed end) become one with their volumes added. Radii follow from volume and the
/// new length. Returns the bars and (nodes merged, bars dropped, bars joined).
pub fn tidy(list: Vec<Bar>, knot: f64, x_lo: f64, x_hi: f64) -> (Vec<Bar>, [usize; 3]) {
    // ends: 2 per bar; union-find over the free ones
    let end = |b: &Bar, e: usize| if e == 0 { b.pts[0] } else { b.pts[b.pts.len() - 1] };
    let ends: Vec<[f64; 3]> = list.iter().flat_map(|b| [end(b, 0), end(b, 1)]).collect();
    let free: Vec<bool> = ends.iter().map(|p| p[0] > x_lo && p[0] < x_hi).collect();
    let mut root: Vec<usize> = (0..ends.len()).collect();
    fn find(root: &mut [usize], mut i: usize) -> usize {
        while root[i] != i {
            root[i] = root[root[i]];
            i = root[i];
        }
        i
    }
    let dist = |a: [f64; 3], b: [f64; 3]| dot(sub(a, b), sub(a, b)).sqrt();
    for i in 0..ends.len() {
        for j in i + 1..ends.len() {
            // the same junction (distance ~0) always joins; free ends also within `knot`
            let d = dist(ends[i], ends[j]);
            if d < 1e-6 || (free[i] && free[j] && d < knot) {
                let (a, b) = (find(&mut root, i), find(&mut root, j));
                root[a] = b;
            }
        }
    }
    let group: Vec<usize> = (0..ends.len()).map(|i| find(&mut root, i)).collect();
    // node position: middle of the distinct end positions of each group (free groups only)
    let mut spots: std::collections::HashMap<usize, Vec<[f64; 3]>> = std::collections::HashMap::new();
    for (i, p) in ends.iter().enumerate() {
        let e = spots.entry(group[i]).or_default();
        if !e.iter().any(|q| dist(*q, *p) < 1e-6) {
            e.push(*p);
        }
    }
    let merged = spots.values().filter(|v| v.len() > 1).count();
    let pos = |g: usize| {
        spots.get(&g).map_or([0.0; 3], |v| {
            let n = v.len() as f64;
            [0, 1, 2].map(|k| v.iter().map(|p| p[k]).sum::<f64>() / n)
        })
    };
    let mut out: Vec<(Bar, [usize; 2])> = Vec::new();
    let (mut dropped, mut joined) = (0, 0);
    for (k, mut b) in list.into_iter().enumerate() {
        let (ga, gb) = (group[2 * k], group[2 * k + 1]);
        if ga == gb {
            dropped += 1;
            continue;
        }
        // drag the line: each point moves by the end's shift times its share of the length from the other end
        let n = b.pts.len();
        let mut s = vec![0.0; n];
        for i in 1..n {
            s[i] = s[i - 1] + dist(b.pts[i], b.pts[i - 1]);
        }
        let l = s[n - 1].max(1e-9);
        let (da, db) =
            (sub(if free[2 * k] { pos(ga) } else { b.pts[0] }, b.pts[0]), sub(if free[2 * k + 1] { pos(gb) } else { b.pts[n - 1] }, b.pts[n - 1]));
        for (i, p) in b.pts.iter_mut().enumerate() {
            let (wa, wb) = (1.0 - s[i] / l, s[i] / l);
            *p = [p[0] + wa * da[0] + wb * db[0], p[1] + wa * da[1] + wb * db[1], p[2] + wa * da[2] + wb * db[2]];
        }
        let key = if ga < gb { [ga, gb] } else { [gb, ga] };
        if let Some((twin, _)) = out.iter_mut().find(|(_, kk)| *kk == key) {
            // keep the longer-lived line (the bigger bar), add the volume
            if b.vol > twin.vol {
                std::mem::swap(&mut twin.pts, &mut b.pts);
            }
            twin.vol += b.vol;
            joined += 1;
            continue;
        }
        out.push((b, key));
    }
    let bars = out
        .into_iter()
        .map(|(mut b, _)| {
            b.r = vec![(b.vol / (std::f64::consts::PI * b.length().max(1e-9))).sqrt(); b.pts.len()];
            b
        })
        .collect();
    (bars, [merged, dropped, joined])
}

/// Fit points for a bar's sweep path: both ends and the points at least 4 bar radii (straight
/// line) from the last one kept, at most about 60. Closer points make SolidCraft's sweep fail with
/// "control net doubles back" (run 13c: 42 points, 4.35 mm radius). Measured on run 13c: this rule
/// builds all 13 bars as one closed body of 69.9 cm3; 4.5 radii along the path, with the last kept
/// point dropped near the end, lost bends and the join of bar 6 failed.
pub fn spline_points(pts: &[[f64; 3]], radius: f64) -> Vec<[f64; 3]> {
    let length: f64 = pts.windows(2).map(|w| dist(w[0], w[1])).sum();
    let gap = (4.0 * radius).max(length / 60.0);
    let (Some(&first), Some(&last)) = (pts.first(), pts.last()) else { return Vec::new() };
    let mut fit = vec![first];
    for p in pts.iter().skip(1).take(pts.len().saturating_sub(2)) {
        if fit.last().is_some_and(|k| dist(*k, *p) >= gap) {
            fit.push(*p);
        }
    }
    if pts.len() > 1 {
        fit.push(last);
    }
    fit
}

/// Buckling of each bar: (axial force N, negative = compression; Euler load N; safety factor), worst case.
/// The force is the stress along the bar's own direction averaged over the cells of its middle half (bending
/// cancels in the average) times the area there; the Euler load P = pi^2 E I / (k L)^2 of a round bar on its
/// thinnest diameter. Cases named "constant" use e_mpa x km (creep). A bar in tension has SF infinity.
pub fn buckling(bars: &[Bar], an: &Analysis, g: &Grid, sol: &[bool], e_mpa: f64, km: f64, k: f64, cv: f64) -> Vec<(f64, f64, f64)> {
    let mut sum = vec![vec![(0.0f64, 0usize); an.cases.len()]; bars.len()];
    for c in (0..g.cells()).filter(|c| sol[*c]) {
        let p = g.cell_centre(c);
        let near = bars.iter().enumerate().map(|(i, b)| (i, b.near(p).0)).min_by(|a, b| a.1.total_cmp(&b.1));
        let Some((i, d)) = near else { continue };
        if d >= 0.5 * cv {
            continue;
        }
        let (s, t) = bars[i].along(p);
        let l = bars[i].length();
        if s < 0.25 * l || s > 0.75 * l {
            continue;
        }
        for (j, case) in an.cases.iter().enumerate() {
            let st = case.stress[c];
            if st[0].is_finite() {
                // t^T sigma t with sigma = (sx, sy, sz, txy, tyz, tzx)
                let ax = st[0] * t[0] * t[0]
                    + st[1] * t[1] * t[1]
                    + st[2] * t[2] * t[2]
                    + 2.0 * (st[3] * t[0] * t[1] + st[4] * t[1] * t[2] + st[5] * t[2] * t[0]);
                sum[i][j].0 += ax;
                sum[i][j].1 += 1;
            }
        }
    }
    bars.iter()
        .zip(&sum)
        .map(|(b, per)| {
            let (n, nb) = (b.r.len(), b.r.len() / 4);
            let mid: Vec<f64> = b.r.iter().copied().skip(nb).take(n.saturating_sub(2 * nb).max(1)).collect();
            let area = std::f64::consts::PI * (mid.iter().sum::<f64>() / mid.len().max(1) as f64).powi(2);
            let d = 2.0 * b.rmin();
            let i = std::f64::consts::PI * d.powi(4) / 64.0;
            let kl = (k * b.length()).max(1e-9);
            per.iter()
                .zip(&an.cases)
                .map(|((sx, cnt), case)| {
                    let force = if *cnt > 0 { sx / *cnt as f64 * area } else { 0.0 };
                    let e = if case.name == "constant" { e_mpa * km } else { e_mpa };
                    let p = std::f64::consts::PI.powi(2) * e * i / (kl * kl);
                    (force, p, if force < 0.0 { p / -force } else { f64::INFINITY })
                })
                .min_by(|a, b| a.2.total_cmp(&b.2))
                .unwrap_or((0.0, 0.0, f64::INFINITY))
        })
        .collect()
}

/// The weakest safety factor of a round: every bar's strength and buckling, and the plate.
pub fn weakest(peak: &[f64], buck: &[(f64, f64, f64)], plate_peak: f64, strength: f64) -> f64 {
    let sf_of = |v: f64| strength / v.max(1e-12);
    peak.iter().zip(buck).map(|(p, b)| sf_of(*p).min(b.2)).fold(sf_of(plate_peak), f64::min)
}

/// New radii from the stress at every point: thicker where SF < sf, thinner (two_way) where SF > 1.3 sf, never
/// below r_min; `taper`: every point on its own, then smoothed so the bar has no bulges and no cone steeper than
/// half its length; else the whole bar by its worst point. Points with no stress measured take their neighbour's.
pub fn resize(bar: &Bar, peak: &[f64], sf: f64, strength: f64, two_way: bool, taper: bool, r_min: f64) -> Vec<f64> {
    let factor = |pk: f64| {
        let s_now = strength / pk.max(1e-12);
        // bending: stress goes with 1/r^3; a thinner bar aims a little above the target SF
        if s_now < sf {
            (sf * pk / strength).cbrt().clamp(1.05, 1.5)
        } else if two_way && s_now > 1.3 * sf {
            // at most 10 % thinner per round: bigger steps overshoot and the sizing swings (run 13)
            (1.1 * sf * pk / strength).cbrt().clamp(0.9, 0.95)
        } else {
            1.0
        }
    };
    let n = bar.r.len();
    let mut pk = peak.to_vec();
    if pk.iter().all(|v| *v <= 0.0) {
        return bar.r.clone();
    }
    for (i, v) in pk.iter_mut().enumerate() {
        if *v <= 0.0 {
            let from = (0..n).filter(|j| peak[*j] > 0.0).min_by_key(|j| j.abs_diff(i)).unwrap_or(i);
            *v = peak[from];
        }
    }
    if !taper {
        let f = factor(pk.iter().copied().fold(0.0, f64::max));
        return bar.r.iter().map(|r| (r * f).max(r_min)).collect();
    }
    let own: Vec<f64> = bar.r.iter().zip(&pk).map(|(r, p)| (r * factor(*p)).max(r_min)).collect();
    let mut r = own.clone();
    // smoothing only fills dips: no point ends up thinner than its own sizing asks
    for _ in 0..3 {
        let o = r.clone();
        for i in 0..n {
            let (a, b) = (o[i.saturating_sub(1)], o[(i + 1).min(n - 1)]);
            r[i] = (0.25 * a + 0.5 * o[i] + 0.25 * b).max(own[i]);
        }
    }
    // no cone steeper than half its length, both ways
    for i in 1..n {
        let l = dot(sub(bar.pts[i], bar.pts[i - 1]), sub(bar.pts[i], bar.pts[i - 1])).sqrt();
        r[i] = r[i].max(r[i - 1] - 0.5 * l);
    }
    for i in (0..n.saturating_sub(1)).rev() {
        let l = dot(sub(bar.pts[i + 1], bar.pts[i]), sub(bar.pts[i + 1], bar.pts[i])).sqrt();
        r[i] = r[i].max(r[i + 1] - 0.5 * l);
    }
    r
}

/// Cuts the arms of the voxel design into pillars: the thinned lines between junctions (and the kept plate and
/// pad); every arm voxel belongs to the line it reaches first through the material, a junction's voxels are
/// shared by its pillars. Each pillar becomes a bar of the same volume along its line, ends that touch the
/// plate or pad run on into it. Returns the bars and the arm volume that belongs to no pillar.
pub fn bars(grid: &Grid, solid: &[bool], keep: &[bool]) -> (Vec<Bar>, f64) {
    let skel = skeleton(grid, solid, keep);
    let line: Vec<bool> = (0..grid.cells()).map(|c| skel[c] && !keep[c]).collect();
    let around = |c: usize, f: &dyn Fn(usize) -> bool| n26().filter_map(|d| step(grid, c, d)).filter(|n| f(*n)).collect::<Vec<usize>>();
    let node: Vec<bool> = (0..grid.cells()).map(|c| line[c] && (around(c, &|n| line[n]).len() != 2 || !around(c, &|n| keep[n]).is_empty())).collect();
    // junction voxels that touch are one junction: its centre, and where it runs into the plate or pad
    let mut node_of = vec![usize::MAX; grid.cells()];
    let mut nodes: Vec<([f64; 3], Option<[f64; 3]>)> = Vec::new();
    for c in 0..grid.cells() {
        if !node[c] || node_of[c] != usize::MAX {
            continue;
        }
        let id = nodes.len();
        node_of[c] = id;
        let (mut stack, mut members) = (vec![c], Vec::new());
        while let Some(q) = stack.pop() {
            members.push(q);
            for n in around(q, &|n| node[n] && node_of[n] == usize::MAX) {
                node_of[n] = id;
                stack.push(n);
            }
        }
        let mean = |cells: &[usize]| {
            let mut m = [0.0; 3];
            for q in cells {
                let p = grid.cell_centre(*q);
                for a in 0..3 {
                    m[a] += p[a] / cells.len() as f64;
                }
            }
            m
        };
        let mut touch: Vec<usize> = members.iter().flat_map(|q| around(*q, &|n| keep[n])).collect();
        touch.sort_unstable();
        touch.dedup();
        nodes.push((mean(&members), (!touch.is_empty()).then(|| mean(&touch))));
    }
    // the lines between junctions
    let mut edge_of = vec![usize::MAX; grid.cells()];
    let mut edges: Vec<(usize, usize, Vec<usize>)> = Vec::new();
    for c in (0..grid.cells()).filter(|c| node[*c]) {
        for first in around(c, &|n| line[n] && !node[n]) {
            if edge_of[first] != usize::MAX {
                continue;
            }
            let (mut prev, mut cur, mut chain, mut end) = (c, first, Vec::new(), None);
            loop {
                if node[cur] {
                    end = Some(node_of[cur]);
                    break;
                }
                if edge_of[cur] != usize::MAX {
                    break; // ran into its own start: a loop with no junction
                }
                edge_of[cur] = edges.len();
                chain.push(cur);
                let Some(next) = around(cur, &|n| line[n] && n != prev).first().copied() else { break };
                (prev, cur) = (cur, next);
            }
            let a = node_of[c];
            edges.push((a, end.unwrap_or(a), chain));
        }
    }
    // every arm voxel to the nearest line voxel through the material
    let e = edges.len();
    let mut owner = vec![usize::MAX; grid.cells()];
    let mut queue = std::collections::VecDeque::new();
    for c in (0..grid.cells()).filter(|c| line[*c]) {
        owner[c] = if node[c] { e + node_of[c] } else { edge_of[c] };
        queue.push_back(c);
    }
    while let Some(c) = queue.pop_front() {
        for n in around(c, &|n| solid[n] && !keep[n] && owner[n] == usize::MAX) {
            owner[n] = owner[c];
            queue.push_back(n);
        }
    }
    let mut count = vec![0.0f64; e + nodes.len()];
    let mut lost = 0.0;
    for c in (0..grid.cells()).filter(|c| solid[*c] && !keep[*c]) {
        match count.get_mut(owner[c]) {
            Some(v) => *v += 1.0,
            None => lost += 1.0,
        }
    }
    let mut degree = vec![0.0f64; nodes.len()];
    for (a, b, _) in &edges {
        degree[*a] += 1.0;
        degree[*b] += 1.0;
    }
    for k in 0..nodes.len() {
        if degree[k] == 0.0 {
            lost += count[e + k];
        }
    }
    let cell = grid.h.powi(3);
    let out = edges
        .iter()
        .enumerate()
        .map(|(i, (a, b, chain))| {
            let mut pts = Vec::new();
            pts.extend(nodes[*a].1);
            pts.push(nodes[*a].0);
            pts.extend(chain.iter().map(|c| grid.cell_centre(*c)));
            pts.push(nodes[*b].0);
            pts.extend(nodes[*b].1);
            let mut bar = Bar {
                pts: round_bends(&simplify(&pts, grid.h), 3),
                vol: cell * (count[i] + count[e + a] / degree[*a] + count[e + b] / degree[*b]),
                r: Vec::new(),
            };
            bar.r = vec![(bar.vol / (std::f64::consts::PI * bar.length().max(grid.h))).sqrt(); bar.pts.len()];
            bar
        })
        .collect();
    (out, lost * cell)
}

/// The frame plate as flat capsules (y:z end points, radius); empty when `strip` <= 0.
pub fn plate_frame(bars: &[Bar], holes: &[[f64; 2]], r: [f64; 2], xb: f64, strip: f64) -> Vec<([f64; 2], [f64; 2], f64)> {
    let mut caps = Vec::new();
    if strip <= 0.0 {
        return caps;
    }
    let mut screws = holes.to_vec();
    screws.sort_by(|a, b| a[1].total_cmp(&b[1]));
    for w in screws.windows(2) {
        caps.push((w[0], w[1], 0.5 * strip));
    }
    for sc in &screws {
        caps.push((*sc, *sc, r[1] + 4.0)); // round the countersink, room for the head
    }
    for b in bars {
        for (end, re) in
            [(b.pts.first(), b.r.first()), (b.pts.last(), b.r.last())].into_iter().filter_map(|(e, r)| Some((e?, *r?))).filter(|(e, _)| e[0] < xb)
        {
            let root = [end[1], end[2]];
            caps.push((root, root, re + 3.0));
            let near = screws.iter().min_by(|a, c| (a[0] - root[0]).hypot(a[1] - root[1]).total_cmp(&(c[0] - root[0]).hypot(c[1] - root[1])));
            if let Some(sc) = near {
                caps.push((root, *sc, 0.5 * strip));
            }
        }
    }
    caps
}

/// Smooth minimum: the union of two shapes with a round fillet of about `k` mm where they meet.
fn smin(a: f64, b: f64, k: f64) -> f64 {
    let t = if k > 0.0 { (k - (a - b).abs()).max(0.0) / k } else { 0.0 };
    a.min(b) - t * t * k / 4.0
}

/// Mesh nodes the bar mesher may use (8 bytes each): about 2 GB of field.
const MAX_BAR_NODES: usize = 250_000_000;

/// The bar design as a closed mesh: the bars, the kept plate and pad as boxes around their voxels, joined with
/// fillets of `blend` mm, wall and tip faces flat, screw holes cut; marching tetrahedra on a `res` mm grid.
/// `strip` > 0: the wall plate is a frame instead of the full box: pads round the screws and the bar roots,
/// strips `strip` mm wide from every bar root to its nearest screw and from screw to screw, `xb` thick.
pub fn bar_mesh(
    grid: &Grid,
    keep: &[bool],
    bars: &[Bar],
    blend: f64,
    res: f64,
    holes: &[[f64; 2]],
    r: [f64; 2],
    xb: f64,
    strip: f64,
) -> Result<Vec<[[f64; 3]; 3]>, String> {
    let reach = grid.n[0] as f64 * grid.h;
    let [plate, pad] = kept_boxes(grid, keep);
    let boxes: Vec<([f64; 3], [f64; 3])> = [plate.filter(|_| strip <= 0.0), pad].into_iter().flatten().collect();
    let frame = plate_frame(bars, holes, r, xb, strip);
    let reach_box: Vec<([f64; 3], [f64; 3])> = bars
        .iter()
        .map(|b| {
            (
                [0, 1, 2].map(|a| b.pts.iter().map(|q| q[a]).fold(f64::INFINITY, f64::min)),
                [0, 1, 2].map(|a| b.pts.iter().map(|q| q[a]).fold(f64::NEG_INFINITY, f64::max)),
            )
        })
        .collect();
    let sdf = |p: [f64; 3]| {
        let mut d = f64::INFINITY;
        for (lo, hi) in &boxes {
            let q: [f64; 3] = [0, 1, 2].map(|a| (p[a] - 0.5 * (lo[a] + hi[a])).abs() - 0.5 * (hi[a] - lo[a]));
            let out = q.map(|v| v.max(0.0));
            d = smin(d, dot(out, out).sqrt() + q[0].max(q[1]).max(q[2]).min(0.0), blend);
        }
        for (a, b, rad) in &frame {
            let flat = seg_dist([0.0, p[1], p[2]], [0.0, a[0], a[1]], [0.0, b[0], b[1]]) - rad;
            // small round on the frame's edges, as on the hole rims
            d = smin(d, -smin(-flat, p[0].min(xb - p[0]), 1.0), blend); // inside the strip and between the faces
        }
        for (b, (blo, bhi)) in bars.iter().zip(&reach_box) {
            // a bar whose box is further than the fillet reaches cannot change d
            let out: [f64; 3] = [0, 1, 2].map(|a| (blo[a] - p[a]).max(p[a] - bhi[a]).max(0.0));
            if dot(out, out).sqrt() - b.rmax() > d + blend {
                continue;
            }
            d = smin(d, b.near(p).0, blend);
        }
        // hole edges get a small round (smooth cut): a sharp rim comes out of the mesher as a saw edge
        -smin(-d.max(-p[0]).max(p[0] - reach), hole_dist(p, holes, r, xb, res), 1.0)
    };
    // room round the design for the thickest bar and the frame's widest part (pads and strips reach past the voxels)
    let reach_out = frame.iter().map(|c| c.2).fold(bars.iter().map(Bar::rmax).fold(0.0, f64::max), f64::max);
    let pad = reach_out + blend + 2.0 * res;
    // half a step off in x, so no node lies on the wall or tip face (the crossing then lands exactly on it)
    let lo = [-1.5 * res, grid.origin[1] - pad, grid.origin[2] - pad];
    let hi = [reach + 1.5 * res, grid.origin[1] + grid.n[1] as f64 * grid.h + pad, grid.origin[2] + grid.n[2] as f64 * grid.h + pad];
    let fd = [0, 1, 2].map(|a| ((hi[a] - lo[a]) / res).ceil() as usize + 1);
    if fd.iter().try_fold(1usize, |acc, v| acc.checked_mul(*v)).is_none_or(|n| n > MAX_BAR_NODES) {
        return Err(format!("the bar mesh would need {}x{}x{} nodes (at most {MAX_BAR_NODES}); use a larger bar_res=", fd[0], fd[1], fd[2]));
    }
    let pos = |a: usize, b: usize, c: usize| [lo[0] + a as f64 * res, lo[1] + b as f64 * res, lo[2] + c as f64 * res];
    let mut field = vec![0.0; fd[0] * fd[1] * fd[2]];
    for a in 0..fd[0] {
        for b in 0..fd[1] {
            for c in 0..fd[2] {
                // A node on (or almost on) the surface gives slivers and flat triangles, which viewers shade
                // as black specks: move it off the surface by a tenth of a step (at most 0.1 res of shape change).
                let v = -sdf(pos(a, b, c));
                field[(a * fd[1] + b) * fd[2] + c] = if v.abs() >= 0.1 * res {
                    v
                } else if v >= 0.0 {
                    0.1 * res
                } else {
                    -0.1 * res
                };
            }
        }
    }
    let mut tris = march(&field, fd, &pos, 0.0);
    finish(&mut tris, holes, r, xb);
    Ok(tris)
}

/// Bar length (mm) that overhangs by more than 45 degrees when the layers stack along `axis`: the parts of the
/// bar that run within 45 degrees of the bed need support (or bridge).
pub fn overhang_mm(bar: &Bar, axis: usize) -> f64 {
    bar.pts
        .windows(2)
        .map(|w| {
            let d = sub(w[1], w[0]);
            let l = dot(d, d).sqrt();
            if l > 0.0 && d[axis].abs() < l * std::f64::consts::FRAC_1_SQRT_2 { l } else { 0.0 }
        })
        .sum()
}
/// The box round the kept voxels of the wall plate (nearer the wall than the middle) and of the load pad
/// (beyond the middle); None where there are none.
pub fn kept_boxes(grid: &Grid, keep: &[bool]) -> [Option<([f64; 3], [f64; 3])>; 2] {
    let reach = grid.n[0] as f64 * grid.h;
    [false, true].map(|tip| {
        let cells: Vec<usize> = (0..grid.cells()).filter(|c| keep[*c] && (grid.cell_centre(*c)[0] > 0.5 * reach) == tip).collect();
        let lo = [0, 1, 2].map(|a| cells.iter().map(|c| grid.cell_centre(*c)[a] - 0.5 * grid.h).fold(f64::INFINITY, f64::min));
        let hi = [0, 1, 2].map(|a| cells.iter().map(|c| grid.cell_centre(*c)[a] + 0.5 * grid.h).fold(f64::NEG_INFINITY, f64::max));
        (!cells.is_empty()).then_some((lo, hi))
    })
}

/// Where the kept load pad starts (x, mm): its cell nearest the wall; `reach` when there is no pad.
pub fn pad_start(grid: &Grid, keep: &[bool]) -> f64 {
    let reach = grid.n[0] as f64 * grid.h;
    (0..grid.cells())
        .filter(|c| keep[*c] && grid.cell_centre(*c)[0] > 0.5 * reach)
        .map(|c| grid.cell_centre(c)[0] - 0.5 * grid.h)
        .fold(reach, f64::min)
}

/// The sketch axes (x, y) of a plane square to the line from `a0` to `a1`, for a bar's profile circle.
pub fn profile_axes(a0: [f64; 3], a1: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let unit = |v: [f64; 3]| {
        let l = dot(v, v).sqrt().max(1e-12);
        [v[0] / l, v[1] / l, v[2] / l]
    };
    let t = unit(sub(a1, a0));
    let helper = if t[2].abs() < 0.9 { [0.0, 0.0, 1.0] } else { [1.0, 0.0, 0.0] };
    let x = unit(cross(helper, t));
    (x, cross(t, x))
}

/// Each bar's peak stress at every point of its line, and the plate's peak, from one solve on the bar mesh.
/// A material cell between the plate (x < `xb`) and the pad (x > `pad_from`) counts for the nearest point of
/// the nearest bar within `cv` mm, by its worst case away from the load and the supports (next to a screw or
/// where the wall pushes, the peak is the clamping spike, which grows with every finer grid and which a
/// thicker bar cannot lower). A plate cell counts unless `held(p)`; with `contact` (the wall pushes back,
/// per case) only by the cases where it is away from that too.
pub fn bar_peaks(
    list: &[Bar],
    an: &Analysis,
    g: &Grid,
    sol: &[bool],
    xb: f64,
    pad_from: f64,
    cv: f64,
    held: &dyn Fn([f64; 3]) -> bool,
    contact: bool,
) -> (Vec<Vec<f64>>, f64) {
    let mut station: Vec<Vec<f64>> = list.iter().map(|b| vec![0.0; b.pts.len()]).collect();
    let mut plate_peak = 0.0f64;
    for c in (0..g.cells()).filter(|c| sol[*c]) {
        let p = g.cell_centre(c);
        let free = || an.cases.iter().filter(|k| !k.near[c]).map(|k| k.vm[c]).filter(|v| v.is_finite()).fold(0.0, f64::max);
        if p[0] < xb {
            if !held(p) {
                plate_peak =
                    plate_peak.max(if contact { free() } else { an.cases.iter().map(|k| k.vm[c]).filter(|v| v.is_finite()).fold(0.0, f64::max) });
            }
            continue;
        }
        if p[0] > pad_from {
            continue;
        }
        let near = list.iter().enumerate().map(|(i, b)| (i, b.near(p))).min_by(|a, b| a.1.0.total_cmp(&b.1.0));
        if let Some((i, (d, k))) = near
            && d < cv
        {
            station[i][k] = station[i][k].max(free());
        }
    }
    (station, plate_peak)
}

/// The next radii of one bar: `resize` by its stress, and never thinner than buckling allows. The Euler load
/// goes with d^4, so a bar at buckling safety factor `buckle_sf` below `sf` grows by (sf / buckle_sf)^1/4
/// (at most 1.5 times), and no bar is thinned below that.
pub fn resize_buckling(bar: &Bar, peak: &[f64], buckle_sf: f64, sf: f64, strength: f64, two_way: bool, taper: bool, r_min: f64) -> Vec<f64> {
    let floor = if buckle_sf.is_finite() { (sf / buckle_sf).powf(0.25).min(1.5) } else { 0.0 };
    resize(bar, peak, sf, strength, two_way, taper, r_min).iter().zip(&bar.r).map(|(n, r)| n.max(r * floor)).collect()
}

/// The next frame strip width when the plate is off its target: plate bending stress goes with 1 / width,
/// aiming a little above `sf`; at most -10 % / +20 % per round (bigger steps made run 13b swing), 8-40 mm.
pub fn next_strip(strip: f64, sf: f64, plate_sf: f64) -> f64 {
    (strip * (1.1 * sf / plate_sf).clamp(0.9, 1.2)).clamp(8.0, 40.0)
}

#[cfg(test)]
mod tests {
    use super::super::mesh::{index, volume};
    use super::*;
    use crate::stress3d::{Case, Region, Setup, analyse, voxelize};
    const HOLE_R: f64 = 2.25;
    const SINK_R: f64 = 4.2;

    #[test]
    fn bends_become_arcs_and_the_ends_stay() {
        let p = round_bends(&[[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [10.0, 10.0, 0.0]], 3);
        assert_eq!((p[0], p[p.len() - 1]), ([0.0; 3], [10.0, 10.0, 0.0]));
        let turn = |a: [f64; 3], b: [f64; 3], c: [f64; 3]| {
            let (u, v) = (sub(b, a), sub(c, b));
            (dot(u, v) / (dot(u, u) * dot(v, v)).sqrt()).acos().to_degrees()
        };
        let sharpest = p.windows(3).map(|w| turn(w[0], w[1], w[2])).fold(0.0, f64::max);
        assert!(sharpest < 20.0, "a 90 degree bend in steps of at most {sharpest:.1} degrees");
        assert_eq!(round_bends(&[[0.0; 3], [1.0, 0.0, 0.0]], 3).len(), 2);
    }

    #[test]
    fn frame_plate_joins_every_bar_root_to_a_screw() {
        let bar = Bar { pts: vec![[2.0, 30.0, 40.0], [100.0, 0.0, 0.0]], vol: 1.0, r: vec![3.0; 2] };
        let caps = plate_frame(&[bar], &[[0.0, 41.0], [0.0, -41.0]], [2.75, 5.2], 5.0, 12.0);
        // spine, two screw pads, root pad, strip root -> top screw
        assert_eq!(caps.len(), 5, "{caps:?}");
        assert!(caps.contains(&([30.0, 40.0], [0.0, 41.0], 6.0)) && caps.contains(&([30.0, 40.0], [30.0, 40.0], 6.0)));
        assert!(plate_frame(&[], &[[0.0, 1.0]], [2.75, 5.2], 5.0, 0.0).is_empty());
        // as a mesh: only inside the plate, about the area of the pads and strips times its thickness
        let g = Grid { origin: [0.0, -10.0, -10.0], h: 1.0, n: [10, 20, 20] };
        let keep = vec![false; g.cells()];
        let caps = plate_frame(&[], &[[0.0, 6.0], [0.0, -6.0]], [1.0, 2.0], 3.0, 4.0);
        let tris = bar_mesh(&g, &keep, &[], 0.0, 0.25, &[[0.0, 6.0], [0.0, -6.0]], [1.0, 2.0], 3.0, 4.0).unwrap();
        assert!(tris.iter().flatten().all(|p| p[0] >= -1e-9 && p[0] <= 3.0 + 1e-9), "plate stays between x 0 and 3");
        let area = 12.0 * 4.0 + 2.0 * std::f64::consts::PI * 36.0; // spine 12 x 4 + two pads of radius 6, less overlap
        assert!(caps.len() == 3 && volume(&tris) < 3.0 * area && volume(&tris) > 0.5 * 3.0 * area, "{}", volume(&tris));
        // strips wider than the grid's own margin: the mesh must still be closed
        let wide = bar_mesh(&g, &keep, &[], 0.0, 0.25, &[[0.0, 9.0], [0.0, -9.0]], [1.0, 2.0], 3.0, 16.0).unwrap();
        let (_, tri) = index(&wide);
        let edges: std::collections::HashSet<(u32, u32)> = tri.iter().flat_map(|t| [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])]).collect();
        assert!(edges.iter().all(|(a, b)| edges.contains(&(*b, *a))), "the wide frame has an open edge");
    }

    #[test]
    fn round_cone_distances() {
        let (a, b) = ([0.0; 3], [10.0, 0.0, 0.0]);
        // equal radii: a capsule
        assert!((round_cone([5.0, 3.0, 0.0], a, b, 1.0, 1.0) - 2.0).abs() < 1e-9);
        assert!((round_cone([-2.0, 0.0, 0.0], a, b, 1.0, 1.0) - 1.0).abs() < 1e-9);
        // tapered 2 -> 1: past the ends the spheres, beside it the cone (slant 0.1 per unit)
        assert!((round_cone([-3.0, 0.0, 0.0], a, b, 2.0, 1.0) - 1.0).abs() < 1e-9);
        assert!((round_cone([12.0, 0.0, 0.0], a, b, 2.0, 1.0) - 1.0).abs() < 1e-9);
        let s = 0.1f64.atan();
        let want = 5.0 * s.cos() - (2.0 - 0.1 * 5.0 + 5.0 * 0.1 * 0.0) * 1.0 / s.cos() * s.cos() * s.cos() - 0.0;
        let got = round_cone([5.0, 5.0, 0.0], a, b, 2.0, 1.0);
        assert!(got > 3.4 && got < 3.6, "{got} (about {want})");
        assert!(round_cone([5.0, 0.0, 0.0], a, b, 2.0, 1.0) < -1.4, "inside");
        // one sphere swallows the other
        assert!((round_cone([0.0, 0.0, 5.0], a, [0.5, 0.0, 0.0], 3.0, 1.0) - 2.0).abs() < 1e-9);
    }

    #[test]
    fn closest_round_and_calm_thinning() {
        // weakest SF over bar strength, buckling and the plate (47 MPa): bar 1 buckles at SF 3.0
        let buck = [(10.0, 1e3, 50.0), (-80.0, 240.0, 3.0)];
        assert!((weakest(&[4.7, 9.4], &buck, 4.7, 47.0) - 3.0).abs() < 1e-12);
        assert!((weakest(&[4.7, 9.4], &[(0.0, 0.0, f64::INFINITY); 2], 23.5, 47.0) - 2.0).abs() < 1e-12, "the plate");
        // a bar at SF 47 would ask for (1.1 x 4 / 47)^1/3 = 0.45 of its size; it gets at most 10 % thinner per round
        let bar = Bar { pts: vec![[0.0; 3], [10.0, 0.0, 0.0]], vol: 0.0, r: vec![5.0, 5.0] };
        assert!(resize(&bar, &[1.0, 1.0], 4.0, 47.0, true, false, 1.0).iter().all(|r| (r - 4.5).abs() < 1e-12));
    }

    #[test]
    fn tapered_sizing_keeps_a_thick_root_and_a_thin_middle() {
        let pts: Vec<[f64; 3]> = (0..11).map(|i| [10.0 * f64::from(i), 0.0, 0.0]).collect();
        let bar = Bar { pts, vol: 0.0, r: vec![4.0; 11] };
        // stress high at the root, low in the middle, unmeasured at the far end
        let peak = [14.0, 12.0, 6.0, 3.0, 2.0, 2.0, 2.0, 2.0, 2.0, 0.0, 0.0];
        let r = resize(&bar, &peak, 4.0, 47.0, true, true, 2.5);
        assert!(r[0] > 4.0 && r[5] < 4.0 && r.iter().all(|v| *v >= 2.5), "{r:?}");
        // SF 4.7 at a point already in the band: it keeps its size, smoothing does not thin it
        let mid = resize(&bar, &[10.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0], 4.0, 47.0, true, true, 2.5);
        assert!(mid[0] >= 4.0 - 1e-12, "{mid:?}");
        assert!(r.windows(2).all(|w| (w[0] - w[1]).abs() <= 5.0 + 1e-9));
        assert_eq!(r[9], r[10], "the unmeasured end takes its neighbour's size");
        // not tapered: the whole bar by its worst point
        let u = resize(&bar, &peak, 4.0, 47.0, true, false, 2.5);
        assert!(u.iter().all(|v| (v - u[0]).abs() < 1e-12) && u[0] > 4.0);
    }

    #[test]
    fn simple_points() {
        let mut nb = [false; 27];
        nb[13] = true;
        assert!(!simple(&nb), "a lone voxel is a piece of its own");
        nb[4] = true;
        assert!(simple(&nb), "the end of a line");
        nb[22] = true;
        assert!(!simple(&nb), "the middle of a line holds it together");
        assert!(!simple(&[true; 27]), "inside a block: a hole would open");
    }

    #[test]
    fn one_pillar_becomes_one_bar_of_its_volume() {
        // plate x 0-2, pad x 18-20, a 4 x 4 arm between them, on a 1 mm grid
        let g = Grid { origin: [0.0, -5.0, -5.0], h: 1.0, n: [20, 10, 10] };
        let at = |c: usize| {
            let p = g.cell_centre(c);
            (p[0], p[1].abs(), p[2].abs())
        };
        let keep: Vec<bool> = (0..g.cells())
            .map(|c| {
                let (x, y, z) = at(c);
                (x < 2.0 || x > 18.0) && y < 3.0 && z < 3.0
            })
            .collect();
        let solid: Vec<bool> = (0..g.cells())
            .map(|c| {
                let (_, y, z) = at(c);
                keep[c] || (y < 2.0 && z < 2.0)
            })
            .collect();
        let (list, lost) = bars(&g, &solid, &keep);
        assert_eq!(list.len(), 1, "{list:?}");
        assert!(lost.abs() < 1e-9);
        let b = &list[0];
        assert!((b.vol - 16.0 * 16.0).abs() < 1e-9, "the arm is 16 x 4 x 4: {}", b.vol);
        let ends = [b.pts[0][0], b.pts[b.pts.len() - 1][0]];
        assert!(ends.iter().any(|x| *x < 2.0) && ends.iter().any(|x| *x > 18.0), "runs into plate and pad: {:?}", b.pts);
        assert!(b.pts.iter().all(|p| p[1].abs() < 1.01 && p[2].abs() < 1.01), "on the arm's axis: {:?}", b.pts);
        // the mesh holds the plate, the pad and the bar
        let tris = bar_mesh(&g, &keep, &list, 0.0, 0.25, &[], [HOLE_R, SINK_R], 0.0, 0.0).unwrap();
        let want = 2.0 * 2.0 * 6.0 * 6.0 + std::f64::consts::PI * b.r[0] * b.r[0] * 16.0;
        assert!((volume(&tris) - want).abs() < 0.05 * want, "{} against {want}", volume(&tris));
        let (pos, tri) = index(&tris);
        assert!(pos.len() < tris.len() && tri.len() == tris.len());
        // closed: every edge once each way; no slivers
        let edges: std::collections::HashSet<(u32, u32)> = tri.iter().flat_map(|t| [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])]).collect();
        assert_eq!(edges.len(), 3 * tri.len(), "an edge is used twice the same way");
        assert!(edges.iter().all(|(a, b)| edges.contains(&(*b, *a))), "the mesh has an open edge");
        let tiny = tris
            .iter()
            .filter(|t| {
                let c = cross(sub(t[1], t[0]), sub(t[2], t[0]));
                dot(c, c).sqrt() / 2.0 < 1e-4
            })
            .count();
        assert_eq!(tiny, 0, "slivers");
    }

    #[test]
    fn overhang_counts_the_flat_parts_only() {
        let bar = |pts: Vec<[f64; 3]>| Bar { r: vec![2.5; pts.len()], pts, vol: 0.0 };
        let flat_then_steep = bar(vec![[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [10.0, 0.0, 20.0]]);
        assert!((overhang_mm(&flat_then_steep, 2) - 10.0).abs() < 1e-9, "upright: the flat 10 mm need support");
        assert!((overhang_mm(&flat_then_steep, 0) - 20.0).abs() < 1e-9, "on the plate: now the 20 mm run is flat");
        assert!(overhang_mm(&bar(vec![[0.0; 3], [10.0, 0.0, 11.0]]), 2) == 0.0, "steeper than 45 degrees prints");
    }

    #[test]
    fn sweep_points_stay_apart_and_keep_the_ends() {
        // run 13c's bar 0: 42 unevenly spaced points along a 120 mm bend, radius 4.35
        let pts: Vec<[f64; 3]> = (0..42)
            .map(|k| {
                let t = (k as f64 / 41.0).powf(1.3);
                [120.0 * t, 20.0 * (3.0 * t).sin(), 0.0]
            })
            .collect();
        let fit = spline_points(&pts, 4.35);
        assert_eq!((fit[0], *fit.last().unwrap()), (pts[0], pts[41]));
        assert!(fit.len() >= 4 && fit.len() < 42, "{}", fit.len());
        // every kept point (not the end) is at least 4 radii from the one before
        for w in fit[..fit.len() - 1].windows(2) {
            assert!(dist(w[0], w[1]) >= 4.0 * 4.35 - 1e-9, "{:?} -> {:?}", w[0], w[1]);
        }
        // a bar shorter than the gap keeps just its ends
        assert_eq!(spline_points(&[[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]], 4.0).len(), 2);
    }

    #[test]
    fn tidy_merges_the_knot_and_keeps_the_roots() {
        let bar = |a: [f64; 3], b: [f64; 3], vol: f64| Bar {
            pts: vec![a, [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0, (a[2] + b[2]) / 2.0], b],
            r: vec![1.0; 3],
            vol,
        };
        // run 11's knot: roots on the plate (x = 4) and three junctions 9-18 mm apart, one arm to the pad (x = 144)
        let (j1, j2, j3) = ([26.0, 11.0, 41.0], [32.0, 20.0, 36.0], [41.0, 19.0, 34.0]);
        let list = vec![
            bar([4.0, 9.0, 44.0], j1, 990.0),
            bar([4.0, 29.0, 44.0], j2, 1470.0),
            bar(j1, j2, 300.0),
            bar(j1, j3, 1230.0),
            bar(j2, j3, 330.0),
            bar(j3, [144.0, 4.0, 11.0], 7430.0),
        ];
        let (out, [merged, dropped, joined]) = tidy(list, 15.0, 9.0, 139.0);
        assert_eq!((out.len(), merged, dropped, joined), (3, 1, 3, 0));
        let mid = [33.0, 50.0 / 3.0, 37.0];
        for b in &out {
            let (a, z) = (b.pts[0], b.pts[b.pts.len() - 1]);
            assert!(a[0] == 4.0 || z[0] == 144.0, "roots and the pad end stay: {a:?} {z:?}");
            assert!([a, z].iter().any(|p| (0..3).all(|k| (p[k] - mid[k]).abs() < 1e-9)), "every bar meets the new node: {a:?} {z:?}");
            assert!((std::f64::consts::PI * b.r[0] * b.r[0] * b.length() - b.vol).abs() < 1e-6 * b.vol, "radius from volume");
        }
        // knot = 0 changes nothing; two bars between the same two nodes join with their volumes
        assert_eq!(tidy(vec![bar([4.0, 0.0, 0.0], j1, 1.0), bar(j1, [144.0, 0.0, 0.0], 1.0)], 0.0, 9.0, 139.0).1, [0, 0, 0]);
        let (two, [_, _, j]) = tidy(vec![bar([4.0, 0.0, 0.0], j1, 100.0), bar([4.0, 0.0, 0.0], [26.0, 12.0, 41.0], 50.0)], 5.0, 9.0, 139.0);
        assert_eq!((two.len(), j), (1, 1));
        assert!((two[0].vol - 150.0).abs() < 1e-9);
    }

    #[test]
    fn buckling_reads_the_push_along_a_rod() {
        use crate::stress3d::box_stl;
        // a 100 x 10 x 10 rod pushed with 100 N along x: 1 MPa of compression in its middle
        let (p, t) = box_stl([0.0, -5.0, -5.0], [100.0, 5.0, 5.0]);
        let (g, sol) = voxelize(&p, &t, 1.0).unwrap();
        let (fixed, load) = (Region::Side { axis: 0, max: false, depth: 0.01 }, Region::Side { axis: 0, max: true, depth: 0.01 });
        let setup = Setup {
            grid: &g,
            solid: &sol,
            e_mpa: 1500.0,
            nu: 0.38,
            fixed: &fixed,
            load: &load,
            cg_tol: 1e-9,
            cg_max: 20_000,
            exclude_layers: 2,
            cell_scale: None,
            multigrid: true,
            contact: None,
        };
        let cases = [
            Case { name: "push".into(), force: [-100.0, 0.0, 0.0], moment: [0.0; 3] },
            Case { name: "constant".into(), force: [-100.0, 0.0, 0.0], moment: [0.0; 3] },
        ];
        let an = analyse(&setup, &cases, |_| {}).unwrap();
        // the tool takes the rod as a round bar of radius 5 (area 78.5 mm2 instead of 100): force = -1 MPa x 78.5
        let bar = Bar { pts: vec![[0.0, 0.0, 0.0], [50.0, 0.0, 0.0], [100.0, 0.0, 0.0]], r: vec![5.0; 3], vol: 0.0 };
        let (f, pe, sf) = buckling(std::slice::from_ref(&bar), &an, &g, &sol, 1500.0, 0.5, 1.0, 1.0)[0];
        let area = std::f64::consts::PI * 25.0;
        assert!((f / -area - 1.0).abs() < 0.05, "force {f}");
        // the constant case is the worst: same push, half the modulus
        let euler = std::f64::consts::PI.powi(2) * 750.0 * std::f64::consts::PI * 10f64.powi(4) / 64.0 / 100f64.powi(2);
        assert!((pe / euler - 1.0).abs() < 1e-9 && (sf - pe / -f).abs() < 1e-9, "{pe} vs {euler}");
        let pulled = [Case { name: "pull".into(), force: [100.0, 0.0, 0.0], moment: [0.0; 3] }];
        let an = analyse(&setup, &pulled, |_| {}).unwrap();
        assert!(buckling(&[bar], &an, &g, &sol, 1500.0, 1.0, 1.0, 1.0)[0].2.is_infinite(), "a pulled bar cannot buckle");
    }
}
