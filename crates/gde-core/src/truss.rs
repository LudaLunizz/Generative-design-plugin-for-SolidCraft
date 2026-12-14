//! Bar-truss bracket designer: round bars from a wall plate to a load pad, chosen and sized by the
//! computer, fast enough for the plugin (a few hundred candidate bars, a dense solve of about a hundred
//! unknowns).
//!
//! A ground structure of nodes (a grid on the plate's front face, a few layers of grids shrinking
//! towards the tip, one node at the pad) and every sensible pair of nodes as a candidate bar. The
//! bars are pin-jointed (a truss: only push or pull along each bar), the plate nodes are held. Fully
//! stressed design sizes every bar to what its strength or Euler buckling needs under the worst load
//! case; bars that carry next to nothing go, a node where only two bars in line meet is dropped and
//! the two become one longer bar, and the rest is sized again with the smallest printable diameter.
//!
//! Pin joints are on the safe side for a printed part with solid joints: no bending is counted that
//! a stiff joint would take, and every bar buckles over its full length (k = 1 unless set).

#![allow(clippy::indexing_slicing)] // node and bar indices come from the structure built here

use crate::linalg::v3::{norm, sub};
use std::f64::consts::PI;

mod gradient;
mod solids;

pub use solids::{Solid, solids};

/// What to design.
#[derive(Clone, Debug)]
pub struct Spec {
    /// Wall to the far face of the tip pad (x), mm.
    pub reach: f64,
    /// Wall plate: width (y), height (z), thickness (x), mm. Its front face is at x = plate_t.
    pub plate_w: f64,
    pub plate_h: f64,
    pub plate_t: f64,
    /// Tip pad: a cube of this size whose far face is at x = reach; the load acts at its back face.
    pub pad: f64,
    /// Load cases at the tip, N (x, y, z).
    pub cases: Vec<(String, [f64; 3])>,
    pub e_mpa: f64,
    /// Strength the bars are sized against (along the layers for a print), MPa.
    pub strength_mpa: f64,
    /// Printed: the axis the layers stack along (0 x, 1 y, 2 z) and in-layer / across-layer strength.
    pub layers: Option<(usize, f64)>,
    pub sf: f64,
    pub d_min: f64,
    /// Effective buckling length factor (1 = pinned ends).
    pub buckle_k: f64,
    /// Nodes per side of each grid (2-4) and grid layers between plate and pad (1-4).
    pub grid: usize,
    pub layers_n: usize,
    /// Screw holes on the plate (y, z) and the clear radius round each, where no bar may start.
    pub holes: Vec<[f64; 2]>,
    pub hole_clear: f64,
    /// Size the bars by gradient (strength and buckling constraints, load shifting counted) after the fully
    /// stressed design, keeping it when the gradient result is not safe or not lighter.
    pub gradient: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Bar {
    pub a: usize,
    pub b: usize,
    pub d: f64,
    pub length: f64,
    /// Axial force per load case, N (positive = pulled).
    pub forces: Vec<f64>,
    pub sf_strength: f64,
    /// Infinity for a bar that is never pushed.
    pub sf_buckling: f64,
}

#[derive(Clone, Debug)]
pub struct Design {
    pub nodes: Vec<[f64; 3]>,
    pub held: Vec<bool>,
    pub tip: usize,
    pub bars: Vec<Bar>,
    /// Tip movement per load case, mm.
    pub tip_moves: Vec<f64>,
    /// Volume of the bars alone (A x L, joints not counted), mm3.
    pub bar_volume: f64,
    pub candidates: usize,
    pub iterations: usize,
    /// Pairs of bars that still cross without a joint (0 unless a joint there made the truss unsolvable).
    pub crossings: usize,
    /// How the bars were sized: "gradient" or "fsd" (fully stressed design).
    pub sizing: &'static str,
    /// Bar volume of the fully stressed design, mm3 (what the gradient sizing is measured against).
    pub fsd_volume: f64,
    /// Gradient iterations used (0 when it was not run or not kept).
    pub gradient_iterations: usize,
}

/// Checks the spec; the reason names the first thing wrong.
pub fn check(s: &Spec) -> Result<(), String> {
    let ok = |v: f64, lo: f64, hi: f64| v.is_finite() && (lo..=hi).contains(&v);
    if !ok(s.reach, 20.0, 5000.0) || !ok(s.plate_w, 10.0, 5000.0) || !ok(s.plate_h, 10.0, 5000.0) || !ok(s.plate_t, 1.0, 100.0) {
        return Err("reach 20-5000, plate width/height 10-5000 and thickness 1-100 mm".into());
    }
    if !ok(s.pad, 2.0, s.plate_w.min(s.plate_h)) || s.reach - s.pad - s.plate_t < 10.0 {
        return Err("the pad must fit inside the plate's size and leave at least 10 mm between plate and pad".into());
    }
    if s.cases.is_empty() || s.cases.iter().any(|(_, f)| f.iter().any(|v| !v.is_finite()) || norm(*f) <= 0.0) {
        return Err("at least one load case with a force".into());
    }
    if !ok(s.e_mpa, 1.0, 1e7) || !ok(s.strength_mpa, 0.1, 1e5) || !ok(s.sf, 1.0, 10.0) || !ok(s.d_min, 0.5, 200.0) || !ok(s.buckle_k, 0.5, 2.0) {
        return Err("stiffness, strength, safety factor 1-10, smallest diameter 0.5-200 mm, buckle_k 0.5-2".into());
    }
    if !(2..=4).contains(&s.grid) || !(1..=4).contains(&s.layers_n) {
        return Err("grid 2-4 nodes per side, 1-4 layers".into());
    }
    if let Some((axis, ratio)) = s.layers
        && (axis > 2 || !ok(ratio, 1.0, 100.0))
    {
        return Err("layers: axis 0-2 and a strength ratio of at least 1".into());
    }
    if s.holes.len() > 16 || !ok(s.hole_clear, 0.0, 100.0) || s.holes.iter().any(|h| h.iter().any(|v| !v.is_finite())) {
        return Err("at most 16 holes with finite positions".into());
    }
    Ok(())
}

/// Nodes, which are held, the tip node, candidate bars.
type Ground = (Vec<[f64; 3]>, Vec<bool>, usize, Vec<(usize, usize)>);

/// The ground structure.
fn ground(s: &Spec) -> Ground {
    let margin = 0.1 * s.plate_w.min(s.plate_h);
    let x_end = s.reach - s.pad; // the pad's back face
    let mut nodes = Vec::new();
    let mut held = Vec::new();
    let mut layer_of = Vec::new();
    let g = s.grid;
    let span = |n: usize, half: f64| -> Vec<f64> { (0..n).map(|i| -half + 2.0 * half * i as f64 / (n - 1) as f64).collect() };
    // the plate's front face, minus spots next to a screw hole
    for y in span(g, 0.5 * s.plate_w - margin) {
        for z in span(g, 0.5 * s.plate_h - margin) {
            if s.holes.iter().any(|h| (h[0] - y).hypot(h[1] - z) < s.hole_clear) {
                continue;
            }
            nodes.push([s.plate_t, y, z]);
            held.push(true);
            layer_of.push(0);
        }
    }
    // layers shrinking from the plate's size to the pad's
    for k in 1..=s.layers_n {
        let t = k as f64 / (s.layers_n + 1) as f64;
        let x = s.plate_t + (x_end - s.plate_t) * t;
        let hw = (0.5 * s.plate_w - margin) * (1.0 - t) + 0.25 * s.pad * t;
        let hh = (0.5 * s.plate_h - margin) * (1.0 - t) + 0.25 * s.pad * t;
        for y in span(g, hw) {
            for z in span(g, hh) {
                nodes.push([x, y, z]);
                held.push(false);
                layer_of.push(k);
            }
        }
    }
    let tip = nodes.len();
    nodes.push([x_end, 0.0, 0.0]);
    held.push(false);
    layer_of.push(s.layers_n + 1);
    // candidates: no bar along the plate, none that runs through another node (any span: a straight leg
    // from the plate to the tip must be possible, else every leg kinks and needs bracing)
    let mut pairs = Vec::new();
    for i in 0..nodes.len() {
        for j in i + 1..nodes.len() {
            if held[i] && held[j] {
                continue;
            }
            let ab = sub(nodes[j], nodes[i]);
            let l = norm(ab);
            let through = (0..nodes.len()).filter(|k| *k != i && *k != j).any(|k| {
                let ap = sub(nodes[k], nodes[i]);
                let t = (ap[0] * ab[0] + ap[1] * ab[1] + ap[2] * ab[2]) / (l * l);
                (0.0..=1.0).contains(&t) && norm(sub(ap, [t * ab[0], t * ab[1], t * ab[2]])) < 1e-6 * l
            });
            if !through {
                pairs.push((i, j));
            }
        }
    }
    (nodes, held, tip, pairs)
}

/// Solves the truss for one load at `tip`: node displacements and each bar's axial force (N).
/// A small spring on every free direction keeps a node that is only held by bars in one plane solvable
/// (it carries no force there anyway). None when the matrix is not positive definite.
fn solve(nodes: &[[f64; 3]], held: &[bool], bars: &[(usize, usize, f64)], e: f64, tip: usize, load: [f64; 3]) -> Option<(Vec<f64>, Vec<f64>)> {
    let mut dof = vec![usize::MAX; nodes.len()];
    let mut n = 0;
    for (i, h) in held.iter().enumerate() {
        if !h {
            dof[i] = n;
            n += 3;
        }
    }
    let mut k = vec![0.0; n * n];
    let mut kmax: f64 = 0.0;
    for &(a, b, area) in bars {
        let d = sub(nodes[b], nodes[a]);
        let l = norm(d);
        let c = [d[0] / l, d[1] / l, d[2] / l];
        let s = e * area / l;
        kmax = kmax.max(s);
        for (p, sp) in [(a, 1.0), (b, -1.0)] {
            for (q, sq) in [(a, 1.0), (b, -1.0)] {
                if dof[p] == usize::MAX || dof[q] == usize::MAX {
                    continue;
                }
                for r in 0..3 {
                    for t in 0..3 {
                        k[(dof[p] + r) * n + dof[q] + t] += sp * sq * s * c[r] * c[t];
                    }
                }
            }
        }
    }
    for i in 0..n {
        k[i * n + i] += 1e-9 * kmax.max(1e-30);
    }
    let mut f = vec![0.0; n];
    if dof[tip] == usize::MAX {
        return None;
    }
    for r in 0..3 {
        f[dof[tip] + r] = load[r];
    }
    // Cholesky, in place (lower triangle)
    for j in 0..n {
        let mut s = k[j * n + j];
        for p in 0..j {
            s -= k[j * n + p] * k[j * n + p];
        }
        if s <= 0.0 || !s.is_finite() {
            return None;
        }
        let ljj = s.sqrt();
        k[j * n + j] = ljj;
        for i in j + 1..n {
            let mut s = k[i * n + j];
            for p in 0..j {
                s -= k[i * n + p] * k[j * n + p];
            }
            k[i * n + j] = s / ljj;
        }
    }
    for i in 0..n {
        let mut s = f[i];
        for p in 0..i {
            s -= k[i * n + p] * f[p];
        }
        f[i] = s / k[i * n + i];
    }
    for i in (0..n).rev() {
        let mut s = f[i];
        for p in i + 1..n {
            s -= k[p * n + i] * f[p];
        }
        f[i] = s / k[i * n + i];
    }
    let disp = |i: usize| if dof[i] == usize::MAX { [0.0; 3] } else { [f[dof[i]], f[dof[i] + 1], f[dof[i] + 2]] };
    let forces = bars
        .iter()
        .map(|&(a, b, area)| {
            let d = sub(nodes[b], nodes[a]);
            let l = norm(d);
            let du = sub(disp(b), disp(a));
            e * area / l * (du[0] * d[0] + du[1] * d[1] + du[2] * d[2]) / l
        })
        .collect();
    let u: Vec<f64> = (0..nodes.len()).flat_map(disp).collect();
    Some((u, forces))
}

/// How much worse a bar's stress counts because of the print layers: its stress across the layers
/// (tension across them, shear on them), as in [`crate::stress3d::across_layers`], times in-layer /
/// across-layer strength, if that is larger. A bar stress s at angle cos = ta to the stack axis puts
/// s·ta² across the layers and s·ta·sqrt(1 - ta²) of shear on them; shear counts sqrt(3) times.
fn layer_factor(s: &Spec, dir: [f64; 3], pulled: bool) -> f64 {
    match s.layers {
        Some((axis, ratio)) => {
            let ta = dir[axis].abs().min(1.0);
            let normal = if pulled { ta * ta } else { 0.0 };
            let shear = ta * (1.0 - ta * ta).max(0.0).sqrt();
            (ratio * (normal * normal + 3.0 * shear * shear).sqrt()).max(1.0)
        }
        None => 1.0,
    }
}

/// Cross-section area a bar of `length` needs for force `n` (N): strength, and Euler buckling when pushed.
fn needed_area(s: &Spec, dir: [f64; 3], length: f64, n: f64) -> f64 {
    let a_strength = s.sf * n.abs() * layer_factor(s, dir, n > 0.0) / s.strength_mpa;
    let a_buckling = if n < 0.0 {
        let kl = s.buckle_k * length;
        let d = (64.0 * s.sf * -n * kl * kl / (PI.powi(3) * s.e_mpa)).powf(0.25);
        PI * d * d / 4.0
    } else {
        0.0
    };
    a_strength.max(a_buckling)
}

/// Fully stressed design: every bar to what its worst case needs, `rounds` times or until settled.
/// Returns the needed areas (before the floor) and the iterations used.
#[allow(clippy::too_many_arguments)]
fn size(
    s: &Spec,
    nodes: &[[f64; 3]],
    held: &[bool],
    tip: usize,
    pairs: &[(usize, usize)],
    area: &mut [f64],
    floor: f64,
    rounds: usize,
) -> Option<(Vec<f64>, usize)> {
    let mut need = vec![0.0f64; pairs.len()];
    for it in 0..rounds {
        let bars: Vec<(usize, usize, f64)> = pairs.iter().zip(area.iter()).map(|(&(a, b), &ar)| (a, b, ar)).collect();
        need.iter_mut().for_each(|v| *v = 0.0);
        for (_, load) in &s.cases {
            let (_, forces) = solve(nodes, held, &bars, s.e_mpa, tip, *load)?;
            for (i, (&(a, b), n)) in pairs.iter().zip(&forces).enumerate() {
                let d = sub(nodes[b], nodes[a]);
                let l = norm(d);
                need[i] = need[i].max(needed_area(s, [d[0] / l, d[1] / l, d[2] / l], l, *n));
            }
        }
        let tiny = 1e-4 * need.iter().copied().fold(0.0, f64::max);
        let mut change: f64 = 0.0;
        for (ar, nd) in area.iter_mut().zip(&need) {
            let new = nd.max(floor).max(tiny);
            change = change.max((new - *ar).abs() / ar.max(1e-12));
            *ar = new;
        }
        if change < 1e-4 {
            return Some((need, it + 1));
        }
    }
    Some((need, rounds))
}

/// The layout: minimum compliance (stiffest truss of a fixed bar volume, summed over the load cases)
/// by optimality criteria; unneeded bars thin to almost nothing, which a stress-based sizing alone does
/// not do. Returns each bar's area share (largest = 1) and the iterations.
fn layout(s: &Spec, nodes: &[[f64; 3]], held: &[bool], tip: usize, pairs: &[(usize, usize)]) -> Option<(Vec<f64>, usize)> {
    let len: Vec<f64> = pairs.iter().map(|&(a, b)| norm(sub(nodes[b], nodes[a]))).collect();
    let volume: f64 = len.iter().sum(); // every bar area 1 to start
    let mut area = vec![1.0f64; pairs.len()];
    let lo = 1e-6;
    let mut iterations = 0;
    for it in 0..300 {
        iterations = it + 1;
        let bars: Vec<(usize, usize, f64)> = pairs.iter().zip(&area).map(|(&(a, b), &ar)| (a, b, ar)).collect();
        // energy per unit volume of each bar, summed over the cases: N^2 / (E A^2)
        let mut sens = vec![0.0f64; pairs.len()];
        for (_, load) in &s.cases {
            let (_, forces) = solve(nodes, held, &bars, s.e_mpa, tip, *load)?;
            for ((v, n), ar) in sens.iter_mut().zip(&forces).zip(&area) {
                *v += n * n / (s.e_mpa * ar * ar);
            }
        }
        // bisection on the multiplier so the volume stays put; area moves at most x2 per step
        let (mut l1, mut l2) = (0.0f64, sens.iter().copied().fold(0.0, f64::max).max(1e-30) * 10.0);
        let mut new = area.clone();
        for _ in 0..80 {
            let lm = 0.5 * (l1 + l2);
            for ((nw, ar), sv) in new.iter_mut().zip(&area).zip(&sens) {
                *nw = (ar * (sv / lm.max(1e-300)).sqrt()).clamp((0.5 * ar).max(lo), 2.0 * ar);
            }
            let v: f64 = new.iter().zip(&len).map(|(a, l)| a * l).sum();
            if v > volume { l1 = lm } else { l2 = lm }
        }
        let change = new.iter().zip(&area).map(|(n, a)| (n - a).abs()).fold(0.0, f64::max);
        area = new;
        if change < 1e-4 {
            break;
        }
    }
    let top = area.iter().copied().fold(0.0, f64::max);
    Some((area.iter().map(|a| a / top).collect(), iterations))
}

/// Drops bars that carry next to nothing (needed area under `keep` x the largest), then tidies: a free
/// node with one bar loses it, a free node (not the tip) with two bars in line merges them.
fn prune(nodes: &[[f64; 3]], held: &[bool], tip: usize, pairs: &[(usize, usize)], need: &[f64], keep: f64) -> Vec<(usize, usize)> {
    let top = need.iter().copied().fold(0.0, f64::max);
    let mut list: Vec<(usize, usize)> = pairs.iter().zip(need).filter(|(_, n)| **n >= keep * top).map(|(p, _)| *p).collect();
    loop {
        let mut changed = false;
        for v in 0..nodes.len() {
            if held[v] || v == tip {
                continue;
            }
            let at: Vec<usize> = (0..list.len()).filter(|i| list[*i].0 == v || list[*i].1 == v).collect();
            let other = |i: usize| if list[i].0 == v { list[i].1 } else { list[i].0 };
            if at.len() == 1 {
                list.remove(at[0]);
                changed = true;
                break;
            }
            if at.len() == 2 {
                let (p, q) = (other(at[0]), other(at[1]));
                let (u, w) = (sub(nodes[p], nodes[v]), sub(nodes[q], nodes[v]));
                let cos = (u[0] * w[0] + u[1] * w[1] + u[2] * w[2]) / (norm(u) * norm(w));
                if cos < -0.999 {
                    list.remove(at[1]);
                    list.remove(at[0]);
                    if !list.iter().any(|&(a, b)| (a, b) == (p.min(q), p.max(q))) {
                        list.push((p.min(q), p.max(q)));
                    }
                    changed = true;
                    break;
                }
            }
        }
        if !changed {
            return list;
        }
    }
}

/// Sizes the bars of `list` and checks the result: None when it cannot be solved or is a mechanism.
fn evaluate(s: &Spec, nodes: &[[f64; 3]], held: &[bool], tip: usize, list: &[(usize, usize)]) -> Option<(Vec<Bar>, Vec<f64>, usize)> {
    let floor_area = PI * s.d_min * s.d_min / 4.0;
    let mut area = vec![floor_area; list.len()];
    let (_, iterations) = size(s, nodes, held, tip, list, &mut area, floor_area, 60)?;
    let (bars, tip_moves) = bars_from_area(s, nodes, held, tip, list, &area)?;
    Some((bars, tip_moves, iterations))
}

/// The bars of `list` with these areas, solved under every load case: forces, safety factors, tip moves.
/// None when it cannot be solved or is a mechanism.
fn bars_from_area(s: &Spec, nodes: &[[f64; 3]], held: &[bool], tip: usize, list: &[(usize, usize)], area: &[f64]) -> Option<(Vec<Bar>, Vec<f64>)> {
    let bars3: Vec<(usize, usize, f64)> = list.iter().zip(area).map(|(&(a, b), &ar)| (a, b, ar)).collect();
    let mut forces = vec![Vec::new(); list.len()];
    let mut tip_moves = Vec::new();
    for (_, load) in &s.cases {
        let (u, f) = solve(nodes, held, &bars3, s.e_mpa, tip, *load)?;
        let mv = norm([u[3 * tip], u[3 * tip + 1], u[3 * tip + 2]]);
        // a mechanism shows as a tip that moves absurdly far for its load
        if !mv.is_finite() || mv > 0.05 * s.reach {
            return None;
        }
        tip_moves.push(mv);
        for (bf, v) in forces.iter_mut().zip(f) {
            bf.push(v);
        }
    }
    let bars = list
        .iter()
        .zip(area)
        .zip(forces)
        .map(|((&(a, b), &ar), fs)| {
            let dv = sub(nodes[b], nodes[a]);
            let l = norm(dv);
            let dir = [dv[0] / l, dv[1] / l, dv[2] / l];
            let d = (4.0 * ar / PI).sqrt();
            let i = PI * d.powi(4) / 64.0;
            let p_euler = PI * PI * s.e_mpa * i / (s.buckle_k * l).powi(2);
            let sf_strength =
                fs.iter().map(|n| s.strength_mpa / (n.abs() * layer_factor(s, dir, *n > 0.0) / ar).max(1e-12)).fold(f64::INFINITY, f64::min);
            let sf_buckling = fs.iter().filter(|n| **n < 0.0).map(|n| p_euler / -n).fold(f64::INFINITY, f64::min);
            Bar { a, b, d, length: l, forces: fs, sf_strength, sf_buckling }
        })
        .collect();
    Some((bars, tip_moves))
}

/// Designs the truss.
pub fn design(s: &Spec) -> Result<Design, String> {
    check(s)?;
    let (mut nodes, mut held, tip, pairs) = ground(s);
    if !held.iter().any(|h| *h) {
        return Err("every plate node is next to a screw hole: make the plate bigger or the holes' clear radius smaller".into());
    }
    // the layout from all candidates, then sizing of the bars it keeps; fall back to keeping more when
    // too few remain for a stable truss
    let (share, it1) = layout(s, &nodes, &held, tip, &pairs).ok_or("the candidate truss cannot be solved")?;
    let found = [0.1, 0.02, 0.005].iter().find_map(|keep| {
        let list = prune(&nodes, &held, tip, &pairs, &share, *keep);
        evaluate(s, &nodes, &held, tip, &list).map(|r| (list, r))
    });
    let Some((mut list, (mut bars, mut tip_moves, mut it2))) = found else {
        return Err("no stable truss found; try more grid nodes or layers".into());
    };
    // once sized, the load settles on fewer bars: drop those that carry almost nothing, while it stays stable
    for _ in 0..4 {
        let top = bars.iter().flat_map(|b| b.forces.iter().map(|f| f.abs())).fold(0.0, f64::max);
        let carry: Vec<f64> = bars.iter().map(|b| b.forces.iter().map(|f| f.abs()).fold(0.0, f64::max) / top.max(1e-30)).collect();
        if carry.iter().all(|c| *c >= 0.02) {
            break;
        }
        let fewer = prune(&nodes, &held, tip, &list, &carry, 0.02);
        match evaluate(s, &nodes, &held, tip, &fewer) {
            Some((b, m, it)) if fewer.len() < list.len() => {
                (list, bars, tip_moves) = (fewer, b, m);
                it2 += it;
            }
            _ => break,
        }
    }
    // bars that cross without a joint fuse into each other in the printed part, which a pin-jointed truss
    // does not count, and the solid is one CAD kernels struggle to join: make each crossing a joint (both
    // bars split there) and size again
    for _ in 0..4 {
        let pairs_x = crossing_pairs(&nodes, &bars);
        if pairs_x.is_empty() {
            break;
        }
        let (more_nodes, split) = split_crossings(&nodes, &list, &pairs_x, 0.5 * s.d_min);
        let mut held2 = held.clone();
        held2.resize(more_nodes.len(), false);
        match evaluate(s, &more_nodes, &held2, tip, &split) {
            Some((b, m, it)) => {
                (nodes, held, list, bars, tip_moves) = (more_nodes, held2, split, b, m);
                it2 += it;
            }
            None => break,
        }
    }
    let volume_of = |bars: &[Bar]| bars.iter().map(|b| PI * b.d * b.d / 4.0 * b.length).sum::<f64>();
    // what the fully stressed design weighs once its diameters are separated, as the result's own bars are
    let separated_volume = |bars: &[Bar]| {
        let mut separated = bars.to_vec();
        separate_diameters(&nodes, &mut separated);
        volume_of(&separated)
    };
    let fsd_volume = separated_volume(&bars);
    let (mut sizing, mut gradient_iterations) = ("fsd", 0);
    if s.gradient {
        let start: Vec<f64> = bars.iter().map(|b| PI * b.d * b.d / 4.0).collect();
        if let Some((area, its)) = gradient::refine(s, &nodes, &held, tip, &list, &start)
            && let Some((g_bars, g_moves)) = bars_from_area(s, &nodes, &held, tip, &list, &area)
            // the same check the fully stressed design passes, and only when it is lighter
            && g_bars.iter().all(|b| b.sf_strength >= s.sf * 0.999 && b.sf_buckling >= s.sf * 0.999)
            && separated_volume(&g_bars) < fsd_volume * (1.0 - 1e-6)
            // a thicker bar must not run into another one: the crossings were joined above, so none may be new
            && crossing_pairs(&nodes, &g_bars).len() <= crossing_pairs(&nodes, &bars).len()
        {
            (bars, tip_moves) = (g_bars, g_moves);
            (sizing, gradient_iterations) = ("gradient", its);
        }
    }
    let crossings = crossing_pairs(&nodes, &bars).len();
    separate_diameters(&nodes, &mut bars);
    let bar_volume = volume_of(&bars);
    Ok(Design {
        nodes,
        held,
        tip,
        bars,
        tip_moves,
        bar_volume,
        candidates: pairs.len(),
        iterations: it1 + it2,
        crossings,
        sizing,
        fsd_volume,
        gradient_iterations,
    })
}

/// Shortest distance between the segments p0-p1 and q0-q1.
fn segment_distance(p0: [f64; 3], p1: [f64; 3], q0: [f64; 3], q1: [f64; 3]) -> f64 {
    closest(p0, p1, q0, q1).0
}

/// The segments' closest points: (distance, s along p0-p1, t along q0-q1), s and t in 0..1.
fn closest(p0: [f64; 3], p1: [f64; 3], q0: [f64; 3], q1: [f64; 3]) -> (f64, f64, f64) {
    use crate::linalg::v3::dot;
    let (d1, d2, r) = (sub(p1, p0), sub(q1, q0), sub(p0, q0));
    let (a, e, f) = (dot(d1, d1), dot(d2, d2), dot(d2, r));
    let (c, b) = (dot(d1, r), dot(d1, d2));
    let denom = a * e - b * b;
    let mut s = if denom > 1e-12 * a * e { ((b * f - c * e) / denom).clamp(0.0, 1.0) } else { 0.0 };
    let mut t = (b * s + f) / e;
    if t < 0.0 {
        t = 0.0;
        s = (-c / a).clamp(0.0, 1.0);
    } else if t > 1.0 {
        t = 1.0;
        s = ((b - c) / a).clamp(0.0, 1.0);
    }
    let pc = [p0[0] + d1[0] * s, p0[1] + d1[1] * s, p0[2] + d1[2] * s];
    let qc = [q0[0] + d2[0] * t, q0[1] + d2[1] * t, q0[2] + d2[2] * t];
    (norm(sub(pc, qc)), s, t)
}

/// Do bars i and j touch away from a shared node: they share no node and come closer than their radii.
fn bars_cross(nodes: &[[f64; 3]], p: &Bar, q: &Bar) -> bool {
    let shared = p.a == q.a || p.a == q.b || p.b == q.a || p.b == q.b;
    !shared && segment_distance(nodes[p.a], nodes[p.b], nodes[q.a], nodes[q.b]) < 0.5 * (p.d + q.d)
}

/// Pairs of bars that cross without a joint.
fn crossing_pairs(nodes: &[[f64; 3]], bars: &[Bar]) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    for i in 0..bars.len() {
        for j in i + 1..bars.len() {
            if bars_cross(nodes, &bars[i], &bars[j]) {
                out.push((i, j));
            }
        }
    }
    out
}

/// Each crossing pair becomes a joint: a node half way between the bars' closest points, both bars
/// split there. A bar crossed twice is split at its first crossing only (the next round takes the rest).
fn split_crossings(nodes: &[[f64; 3]], list: &[(usize, usize)], crossings: &[(usize, usize)], merge: f64) -> (Vec<[f64; 3]>, Vec<(usize, usize)>) {
    let mut nodes = nodes.to_vec();
    let mut used = vec![false; list.len()];
    let mut out: Vec<(usize, usize)> = Vec::new();
    for &(i, j) in crossings {
        if used[i] || used[j] {
            continue;
        }
        let ((a1, b1), (a2, b2)) = (list[i], list[j]);
        let (_, s, t) = closest(nodes[a1], nodes[b1], nodes[a2], nodes[b2]);
        // a crossing right at a bar's end would make a zero-length bar: leave that pair alone
        if !(0.02..=0.98).contains(&s) || !(0.02..=0.98).contains(&t) {
            continue;
        }
        let at = |a: [f64; 3], b: [f64; 3], f: f64| [a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f, a[2] + (b[2] - a[2]) * f];
        let (p, q) = (at(nodes[a1], nodes[b1], s), at(nodes[a2], nodes[b2], t));
        let m = [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), 0.5 * (p[2] + q[2])];
        // several pairs often cross at one point (symmetric X bracing): they share one joint
        let k = match (0..nodes.len()).find(|&n| norm(sub(nodes[n], m)) < merge) {
            Some(n) if ![a1, b1, a2, b2].contains(&n) => n,
            Some(_) => continue,
            None => {
                nodes.push(m);
                nodes.len() - 1
            }
        };
        used[i] = true;
        used[j] = true;
        for (a, b) in [(a1, k), (k, b1), (a2, k), (k, b2)] {
            out.push((a.min(b), a.max(b)));
        }
    }
    out.extend(list.iter().zip(&used).filter(|(_, u)| !**u).map(|(p, _)| *p));
    out.sort_unstable();
    out.dedup();
    (nodes, out)
}

/// Bars that meet (at a node or crossing) get diameters at least 0.1 mm apart, rounded up only: two
/// equal round bars whose axes meet have a self-crossing intersection curve, which CAD kernels handle
/// badly. The safety factors are scaled to the thicker bars (strength with the area, buckling with d^4).
fn separate_diameters(nodes: &[[f64; 3]], bars: &mut [Bar]) {
    const STEP: f64 = 0.1;
    for i in 0..bars.len() {
        let d0 = bars[i].d;
        let mut d = d0;
        loop {
            let clash = (0..i).any(|j| {
                let (p, q) = (&bars[i], &bars[j]);
                let meet = p.a == q.a
                    || p.a == q.b
                    || p.b == q.a
                    || p.b == q.b
                    || segment_distance(nodes[p.a], nodes[p.b], nodes[q.a], nodes[q.b]) < 0.5 * (d + q.d) + 1.0;
                meet && (d - q.d).abs() < 0.999 * STEP
            });
            if !clash {
                break;
            }
            d += STEP;
        }
        if d > d0 {
            let b = &mut bars[i];
            let k = d / d0;
            b.d = d;
            b.sf_strength *= k * k;
            b.sf_buckling *= k.powi(4);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spec() -> Spec {
        Spec {
            reach: 150.0,
            plate_w: 80.0,
            plate_h: 100.0,
            plate_t: 5.0,
            pad: 20.0,
            cases: vec![("down+side".into(), [0.0, 22.5, -75.0]), ("down-side".into(), [0.0, -22.5, -75.0])],
            e_mpa: 1500.0,
            strength_mpa: 47.0,
            layers: None,
            sf: 4.0,
            d_min: 5.0,
            buckle_k: 1.0,
            grid: 3,
            layers_n: 3,
            holes: vec![[-6.5, 41.0], [-6.5, -41.0]],
            hole_clear: 9.2,
            gradient: false,
        }
    }

    /// Two bars from the wall to a tip, hand-solvable: a pulled top bar and a pushed bottom bar.
    #[test]
    fn two_bar_bracket_matches_statics() {
        let nodes = [[0.0, 0.0, 50.0], [0.0, 0.0, -50.0], [100.0, 0.0, 0.0], [0.0, 50.0, 0.0]];
        let held = [true, true, false, true];
        // a third bar sideways keeps the tip from swinging in y
        let bars = [(0, 2, 50.0), (1, 2, 50.0), (3, 2, 50.0)];
        let (u, f) = solve(&nodes, &held, &bars, 1000.0, 2, [0.0, 0.0, -100.0]).unwrap();
        // by statics: each inclined bar carries 100 / (2 sin) with sin = 50 / 111.8
        let l = (100.0f64 * 100.0 + 50.0 * 50.0).sqrt();
        let n = 100.0 / (2.0 * 50.0 / l);
        assert!((f[0] - n).abs() < 1e-6 * n && (f[1] + n).abs() < 1e-6 * n, "{f:?}");
        assert!(f[2].abs() < 1e-6, "the side bar carries nothing under a down load: {}", f[2]);
        assert!(u[3 * 2 + 2] < 0.0, "the tip goes down");
    }

    #[test]
    fn needed_area_covers_strength_and_buckling() {
        let s = spec();
        // pulled 100 N: 4 x 100 / 47
        assert!((needed_area(&s, [1.0, 0.0, 0.0], 100.0, 100.0) - 400.0 / 47.0).abs() < 1e-12);
        // pushed 100 N over 100 mm: Euler on d^4
        let a = needed_area(&s, [1.0, 0.0, 0.0], 100.0, -100.0);
        let d = (4.0 * a / PI).sqrt();
        let p = PI * PI * 1500.0 * PI * d.powi(4) / 64.0 / 100.0f64.powi(2);
        assert!((p / 100.0 - 4.0).abs() < 1e-9, "buckles at sf x the push: {p}");
        // printed with the layers along x: pulling straight across them counts 47/30 more
        let printed = Spec { layers: Some((0, 47.0 / 30.0)), ..spec() };
        assert!((needed_area(&printed, [1.0, 0.0, 0.0], 10.0, 100.0) / needed_area(&s, [1.0, 0.0, 0.0], 10.0, 100.0) - 47.0 / 30.0).abs() < 1e-12);
        assert!(
            (needed_area(&printed, [0.0, 1.0, 0.0], 10.0, 100.0) - needed_area(&s, [0.0, 1.0, 0.0], 10.0, 100.0)).abs() < 1e-12,
            "along the layers: plain"
        );
        // at 45° to the layers (ratio 2): pulled = sqrt(0.5² + 3·0.5²) = 1, pushed = sqrt(3)·0.5: layer shear at z/sqrt(3)
        let r = Spec { layers: Some((0, 2.0)), ..spec() };
        let h = 0.5f64.sqrt();
        assert!((layer_factor(&r, [h, h, 0.0], true) - 2.0).abs() < 1e-12);
        assert!((layer_factor(&r, [h, h, 0.0], false) - 3f64.sqrt()).abs() < 1e-12);
    }

    fn heavy() -> Spec {
        Spec { cases: vec![("a".into(), [0.0, 60.0, -300.0]), ("b".into(), [0.0, -60.0, -300.0])], d_min: 2.0, ..spec() }
    }

    /// The gradient sizing keeps every limit the fully stressed design keeps, on the same bars, and is
    /// lighter where the bars are above the smallest diameter.
    #[test]
    fn gradient_sizing_is_lighter_and_as_safe() {
        let sp = heavy();
        let fsd = design(&Spec { gradient: false, ..sp.clone() }).unwrap();
        let grad = design(&Spec { gradient: true, ..sp.clone() }).unwrap();
        assert_eq!(fsd.sizing, "fsd");
        assert_eq!(grad.sizing, "gradient", "this load has bars above the floor, so there is something to save");
        assert!(grad.gradient_iterations > 1);
        assert_eq!(grad.bars.len(), fsd.bars.len());
        assert!((grad.fsd_volume - fsd.bar_volume).abs() < 1e-6 * fsd.bar_volume, "it reports what the fully stressed design weighed");
        assert!(grad.bar_volume < fsd.bar_volume * 0.995, "{} against {}", grad.bar_volume, fsd.bar_volume);
        for b in &grad.bars {
            assert!(b.d >= sp.d_min - 1e-9);
            assert!(
                b.sf_strength >= sp.sf * 0.999 && b.sf_buckling >= sp.sf * 0.999,
                "bar {}-{}: SF {} / {}",
                b.a,
                b.b,
                b.sf_strength,
                b.sf_buckling
            );
        }
    }

    /// With every bar at the smallest diameter there is nothing to save: the result is the fully stressed one.
    #[test]
    fn gradient_sizing_keeps_the_fully_stressed_design_when_it_cannot_win() {
        let (a, b) = (design(&Spec { gradient: false, ..spec() }).unwrap(), design(&Spec { gradient: true, ..spec() }).unwrap());
        assert_eq!(b.sizing, "fsd");
        assert_eq!(a.bars, b.bars);
    }

    #[test]
    fn designs_a_bracket_that_holds_every_case() {
        let s = spec();
        let d = design(&s).unwrap();
        assert!(d.bars.len() >= 3 && d.bars.len() < d.candidates / 4, "{} bars of {} candidates", d.bars.len(), d.candidates);
        for b in &d.bars {
            assert!(b.d >= s.d_min - 1e-9, "no bar under the smallest diameter");
            assert!(b.sf_strength >= s.sf * 0.999 && b.sf_buckling >= s.sf * 0.999, "bar {}-{}: SF {} / {}", b.a, b.b, b.sf_strength, b.sf_buckling);
        }
        // equilibrium at the tip: the bars there carry the load (down case)
        let at_tip: Vec<&Bar> = d.bars.iter().filter(|b| b.a == d.tip || b.b == d.tip).collect();
        let mut sum = [0.0; 3];
        for b in &at_tip {
            let other = if b.a == d.tip { b.b } else { b.a };
            let v = sub(d.nodes[other], d.nodes[d.tip]);
            let l = norm(v);
            for k in 0..3 {
                sum[k] += b.forces[0] * v[k] / l;
            }
        }
        let load = s.cases[0].1;
        assert!((0..3).all(|k| (sum[k] + load[k]).abs() < 1e-3 * norm(load)), "tip equilibrium {sum:?}");
        assert!(d.tip_moves.iter().all(|m| *m > 0.0 && *m < 10.0), "{:?}", d.tip_moves);
        // no bar starts next to a screw hole
        for (n, h) in d.nodes.iter().zip(&d.held) {
            if *h {
                assert!(s.holes.iter().all(|c| (c[0] - n[1]).hypot(c[1] - n[2]) >= s.hole_clear));
            }
        }
    }

    #[test]
    #[ignore]
    fn debug_need_spread() {
        let s = spec();
        let (nodes, held, tip, pairs) = ground(&s);
        let (need, it) = layout(&s, &nodes, &held, tip, &pairs).unwrap();
        let top = need.iter().copied().fold(0.0, f64::max);
        for f in [0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.001] {
            eprintln!("need >= {f} top: {}", need.iter().filter(|n| **n >= f * top).count());
        }
        eprintln!("iterations {it}, candidates {}", pairs.len());
        let d = design(&s).unwrap();
        for b in &d.bars {
            eprintln!(
                "bar {:?} -> {:?}: d {:.1} L {:.0} N {:?} SF {:.1} / {:.1}",
                d.nodes[b.a],
                d.nodes[b.b],
                b.d,
                b.length,
                b.forces.iter().map(|f| f.round()).collect::<Vec<_>>(),
                b.sf_strength,
                b.sf_buckling
            );
        }
        eprintln!(
            "{} bars, {:.1} cm3 bars ({:.0} g PETG), tip {:?}, it {}",
            d.bars.len(),
            d.bar_volume / 1000.0,
            d.bar_volume * 1.27e-3,
            d.tip_moves,
            d.iterations
        );
    }

    #[test]
    fn bad_specs_are_refused() {
        assert!(design(&Spec { grid: 9, ..spec() }).is_err());
        assert!(design(&Spec { cases: vec![], ..spec() }).is_err());
        assert!(design(&Spec { pad: 200.0, ..spec() }).is_err());
        assert!(design(&Spec { hole_clear: 100.0, ..spec() }).is_err(), "every plate node next to a hole");
    }

    /// The default bracket: no two bars cross without a joint, and bars that meet differ by 0.1 mm or more.
    #[test]
    fn bars_do_not_cross_and_meeting_bars_differ() {
        for reach in [100.0, 130.0, 150.0, 160.0, 200.0] {
            let d = design(&Spec { reach, ..spec() }).unwrap();
            assert_eq!(d.crossings, 0, "reach {reach}");
            assert!(crossing_pairs(&d.nodes, &d.bars).is_empty());
            for (i, p) in d.bars.iter().enumerate() {
                for q in &d.bars[..i] {
                    if p.a == q.a || p.a == q.b || p.b == q.a || p.b == q.b {
                        assert!((p.d - q.d).abs() > 0.099, "reach {reach}: bars at a node {} and {}", p.d, q.d);
                    }
                }
            }
        }
    }

    #[test]
    fn segment_distance_is_exact() {
        assert!((segment_distance([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.5, -1.0, 2.0], [0.5, 1.0, 2.0]) - 2.0).abs() < 1e-12);
        assert!((segment_distance([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [3.0, 0.0, 0.0]) - 1.0).abs() < 1e-12);
        assert!(segment_distance([0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]) < 1e-12);
    }
}
