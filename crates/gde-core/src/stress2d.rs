//! Stress check of a flat part loaded in its own plane: plane stress on a grid.
//!
//! The body's triangle mesh is sampled on a square grid in its plane (the plane across its
//! thinnest direction unless chosen), at mid-thickness, by casting rays through the thickness.
//! Cells inside are material (E x thickness), the rest is near-void (1e-9 of it). Supports and
//! the load sit on the grid nodes along the chosen faces: planar side faces of the plate, or
//! cylinder faces whose axis runs through the thickness (holes, round edges). The system is solved
//! with the multigrid solver; stresses are taken at cell centres (von Mises, plane stress).
//!
//! Units: mm, N, MPa. Everything here is bounded and returns errors instead of panicking.

use crate::linalg::Stop;
use crate::topo2d::{Solver, System, solve};

pub type P3 = [f64; 3];

fn comp(p: &P3, k: usize) -> f64 {
    p.get(k).copied().unwrap_or(0.0)
}

#[derive(Clone, Debug)]
pub enum FaceGeom {
    Plane { normal: P3 },
    Cylinder { axis: P3, origin: P3, radius: f64 },
    Other,
}

#[derive(Clone, Debug)]
pub struct Face {
    pub index: usize,
    pub name: String,
    pub centroid: P3,
    pub area: f64,
    pub geom: FaceGeom,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PlaneChoice {
    Auto,
    Xy,
    Xz,
    Yz,
}

pub struct Input<'a> {
    pub positions: &'a [P3],
    pub triangles: &'a [[u32; 3]],
    pub faces: &'a [Face],
    pub plane: PlaneChoice,
    /// Cells along the longer in-plane side.
    pub resolution: usize,
    pub fixed: &'a str,
    pub load: &'a str,
    /// Total force in N, component-local axes.
    pub force: P3,
    pub e_mpa: f64,
    pub nu: f64,
}

/// How the peak stress was read.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PeakRead {
    /// The largest surface stress (no singular point, or the peak is away from them).
    Surface,
    /// Extrapolated to a point where a flat support meets a free edge, from the peaks beyond
    /// `r_mm` and `2 r_mm` of such points (hot-spot style): 2 P(r) - P(2r), r = 0.6 x the length of
    /// the flat support face in the plane (the section depth at a clamp; at least 2 cells).
    Extrapolated { r_mm: f64 },
}

pub struct Output {
    pub axes: [usize; 3], // in-plane a, in-plane b, thickness w
    pub thickness: f64,
    pub cell: f64,
    pub nx: usize,
    pub ny: usize,
    pub solid_cells: usize,
    pub fixed_nodes: usize,
    pub load_nodes: usize,
    /// The peak the verdict uses: the surface peak, or, where a flat support meets a free edge (a stress
    /// singularity), the value extrapolated to that point from the peaks beyond `r` and `2r`.
    pub max_vm: f64,
    pub max_vm_at: P3,
    /// How `max_vm` was read.
    pub peak_read: PeakRead,
    /// The surface peak at the singular points, left out because it grows with finer grids (None: no
    /// singular point, or it was not the peak).
    pub singular_peak: Option<f64>,
    pub p99_vm: f64,
    pub max_disp: f64,
    pub max_disp_at: P3,
    pub cg_iterations: usize,
    /// Why the CG stopped.
    pub stop: Stop,
    pub warnings: Vec<String>,
    pub picture: Vec<String>,
}

impl Output {
    pub fn converged(&self) -> bool {
        self.stop == Stop::Converged
    }
}

const AXIS: [&str; 3] = ["x", "y", "z"];

/// The share weight of a load node at `p`: on the ring of a hole (`(centre a, centre b, radius)`,
/// within `band`), cos of the angle between the node's direction from the centre and the force, 0 on the
/// far side; anywhere else 1.
fn bearing_weight(p: (f64, f64), holes: &[(f64, f64, f64)], force: (f64, f64), band: f64) -> f64 {
    let size = (force.0 * force.0 + force.1 * force.1).sqrt();
    for &(ca, cb, r) in holes {
        let d = ((p.0 - ca).powi(2) + (p.1 - cb).powi(2)).sqrt();
        if (d - r).abs() <= band && d > 0.0 && size > 0.0 {
            return (((p.0 - ca) * force.0 + (p.1 - cb) * force.1) / (d * size)).max(0.0);
        }
    }
    1.0
}

/// A body sampled on a square grid in its plane.
pub struct Raster {
    pub lo: P3,
    pub hi: P3,
    /// In-plane a, in-plane b, thickness w.
    pub axes: [usize; 3],
    pub thickness: f64,
    /// Cell size.
    pub h: f64,
    pub nx: usize,
    pub ny: usize,
    /// Share of each cell inside the body, grid order `i * ny + j`.
    pub frac: Vec<f64>,
    pub warnings: Vec<String>,
}

/// Samples the mesh on a square grid in its plane (across the thinnest direction unless chosen), at
/// mid-thickness, `resolution` cells along the longer side, each side rounded up to a multiple of 8.
/// `Err` when the grid would pass `max_cells` or the mesh is unusable.
pub fn rasterise(positions: &[P3], triangles: &[[u32; 3]], plane: PlaneChoice, resolution: usize, max_cells: usize) -> Result<Raster, String> {
    if positions.is_empty() || triangles.is_empty() {
        return Err("the body has no mesh".into());
    }
    let mut warnings = Vec::new();
    // Bounding box and axes.
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in positions {
        for k in 0..3 {
            let v = comp(p, k);
            if !v.is_finite() {
                return Err("the mesh has a non-finite point".into());
            }
            if let (Some(l), Some(h)) = (lo.get_mut(k), hi.get_mut(k)) {
                *l = l.min(v);
                *h = h.max(v);
            }
        }
    }
    let extent = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    let w = match plane {
        PlaneChoice::Xy => 2,
        PlaneChoice::Xz => 1,
        PlaneChoice::Yz => 0,
        PlaneChoice::Auto => (0..3).min_by(|i, j| comp(&extent, *i).total_cmp(&comp(&extent, *j))).unwrap_or(2),
    };
    let (a, b) = match w {
        0 => (1, 2),
        1 => (0, 2),
        _ => (0, 1),
    };
    let thickness = comp(&extent, w);
    let (la, lb) = (comp(&extent, a), comp(&extent, b));
    if !(thickness > 0.0 && la > 0.0 && lb > 0.0) {
        return Err("the body is flat or empty in some direction".into());
    }
    let h = la.max(lb) / resolution as f64;
    let round8 = |n: usize| n.max(8).div_ceil(8) * 8;
    let nx = round8((la / h - 1e-9).ceil() as usize);
    let ny = round8((lb / h - 1e-9).ceil() as usize);
    if nx.saturating_mul(ny) > max_cells {
        return Err("the grid would be too large; lower the resolution".into());
    }
    let (a0, b0) = (comp(&lo, a), comp(&lo, b));
    let wmid = comp(&lo, w) + 0.5 * thickness;

    // Rasterise: per cell, count mesh crossings above three heights (25%, 50%, 75% thickness).
    let levels = [comp(&lo, w) + 0.25 * thickness, wmid, comp(&lo, w) + 0.75 * thickness];
    let jitter = (h * 1.234_567e-4, h * 2.718_281e-4);
    let mut crossings = vec![[0u32; 3]; nx * ny];
    const SS: usize = 4;
    let (snx, sny) = (nx * SS, ny * SS);
    let mut sub = vec![0u8; snx * sny];
    for tri in triangles {
        let [Some(p), Some(q), Some(r)] = tri.map(|i| positions.get(i as usize)) else {
            return Err("the mesh has a triangle with a bad vertex index".into());
        };
        let (pa, pb, pw) = (comp(p, a), comp(p, b), comp(p, w));
        let (qa, qb, qw) = (comp(q, a), comp(q, b), comp(q, w));
        let (ra, rb, rw) = (comp(r, a), comp(r, b), comp(r, w));
        let det = (qa - pa) * (rb - pb) - (ra - pa) * (qb - pb);
        if det.abs() < 1e-12 * la * lb {
            continue; // parallel to the thickness: rays along it never cross it
        }
        let ia0 = (((pa.min(qa).min(ra) - a0) / h - 0.5).floor().max(0.0)) as usize;
        let ia1 = ((((pa.max(qa).max(ra) - a0) / h - 0.5).ceil().max(0.0)) as usize).min(nx.saturating_sub(1));
        let ib0 = (((pb.min(qb).min(rb) - b0) / h - 0.5).floor().max(0.0)) as usize;
        let ib1 = ((((pb.max(qb).max(rb) - b0) / h - 0.5).ceil().max(0.0)) as usize).min(ny.saturating_sub(1));
        // Sub-samples (SS x SS per cell): parity of the crossings above the mid-thickness level.
        {
            let (sa0, sa1) = (ia0 * SS, ((ia1 + 1) * SS).min(snx));
            let (sb0, sb1) = (ib0 * SS, ((ib1 + 1) * SS).min(sny));
            let sh = h / SS as f64;
            for si in sa0..sa1 {
                let ca = a0 + (si as f64 + 0.5) * sh + jitter.0;
                for sj in sb0..sb1 {
                    let cb = b0 + (sj as f64 + 0.5) * sh + jitter.1;
                    let s = ((ca - pa) * (rb - pb) - (ra - pa) * (cb - pb)) / det;
                    let t = ((qa - pa) * (cb - pb) - (ca - pa) * (qb - pb)) / det;
                    if s < 0.0 || t < 0.0 || s + t > 1.0 {
                        continue;
                    }
                    if pw + s * (qw - pw) + t * (rw - pw) > wmid {
                        if let Some(c) = sub.get_mut(si * sny + sj) {
                            *c ^= 1;
                        }
                    }
                }
            }
        }
        for i in ia0..=ia1 {
            for j in ib0..=ib1 {
                let ca = a0 + (i as f64 + 0.5) * h + jitter.0;
                let cb = b0 + (j as f64 + 0.5) * h + jitter.1;
                // Barycentric coordinates of the cell centre in the projected triangle.
                let s = ((ca - pa) * (rb - pb) - (ra - pa) * (cb - pb)) / det;
                let t = ((qa - pa) * (cb - pb) - (ca - pa) * (qb - pb)) / det;
                if s < 0.0 || t < 0.0 || s + t > 1.0 {
                    continue;
                }
                let hit = pw + s * (qw - pw) + t * (rw - pw);
                if let Some(c) = crossings.get_mut(i * ny + j) {
                    for (count, level) in c.iter_mut().zip(levels) {
                        if hit > level {
                            *count += 1;
                        }
                    }
                }
            }
        }
    }
    let mut frac = vec![0.0f64; nx * ny];
    for i in 0..nx {
        for j in 0..ny {
            let mut n = 0u32;
            for di in 0..SS {
                for dj in 0..SS {
                    n += u32::from(sub.get((i * SS + di) * sny + j * SS + dj).copied().unwrap_or(0));
                }
            }
            if let Some(f) = frac.get_mut(i * ny + j) {
                *f = f64::from(n) / (SS * SS) as f64;
            }
        }
    }
    let solid_cells = frac.iter().filter(|f| **f >= 0.5).count();
    let differ = crossings.iter().filter(|c| (c[0] % 2 == 1) != (c[1] % 2 == 1) || (c[2] % 2 == 1) != (c[1] % 2 == 1)).count();
    if differ as f64 > 0.02 * solid_cells as f64 {
        warnings.push(format!(
            "the outline changes through the thickness ({:.0}% of the cells differ between 25% and 75% depth): the part is not a flat plate of one thickness, so the result is approximate",
            100.0 * differ as f64 / solid_cells as f64
        ));
    }
    Ok(Raster { lo, hi, axes: [a, b, w], thickness, h, nx, ny, frac, warnings })
}

/// Runs the check. `Err` carries a message for the user.
pub fn check(input: &Input) -> Result<Output, String> {
    if !(input.e_mpa.is_finite() && input.e_mpa > 0.0) || !(input.nu.is_finite() && (0.0..0.5).contains(&input.nu)) {
        return Err("the material needs a Young's modulus and a Poisson ratio from 0 to 0.5".into());
    }
    if !(10..=400).contains(&input.resolution) {
        return Err("resolution: expected 10 to 400 cells".into());
    }
    if input.positions.is_empty() || input.triangles.is_empty() {
        return Err("the body has no mesh".into());
    }
    if input.force.iter().any(|f| !f.is_finite()) {
        return Err("force: expected finite numbers".into());
    }
    let Raster { lo, hi, axes: [a, b, w], thickness, h, nx, ny, frac, mut warnings } =
        rasterise(input.positions, input.triangles, input.plane, input.resolution, crate::topo2d::MAX_ELEMENTS)?;
    let (la, lb) = (comp(&hi, a) - comp(&lo, a), comp(&hi, b) - comp(&lo, b));
    if thickness > 0.5 * la.min(lb) {
        warnings.insert(
            0,
            format!(
                "the part is {thickness:.1} mm thick across {} but only {:.1} mm in its shorter side: it is not a thin plate, so a plane-stress result is rough",
                AXIS.get(w).unwrap_or(&"?"),
                la.min(lb)
            ),
        );
    }
    let (a0, b0) = (comp(&lo, a), comp(&lo, b));
    let wmid = comp(&lo, w) + 0.5 * thickness;
    // A cell counts as material when at least half of it is; nodes touch material when any part is.
    let solid: Vec<bool> = frac.iter().map(|f| *f >= 0.5).collect();
    let present: Vec<bool> = frac.iter().map(|f| *f > 0.0).collect();
    let solid_cells = solid.iter().filter(|s| **s).count();
    if solid_cells == 0 {
        return Err("no material found in the body's plane; check the plane choice and that the body is closed".into());
    }

    // Nodes that touch material.
    let nodes_y = ny + 1;
    let node_in_material = |i: usize, j: usize| {
        let cell = |ci: Option<usize>, cj: Option<usize>| match (ci, cj) {
            (Some(ci), Some(cj)) if ci < nx && cj < ny => present.get(ci * ny + cj).copied().unwrap_or(false),
            _ => false,
        };
        cell(Some(i), Some(j)) || cell(i.checked_sub(1), Some(j)) || cell(Some(i), j.checked_sub(1)) || cell(i.checked_sub(1), j.checked_sub(1))
    };
    let node_pos = |i: usize, j: usize| (a0 + i as f64 * h, b0 + j as f64 * h);

    let select = |spec: &str, what: &str| -> Result<Vec<usize>, String> {
        let faces = resolve_faces(spec, input.faces, w, &lo, &hi, h, what)?;
        let mut nodes = Vec::new();
        for face in &faces {
            let before = nodes.len();
            match &face.geom {
                FaceGeom::Plane { normal } => {
                    let (na, nb) = (comp(normal, a), comp(normal, b));
                    let len = (na * na + nb * nb).sqrt();
                    if len < 0.95 {
                        return Err(format!(
                            "{what}: face {} is a top or bottom face of the plate; pick a side face (its edge in the outline), a hole, or a side like -x",
                            face.name
                        ));
                    }
                    let (na, nb) = (na / len, nb / len);
                    let (ca, cb) = (comp(&face.centroid, a), comp(&face.centroid, b));
                    let d = na * ca + nb * cb;
                    let s0 = -nb * ca + na * cb;
                    let half = 0.5 * face.area / thickness;
                    for i in 0..=nx {
                        for j in 0..=ny {
                            let (pa, pb) = node_pos(i, j);
                            if (na * pa + nb * pb - d).abs() <= 0.6 * h && (-nb * pa + na * pb - s0).abs() <= half + 0.6 * h && node_in_material(i, j)
                            {
                                nodes.push(i * nodes_y + j);
                            }
                        }
                    }
                }
                FaceGeom::Cylinder { axis, origin, radius } => {
                    let norm = (axis.iter().map(|v| v * v).sum::<f64>()).sqrt();
                    if !(norm > 0.0 && (comp(axis, w) / norm).abs() > 0.95) {
                        return Err(format!("{what}: face {} is round but its axis does not run through the plate's thickness", face.name));
                    }
                    let (ca, cb) = (comp(origin, a), comp(origin, b));
                    // A fillet or half a split hole is only part of the circle: its arc follows from the area, and
                    // its centroid lies on the arc's middle direction. A whole bore (or no direction) keeps every angle.
                    let arc = face.area / (thickness * radius);
                    let (ma, mb) = (comp(&face.centroid, a) - ca, comp(&face.centroid, b) - cb);
                    let mid = (ma * ma + mb * mb).sqrt();
                    let cos_limit = if arc.is_finite() && arc < 0.95 * std::f64::consts::TAU && mid > 1e-6 * radius {
                        (arc / 2.0 + 0.75 * h / radius).min(std::f64::consts::PI).cos()
                    } else {
                        -1.0
                    };
                    for i in 0..=nx {
                        for j in 0..=ny {
                            let (pa, pb) = node_pos(i, j);
                            let dist = ((pa - ca).powi(2) + (pb - cb).powi(2)).sqrt();
                            let on_arc = cos_limit <= -1.0 || (dist > 0.0 && ((pa - ca) * ma + (pb - cb) * mb) / (dist * mid) >= cos_limit);
                            if (dist - radius).abs() <= 0.75 * h && on_arc && node_in_material(i, j) {
                                nodes.push(i * nodes_y + j);
                            }
                        }
                    }
                }
                FaceGeom::Other => return Err(format!("{what}: face {} is neither flat nor a cylinder; pick another face", face.name)),
            }
            if nodes.len() == before {
                return Err(format!("{what}: face {} touches no grid point at this resolution; raise the resolution", face.name));
            }
        }
        nodes.sort_unstable();
        nodes.dedup();
        Ok(nodes)
    };
    let fixed_nodes = select(input.fixed, "fixed")?;
    let load_nodes_all = select(input.load, "load")?;
    let fixed_set: std::collections::BTreeSet<usize> = fixed_nodes.iter().copied().collect();
    let load_nodes: Vec<usize> = load_nodes_all.iter().copied().filter(|n| !fixed_set.contains(n)).collect();
    if load_nodes.is_empty() {
        return Err("the load face lies entirely on the supports; nothing would move".into());
    }
    if load_nodes.len() < load_nodes_all.len() {
        warnings.push("part of the load face touches the supports; the load there goes straight into them".into());
    }
    let total = (input.force.iter().map(|f| f * f).sum::<f64>()).sqrt();
    if total == 0.0 {
        return Err("force: all components are zero".into());
    }
    let (fa, fb, fw) = (comp(&input.force, a), comp(&input.force, b), comp(&input.force, w));
    if fw.abs() > 0.01 * total {
        warnings.push(format!(
            "{:.1} N of the force points through the plate ({}); a plane-stress check ignores it (bending out of the plane is not covered)",
            fw,
            AXIS.get(w).unwrap_or(&"?")
        ));
    }
    if (fa * fa + fb * fb).sqrt() < 1e-9 * total {
        return Err("the force has no part in the plate's plane".into());
    }

    let ndof = 2 * (nx + 1) * nodes_y;
    let mut fixed = vec![false; ndof];
    for n in &fixed_nodes {
        for c in 0..2 {
            if let Some(slot) = fixed.get_mut(2 * n + c) {
                *slot = true;
            }
        }
    }
    // A pin in a hole only bears on the side the force pushes toward: those nodes get cos(angle to the
    // force) of it (the usual cosine bearing spread), the far side none. Other faces share it evenly.
    let holes: Vec<(f64, f64, f64)> = resolve_faces(input.load, input.faces, w, &lo, &hi, h, "load")?
        .iter()
        .filter_map(|f| match f.geom {
            FaceGeom::Cylinder { origin, radius, .. } => Some((comp(&origin, a), comp(&origin, b), radius)),
            _ => None,
        })
        .filter(|&(ca, cb, _)| {
            // a hole, not a boss: no material at the centre
            let (ci, cj) = (((ca - a0) / h).floor(), ((cb - b0) / h).floor());
            !(ci >= 0.0
                && cj >= 0.0
                && (ci as usize) < nx
                && (cj as usize) < ny
                && present.get(ci as usize * ny + cj as usize).copied().unwrap_or(false))
        })
        .collect();
    let mut weights: Vec<f64> = load_nodes.iter().map(|&n| bearing_weight(node_pos(n / nodes_y, n % nodes_y), &holes, (fa, fb), 0.75 * h)).collect();
    if weights.iter().sum::<f64>() <= 0.0 {
        weights = vec![1.0; load_nodes.len()];
    }
    let total_weight: f64 = weights.iter().sum();
    let mut load = vec![0.0; ndof];
    for (n, wt) in load_nodes.iter().zip(&weights) {
        let share = wt / total_weight;
        if let Some(slot) = load.get_mut(2 * n) {
            *slot += fa * share;
        }
        if let Some(slot) = load.get_mut(2 * n + 1) {
            *slot += fb * share;
        }
    }
    let et = input.e_mpa * thickness;
    // Each cell is as stiff as the share of it that is material, so a round edge is smooth, not stepped.
    let modulus: Vec<f64> = frac.iter().map(|f| et * f.max(1e-9)).collect();
    let system = System {
        nx,
        ny,
        nu: input.nu,
        modulus: &modulus,
        fixed,
        load: &load,
        solver: Solver::Multigrid,
        cg_tol: 1e-9,
        cg_max: 5000,
        coarse_budget: 0,
    };
    let analysis = solve(&system, None, &|| 0.0);
    if !analysis.converged() {
        warnings.push(format!("the solver did not fully converge ({}); the supports may leave the part free to move or turn", analysis.stop.name()));
    }
    let u = &analysis.u;

    // Stresses at cell centres.
    let c = input.e_mpa / (1.0 - input.nu * input.nu);
    let corners = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
    let mut vm = vec![f64::NAN; nx * ny];
    for i in 0..nx {
        for j in 0..ny {
            if !solid.get(i * ny + j).copied().unwrap_or(false) {
                continue;
            }
            let dofs = crate::mg2d::cell_dofs(ny, i, j);
            let ue = dofs.map(|d| u.get(d).copied().unwrap_or(0.0));
            let (mut ex, mut ey, mut gxy) = (0.0, 0.0, 0.0);
            for (n, (xi, eta)) in corners.iter().enumerate() {
                let (dx, dy) = (xi / (2.0 * h), eta / (2.0 * h));
                let ux = ue.get(2 * n).copied().unwrap_or(0.0);
                let uy = ue.get(2 * n + 1).copied().unwrap_or(0.0);
                ex += dx * ux;
                ey += dy * uy;
                gxy += dy * ux + dx * uy;
            }
            let sx = c * (ex + input.nu * ey);
            let sy = c * (ey + input.nu * ex);
            let txy = c * (1.0 - input.nu) / 2.0 * gxy;
            if let Some(slot) = vm.get_mut(i * ny + j) {
                *slot = (sx * sx - sx * sy + sy * sy + 3.0 * txy * txy).sqrt();
            }
        }
    }
    let to3 = |pa: f64, pb: f64| {
        let mut p = [0.0; 3];
        for (k, v) in [(a, pa), (b, pb), (w, wmid)] {
            if let Some(slot) = p.get_mut(k) {
                *slot = v;
            }
        }
        p
    };
    let all = |_: usize| true;
    let (surface_vm, surface_at) = surface_peak(&frac, &vm, nx, ny, 1, &all);
    let (surface_wide, _) = surface_peak(&frac, &vm, nx, ny, 2, &all);
    let mut max_vm = 0.0;
    let mut max_at = 0;
    for (k, v) in vm.iter().enumerate() {
        if v.is_finite() && *v > max_vm {
            max_vm = *v;
            max_at = k;
        }
    }
    let cell_max = max_vm;
    let mut max_point: Option<(f64, f64)> = None;
    if surface_vm > 0.0 {
        max_vm = surface_vm;
        max_at = surface_at;
    }
    // Where a held or loaded edge meets a free edge the stress is singular: its peak grows without end as
    // the cells shrink. Read the peak beyond a physical distance r from those points and beyond 2r, and
    // extrapolate linearly back to the point (as hot-spot methods do): exact for bending that grows
    // linearly toward a clamped root, and the same at every fine enough grid because r is in mm.
    // Singular points: held nodes of a flat support face on the surface, next to a free surface node.
    // A support on a hole (a pin) is left out: the concentration beside the hole is the real peak there.
    // Loads are left out too: a pin's bearing load fades out at the arc's ends, and a load spread over a
    // face is only weakly singular. Each point keeps the in-plane length of its face: the section depth
    // at a clamp, the scale over which the clamp disturbs the stress (Saint-Venant).
    let flat_supports: Vec<(f64, f64, f64, f64, f64, f64)> = resolve_faces(input.fixed, input.faces, w, &lo, &hi, h, "fixed")?
        .iter()
        .filter_map(|f| match f.geom {
            FaceGeom::Plane { normal } => {
                let (na, nb) = (comp(&normal, a), comp(&normal, b));
                let len = na.hypot(nb);
                (len >= 0.95).then(|| {
                    let (na, nb) = (na / len, nb / len);
                    let (ca, cb) = (comp(&f.centroid, a), comp(&f.centroid, b));
                    (na, nb, na * ca + nb * cb, -nb * ca + na * cb, 0.5 * f.area / thickness, f.area / thickness)
                })
            }
            _ => None,
        })
        .collect();
    let fixed_set: std::collections::BTreeSet<usize> = fixed_nodes.iter().copied().collect();
    let cell_solid = |ci: isize, cj: isize| {
        ci >= 0 && cj >= 0 && (ci as usize) < nx && (cj as usize) < ny && solid.get(ci as usize * ny + cj as usize).copied().unwrap_or(false)
    };
    let on_surface = |i: usize, j: usize| {
        let (i, j) = (i as isize, j as isize);
        node_in_material(i as usize, j as usize) && !(cell_solid(i, j) && cell_solid(i - 1, j) && cell_solid(i, j - 1) && cell_solid(i - 1, j - 1))
    };
    // (position, r): r = 0.6 x the face's in-plane length, at least 2 cells
    let mut singular: Vec<((f64, f64), f64)> = Vec::new();
    for &n in &fixed_set {
        let (i, j) = (n / nodes_y, n % nodes_y);
        if !on_surface(i, j) {
            continue;
        }
        let free_next = [(i.wrapping_sub(1), j), (i + 1, j), (i, j.wrapping_sub(1)), (i, j + 1)]
            .iter()
            .any(|&(p, q)| p <= nx && q <= ny && on_surface(p, q) && !fixed_set.contains(&(p * nodes_y + q)));
        if !free_next {
            continue;
        }
        let (pa, pb) = node_pos(i, j);
        let face_len = flat_supports
            .iter()
            .filter(|&&(na, nb, d, s0, half, _)| (na * pa + nb * pb - d).abs() <= 0.6 * h && (-nb * pa + na * pb - s0).abs() <= half + 0.6 * h)
            .map(|f| f.5)
            .fold(0.0, f64::max);
        if face_len > 0.0 {
            singular.push(((pa, pb), (0.6 * face_len).max(2.0 * h)));
        }
    }
    let mut peak_read = PeakRead::Surface;
    let mut singular_peak = None;
    if !singular.is_empty() && surface_vm > 0.0 {
        // r = 0.6 x the support face's length: between the 0.4 and 1.0 section depths of hot-spot practice;
        // on a clamped cantilever it reads within 1.5 % of beam theory at 120 to 400 cells (0.4 read 2.5 %
        // low, still inside the clamp's local disturbance)
        let r = singular.iter().map(|s| s.1).fold(0.0, f64::max);
        // cell k counts as `scale` x r away when it is that far from every singular point
        let beyond = |scale: f64, k: usize| {
            let (ca, cb) = (a0 + ((k / ny) as f64 + 0.5) * h, b0 + ((k % ny) as f64 + 0.5) * h);
            singular.iter().all(|((pa, pb), rs)| (ca - pa).hypot(cb - pb) >= scale * rs)
        };
        let (p1, p1_at) = surface_peak(&frac, &vm, nx, ny, 1, &|k| beyond(1.0, k));
        let (p2, _) = surface_peak(&frac, &vm, nx, ny, 1, &|k| beyond(2.0, k));
        if p1 > 0.0 {
            // never above the singular peak itself, never below what is read beyond r; with nothing beyond
            // 2r (a short part) there is no second point to extrapolate from: the peak beyond r stands
            let at_point = if p2 > 0.0 { (2.0 * p1 - p2).min(surface_vm).max(p1) } else { p1 };
            if p2 <= 0.0 {
                warnings.push(format!(
                    "the part is too short beside the singular points (where a support or the load meets a free edge) to extrapolate the peak to them: it is read {r:.1} mm away from them, so it may be low"
                ));
            }
            if surface_vm > at_point * (1.0 + 1e-9) {
                singular_peak = Some(surface_vm);
            }
            max_vm = at_point;
            if at_point > p1 * (1.0 + 1e-9) {
                peak_read = PeakRead::Extrapolated { r_mm: r };
                // the point it was extrapolated to: the singular point nearest the peak beyond r
                let (ca, cb) = (a0 + ((p1_at / ny) as f64 + 0.5) * h, b0 + ((p1_at % ny) as f64 + 0.5) * h);
                if let Some(&((pa, pb), _)) = singular.iter().min_by(|x, y| (x.0.0 - ca).hypot(x.0.1 - cb).total_cmp(&(y.0.0 - ca).hypot(y.0.1 - cb)))
                {
                    max_at = usize::MAX;
                    max_point = Some((pa, pb));
                }
            } else {
                max_at = p1_at;
            }
        } else {
            warnings.push("every cell lies close to where a support or the load meets a free edge, where the peak grows with finer grids: the peak shown is that singular value".into());
        }
    }
    let mut sorted: Vec<f64> = vm.iter().copied().filter(|v| v.is_finite()).collect();
    sorted.sort_by(f64::total_cmp);
    let p99 = sorted.get(((sorted.len() as f64 * 0.99) as usize).min(sorted.len().saturating_sub(1))).copied().unwrap_or(0.0);
    let max_vm_at = match max_point {
        Some((pa, pb)) => to3(pa, pb),
        None => {
            let (mi, mj) = (max_at / ny.max(1), max_at % ny.max(1));
            to3(a0 + (mi as f64 + 0.5) * h, b0 + (mj as f64 + 0.5) * h)
        }
    };

    let mut max_disp = 0.0;
    let mut max_disp_node = 0;
    for i in 0..=nx {
        for j in 0..=ny {
            if !node_in_material(i, j) {
                continue;
            }
            let n = i * nodes_y + j;
            let d = (u.get(2 * n).copied().unwrap_or(0.0).powi(2) + u.get(2 * n + 1).copied().unwrap_or(0.0).powi(2)).sqrt();
            if d > max_disp {
                max_disp = d;
                max_disp_node = n;
            }
        }
    }
    let (di, dj) = (max_disp_node / nodes_y, max_disp_node % nodes_y);
    let (dpa, dpb) = node_pos(di, dj);
    if !max_disp.is_finite() || max_disp > 0.2 * la.max(lb) {
        warnings
            .push("the part moves very far: check that the supports hold it (a single point or a part not connected to them lets it swing)".into());
    }
    if surface_vm > 0.0 && (surface_vm - surface_wide) > 0.04 * surface_vm {
        warnings.push(format!(
            "the stress changes quickly over the few cells next to the peak (a small hole or round edge for this grid): the peak of {surface_vm:.1} MPa is probably low, by more than {:.0}%; raise the resolution",
            100.0 * (surface_vm - surface_wide) / surface_vm
        ));
    }
    if max_vm > 1.5 * p99 && sorted.len() >= 100 {
        warnings.push(
            "the peak stress sits in a few cells only. At a round hole or fillet it is the stress at the surface and settles with finer grids; at a sharp inside corner or the edge of a support or load it keeps growing with them: round the corner, or judge by the 99th percentile"
                .into(),
        );
    }

    Ok(Output {
        axes: [a, b, w],
        thickness,
        cell: h,
        nx,
        ny,
        solid_cells,
        fixed_nodes: fixed_nodes.len(),
        load_nodes: load_nodes.len(),
        max_vm,
        max_vm_at,
        peak_read,
        singular_peak,
        p99_vm: p99,
        max_disp,
        max_disp_at: to3(dpa, dpb),
        cg_iterations: analysis.cg_iterations,
        stop: analysis.stop,
        warnings,
        picture: heat_picture(&vm, nx, ny, cell_max, 60),
    })
}

/// Area (in cells) of the square [-r, r]^2 on the side `p . n <= d` of a line.
fn clipped_area(n: (f64, f64), d: f64, r: f64) -> f64 {
    // Polygon clipping of the square against the half plane (Sutherland-Hodgman, one edge).
    let pts = [(-r, -r), (r, -r), (r, r), (-r, r)];
    let side = |p: (f64, f64)| p.0 * n.0 + p.1 * n.1 - d;
    let mut poly: Vec<(f64, f64)> = Vec::with_capacity(6);
    for (p, q) in pts.iter().zip(pts.iter().cycle().skip(1)) {
        let (sp, sq) = (side(*p), side(*q));
        if sp <= 0.0 {
            poly.push(*p);
        }
        if (sp <= 0.0) != (sq <= 0.0) {
            let t = sp / (sp - sq);
            poly.push((p.0 + t * (q.0 - p.0), p.1 + t * (q.1 - p.1)));
        }
    }
    let mut area = 0.0;
    for (p, q) in poly.iter().zip(poly.iter().cycle().skip(1)) {
        area += p.0 * q.1 - q.0 * p.1;
    }
    0.5 * area.abs()
}

/// The stress at the surface of the part, not at the centre of the nearest cell: the stress
/// changes fast next to a hole or a fillet (about 20 MPa per mm for a 5 mm hole), so a cell
/// centre 0 to 0.3 mm inside the surface reads several MPa low, and by a different amount for
/// every grid. For every full cell near an edge: a plane is fitted to the stress of the full cells
/// of its (2r+1)^2 patch, the surface is placed from the share of material in the patch (a straight
/// edge of that area, along the gradient of the share), and the plane is read there.
/// Returns (peak, cell index of the peak); cells away from edges count with their own value.
fn surface_peak(frac: &[f64], vm: &[f64], nx: usize, ny: usize, r: isize, keep: &dyn Fn(usize) -> bool) -> (f64, usize) {
    let at = |i: isize, j: isize| -> (f64, f64) {
        if i < 0 || j < 0 || i >= nx as isize || j >= ny as isize {
            return (0.0, f64::NAN);
        }
        let k = i as usize * ny + j as usize;
        (frac.get(k).copied().unwrap_or(0.0), vm.get(k).copied().unwrap_or(f64::NAN))
    };
    let (mut best, mut best_at) = (0.0, 0);
    let half = r as f64 + 0.5;
    let full_area = (2.0 * half) * (2.0 * half);
    for i in 0..nx as isize {
        for j in 0..ny as isize {
            let (f0, v0) = at(i, j);
            if f0 < 0.999 || !v0.is_finite() || !keep(i as usize * ny + j as usize) {
                continue;
            }
            let mut value = v0;
            let (mut area, mut gx, mut gy) = (0.0, 0.0, 0.0);
            for di in -r..=r {
                for dj in -r..=r {
                    let f = at(i + di, j + dj).0;
                    area += f;
                    gx += di as f64 * f;
                    gy += dj as f64 * f;
                }
            }
            if area < full_area - 1e-9 {
                let glen = (gx * gx + gy * gy).sqrt();
                if glen > 1e-6 {
                    let n = (-gx / glen, -gy / glen); // out of the material
                    let (mut lo_d, mut hi_d) = (-half * 1.5, half * 1.5);
                    for _ in 0..40 {
                        let mid = 0.5 * (lo_d + hi_d);
                        if clipped_area(n, mid, half) < area {
                            lo_d = mid;
                        } else {
                            hi_d = mid;
                        }
                    }
                    let d = 0.5 * (lo_d + hi_d); // distance from the cell centre to the surface, in cells
                    // Least-squares plane through the full cells of the patch: v = a + b x + c y.
                    let (mut s1, mut sx, mut sy, mut sxx, mut sxy, mut syy) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
                    let (mut sv, mut sxv, mut syv) = (0.0, 0.0, 0.0);
                    for di in -r..=r {
                        for dj in -r..=r {
                            let (f, v) = at(i + di, j + dj);
                            if f < 0.999 || !v.is_finite() {
                                continue;
                            }
                            let (x, y) = (di as f64, dj as f64);
                            s1 += 1.0;
                            sx += x;
                            sy += y;
                            sxx += x * x;
                            sxy += x * y;
                            syy += y * y;
                            sv += v;
                            sxv += x * v;
                            syv += y * v;
                        }
                    }
                    // Solve the 3x3 normal equations by Cramer's rule.
                    let det = s1 * (sxx * syy - sxy * sxy) - sx * (sx * syy - sxy * sy) + sy * (sx * sxy - sxx * sy);
                    if s1 >= 4.0 && det.abs() > 1e-9 && (0.0..=2.0 * half).contains(&d) {
                        let a = (sv * (sxx * syy - sxy * sxy) - sx * (sxv * syy - sxy * syv) + sy * (sxv * sxy - sxx * syv)) / det;
                        let b = (s1 * (sxv * syy - sxy * syv) - sv * (sx * syy - sxy * sy) + sy * (sx * syv - sxv * sy)) / det;
                        let c = (s1 * (sxx * syv - sxv * sxy) - sx * (sx * syv - sxv * sy) + sv * (sx * sxy - sxx * sy)) / det;
                        let extrapolated = a + (b * n.0 + c * n.1) * d;
                        if extrapolated.is_finite() {
                            value = extrapolated.max(v0);
                        }
                    }
                }
            }
            if value > best {
                best = value;
                best_at = i as usize * ny + j as usize;
            }
        }
    }
    (best, best_at)
}

/// The faces a selector names: comma-separated face names, face numbers, or sides (+x, -y, ...).
fn resolve_faces<'f>(spec: &str, faces: &'f [Face], w: usize, lo: &P3, hi: &P3, h: f64, what: &str) -> Result<Vec<&'f Face>, String> {
    let mut out: Vec<&Face> = Vec::new();
    let parts: Vec<&str> = spec.split(',').map(str::trim).filter(|s| !s.is_empty()).collect();
    if parts.is_empty() {
        return Err(format!("{what}: name a face (as model.faces lists it, e.g. F1:-x), its number, or a side such as -x"));
    }
    if parts.len() > 32 {
        return Err(format!("{what}: at most 32 faces"));
    }
    for part in parts {
        let side = match part.as_bytes() {
            [sign @ (b'+' | b'-'), axis @ (b'x' | b'y' | b'z' | b'X' | b'Y' | b'Z')] => {
                Some((*sign == b'+', (axis.to_ascii_lowercase() - b'x') as usize))
            }
            _ => None,
        };
        if let Some((plus, k)) = side {
            if k == w {
                return Err(format!("{what}: {part} is the plate's top or bottom; pick a side of the outline"));
            }
            let target = if plus { comp(hi, k) } else { comp(lo, k) };
            let sign = if plus { 1.0 } else { -1.0 };
            let found: Vec<&Face> = faces
                .iter()
                .filter(|f| match &f.geom {
                    FaceGeom::Plane { normal } => comp(normal, k) * sign > 0.99 && (comp(&f.centroid, k) - target).abs() <= 0.5 * h,
                    _ => false,
                })
                .collect();
            if found.is_empty() {
                return Err(format!("{what}: no flat face on the {part} side of the part"));
            }
            out.extend(found);
            continue;
        }
        let found = if let Ok(index) = part.parse::<usize>() {
            faces.iter().find(|f| f.index == index)
        } else {
            faces.iter().find(|f| f.name.eq_ignore_ascii_case(part))
        };
        match found {
            Some(f) => out.push(f),
            None => return Err(format!("{what}: no face {:?} on this body (model.faces lists them)", part.chars().take(64).collect::<String>())),
        }
    }
    Ok(out)
}

/// Text heat map: one character per block of cells (the block's highest stress), top row first.
fn heat_picture(vm: &[f64], nx: usize, ny: usize, max: f64, max_cols: usize) -> Vec<String> {
    let shades = ['.', ':', '-', '=', '+', '*', '#', '%', '@'];
    let step = nx.div_ceil(max_cols.max(1)).max(1);
    let ystep = 2 * step;
    let mut rows = Vec::new();
    let mut j = ny;
    while j > 0 {
        let j0 = j.saturating_sub(ystep);
        let mut line = String::new();
        let mut i = 0;
        while i < nx {
            let mut best: Option<f64> = None;
            for x in i..(i + step).min(nx) {
                for y in j0..j {
                    if let Some(v) = vm.get(x * ny + y).filter(|v| v.is_finite()) {
                        best = Some(best.map_or(*v, |b: f64| b.max(*v)));
                    }
                }
            }
            line.push(match best {
                None => ' ',
                Some(v) => {
                    let k = if max > 0.0 { ((v / max) * (shades.len() - 1) as f64).round() as usize } else { 0 };
                    shades.get(k.min(shades.len() - 1)).copied().unwrap_or('.')
                }
            });
            i += step;
        }
        rows.push(line.trim_end().to_string());
        j = j0;
    }
    while rows.last().is_some_and(String::is_empty) {
        rows.pop();
    }
    let first = rows.iter().position(|r| !r.is_empty()).unwrap_or(rows.len());
    rows.split_off(first)
}

/// A closed box mesh and its six faces, for tests and examples.
pub fn box_mesh(size: P3) -> (Vec<P3>, Vec<[u32; 3]>, Vec<Face>) {
    let [x, y, z] = size;
    let p = vec![[0.0, 0.0, 0.0], [x, 0.0, 0.0], [x, y, 0.0], [0.0, y, 0.0], [0.0, 0.0, z], [x, 0.0, z], [x, y, z], [0.0, y, z]];
    let t = vec![
        [0, 2, 1],
        [0, 3, 2], // bottom
        [4, 5, 6],
        [4, 6, 7], // top
        [0, 1, 5],
        [0, 5, 4], // -y
        [3, 7, 6],
        [3, 6, 2], // +y
        [0, 4, 7],
        [0, 7, 3], // -x
        [1, 2, 6],
        [1, 6, 5], // +x
    ];
    let face = |index: usize, name: &str, centroid: P3, area: f64, normal: P3| Face {
        index,
        name: name.into(),
        centroid,
        area,
        geom: FaceGeom::Plane { normal },
    };
    let faces = vec![
        face(0, "F1:+z", [x / 2.0, y / 2.0, z], x * y, [0.0, 0.0, 1.0]),
        face(1, "F1:-z", [x / 2.0, y / 2.0, 0.0], x * y, [0.0, 0.0, -1.0]),
        face(2, "F1:-y", [x / 2.0, 0.0, z / 2.0], x * z, [0.0, -1.0, 0.0]),
        face(3, "F1:+y", [x / 2.0, y, z / 2.0], x * z, [0.0, 1.0, 0.0]),
        face(4, "F1:-x", [0.0, y / 2.0, z / 2.0], y * z, [-1.0, 0.0, 0.0]),
        face(5, "F1:+x", [x, y / 2.0, z / 2.0], y * z, [1.0, 0.0, 0.0]),
    ];
    (p, t, faces)
}

/// A closed plate (size x, y, thickness z, corner at the origin) with one round hole through its
/// thickness, for tests and examples. Only the top and bottom faces matter for the grid check; the
/// side walls are left out of the mesh (they are parallel to the thickness and never sampled).
pub fn plate_with_hole_mesh(size: P3, centre: [f64; 2], radius: f64, segments: usize) -> (Vec<P3>, Vec<[u32; 3]>) {
    let [x, y, z] = size;
    let n = segments.max(8);
    // Outer boundary points along the same rays as the hole points, plus the four corners.
    let ray_hit = |ang: f64| -> [f64; 2] {
        let (dx, dy) = (ang.cos(), ang.sin());
        let mut t = f64::INFINITY;
        if dx > 1e-12 {
            t = t.min((x - centre[0]) / dx);
        } else if dx < -1e-12 {
            t = t.min(-centre[0] / dx);
        }
        if dy > 1e-12 {
            t = t.min((y - centre[1]) / dy);
        } else if dy < -1e-12 {
            t = t.min(-centre[1] / dy);
        }
        [centre[0] + t * dx, centre[1] + t * dy]
    };
    let mut angles: Vec<f64> = (0..n).map(|k| std::f64::consts::TAU * (k as f64 + 0.37) / n as f64).collect();
    for corner in [[x, y], [0.0, y], [0.0, 0.0], [x, 0.0]] {
        let mut a = (corner[1] - centre[1]).atan2(corner[0] - centre[0]);
        if a < 0.0 {
            a += std::f64::consts::TAU;
        }
        angles.push(a);
    }
    angles.sort_by(f64::total_cmp);
    // One ring of inner (hole) and outer points per angle; every ring step becomes two triangles.
    let m = angles.len();
    let mut pos = Vec::new();
    for zz in [0.0, z] {
        for a in &angles {
            pos.push([centre[0] + radius * a.cos(), centre[1] + radius * a.sin(), zz]);
        }
        for a in &angles {
            let o = ray_hit(*a);
            pos.push([o[0], o[1], zz]);
        }
    }
    let mut tri = Vec::new();
    for layer in 0..2usize {
        let base = layer * 2 * m;
        for k in 0..m {
            let k2 = (k + 1) % m;
            let (i0, i1, o0, o1) = ((base + k) as u32, (base + k2) as u32, (base + m + k) as u32, (base + m + k2) as u32);
            if layer == 0 {
                tri.push([i0, o1, o0]);
                tri.push([i0, i1, o1]);
            } else {
                tri.push([i0, o0, o1]);
                tri.push([i0, o1, i1]);
            }
        }
    }
    (pos, tri)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bar_input<'a>(mesh: &'a (Vec<P3>, Vec<[u32; 3]>, Vec<Face>), resolution: usize, force: P3) -> Input<'a> {
        Input {
            positions: &mesh.0,
            triangles: &mesh.1,
            faces: &mesh.2,
            plane: PlaneChoice::Auto,
            resolution,
            fixed: "-x",
            load: "+x",
            force,
            e_mpa: 68_900.0,
            nu: 0.33,
        }
    }

    /// Cantilever 100 x 10 mm, 5 mm thick, aluminium, 100 N down at the free end.
    /// Beam theory: bending stress at the root 6 F L / (t h^2) = 120 MPa; tip deflection
    /// F L^3 / (3 E I) + F L / (k G A) = 1.171 mm.
    #[test]
    fn cantilever_matches_beam_theory() {
        let mesh = box_mesh([100.0, 10.0, 5.0]);
        let out = check(&bar_input(&mesh, 200, [0.0, -100.0, 0.0])).unwrap();
        assert_eq!(out.axes, [0, 1, 2]);
        assert!((out.thickness - 5.0).abs() < 1e-12);
        assert!(out.converged());
        let (e, nu, l, h, t, f) = (68_900.0, 0.33, 100.0, 10.0, 5.0, 100.0);
        let i = t * h * h * h / 12.0;
        let g = e / (2.0 * (1.0 + nu));
        let tip = f * l * l * l / (3.0 * e * i) + f * l / (5.0 / 6.0 * g * h * t);
        let ratio_d = out.max_disp / tip;
        assert!((0.95..=1.02).contains(&ratio_d), "tip {} vs {tip}", out.max_disp);
        // The 99th percentile sits in the root's outer fibres, away from the corner peak.
        let sigma = 6.0 * f * l / (t * h * h);
        let ratio_s = out.p99_vm / sigma;
        assert!((0.85..=1.1).contains(&ratio_s), "p99 {} vs {sigma}", out.p99_vm);
        assert!(out.max_vm_at[0] < 5.0, "peak should be at the fixed end: {:?}", out.max_vm_at);
        assert_eq!(out.solid_cells, 200 * 20);
    }

    /// The corners of a clamped edge are a stress singularity: the raw surface peak there grows with every
    /// finer grid (about 118.6, 125.5, 138 MPa at 120, 240, 400 cells). The peak the verdict uses is
    /// extrapolated to the clamp from 0.6 and 1.2 section depths away, so it settles, at beam theory's
    /// 120 MPa within 1.5 %, and the singular value is only reported.
    #[test]
    fn a_clamped_edge_peak_settles_at_beam_theory() {
        let mesh = box_mesh([100.0, 10.0, 5.0]);
        let mut peaks = Vec::new();
        for res in [120, 240, 400] {
            let out = check(&bar_input(&mesh, res, [0.0, -100.0, 0.0])).unwrap();
            assert_eq!(out.peak_read, PeakRead::Extrapolated { r_mm: 6.0 }, "{res}");
            assert!((out.max_vm / 120.0 - 1.0).abs() < 0.015, "{res}: peak {} MPa", out.max_vm);
            assert!(out.max_vm_at[0] < 1e-9, "{res}: read at the clamp, not {:?}", out.max_vm_at);
            peaks.push((out.max_vm, out.singular_peak.unwrap_or(0.0)));
        }
        let (lo, hi) = peaks.iter().fold((f64::MAX, f64::MIN), |(l, h), p| (l.min(p.0), h.max(p.0)));
        assert!(hi - lo < 0.01 * hi, "the peak moves with the grid: {peaks:?}");
        assert!(peaks[2].1 > peaks[1].1 && peaks[1].1 > peaks[0].1, "the singular value should grow: {peaks:?}");
    }

    /// Plate 120 x 40 x 5 with a 10 mm hole, 3000 N pull: net stress 20 MPa, Peterson's Kt on the net
    /// section for d/w = 0.25 is 2.42, so the stress at the hole's side is about 48.4 MPa. The peak at a
    /// round edge must not jump by several MPa when the hole moves a fraction of a cell on the grid.
    #[test]
    fn hole_peak_is_stable_and_near_theory() {
        let (_, _, faces) = box_mesh([120.0, 40.0, 5.0]);
        let mut peaks = Vec::new();
        for shift in [0.0, 0.07, 0.13, 0.21] {
            let (pos, tri) = plate_with_hole_mesh([120.0, 40.0, 5.0], [60.0 + shift, 20.0 + 0.6 * shift], 5.0, 96);
            let input = Input {
                positions: &pos,
                triangles: &tri,
                faces: &faces,
                plane: PlaneChoice::Auto,
                resolution: 300,
                fixed: "-x",
                load: "+x",
                force: [3000.0, 0.0, 0.0],
                e_mpa: 68_900.0,
                nu: 0.33,
            };
            let out = check(&input).unwrap();
            assert!(out.converged());
            assert!((out.p99_vm - 22.0).abs() < 1.5, "p99 {}", out.p99_vm);
            assert!(
                (out.max_vm_at[1] - 20.0).abs() > 3.0 && (out.max_vm_at[0] - 60.0).abs() < 3.0,
                "peak should be at the hole's side: {:?}",
                out.max_vm_at
            );
            peaks.push(out.max_vm);
        }
        let (lo, hi) = peaks.iter().fold((f64::MAX, f64::MIN), |(l, h), v| (l.min(*v), h.max(*v)));
        assert!(lo > 0.90 * 48.4 && hi < 1.04 * 48.4, "peaks {peaks:?}");
        assert!(hi - lo < 0.06 * hi, "peak jumps with the hole position: {peaks:?}");
    }

    #[test]
    fn a_pin_bears_on_the_side_it_pushes_toward() {
        let holes = [(0.0, 0.0, 5.0)];
        let w = |x: f64, y: f64| bearing_weight((x, y), &holes, (3000.0, 0.0), 0.5);
        assert!((w(5.0, 0.0) - 1.0).abs() < 1e-12);
        assert_eq!(w(-5.0, 0.0), 0.0);
        assert!(w(0.0, 5.0).abs() < 1e-12);
        assert!((w(3.0, 4.0) - 0.6).abs() < 1e-12);
        assert_eq!(w(50.0, 0.0), 1.0, "a node off the ring keeps an even share");
        // a lug pulled by its pin: the peak sits in the ligament past the hole, not behind it
        let (pos, tri) = plate_with_hole_mesh([120.0, 40.0, 5.0], [95.0, 20.0], 5.0, 96);
        let (_, _, mut faces) = box_mesh([120.0, 40.0, 5.0]);
        faces.push(Face {
            index: 9,
            name: "F7:pin".into(),
            centroid: [95.0, 20.0, 2.5],
            area: std::f64::consts::TAU * 5.0 * 5.0,
            geom: FaceGeom::Cylinder { axis: [0.0, 0.0, 1.0], origin: [95.0, 20.0, 0.0], radius: 5.0 },
        });
        let input = Input {
            positions: &pos,
            triangles: &tri,
            faces: &faces,
            plane: PlaneChoice::Auto,
            resolution: 240,
            fixed: "-x",
            load: "F7:pin",
            force: [3000.0, 0.0, 0.0],
            e_mpa: 68_900.0,
            nu: 0.33,
        };
        let out = check(&input).unwrap();
        assert!(out.converged());
        assert!(out.max_vm_at[0] > 88.0, "peak at {:?}", out.max_vm_at);
        // net section 3000 N / (30 mm x 5 mm) = 20 MPa; a pin-loaded lug peaks several times that
        // (103.6 MPa here; spreading the load over the whole ring gave 40.0 MPa)
        assert!(out.max_vm > 3.0 * 20.0, "peak {} MPa", out.max_vm);
    }

    #[test]
    fn coarse_grid_at_a_hole_warns_that_the_peak_is_low() {
        let (_, _, faces) = box_mesh([120.0, 40.0, 5.0]);
        let (pos, tri) = plate_with_hole_mesh([120.0, 40.0, 5.0], [60.0, 20.0], 5.0, 96);
        let run = |resolution| {
            let input = Input {
                positions: &pos,
                triangles: &tri,
                faces: &faces,
                plane: PlaneChoice::Auto,
                resolution,
                fixed: "-x",
                load: "+x",
                force: [3000.0, 0.0, 0.0],
                e_mpa: 68_900.0,
                nu: 0.33,
            };
            check(&input).unwrap()
        };
        let coarse = run(100);
        assert!(coarse.warnings.iter().any(|w| w.contains("probably low")), "{:?}", coarse.warnings);
        let fine = run(400);
        assert!(!fine.warnings.iter().any(|w| w.contains("probably low")), "{:?}", fine.warnings);
        assert!(fine.max_vm > coarse.max_vm);
    }

    /// A straight edge on a cell boundary must not be moved or sharpened by the surface reading.
    #[test]
    fn surface_peak_leaves_flat_fields_alone() {
        let (nx, ny) = (12, 10);
        let frac = vec![1.0; nx * ny];
        let vm = vec![7.0; nx * ny];
        let (peak, _) = surface_peak(&frac, &vm, nx, ny, 1, &|_| true);
        assert!((peak - 7.0).abs() < 1e-9);
        // A half-covered edge column with a stress rising 2 MPa per cell towards the edge: the surface
        // sits 0.5 cell beyond the last full column, so the reading is 1 MPa above that column.
        let mut frac = vec![1.0; nx * ny];
        let mut vm = vec![0.0; nx * ny];
        for i in 0..nx {
            for j in 0..ny {
                vm[i * ny + j] = 10.0 + 2.0 * i as f64;
                if i == nx - 1 {
                    frac[i * ny + j] = 0.0;
                }
            }
        }
        let (peak, _) = surface_peak(&frac, &vm, nx, ny, 1, &|_| true);
        // Last full column i = nx-2 has vm 10 + 2 (nx-2) = 30; its surface is 0.5 cell on: 31.
        assert!((peak - 31.0).abs() < 0.3, "peak {peak}");
    }

    #[test]
    fn plane_is_the_thinnest_direction() {
        let mesh = box_mesh([100.0, 4.0, 20.0]);
        let mut input = bar_input(&mesh, 100, [0.0, 0.0, -50.0]);
        input.fixed = "-x";
        input.load = "+x";
        let out = check(&input).unwrap();
        assert_eq!(out.axes, [0, 2, 1]);
    }

    #[test]
    fn out_of_plane_force_is_warned_about() {
        let mesh = box_mesh([100.0, 10.0, 5.0]);
        let out = check(&bar_input(&mesh, 100, [0.0, -100.0, 30.0])).unwrap();
        assert!(out.warnings.iter().any(|w| w.contains("through the plate")));
    }

    #[test]
    fn bad_selections_are_explained() {
        let mesh = box_mesh([100.0, 10.0, 5.0]);
        for (fixed, load, needle) in [
            ("+z", "+x", "top or bottom"),
            ("F1:+z", "+x", "top or bottom"),
            ("nope", "+x", "no face"),
            ("", "+x", "name a face"),
            ("-x", "-x", "entirely on the supports"),
        ] {
            let mut input = bar_input(&mesh, 100, [0.0, -100.0, 0.0]);
            input.fixed = fixed;
            input.load = load;
            let err = check(&input).err().unwrap();
            assert!(err.contains(needle), "{fixed}/{load}: {err}");
        }
        let mut input = bar_input(&mesh, 100, [0.0, 0.0, 0.0]);
        input.load = "+x";
        assert!(check(&input).is_err());
    }

    #[test]
    fn faces_by_number_and_name_work() {
        let mesh = box_mesh([100.0, 10.0, 5.0]);
        let mut input = bar_input(&mesh, 100, [0.0, -100.0, 0.0]);
        input.fixed = "4";
        input.load = "f1:+X";
        assert!(check(&input).is_ok());
    }

    #[test]
    fn hole_support_selects_a_ring_of_nodes() {
        let mut mesh = box_mesh([100.0, 30.0, 5.0]);
        // A cylinder face at (15, 15), radius 3. The mesh has no hole, so the ring lies in the
        // material: enough to check the selection.
        mesh.2.push(Face {
            index: 9,
            name: "F2:bore:side:0".into(),
            centroid: [15.0, 15.0, 2.5],
            area: 94.0,
            geom: FaceGeom::Cylinder { axis: [0.0, 0.0, 1.0], origin: [15.0, 15.0, -200.0], radius: 3.0 },
        });
        let mut input = bar_input(&mesh, 100, [0.0, -100.0, 0.0]);
        input.fixed = "F2:bore:side:0";
        let out = check(&input).unwrap();
        assert!(out.fixed_nodes >= 8, "{}", out.fixed_nodes);
        assert!(out.converged());
    }

    #[test]
    fn part_of_a_circle_selects_only_its_arc() {
        let ring = |area: f64, centroid: P3| {
            let mut mesh = box_mesh([100.0, 30.0, 5.0]);
            mesh.2.push(Face {
                index: 9,
                name: "F2:round".into(),
                centroid,
                area,
                geom: FaceGeom::Cylinder { axis: [0.0, 0.0, 1.0], origin: [15.0, 15.0, -200.0], radius: 3.0 },
            });
            let mut input = bar_input(&mesh, 100, [0.0, -100.0, 0.0]);
            input.fixed = "F2:round";
            check(&input).unwrap().fixed_nodes
        };
        let full = ring(std::f64::consts::TAU * 3.0 * 5.0, [15.0, 15.0, 2.5]);
        // a quarter circle facing +x: centroid r sin(a)/a out from the axis, a = pi/4
        let quarter =
            ring(std::f64::consts::FRAC_PI_2 * 3.0 * 5.0, [15.0 + 3.0 * std::f64::consts::FRAC_1_SQRT_2 / std::f64::consts::FRAC_PI_4, 15.0, 2.5]);
        assert!(quarter >= 2 && 2 * quarter < full, "quarter {quarter}, full {full}");
    }

    #[test]
    fn hostile_inputs_never_panic() {
        let mesh = box_mesh([100.0, 10.0, 5.0]);
        let bad_tri = vec![[0u32, 1, 99]];
        let nan_pos = vec![[f64::NAN, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let mut inputs = Vec::new();
        let base = bar_input(&mesh, 100, [0.0, -100.0, 0.0]);
        inputs.push(Input { triangles: &bad_tri, ..bar_input(&mesh, 100, [0.0, -1.0, 0.0]) });
        inputs.push(Input { positions: &nan_pos, triangles: &bad_tri, ..bar_input(&mesh, 100, [0.0, -1.0, 0.0]) });
        inputs.push(Input { resolution: 0, ..bar_input(&mesh, 100, [0.0, -1.0, 0.0]) });
        inputs.push(Input { e_mpa: f64::NAN, ..bar_input(&mesh, 100, [0.0, -1.0, 0.0]) });
        inputs.push(Input { force: [f64::INFINITY, 0.0, 0.0], ..bar_input(&mesh, 100, [0.0, -1.0, 0.0]) });
        inputs.push(Input { positions: &[], ..bar_input(&mesh, 100, [0.0, -1.0, 0.0]) });
        for input in &inputs {
            assert!(check(input).is_err());
        }
        assert!(check(&base).is_ok());
    }
}
