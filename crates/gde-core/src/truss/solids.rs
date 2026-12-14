//! A truss design as round bars and ball joints that join cleanly into one body.

use super::Design;

/// One bar or joint of a bar bracket, mm.
#[derive(Clone, Debug, PartialEq)]
pub enum Solid {
    /// Bar `bar` as a cylinder from `base` along `axis`, `length` long (the axis length).
    Bar { bar: usize, base: [f64; 3], axis: [f64; 3], length: f64, diameter: f64 },
    /// The ball at node `node`.
    Ball { node: usize, centre: [f64; 3], diameter: f64 },
}

/// The bars and joints of `d` as solids that join cleanly: bar ends on the plate (`plate_t` thick, along
/// x) run into the plate, bars to the tip run into the pad (a cube `pad` wide), so no end face sits flat on
/// a face, and each free node gets a ball 1.2 times its thickest bar (a ball exactly as thick
/// touches the bar all round, which kernels refuse).
pub fn solids(d: &Design, plate_t: f64, pad: f64) -> Vec<Solid> {
    let node = |i: usize| d.nodes.get(i).copied().unwrap_or([0.0; 3]);
    let held = |i: usize| d.held.get(i).copied().unwrap_or(false);
    let along = |p: [f64; 3], u: [f64; 3], s: f64| [p[0] + u[0] * s, p[1] + u[1] * s, p[2] + u[2] * s];
    let mut out = Vec::new();
    for (i, b) in d.bars.iter().enumerate() {
        let (mut a, mut z) = (node(b.a), node(b.b));
        let l = b.length.max(1e-9);
        let u = [(z[0] - a[0]) / l, (z[1] - a[1]) / l, (z[2] - a[2]) / l];
        let side = (1.0 - u[0] * u[0]).max(0.0).sqrt();
        let ux = u[0].abs().max(0.05);
        // into the plate: half its thickness deep (x), never out of its back face
        let into_plate = (0.5 * plate_t / ux).min(0.9 * plate_t / ux);
        // into the pad: half its size deep, the end staying inside its sides
        let into_pad = (0.5 * pad / ux).min(if side > 1e-9 { 0.4 * pad / side } else { f64::INFINITY });
        if held(b.a) {
            a = along(a, u, -into_plate);
        }
        if held(b.b) {
            z = along(z, u, into_plate);
        }
        if b.b == d.tip {
            z = along(z, u, into_pad);
        }
        if b.a == d.tip {
            a = along(a, u, -into_pad);
        }
        let axis = [z[0] - a[0], z[1] - a[1], z[2] - a[2]];
        let length = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
        out.push(Solid::Bar { bar: i, base: a, axis, length, diameter: b.d });
    }
    let mut thickest = vec![0.0f64; d.nodes.len()];
    for b in &d.bars {
        for n in [b.a, b.b] {
            if let Some(j) = thickest.get_mut(n) {
                *j = j.max(b.d);
            }
        }
    }
    for (k, (n, dj)) in d.nodes.iter().zip(&thickest).enumerate() {
        if *dj > 0.0 && !held(k) && k != d.tip {
            out.push(Solid::Ball { node: k, centre: *n, diameter: 1.2 * dj });
        }
    }
    out
}
