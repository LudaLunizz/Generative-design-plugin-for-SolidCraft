//! Stress pictures: a mesh coloured by the stress in the material under it, as PLY and as rendered
//! views with a labelled colour bar, also moved by the solved displacements.

#![allow(clippy::indexing_slicing)] // point, triangle and cell indices come from the mesh and the grid

use crate::linalg::v3::{cross, dot, sub};
use crate::stress3d::{Analysis, Grid, heat, png};

/// The stress at a surface point: the mean of the material cells around it (the nearest one further in if
/// none touches it); 0 if there is no material near.
fn stress_at(g: &Grid, vm: &[f64], p: [f64; 3]) -> f64 {
    let f = [0, 1, 2].map(|a| (p[a] - g.origin[a]) / g.h);
    let pick = |base: [i64; 3], span: i64| {
        let mut v = Vec::new();
        for q in 0..span.pow(3) {
            let ijk = [base[0] + q / (span * span), base[1] + (q / span) % span, base[2] + q % span];
            if (0..3).all(|a| ijk[a] >= 0 && (ijk[a] as usize) < g.n[a]) {
                let s = vm[g.cell_index(ijk[0] as usize, ijk[1] as usize, ijk[2] as usize)];
                if s.is_finite() {
                    v.push(s);
                }
            }
        }
        (!v.is_empty()).then(|| v.iter().sum::<f64>() / v.len() as f64)
    };
    pick(f.map(|v| (v - 0.5).floor() as i64), 2).or_else(|| pick(f.map(|v| v.floor() as i64 - 1), 3)).unwrap_or(0.0)
}

/// Binary PLY with a colour per point (Blender: Import PLY, then show the "Col" colour attribute).
fn ply(pos: &[[f64; 3]], tri: &[[u32; 3]], rgb: &[[u8; 3]]) -> Vec<u8> {
    let mut out = format!("ply\nformat binary_little_endian 1.0\nelement vertex {}\nproperty float x\nproperty float y\nproperty float z\nproperty uchar red\nproperty uchar green\nproperty uchar blue\nelement face {}\nproperty list uchar int vertex_indices\nend_header\n", pos.len(), tri.len()).into_bytes();
    for (p, c) in pos.iter().zip(rgb) {
        for v in p {
            out.extend((*v as f32).to_le_bytes());
        }
        out.extend(c);
    }
    for t in tri {
        out.push(3);
        for v in t {
            out.extend(v.to_le_bytes());
        }
    }
    out
}

/// 3x5 pixel glyphs (rows top to bottom, bit 4 = left) for the colour bar labels.
fn glyph(c: char) -> [u8; 5] {
    match c {
        '0' => [7, 5, 5, 5, 7],
        '1' => [2, 6, 2, 2, 7],
        '2' => [7, 1, 7, 4, 7],
        '3' => [7, 1, 7, 1, 7],
        '4' => [5, 5, 7, 1, 1],
        '5' => [7, 4, 7, 1, 7],
        '6' => [7, 4, 7, 5, 7],
        '7' => [7, 1, 1, 1, 1],
        '8' => [7, 5, 7, 5, 7],
        '9' => [7, 5, 7, 1, 7],
        '.' => [0, 0, 0, 0, 2],
        'M' => [5, 7, 7, 5, 5],
        'P' => [7, 5, 7, 4, 4],
        'a' => [0, 3, 5, 5, 3],
        _ => [0; 5],
    }
}

/// Writes `s` in white with its top-left corner at (x, y), each glyph pixel `k` x `k`; clipped to the image.
fn text(img: &mut [u8], w: usize, x: usize, y: usize, s: &str, k: usize) {
    for (n, c) in s.chars().enumerate() {
        for (row, bits) in glyph(c).iter().enumerate() {
            for col in 0..3 {
                if bits >> (2 - col) & 1 == 1 {
                    for (dx, dy) in (0..k).flat_map(|dx| (0..k).map(move |dy| (dx, dy))) {
                        let (px, py) = (x + n * 4 * k + col * k + dx, y + row * k + dy);
                        if px < w
                            && let Some(p) = img.get_mut(3 * (py * w + px)..3 * (py * w + px) + 3)
                        {
                            p.copy_from_slice(&[255; 3]);
                        }
                    }
                }
            }
        }
    }
}

/// A picture of the coloured mesh looking along `look` (orthographic, lit from the eye, z-buffered), with the
/// colour scale (blue = 0, red = `max` MPa) along the bottom, labelled in MPa.
fn render(pos: &[[f64; 3]], tri: &[[u32; 3]], rgb: &[[u8; 3]], look: [f64; 3], w: usize, h: usize, max: f64) -> Vec<u8> {
    let unit = |v: [f64; 3]| {
        let l = dot(v, v).sqrt();
        v.map(|x| x / l)
    };
    let f = unit(look);
    let right = unit(cross(f, if f[2].abs() > 0.99 { [0.0, 1.0, 0.0] } else { [0.0, 0.0, 1.0] }));
    let up = cross(right, f);
    let s: Vec<[f64; 3]> = pos.iter().map(|p| [dot(*p, right), dot(*p, up), dot(*p, f)]).collect();
    let (bar, m) = (16usize, 20.0);
    let lo = [0, 1].map(|a| s.iter().map(|v| v[a]).fold(f64::INFINITY, f64::min));
    let hi = [0, 1].map(|a| s.iter().map(|v| v[a]).fold(f64::NEG_INFINITY, f64::max));
    let scale = ((w as f64 - 2.0 * m) / (hi[0] - lo[0])).min((h as f64 - 3.0 * m - bar as f64) / (hi[1] - lo[1]));
    let px = |v: [f64; 3]| [m + (v[0] - lo[0]) * scale, h as f64 - 2.0 * m - bar as f64 - (v[1] - lo[1]) * scale, v[2]];
    let mut img = vec![16u8; w * h * 3];
    let mut depth = vec![f64::INFINITY; w * h];
    for t in tri {
        let ix = t.map(|i| i as usize);
        let [a, b, c] = ix.map(|i| px(s[i]));
        let shade = 0.3 + 0.7 * dot(unit(cross(sub(pos[ix[1]], pos[ix[0]]), sub(pos[ix[2]], pos[ix[0]]))), f).abs();
        let area = (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]);
        if !shade.is_finite() || area.abs() < 1e-12 {
            continue;
        }
        let x0 = a[0].min(b[0]).min(c[0]).floor().max(0.0) as usize;
        let x1 = (a[0].max(b[0]).max(c[0]).ceil() as usize).min(w - 1);
        let y0 = a[1].min(b[1]).min(c[1]).floor().max(0.0) as usize;
        let y1 = (a[1].max(b[1]).max(c[1]).ceil() as usize).min(h - 1);
        for y in y0..=y1 {
            for x in x0..=x1 {
                let (qx, qy) = (x as f64 + 0.5, y as f64 + 0.5);
                let wb = ((qx - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (qy - a[1])) / area;
                let wc = ((b[0] - a[0]) * (qy - a[1]) - (qx - a[0]) * (b[1] - a[1])) / area;
                let wa = 1.0 - wb - wc;
                if wa < 0.0 || wb < 0.0 || wc < 0.0 {
                    continue;
                }
                let z = wa * a[2] + wb * b[2] + wc * c[2];
                if z >= depth[y * w + x] {
                    continue;
                }
                depth[y * w + x] = z;
                for k in 0..3 {
                    let col = wa * f64::from(rgb[ix[0]][k]) + wb * f64::from(rgb[ix[1]][k]) + wc * f64::from(rgb[ix[2]][k]);
                    img[3 * (y * w + x) + k] = (col * shade).round().clamp(0.0, 255.0) as u8;
                }
            }
        }
    }
    for y in h - m as usize - bar..h - m as usize {
        for x in m as usize..w - m as usize {
            let c = heat((x as f64 - m) / (w as f64 - 2.0 * m));
            img[3 * (y * w + x)..3 * (y * w + x) + 3].copy_from_slice(&c);
        }
    }
    // 5 labels under the bar (0, 1/4 .. max); the last one says the unit and stays inside the picture
    let k = 3;
    for i in 0..=4 {
        let v = max * f64::from(i) / 4.0;
        let label = if i == 4 { format!("{v:.1} MPa") } else { format!("{v:.1}") };
        let width = label.chars().count() * 4 * k;
        let centre = m + f64::from(i) / 4.0 * (w as f64 - 2.0 * m);
        let x = (centre - 0.5 * width as f64).clamp(0.0, (w - width) as f64) as usize;
        text(&mut img, w, x, h - m as usize + 4, &label, k);
    }
    img
}

/// Nodes that touch material (a node of any cell with a stress); the others carry no movement.
fn material_nodes(g: &Grid, vm: &[f64]) -> Vec<bool> {
    let mut on = vec![false; g.nodes()];
    for c in (0..g.cells()).filter(|c| vm[*c].is_finite()) {
        let [i, j, k] = g.cell_ijk(c);
        for q in 0..8 {
            on[g.node_index(i + q / 4, j + (q / 2) % 2, k + q % 2)] = true;
        }
    }
    on
}

/// The movement at p: trilinear over the 8 nodes of its cell, counting only nodes that touch material
/// (a point on the surface is not pulled towards the zero of the empty nodes next to it).
fn disp_at(g: &Grid, u: &[f64], on: &[bool], p: [f64; 3]) -> [f64; 3] {
    let f = [0, 1, 2].map(|a| ((p[a] - g.origin[a]) / g.h).clamp(0.0, g.n[a] as f64));
    let c = [0, 1, 2].map(|a| (f[a].floor() as usize).min(g.n[a] - 1));
    let (mut acc, mut wsum) = ([0.0; 3], 0.0);
    for q in 0..8 {
        let d = [q / 4, (q / 2) % 2, q % 2];
        let n = g.node_index(c[0] + d[0], c[1] + d[1], c[2] + d[2]);
        if on[n] {
            let w: f64 = (0..3)
                .map(|a| {
                    let t = f[a] - c[a] as f64;
                    if d[a] == 1 { t } else { 1.0 - t }
                })
                .product();
            for a in 0..3 {
                acc[a] += w * u[3 * n + a];
            }
            wsum += w;
        }
    }
    if wsum > 1e-12 { acc.map(|v| v / wsum) } else { [0.0; 3] }
}

/// The largest of 1, 2, 5 x 10^n that is not above x (a magnification that reads well).
fn round_down_125(x: f64) -> f64 {
    let e = 10f64.powf(x.log10().floor());
    [5.0, 2.0, 1.0].into_iter().map(|m| m * e).find(|v| *v <= x * (1.0 + 1e-9)).unwrap_or(e)
}
/// The stress pictures of one solve, all on one scale: blue = 0, red = `max` MPa and above, the same for every
/// case and view, so pictures compare directly. Per case: CASE-stress.ply, CASE-stress-{iso,side,top}.png and
/// CASE-deformed-{iso,side,top}.png, the shape moved `deform` times (0 = a round factor that makes the largest
/// movement of all cases about 8 % of the part; the same for every case) with the unloaded shape in grey
/// behind. Each file goes to `save(name, bytes)`. Returns the factor used and the largest movement (mm).
pub fn stress_pictures(
    pos: &[[f64; 3]],
    tri: &[[u32; 3]],
    g: &Grid,
    an: &Analysis,
    max: f64,
    deform: f64,
    save: &mut dyn FnMut(&str, &[u8]) -> Result<(), String>,
) -> Result<(f64, f64), String> {
    let views = [("iso", [-1.0, 0.7, -0.6]), ("side", [0.0, 1.0, 0.0]), ("top", [0.0, 0.0, -1.0])];
    let lo = [0, 1, 2].map(|a| pos.iter().map(|p| p[a]).fold(f64::INFINITY, f64::min));
    let hi = [0, 1, 2].map(|a| pos.iter().map(|p| p[a]).fold(f64::NEG_INFINITY, f64::max));
    let size = (0..3).map(|a| hi[a] - lo[a]).fold(0.0, f64::max);
    let most = an.cases.iter().map(|c| c.max_disp).fold(0.0, f64::max);
    let k = if deform > 0.0 {
        deform
    } else if most > 0.0 {
        round_down_125(0.08 * size / most)
    } else {
        1.0
    };
    let on = an.cases.first().map(|c| material_nodes(g, &c.vm)).unwrap_or_default();
    for c in &an.cases {
        let rgb: Vec<[u8; 3]> = pos.iter().map(|p| heat(stress_at(g, &c.vm, *p) / max)).collect();
        save(&format!("{}-stress.ply", c.name), &ply(pos, tri, &rgb))?;
        let moved: Vec<[f64; 3]> = pos
            .iter()
            .map(|p| {
                let d = disp_at(g, &c.u, &on, *p);
                [0, 1, 2].map(|a| p[a] + k * d[a])
            })
            .collect();
        for (view, look) in views {
            save(&format!("{}-stress-{view}.png", c.name), &png(1200, 900, &render(pos, tri, &rgb, look, 1200, 900, max)))?;
            // unloaded shape pushed straight back along the line of sight: same place on the picture, always behind
            let l = dot(look, look).sqrt();
            let back = 10.0 * size;
            let both: Vec<[f64; 3]> = moved.iter().copied().chain(pos.iter().map(|p| [0, 1, 2].map(|a| p[a] + back * look[a] / l))).collect();
            let n = pos.len() as u32;
            let tris: Vec<[u32; 3]> = tri.iter().copied().chain(tri.iter().map(|t| t.map(|i| i + n))).collect();
            let cols: Vec<[u8; 3]> = rgb.iter().copied().chain(std::iter::repeat_n([90, 90, 90], pos.len())).collect();
            save(&format!("{}-deformed-{view}.png", c.name), &png(1200, 900, &render(&both, &tris, &cols, look, 1200, 900, max)))?;
        }
    }
    Ok((k, most))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn colour_bar_is_labelled_inside_the_picture() {
        let white = |img: &[u8]| img.chunks(3).filter(|p| p == &[255, 255, 255]).count();
        let mut img = vec![0u8; 40 * 20 * 3];
        text(&mut img, 40, 0, 0, "8", 2);
        assert_eq!(white(&img), 13 * 4, "an 8 has 13 glyph pixels, each 2x2");
        let (w, h) = (300, 200);
        let pos = [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [0.0, 10.0, 0.0]];
        let img = render(&pos, &[[0, 1, 2]], &[[0, 0, 0]; 3], [0.0, 0.0, -1.0], w, h, 12.5);
        let below_bar = &img[3 * w * (h - 16)..];
        assert!(white(below_bar) > 0, "labels under the bar");
        let column = |x: usize| (h - 16..h).any(|y| img[3 * (y * w + x)..3 * (y * w + x) + 3] == [255; 3]);
        assert!((0..20).any(column) && (w - 20..w).any(column), "0 at the left end, 12.5 MPa at the right end, both inside");
    }

    #[test]
    fn movement_follows_the_material_nodes_only() {
        // two cells along x: the first has material and moves 1 mm down at every node, the second is empty
        let g = Grid { origin: [0.0; 3], h: 2.0, n: [2, 1, 1] };
        let vm = [5.0, f64::NAN];
        let on = material_nodes(&g, &vm);
        assert_eq!(on.iter().filter(|o| **o).count(), 8, "the empty cell adds no nodes");
        let mut u = vec![0.0; 3 * g.nodes()];
        for n in (0..g.nodes()).filter(|n| on[*n]) {
            u[3 * n + 2] = -1.0;
        }
        assert_eq!(disp_at(&g, &u, &on, [1.0, 1.0, 1.0]), [0.0, 0.0, -1.0], "inside the material");
        // on the shared face and just past it: the empty nodes must not pull the surface back towards 0
        assert_eq!(disp_at(&g, &u, &on, [2.0, 0.5, 1.5]), [0.0, 0.0, -1.0]);
        assert_eq!(disp_at(&g, &u, &on, [2.4, 1.0, 1.0]), [0.0, 0.0, -1.0]);
        assert_eq!(disp_at(&g, &u, &on, [9.0, 1.0, 1.0]), [0.0; 3], "far outside, no material nodes");
        assert_eq!([round_down_125(7.3), round_down_125(20.0), round_down_125(0.13), round_down_125(1.0)], [5.0, 20.0, 0.1, 1.0]);
    }
}
