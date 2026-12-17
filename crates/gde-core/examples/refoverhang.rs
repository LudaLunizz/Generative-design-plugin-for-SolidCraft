//! Black-box outcomes of gde_core::overhang for the clean-room referee: public API only.
//! cargo run --release --example refoverhang > reference_overhang.json
use gde_core::overhang::{Build, Kind, Overhang};

fn rho_at(e: usize, scale: f64, off: f64) -> f64 {
    off + scale * (0.5 + 0.5 * (1.3 * e as f64 + 0.7).sin())
}
fn g_at(e: usize) -> f64 {
    -(0.1 + (0.9 * e as f64).cos().powi(2))
}
fn kinds(count: usize, void: &[usize], passive: &[usize]) -> Vec<Kind> {
    (0..count)
        .map(|e| {
            if void.contains(&e) {
                Kind::Void
            } else if passive.contains(&e) {
                Kind::Passive
            } else {
                Kind::Free
            }
        })
        .collect()
}
fn arr(v: &[f64]) -> String {
    format!("[{}]", v.iter().map(|x| format!("{x:e}")).collect::<Vec<_>>().join(","))
}

#[allow(clippy::too_many_arguments)]
fn case(
    name: &str,
    n: [usize; 3],
    axis: usize,
    reverse: bool,
    plate: Option<Build>,
    void: &[usize],
    passive: &[usize],
    scale: f64,
    off: f64,
    rho_override: Option<Vec<f64>>,
) -> String {
    let count = n[0] * n[1] * n[2];
    let kind = kinds(count, void, passive);
    let am = match plate {
        Some(b) => Overhang::new(n[0], n[1], b, kind),
        None => Overhang::new_3d(n, axis, reverse, kind),
    };
    let rho: Vec<f64> = rho_override.unwrap_or_else(|| (0..count).map(|e| rho_at(e, scale, off)).collect());
    let g: Vec<f64> = (0..count).map(g_at).collect();
    let t = am.forward(&rho);
    let gx = am.backward(&rho, &t, &g);
    let solid: Vec<bool> = rho.iter().map(|&r| r > 0.5).collect();
    format!("\"{name}\":{{\"t\":{},\"grad\":{},\"unsupported\":{}}}", arr(&t), arr(&gx), am.unsupported(&solid))
}

fn main() {
    let mut out = Vec::new();
    for (b, s) in [(Build::Up, "up"), (Build::Down, "down"), (Build::Left, "left"), (Build::Right, "right")] {
        out.push(case(&format!("plate_7x6_{s}"), [7, 6, 1], 0, false, Some(b), &[20], &[27], 0.7, 0.25, None));
        out.push(case(&format!("plate_7x6_{s}_low"), [7, 6, 1], 0, false, Some(b), &[], &[], 0.02, 0.0, None));
    }
    for (axis, rev) in [(0, false), (0, true), (1, false), (1, true), (2, false), (2, true)] {
        out.push(case(&format!("box_4x5x3_a{axis}_{}", if rev { "rev" } else { "fwd" }), [4, 5, 3], axis, rev, None, &[17], &[31], 0.7, 0.25, None));
    }
    out.push(case("box_6x5x7_a2_fwd_wide", [6, 5, 7], 2, false, None, &[40, 41], &[100, 150], 1.0, 0.0, None));
    out.push(case("box_5x4x6_a1_rev_low", [5, 4, 6], 1, true, None, &[], &[], 0.03, 0.0, None));
    out.push(case("plate_60x20_up", [60, 20, 1], 0, false, Some(Build::Up), &[], &[], 1.0, 0.0, None));
    // binary stair: column i is solid up to row 1 + 2 i... in the old test shape (nx 10, ny 6, step 2)
    let (nx, ny) = (10, 6);
    let mut stair = vec![0.0; nx * ny];
    for j in 0..ny {
        for i in 0..=(1 + 2 * j).min(nx - 1) {
            if let Some(c) = stair.get_mut(i * ny + j) {
                *c = 1.0;
            }
        }
    }
    for (b, s) in [(Build::Up, "up"), (Build::Down, "down"), (Build::Left, "left"), (Build::Right, "right")] {
        out.push(case(&format!("stair_10x6_{s}"), [10, 6, 1], 0, false, Some(b), &[], &[], 1.0, 0.0, Some(stair.clone())));
    }
    println!("{{{}}}", out.join(",\n"));
}
