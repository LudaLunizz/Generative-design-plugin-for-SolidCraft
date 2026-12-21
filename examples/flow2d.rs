#![allow(clippy::indexing_slicing)] // dev example: node and cell indices come from the grid sizes above
//! A 2D oil channel with a plate standing in it: Stokes–Brinkman flow, pressure loss and a speed map.
//!   cargo run --release --example flow2d
use gde_core::flow2d::{self, Port, Problem, Settings, Side};
use gde_core::topo2d::ascii;

fn main() {
    // Oil (μ 0.1 Pa·s, ρ 900 kg/m³) at 1 mm/s through a channel 16 mm high and 64 mm long; a 4 mm thick plate
    // stands 10 mm up from the floor at mid-length. Units mm, mm/s, Pa·s, so pressures come out in Pa.
    let (nx, ny, h) = (128, 32, 0.5);
    let (mu, rho, mean) = (0.1, 900.0, 1.0);
    let (height, length) = (ny as f64 * h, nx as f64 * h);
    let plate = |ex: usize, ey: usize| (60..68).contains(&ex) && ey < 20;
    let blocked = 1e4 * mu / (h * h);
    let alpha = (0..nx).flat_map(|ex| (0..ny).map(move |ey| if plate(ex, ey) { blocked } else { 0.0 })).collect();
    let port = |side| Port { side, start: 0, cells: ny };
    let problem = Problem {
        nx,
        ny,
        h,
        mu,
        alpha,
        inlet: port(Side::Left),
        inlet_speed: flow2d::parabolic(ny, mean),
        outlet: port(Side::Right),
        settings: Settings::default(),
    };
    let reynolds = rho * (mean / 1e3) * (height / 1e3) / mu;
    println!("grid {nx} x {ny}, cell {h} mm, Re {reynolds:.3} (Stokes flow needs Re well below 1)");
    let started = std::time::Instant::now();
    let flow = match flow2d::solve(&problem) {
        Ok(f) => f,
        Err(e) => {
            println!("refused: {e}");
            std::process::exit(1);
        }
    };
    println!("{} after {} pressure steps, {} CG steps, {} ms", flow.stop.name(), flow.outer, flow.cg_iterations, started.elapsed().as_millis());
    println!("flow in {:.4} mm²/s, out {:.4} mm²/s (per mm depth)", flow.inflow, flow.outflow);
    let open = 12.0 * mu * mean * length / (height * height);
    println!("pressure loss {:.4} Pa (inlet cells {:.4} Pa; open channel 12 μ U L / H² = {open:.4} Pa)", flow.pressure_drop, flow.inlet_pressure);
    // speed per cell: mean of its 4 corners, scaled to the fastest
    let speed = |n: usize| flow.velocity[2 * n].hypot(flow.velocity[2 * n + 1]);
    let cells: Vec<f64> = (0..nx)
        .flat_map(|ex| (0..ny).map(move |ey| ex * (ny + 1) + ey))
        .map(|n0| (speed(n0) + speed(n0 + 1) + speed(n0 + ny + 1) + speed(n0 + ny + 2)) / 4.0)
        .collect();
    let top = cells.iter().copied().fold(f64::MIN_POSITIVE, f64::max);
    println!("speed, darker = faster (max {top:.3} mm/s):");
    for line in ascii(&cells.iter().map(|s| s / top).collect::<Vec<_>>(), nx, ny, 64) {
        println!("|{line}|");
    }
}
