//! Fluid topology optimisation in 2D (Borrvall and Petersson, 2003): which cells of a design area to leave
//! open so that steady flow from the inlet to the outlet loses the least power, with at most a given share
//! of the area open.
//!
//! Each design cell holds γ in [0, 1] (1 fluid, 0 solid) and the inverse permeability
//! α(γ) = α_max q (1 − γ) / (q + γ): small q makes part-open cells nearly as tight as solid ones, which
//! pushes the design to 0 or 1. The flow is [`flow2d`](crate::flow2d)'s Stokes–Brinkman model and
//! [`Mma`] moves the design. The objective is flow2d's [`power`]: it is the solve's own saddle point value,
//! so its gradient comes from the solved flow with no adjoint solve. Stokes flow (no inertia) needs no
//! filter: Borrvall and Petersson show this problem has a solution as it stands.
//!
//! Each design's flow starts from the previous one's ([`solve_from`](crate::flow2d::solve_from)).

// design vectors are as long as the design cell list, grid vectors nx * ny (Problem::check)
#![allow(clippy::indexing_slicing)]

use crate::flow2d::{self, Flow, Problem, power};
use crate::linalg::Stop;
use crate::mma::{Constraints, Mma, Terms};

/// Optimiser settings.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Settings {
    /// Largest open share of the design cells, in (0, 1].
    pub volume: f64,
    /// α of a solid design cell. Borrvall and Petersson use 2.5 μ / (0.01 L)² for a domain L wide; it must
    /// stay well below 1e4 μ / h², where flow2d's steps grow again.
    pub alpha_max: f64,
    /// Shape of α(γ): Borrvall and Petersson use 0.1 (0.01 for a first, smoother pass).
    pub q: f64,
    pub max_iterations: usize,
    /// Stop when no design value moves more than this in one step.
    pub min_change: f64,
    /// MMA's move limit, the largest change of γ per step.
    pub move_limit: f64,
}

/// The optimised design and its flow.
#[derive(Clone, Debug)]
pub struct Outcome {
    /// γ per cell, grid order: 1 open, 0 solid (also the given solid cells).
    pub design: Vec<f64>,
    /// The flow through the final design.
    pub flow: Flow,
    /// flow2d's [`power`] Φ of each design tried, the last one the final design's.
    pub history: Vec<f64>,
    /// Largest design change of the last step.
    pub change: f64,
}

/// α(γ) and its derivative.
pub fn alpha(gamma: f64, alpha_max: f64, q: f64) -> (f64, f64) {
    let d = q + gamma;
    (alpha_max * q * (1.0 - gamma) / d, -alpha_max * q * (1.0 + q) / (d * d))
}

/// Optimise the design cells of `base`: every cell with finite α (its value is ignored); cells with α = ∞ stay
/// solid. Starts from γ = `volume` everywhere.
pub fn optimise(base: &Problem, s: &Settings) -> Result<Outcome, String> {
    base.check()?;
    if !(s.volume > 0.0 && s.volume <= 1.0) {
        return Err("the open share must lie in (0, 1]".into());
    }
    if !(s.alpha_max > 0.0 && s.alpha_max.is_finite() && s.q > 0.0 && s.q.is_finite()) {
        return Err("α_max and q must be positive numbers".into());
    }
    if !(s.max_iterations >= 1 && s.min_change >= 0.0 && s.move_limit > 0.0 && s.move_limit <= 1.0) {
        return Err("give at least 1 iteration, a change of 0 or more and a move limit in (0, 1]".into());
    }
    let cells: Vec<usize> = (0..base.alpha.len()).filter(|&e| base.alpha[e].is_finite()).collect();
    if cells.is_empty() {
        return Err("there are no design cells (every cell is solid)".into());
    }
    let n = cells.len();
    let mut x = vec![s.volume; n];
    let mut mma = Mma::new(n, 1, s.move_limit);
    let (lo, hi) = (vec![0.0; n], vec![1.0; n]);
    let volume_gradient = vec![vec![1.0 / (n as f64 * s.volume); n]];
    let mut problem = base.clone();
    let mut history = Vec::new();
    let mut change = f64::INFINITY;
    let mut last: Option<Flow> = None;
    loop {
        for (&e, &g) in cells.iter().zip(&x) {
            problem.alpha[e] = alpha(g, s.alpha_max, s.q).0;
        }
        let flow = flow2d::solve_from(&problem, last.as_ref())?;
        if flow.stop != Stop::Converged {
            return Err(format!("the flow solve stopped unconverged ({:?}) at design {}", flow.stop, history.len() + 1));
        }
        let (phi, dphi) = power(&problem, &flow);
        history.push(phi);
        if history.len() == s.max_iterations || change < s.min_change {
            let mut design = vec![0.0; base.alpha.len()];
            for (&e, &g) in cells.iter().zip(&x) {
                design[e] = g;
            }
            return Ok(Outcome { design, flow, history, change });
        }
        last = Some(flow);
        // scaled by the first design's Φ so MMA sees numbers near 1
        let df0: Vec<f64> = cells.iter().zip(&x).map(|(&e, &g)| dphi[e] * alpha(g, s.alpha_max, s.q).1 / history[0]).collect();
        let volume = [x.iter().sum::<f64>() / (n as f64 * s.volume) - 1.0];
        change = mma.update(
            &mut x,
            &lo,
            &hi,
            &df0,
            &Constraints { values: &volume, gradients: &volume_gradient },
            &Terms { a0: 1.0, a: &[0.0], c: &[1000.0], d: &[1.0] },
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::flow2d::{Port, Settings as FlowSettings, Side, parabolic};

    fn square(n: usize, inlet: Port, outlet: Port) -> Problem {
        Problem {
            nx: n,
            ny: n,
            h: 1.0 / n as f64,
            mu: 1.0,
            alpha: vec![0.0; n * n],
            inlet,
            inlet_speed: parabolic(inlet.cells, 1.0),
            outlet,
            settings: FlowSettings { tol: 1e-8, max_iterations: 5_000 },
        }
    }

    const SETTINGS: Settings = Settings { volume: 0.5, alpha_max: 2.5e4, q: 0.1, max_iterations: 100, min_change: 0.01, move_limit: 0.2 };

    /// The design as text, top row first: '#' solid, '.' open, '+' between.
    fn picture(design: &[f64], nx: usize, ny: usize) -> String {
        (0..ny)
            .rev()
            .map(|ey| {
                (0..nx)
                    .map(|ex| design[ex * ny + ey])
                    .map(|g| {
                        if g < 0.1 {
                            '#'
                        } else if g > 0.9 {
                            '.'
                        } else {
                            '+'
                        }
                    })
                    .collect::<String>()
                    + "\n"
            })
            .collect()
    }

    #[test]
    fn alpha_derivative_matches_finite_differences() {
        for g in [0.0, 0.3, 0.9] {
            let d = (alpha(g + 1e-6, 2.5e4, 0.1).0 - alpha(g - 1e-6, 2.5e4, 0.1).0) / 2e-6;
            assert!((d / alpha(g, 2.5e4, 0.1).1 - 1.0).abs() < 1e-6);
        }
        assert_eq!(alpha(1.0, 2.5e4, 0.1).0, 0.0);
        assert_eq!(alpha(0.0, 2.5e4, 0.1).0, 2.5e4);
    }

    #[test]
    fn diffuser_narrows_symmetrically_to_the_outlet() {
        // Borrvall and Petersson's diffuser, with a do-nothing outlet: the whole left side in, the middle third of the
        // right side out, half the square open
        let n = 24;
        let base = square(n, Port { side: Side::Left, start: 0, cells: n }, Port { side: Side::Right, start: n / 3, cells: n / 3 });
        let out = optimise(&base, &SETTINGS).unwrap();
        println!(
            "diffuser: Φ {:.4} -> {:.4} in {} designs\n{}",
            out.history[0],
            out.history.last().unwrap(),
            out.history.len(),
            picture(&out.design, n, n)
        );
        let open: f64 = out.design.iter().sum::<f64>() / (n * n) as f64;
        assert!(open <= 0.5 + 1e-3, "open share {open}");
        // q = 0.1 and no projection leave a grey rim one cell wide along the slanted walls (7 % at 30 x 30)
        let grey = out.design.iter().filter(|g| **g > 0.1 && **g < 0.9).count();
        assert!(grey * 10 < n * n, "{grey} cells neither open nor solid");
        let worst = (0..n)
            .flat_map(|ex| (0..n).map(move |ey| (ex, ey)))
            .map(|(ex, ey)| (out.design[ex * n + ey] - out.design[ex * n + n - 1 - ey]).abs())
            .fold(0.0, f64::max);
        assert!(worst < 0.05, "not symmetric: {worst}");
        assert!(out.history.last().unwrap() < &(0.5 * out.history[0]), "{:?}", out.history);
        // the cells along the outlet and the middle half of the inlet stay open (the inlet's speed falls to 0 at its
        // ends, and the walls close in there: 3 part-closed cells at each end at 24 x 24)
        assert!((n / 4..3 * n / 4).all(|ey| out.design[ey] > 0.9) && (n / 3..2 * n / 3).all(|ey| out.design[(n - 1) * n + ey] > 0.9));
    }

    #[test]
    fn bend_connects_the_inlet_to_the_outlet() {
        // Borrvall and Petersson's pipe bend: in on the left at heights 0.7 to 0.9, out on the bottom at 0.7 to 0.9;
        // a quarter of the square open
        let n = 20;
        let port = |side| Port { side, start: 14, cells: 4 };
        let base = square(n, port(Side::Left), port(Side::Bottom));
        let out = optimise(&base, &Settings { volume: 0.25, ..SETTINGS }).unwrap();
        println!(
            "bend: Φ {:.4} -> {:.4} in {} designs\n{}",
            out.history[0],
            out.history.last().unwrap(),
            out.history.len(),
            picture(&out.design, n, n)
        );
        // flood the open cells from the inlet; the outlet must be reached
        let open = |e: usize| out.design[e] > 0.5;
        let mut seen = vec![false; n * n];
        let mut todo: Vec<usize> = (14..18).filter(|&ey| open(ey)).collect();
        while let Some(e) = todo.pop() {
            if std::mem::replace(&mut seen[e], true) {
                continue;
            }
            let (ex, ey) = (e / n, e % n);
            for (dx, dy) in [(1, 0), (-1, 0), (0, 1), (0, -1)] {
                let (x, y) = (ex as i64 + dx, ey as i64 + dy);
                if (0..n as i64).contains(&x) && (0..n as i64).contains(&y) && open(x as usize * n + y as usize) {
                    todo.push(x as usize * n + y as usize);
                }
            }
        }
        assert!((14..18).any(|ex| seen[ex * n]), "the open cells do not reach the outlet");
        // the far corners stay solid
        assert!(out.design[n - 1] < 0.1 && out.design[(n - 1) * n] < 0.1 && out.design[n * n - 1] < 0.1);
    }
}
