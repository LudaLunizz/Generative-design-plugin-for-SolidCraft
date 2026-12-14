#![allow(clippy::indexing_slicing, clippy::print_stdout, clippy::print_stderr, clippy::unwrap_used, clippy::expect_used, clippy::panic)] // dev check binary: a panic is the right failure
//! Fixed topo2d cases: the acceptance check of the clean-room rewrite, kept as a
//! regression check. Uses only the public interface. `topo2d-reference.json` = outcomes of the previous topo2d.rs.
//!   cargo run --release --example refcases > out.json          (print outcomes)
//!   cargo run --release --example refcases -- --check examples/topo2d-reference.json   (compare, 0.4 %)
use generative_design_engine::overhang::Build;
use generative_design_engine::topo2d::{self, Custom, Goal, LoadCase, Problem, Solver};
use serde_json::{Value, json};

const TOL: f64 = 0.004;

fn base(nx: usize, ny: usize, load: LoadCase, its: usize) -> Problem {
    Problem {
        nx,
        ny,
        volfrac: 0.5,
        penal: 3.0,
        rmin: 1.5,
        nu: 0.3,
        load,
        max_iterations: its,
        change_tol: 0.0,
        cg_tol: 1e-6,
        cg_max: 20_000,
        solver: Solver::Multigrid,
        beta_final: 0.0,
        beta_every: 30,
        tip_rows: 0,
        coarse_budget: 0,
        pad_rows: 0,
        custom: Custom::default(),
        mirror_x: false,
        mirror_y: false,
        repeat_x: 1,
        repeat_y: 1,
        build: Build::None,
        goal: Goal::default(),
    }
}

/// Left edge held, case 1 down at the right middle, case 2 sideways at the right top.
fn two_cases(nx: usize, ny: usize) -> Custom {
    let node = |i: usize, j: usize| i * (ny + 1) + j;
    Custom {
        fixed_nodes: (0..=ny).map(|j| node(0, j)).collect(),
        loads: vec![(node(nx, ny / 2), 0.0, -1.0)],
        cases: vec![vec![(node(nx, ny), 1.0, 0.0)]],
        ..Custom::default()
    }
}

fn cases() -> Vec<(&'static str, Problem)> {
    let mut v = vec![("mbb_60x20_200", base(60, 20, LoadCase::Mbb, 200))];
    let mut p = base(60, 20, LoadCase::Mbb, 200);
    p.solver = Solver::Jacobi;
    v.push(("mbb_60x20_200_jacobi", p));
    v.push(("mbb_240x80_200", base(240, 80, LoadCase::Mbb, 200)));
    v.push(("cantilever_60x30_100", base(60, 30, LoadCase::Cantilever, 100)));
    let mut p = base(120, 40, LoadCase::Mbb, 200);
    (p.beta_final, p.beta_every) = (16.0, 30);
    v.push(("mbb_120x40_heaviside16", p));
    let mut p = base(120, 30, LoadCase::TipPad(10), 100);
    p.tip_rows = 10;
    v.push(("tippad_120x30_taper", p));
    let mut p = base(60, 30, LoadCase::Custom, 100);
    p.custom = two_cases(60, 30);
    v.push(("custom_two_cases_sum", p.clone()));
    p.goal = Goal::Stiffness { worst: true };
    v.push(("custom_two_cases_worst", p));
    let mut p = base(60, 20, LoadCase::Mbb, 100);
    p.mirror_x = true;
    v.push(("mbb_60x20_mirror_x", p));
    let mut p = base(120, 20, LoadCase::Mbb, 100);
    p.repeat_x = 2;
    v.push(("mbb_120x20_repeat2", p));
    let mut p = base(60, 20, LoadCase::Mbb, 100);
    p.build = Build::Up;
    v.push(("mbb_60x20_build_up", p));
    let mut p = base(60, 30, LoadCase::Cantilever, 150);
    p.goal = Goal::Lightest { limit: LIGHTEST_LIMIT, p_norm: 8.0, compliance_limits: [0.0; topo2d::MAX_CASES] };
    v.push(("cantilever_lightest", p));
    v
}

/// Grid stress limit for the Lightest case (grid units, unit load).
const LIGHTEST_LIMIT: f64 = 0.5;

fn run(name: &str, p: &Problem) -> Value {
    p.check().unwrap_or_else(|e| panic!("{name}: {e}"));
    let out = topo2d::optimise(p, |_, _| true);
    let last = out.history.last().expect("no iterations");
    json!({"case": name, "compliance": last.compliance, "volume": last.volume, "stress_ratio": last.stress_ratio,
           "iterations": out.history.len()})
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    // Pure FE checks: no optimiser path in them, so they must agree almost exactly.
    let mut rows = Vec::new();
    let k = topo2d::element_stiffness(0.3);
    rows.push(json!({"case": "element_stiffness_nu0.3", "k00": k[0][0], "k01": k[0][1], "k02": k[0][2], "k05": k[0][5], "k07": k[0][7]}));
    let p = base(60, 20, LoadCase::Mbb, 1);
    let a = topo2d::analyse(&p, &vec![0.5f64.powi(3); 60 * 20], None);
    rows.push(json!({"case": "analyse_mbb_60x20_uniform0.5", "compliance": a.compliance}));
    for (name, p) in cases() {
        let r = run(name, &p);
        eprintln!("{r}");
        rows.push(r);
    }
    let got = Value::Array(rows);
    if args.first().map(String::as_str) != Some("--check") {
        println!("{}", serde_json::to_string_pretty(&got).unwrap());
        return;
    }
    let reference: Value = serde_json::from_str(&std::fs::read_to_string(&args[1]).unwrap()).unwrap();
    let mut fails = 0;
    for (r, g) in reference.as_array().unwrap().iter().zip(got.as_array().unwrap()) {
        for (key, rv) in r.as_object().unwrap() {
            let (Some(rv), Some(gv)) = (rv.as_f64(), g[key].as_f64()) else { continue };
            if key == "iterations" || (rv == 0.0 && gv == 0.0) {
                continue;
            }
            let off = (gv / rv - 1.0).abs();
            let ok = off <= TOL;
            fails += usize::from(!ok);
            println!(
                "{} {:<32} {:<13} ref {:>12.6} got {:>12.6} off {:>6.3} %",
                if ok { "ok  " } else { "FAIL" },
                r["case"].as_str().unwrap(),
                key,
                rv,
                gv,
                off * 100.0
            );
        }
    }
    println!("{fails} outside {:.1} %", TOL * 100.0);
    std::process::exit(i32::from(fails > 0));
}
