//! The seven MMA cases of the clean-room referee numericalmma (https://github.com/LudaLunizz/numericalmma),
//! run through gde_core::mma's public interface. Prints one record {k, change, f0, f, x} per call, the
//! shape of numericalmma's reference files:
//!   cargo run --release -p gde-core --example refmma > out.json
//! then compare the designs with `numericalmma all` (they agree to about 1e-13 of the range).
use gde_core::mma::{Constraints, Mma, Terms};

struct Case {
    name: &'static str,
    n: usize,
    m: usize,
    x0: Vec<f64>,
    xmin: Vec<f64>,
    xmax: Vec<f64>,
    move_limit: f64,
    asy: Option<(f64, f64, f64)>,
    a0: f64,
    a: Vec<f64>,
    c: Vec<f64>,
    d: Vec<f64>,
    iters: usize,
    reset_before: Option<usize>,
    /// f0, df0, f_i, df_i at x
    eval: Box<dyn Fn(&[f64]) -> (f64, Vec<f64>, Vec<f64>, Vec<Vec<f64>>)>,
}

fn sphere() -> Case {
    Case {
        name: "two_spheres",
        n: 3,
        m: 2,
        x0: vec![4.0, 3.0, 2.0],
        xmin: vec![0.0; 3],
        xmax: vec![5.0; 3],
        move_limit: 1.0,
        asy: None,
        a0: 1.0,
        a: vec![0.0; 2],
        c: vec![1000.0; 2],
        d: vec![1.0; 2],
        iters: 30,
        reset_before: None,
        eval: Box::new(|x| {
            let s = [[5.0, 2.0, 1.0], [3.0, 4.0, 3.0]];
            let f0 = x.iter().map(|v| v * v).sum();
            let g0 = x.iter().map(|v| 2.0 * v).collect();
            let fi = s.iter().map(|s| x.iter().zip(s).map(|(v, c)| (v - c) * (v - c)).sum::<f64>() - 9.0).collect();
            let gi = s.iter().map(|s| x.iter().zip(s).map(|(v, c)| 2.0 * (v - c)).collect()).collect();
            (f0, g0, fi, gi)
        }),
    }
}

fn minmax1d() -> Case {
    Case {
        name: "min_max_1d",
        n: 1,
        m: 2,
        x0: vec![0.8],
        xmin: vec![-2.0],
        xmax: vec![2.0],
        move_limit: 0.5,
        asy: None,
        a0: 1.0,
        a: vec![1.0; 2],
        c: vec![1000.0; 2],
        d: vec![1.0; 2],
        iters: 30,
        reset_before: None,
        eval: Box::new(|x| {
            let v = x.first().copied().unwrap_or(0.0);
            (0.0, vec![0.0], vec![(v - 1.0) * (v - 1.0), (v + 1.0) * (v + 1.0)], vec![vec![2.0 * (v - 1.0)], vec![2.0 * (v + 1.0)]])
        }),
    }
}

fn cantilever(name: &'static str, asy: Option<(f64, f64, f64)>) -> Case {
    Case {
        name,
        n: 5,
        m: 1,
        x0: vec![5.0; 5],
        xmin: vec![1.0; 5],
        xmax: vec![10.0; 5],
        move_limit: 1.0,
        asy,
        a0: 1.0,
        a: vec![0.0],
        c: vec![1000.0],
        d: vec![1.0],
        iters: 20,
        reset_before: None,
        eval: Box::new(|x| {
            let k = [61.0, 37.0, 19.0, 7.0, 1.0];
            let f0 = 0.0624 * x.iter().sum::<f64>();
            let g0 = vec![0.0624; 5];
            let f1 = x.iter().zip(k).map(|(v, k)| k / (v * v * v)).sum::<f64>() - 1.0;
            let g1 = x.iter().zip(k).map(|(v, k)| -3.0 * k / (v * v * v * v)).collect();
            (f0, g0, vec![f1], vec![g1])
        }),
    }
}

fn compliance500() -> Case {
    let n = 500;
    Case {
        name: "compliance_like_500",
        n,
        m: 1,
        x0: vec![0.5; n],
        xmin: vec![0.001; n],
        xmax: vec![1.0; n],
        move_limit: 0.2,
        asy: None,
        a0: 1.0,
        a: vec![0.0],
        c: vec![1000.0],
        d: vec![1.0],
        iters: 25,
        reset_before: Some(13),
        eval: Box::new(move |x| {
            let w = |j: usize| 1.0 + ((j + 1) as f64).sin().powi(2);
            let f0 = x.iter().enumerate().map(|(j, v)| w(j) / v).sum::<f64>() / n as f64;
            let g0 = x.iter().enumerate().map(|(j, v)| -w(j) / (v * v) / n as f64).collect();
            let f1 = x.iter().sum::<f64>() / (0.4 * n as f64) - 1.0;
            (f0, g0, vec![f1], vec![vec![1.0 / (0.4 * n as f64); n]])
        }),
    }
}

fn minmax50() -> Case {
    let n = 50;
    let t = |i: usize, j: usize| 0.5 + 0.4 * (1.7 * ((i + 1) * (j + 1)) as f64).sin();
    Case {
        name: "min_max_50",
        n,
        m: 3,
        x0: vec![0.5; n],
        xmin: vec![0.0; n],
        xmax: vec![1.0; n],
        move_limit: 0.5,
        asy: None,
        a0: 1.0,
        a: vec![1.0; 3],
        c: vec![1000.0; 3],
        d: vec![1.0; 3],
        iters: 30,
        reset_before: None,
        eval: Box::new(move |x| {
            let fi = (0..3).map(|i| x.iter().enumerate().map(|(j, v)| (v - t(i, j)).powi(2)).sum::<f64>() / n as f64).collect();
            let gi = (0..3).map(|i| x.iter().enumerate().map(|(j, v)| 2.0 * (v - t(i, j)) / n as f64).collect()).collect();
            (0.0, vec![0.0; n], fi, gi)
        }),
    }
}

fn infeasible() -> Case {
    Case {
        name: "infeasible_5",
        n: 5,
        m: 1,
        x0: vec![0.5; 5],
        xmin: vec![0.0; 5],
        xmax: vec![1.0; 5],
        move_limit: 0.5,
        asy: None,
        a0: 1.0,
        a: vec![0.0],
        c: vec![100.0],
        d: vec![1.0],
        iters: 15,
        reset_before: None,
        eval: Box::new(|x| (x.iter().sum(), vec![1.0; 5], vec![10.0 - x.iter().sum::<f64>()], vec![vec![-1.0; 5]])),
    }
}

fn num(v: f64) -> String {
    format!("{v:.17e}")
}

fn list(v: &[f64]) -> String {
    format!("[{}]", v.iter().map(|&v| num(v)).collect::<Vec<_>>().join(", "))
}

fn main() {
    let cases = [
        sphere(),
        minmax1d(),
        cantilever("cantilever_5", None),
        cantilever("cantilever_5_asy", Some((0.2, 1.3, 0.65))),
        compliance500(),
        minmax50(),
        infeasible(),
    ];
    let mut out = Vec::new();
    for case in cases {
        let mut mma = Mma::new(case.n, case.m, case.move_limit);
        if let Some((i, u, d)) = case.asy {
            mma.asy_init = i;
            mma.asy_incr = u;
            mma.asy_decr = d;
        }
        let mut x = case.x0.clone();
        let mut iters = Vec::new();
        for k in 1..=case.iters {
            if case.reset_before == Some(k) {
                mma.reset();
            }
            let (_, g0, fi, gi) = (case.eval)(&x);
            let change = mma.update(
                &mut x,
                &case.xmin,
                &case.xmax,
                &g0,
                &Constraints { values: &fi, gradients: &gi },
                &Terms { a0: case.a0, a: &case.a, c: &case.c, d: &case.d },
            );
            let (f0, _, fi, _) = (case.eval)(&x);
            iters.push(format!("{{\"k\": {k}, \"change\": {}, \"f0\": {}, \"f\": {}, \"x\": {}}}", num(change), num(f0), list(&fi), list(&x)));
        }
        out.push(format!("  \"{}\": [\n    {}\n  ]", case.name, iters.join(",\n    ")));
    }
    println!("{{\n{}\n}}", out.join(",\n"));
}
