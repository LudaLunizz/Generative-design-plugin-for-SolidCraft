//! The plate optimiser's extra refine pass, outside SolidCraft: the same optimisation as the
//! plugin's `optimise-plate`, but at up to 800 cells across, solved on the GPU, with the inside
//! corners rounded. It writes the build steps (sketch, extrude, material) as a script that
//! `solidcraft-cli run SCRIPT` or the MCP `batch {path}` runs in the open design.
//!
//! plate_refine [key=value ...] --out SCRIPT.json (an unknown or repeated key is an error)
//!   width=200 height=100 thickness=10 material=aluminium-6061-t6 load=cantilever share=0.4
//!   cells=480 iterations=3000 (a limit: the optimiser stops as soon as the design has settled,
//!   which took 1,340 iterations at 480 x 240 cells)
//!   min_member=3 (mm; the filter radius, so it holds at any grid)
//!   round=4 (fillet radius where members meet, mm) force=500
//!   name="Refined plate"
//!   setup="fixed=left; load=..." (with load=custom, as in the plugin)
//!   build=none (or up, down, left, right: printing limit, 45 degree overhangs)
//!   symmetry=none (or left-right, top-bottom, both)   sf=2 (safety factor for the strength estimate)
//!   goal=stiffness (or lightest: least material under yield / sf)   combine=sum (or worst, for several load cases)
//!   gpu=1 (default; needs a build with --features gpu, else the CPU multigrid is used)
//!   gpu_max=80 (largest GPU busy share, percent)
//!
//! The reply (stdout) is the same JSON report the plugin gives, plus the script's path.
#![allow(clippy::unwrap_used)] // command-line tool: a failure to write the script is fatal anyway

use generative_design_engine::cli::Args;
use generative_design_engine::engine::{Failure, Host, Level, PlateLimits, PlateParams, optimise_plate};
use generative_design_engine::library::Library;
use generative_design_engine::topo2d::Solver;
use serde_json::{Value, json};

/// Records the edit commands instead of running them; answers the reads as an empty design.
const KEYS: &[&str] = &[
    "width",
    "height",
    "thickness",
    "material",
    "load",
    "force",
    "share",
    "cells",
    "iterations",
    "min_member",
    "round",
    "name",
    "setup",
    "symmetry",
    "build",
    "sf",
    "goal",
    "combine",
    "gpu",
    "gpu_max",
];

struct Recorder {
    steps: Vec<Value>,
    last_progress: f32,
}

impl Host for Recorder {
    type Error = String;
    fn run(&mut self, command: &str, args: &Value) -> Result<Value, Failure<String>> {
        match command {
            "document.inspect" => Ok(json!({ "bodies": [] })),
            "material.list" => Ok(json!({ "materials": [] })),
            "material.create" | "material.assign" | "sketch.create" | "sketch.finish" | "sketch.line" | "sketch.spline.fit_point" => {
                self.steps.push(json!({ "command": command, "params": args }));
                Ok(json!({}))
            }
            "solid.extrude" => {
                self.steps.push(json!({ "command": command, "params": args }));
                Ok(json!({ "created_bodies": [args.get("body_name").cloned().unwrap_or(Value::Null)] }))
            }
            other => Err(Failure::Host(format!("plate_refine does not run {other}"))),
        }
    }
    fn log(&mut self, _: Level, message: &str) {
        generative_design_engine::note!("{message}");
    }
    fn progress(&mut self, fraction: f32, message: &str) {
        if fraction - self.last_progress >= 0.1 || fraction >= 1.0 {
            generative_design_engine::note!("{:3.0} %  {message}", fraction * 100.0);
            self.last_progress = fraction;
        }
    }
    fn cancelled(&mut self) -> bool {
        false
    }
}

fn main() {
    let mut out = String::from("plate-refine.json");
    let mut rest = Vec::new();
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        if a == "--out" {
            let Some(path) = args.next() else {
                generative_design_engine::note!("--out needs a file name");
                std::process::exit(2)
            };
            out = path;
        } else {
            rest.push(a);
        }
    }
    let kv = Args::parse(rest, KEYS).unwrap_or_else(|e| {
        generative_design_engine::note!("{e} (use key=value or --out FILE)");
        std::process::exit(2)
    });
    let num = |k: &str, d: f64| -> f64 {
        kv.num(k, d).unwrap_or_else(|e| {
            generative_design_engine::note!("{e}");
            std::process::exit(2)
        })
    };
    let text = |k: &str, d: &str| kv.get(k).cloned().unwrap_or_else(|| d.to_string());
    let whole = |k: &str, d: usize| -> usize {
        kv.count(k, d).unwrap_or_else(|e| {
            generative_design_engine::note!("{e}");
            std::process::exit(2)
        })
    };
    let gpu = kv.flag("gpu", /* default = */ true).unwrap_or_else(|e| {
        generative_design_engine::note!("{e}");
        std::process::exit(2)
    });
    if gpu && !cfg!(feature = "gpu") {
        generative_design_engine::note!("gpu=1 needs a build with --features gpu; solving on the CPU");
    }
    #[cfg(feature = "gpu")]
    generative_design_engine::gpu::set_max_busy(num("gpu_max", 80.0).round().clamp(1.0, 100.0) as u32);
    // the GPU that will solve (None: the CPU); a GPU named with GDE_GPU that does not open stops here
    #[cfg(feature = "gpu")]
    let gpu_name = if gpu {
        generative_design_engine::gpu::start().unwrap_or_else(|e| {
            generative_design_engine::note!("{e}");
            std::process::exit(1)
        })
    } else {
        None
    };
    #[cfg(not(feature = "gpu"))]
    let gpu_name: Option<String> = None;
    if let Some(name) = &gpu_name {
        generative_design_engine::note!("GPU solver: {name}");
    }

    let p = PlateParams {
        width_mm: num("width", 200.0),
        height_mm: num("height", 100.0),
        thickness_mm: num("thickness", 10.0),
        material: text("material", "aluminium-6061-t6"),
        load_case: text("load", "cantilever"),
        force_n: num("force", 500.0),
        volume_share: num("share", 0.4),
        cells: whole("cells", 480),
        iterations: whole("iterations", 3000),
        // The plugin counts the filter in cells; here it is mm, so finer grids keep members printable.
        filter_radius: (num("min_member", 3.0) / (num("width", 200.0) / num("cells", 480.0))).max(1.0),
        round_mm: num("round", 4.0),
        name: text("name", "Refined plate"),
        setup: text("setup", ""),
        symmetry: text("symmetry", "none"),
        build_direction: text("build", "none"),
        safety_factor: num("sf", 2.0),
        goal: text("goal", "stiffness"),
        combine: text("combine", "sum"),
        max_deflection_mm: num("max_deflection", 0.0),
        repeat_x: whole("repeat_x", 1),
        repeat_y: whole("repeat_y", 1),
        compare_materials: false,
    };
    let limits = PlateLimits {
        max_cells: 400_000,
        max_work: 400_000 * 3000,
        max_across: 800,
        max_iterations: 3000,
        max_filter: 24.0,
        solver: if gpu { Solver::Gpu } else { Solver::Multigrid },
    };
    let library = Library::builtin().unwrap_or_else(|e| {
        generative_design_engine::note!("material library: {e}");
        std::process::exit(1)
    });
    // the script is written after the run (minutes to hours): a path that cannot be written fails now
    if let Err(e) = std::fs::OpenOptions::new().write(true).create(true).truncate(false).open(&out) {
        generative_design_engine::note!("{out}: {e}");
        std::process::exit(1);
    }
    let t0 = std::time::Instant::now();
    let mut host = Recorder { steps: Vec::new(), last_progress: -1.0 };
    match optimise_plate(&mut host, &library, p, limits) {
        Ok(mut report) => {
            let script = serde_json::to_string_pretty(&json!({ "commands": host.steps })).unwrap_or_default();
            if let Err(e) = std::fs::write(&out, script) {
                // keep the run's report: print it, then fail
                generative_design_engine::note!("{out}: {e} (the report follows; the drawing script is lost)");
                println!("{}", serde_json::to_string_pretty(&report).unwrap_or_default());
                std::process::exit(1);
            }
            if let Some(o) = report.as_object_mut() {
                o.insert("script".into(), json!(out));
                o.insert("seconds".into(), json!((t0.elapsed().as_secs_f64() * 10.0).round() / 10.0));
                // the GPU solves grids from GPU_MIN_CELLS up; smaller ones are faster on the CPU
                let cells = o.get("plate").and_then(|g| Some(g.get("cells_x")?.as_u64()? * g.get("cells_y")?.as_u64()?)).unwrap_or(0) as usize;
                #[cfg(feature = "gpu")]
                let on_gpu = gpu_name.is_some() && cells >= generative_design_engine::gpu::GPU_MIN_CELLS;
                #[cfg(not(feature = "gpu"))]
                let on_gpu = gpu_name.is_some() && cells > 0;
                o.insert(
                    "solver".into(),
                    json!(match &gpu_name {
                        Some(name) if on_gpu => format!("GPU multigrid ({name})"),
                        Some(_) => "CPU multigrid (grid too small to gain from the GPU)".to_string(),
                        None => "CPU multigrid".to_string(),
                    }),
                );
            }
            println!("{}", serde_json::to_string_pretty(&report).unwrap());
        }
        Err(Failure::Input { field, code, reason, repair }) => {
            generative_design_engine::note!("{field}: {}", generative_design_engine::engine::refusal_text(code, &reason, &repair));
            std::process::exit(2);
        }
        Err(Failure::Host(e)) | Err(Failure::Internal(e)) => {
            generative_design_engine::note!("failed: {e}");
            std::process::exit(1);
        }
        Err(Failure::Cancelled) => std::process::exit(1),
    }
}
