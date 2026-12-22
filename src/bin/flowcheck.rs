//! The plugin's `flow-check` entry outside SolidCraft: the same check on a saved design, without the
//! plugin's fuel and grid cap (16,384 cells), so a finer grid or a passage that needs more solver steps
//! still gets an answer. It reads the body through `solidcraft-cli` (on PATH), as the plugin reads it.
//!
//! flowcheck design=PART.sc [body=NAME] [inlet=-x] [outlet=+x] [mean_speed=1] [viscosity=0.1]
//!           [density=900] [plane=auto] [resolution=128] [picture=1]
//!
//!   design      the saved design (.sc)
//!   body        the fluid passage (default: the design's only body)
//!   inlet       side of the bounding box the fluid comes in: -x, +x, -y, +y, -z, +z; outlet likewise
//!   mean_speed  mean speed across the inlet, mm/s; viscosity Pa·s; density kg/m³ (for the Reynolds number)
//!   plane       auto, xy, xz or yz
//!   resolution  cells along the longer side: up to 131,072, the grid up to 1,048,576 cells (about 1 GB;
//!               solver steps double each time the cells halve, so the largest grids take about an hour)
//!
//! The reply (stdout) is the same JSON the plugin gives; progress goes to stderr.

use generative_design_engine::engine::{Failure, FlowLimits, FlowParams, Host, Level, flow_check, refusal_text};
use generative_design_engine::note;
use serde_json::{Value, json};
use std::io::Write;
use std::process::{Command, Stdio};

const KEYS: [&str; 10] = ["design", "body", "inlet", "outlet", "mean_speed", "viscosity", "density", "plane", "resolution", "picture"];

/// Answers the plugin's reads from a saved design, one `solidcraft-cli run` per command.
struct Design {
    path: String,
}

impl Host for Design {
    type Error = String;
    fn run(&mut self, command: &str, args: &Value) -> Result<Value, Failure<String>> {
        let failed = |e: String| Failure::Host(format!("solidcraft-cli {command}: {e}"));
        let mut child = Command::new("solidcraft-cli")
            .args(["run", "-", "--in", &self.path, "--results", "--quiet"])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .map_err(|e| failed(format!("{e} (is SolidCraft installed?)")))?;
        let script = json!({ "commands": [{ "command": command, "params": args }] }).to_string();
        // the script is small: written in full (and stdin closed) before the reply is read
        child.stdin.take().ok_or_else(|| failed("no stdin".into()))?.write_all(script.as_bytes()).map_err(|e| failed(e.to_string()))?;
        let out = child.wait_with_output().map_err(|e| failed(e.to_string()))?;
        // one result per step on success; {error, results} when a step fails
        match serde_json::from_slice::<Value>(&out.stdout) {
            Ok(Value::Array(mut results)) if out.status.success() && results.len() == 1 => Ok(results.remove(0)),
            Ok(reply) => match reply.get("error") {
                Some(error) => Err(failed(error.to_string())),
                None => Err(failed(String::from_utf8_lossy(&out.stderr).trim().to_string())),
            },
            Err(_) => Err(failed(String::from_utf8_lossy(&out.stderr).trim().to_string())),
        }
    }
    fn log(&mut self, _: Level, message: &str) {
        note!("{message}");
    }
    fn progress(&mut self, _: f32, message: &str) {
        note!("{message}");
    }
    fn cancelled(&mut self) -> bool {
        false
    }
}

fn main() {
    let fail = |e: String| -> ! {
        note!("flowcheck: {e}");
        std::process::exit(2)
    };
    let args = generative_design_engine::cli::Args::parse(std::env::args().skip(1), &KEYS).unwrap_or_else(|e| fail(e));
    let d = FlowParams::default();
    let text = |k: &str, d: &str| args.get(k).cloned().unwrap_or_else(|| d.to_string());
    let p = FlowParams {
        body: text("body", &d.body),
        inlet: text("inlet", &d.inlet),
        outlet: text("outlet", &d.outlet),
        mean_speed: args.num("mean_speed", d.mean_speed).unwrap_or_else(|e| fail(e)),
        viscosity: args.num("viscosity", d.viscosity).unwrap_or_else(|e| fail(e)),
        density: args.num("density", d.density).unwrap_or_else(|e| fail(e)),
        plane: text("plane", &d.plane),
        resolution: args.count("resolution", d.resolution).unwrap_or_else(|e| fail(e)),
        picture: args.flag("picture", d.picture).unwrap_or_else(|e| fail(e)),
    };
    let path = args.get("design").cloned().unwrap_or_else(|| fail("design=PART.sc is needed (the saved design)".into()));
    if !std::path::Path::new(&path).is_file() {
        fail(format!("{path}: no such file"));
    }
    let t0 = std::time::Instant::now();
    match flow_check(&mut Design { path }, p, FlowLimits::NATIVE) {
        Ok(mut report) => {
            if let Some(o) = report.as_object_mut() {
                o.insert("seconds".into(), json!((t0.elapsed().as_secs_f64() * 10.0).round() / 10.0));
            }
            println!("{}", serde_json::to_string_pretty(&report).unwrap_or_default());
        }
        Err(Failure::Input { field, code, reason, repair }) => fail(format!("{field}: {}", refusal_text(code, &reason, &repair))),
        Err(Failure::Host(e) | Failure::Internal(e)) => {
            note!("flowcheck: failed: {e}");
            std::process::exit(1);
        }
        Err(Failure::Cancelled) => std::process::exit(1),
    }
}
