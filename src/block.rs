//! The choices of the optimise-block entry and the `topo3d` tool: what they ask for ([`Spec`]), the
//! solver settings that go with it, and the SolidCraft commands that build the result. The maths is
//! [`gde_core::topo3d`].

use gde_core::stress3d::{Grid, P3, Region};
use gde_core::topo3d::{MAX_CELLS, MAX_LOADS, Problem, box_grid, layer_runs};
use serde_json::{Value, json};

/// SolidCraft commands in order: (command, its params).
pub type Commands = Vec<(&'static str, Value)>;

/// SolidCraft commands that build `solid` as one body `name`, and the volume they build (mm³): per run of
/// equal z layers ([`layer_runs`]) a sketch on the XY plane at that height and an extrude through the run;
/// the first makes the body, the rest join it.
pub fn build_commands(grid: &Grid, solid: &[bool], density: &[f64], name: &str) -> Result<(Commands, f64), String> {
    use gde_core::outline::{Piece, Point, Shape};
    let (runs, volume) = layer_runs(grid, solid, density)?;
    let r = |v: f64| (v * 1e4).round() / 1e4;
    let xy =
        |pts: &[Point]| -> Vec<Value> { pts.iter().map(|&(x, y)| json!([r(grid.origin[0] + x * grid.h), r(grid.origin[1] + y * grid.h)])).collect() };
    let mut commands = Vec::new();
    for (index, run) in runs.iter().enumerate() {
        let (k, count) = (run.first, run.count);
        let z0 = grid.origin[2] + k as f64 * grid.h;
        commands.push(("sketch.create", json!({"plane": "XY", "offset": r(z0), "name": format!("{name} layer {}", k + 1)})));
        for outline in &run.outlines {
            match &outline.shape {
                Shape::Polygon(p) => commands.push(("sketch.line", json!({"points": xy(p), "closed": true}))),
                Shape::Spline(p) => commands.push(("sketch.spline.fit_point", json!({"points": xy(p), "periodic": true}))),
                Shape::Mixed(pieces) => {
                    for piece in pieces {
                        match piece {
                            Piece::Line(p) => commands.push(("sketch.line", json!({"points": xy(p)}))),
                            Piece::Curve(p) => commands.push(("sketch.spline.fit_point", json!({"points": xy(p)}))),
                        }
                    }
                }
            }
        }
        commands.push(("sketch.finish", json!({})));
        let mut extrude = json!({"distance": r(count as f64 * grid.h), "name": format!("{name} layers {}-{}", k + 1, k + count)});
        if let Some(o) = extrude.as_object_mut() {
            if index == 0 {
                o.insert("operation".into(), json!("new"));
                o.insert("body_name".into(), json!(name));
            } else {
                o.insert("operation".into(), json!("join"));
                // every body it touches: a first layer in separate pieces (two feet on the held face) is
                // several bodies until a layer above joins them
                o.insert("all_bodies_touched".into(), json!(true));
            }
        }
        commands.push(("solid.extrude", extrude));
    }
    if runs.is_empty() {
        return Err("no material left to build".into());
    }
    Ok((commands, volume))
}

/// Further load cases as text: `X:Y:Z:FX:FY:FZ` (mm, N) per load, loads separated by `;`. Empty = none.
pub fn more_loads(text: &str) -> Result<Vec<(P3, P3)>, String> {
    let items: Vec<&str> = text.split(';').map(str::trim).filter(|i| !i.is_empty()).collect();
    if items.len() >= MAX_LOADS {
        return Err(format!("at most {} more loads", MAX_LOADS - 1));
    }
    items
        .iter()
        .map(|item| {
            let v: Vec<f64> = item
                .split(':')
                .map(|x| x.trim().parse::<f64>().ok().filter(|v| v.is_finite()))
                .collect::<Option<_>>()
                .ok_or(format!("{item:?}: expected X:Y:Z:FX:FY:FZ (mm, N)"))?;
            match v.as_slice() {
                [x, y, z, fx, fy, fz] => Ok(([*x, *y, *z], [*fx, *fy, *fz])),
                _ => Err(format!("{item:?}: expected six numbers X:Y:Z:FX:FY:FZ (mm, N)")),
            }
        })
        .collect()
}

/// The box faces a block can be held on: (name, axis, at the max end).
pub const SIDES: [(&str, usize, bool); 6] =
    [("left", 0, false), ("right", 0, true), ("front", 1, false), ("back", 1, true), ("bottom", 2, false), ("top", 2, true)];

/// What the plugin entry and the command-line tool ask for, in mm, N and MPa.
pub struct Spec {
    /// Box size along x, y, z.
    pub size: P3,
    /// Cells along the longest side (the others get as many as fit, at least 2).
    pub cells: usize,
    /// One of [`SIDES`].
    pub fixed_side: String,
    /// Load cases, each acting on its own: (point, force). A load acts on the patch of nodes within
    /// 1.1 cells of its point.
    pub loads: Vec<(P3, P3)>,
    pub share: f64,
    pub e_mpa: f64,
    pub nu: f64,
    pub iterations: usize,
    /// "none" or one of [`SIDES`]: the face that sits on the printer's build plate.
    pub build_plate: String,
}

impl Spec {
    pub fn problem(&self) -> Result<Problem, String> {
        if self.size.iter().any(|s| !(*s > 0.0 && s.is_finite())) {
            return Err("every side of the box must be a positive size".into());
        }
        let (_, axis, max) = SIDES
            .iter()
            .find(|s| s.0 == self.fixed_side)
            .ok_or(format!("fixed side {:?}: use left, right, front, back, bottom or top", self.fixed_side))?;
        let build = match self.build_plate.as_str() {
            "none" => None,
            plate => Some(
                SIDES
                    .iter()
                    .find(|s| s.0 == plate)
                    .map(|s| (s.1, s.2))
                    .ok_or(format!("build plate {plate:?}: use none, left, right, front, back, bottom or top"))?,
            ),
        };
        let grid = box_grid(&self.size, self.cells, *axis);
        let (n, h) = (grid.n, grid.h);
        let count = n.iter().product::<usize>();
        if count > MAX_CELLS {
            return Err(format!("{} x {} x {} = {count} cells, more than {MAX_CELLS} (a thin side makes the cells small)", n[0], n[1], n[2]));
        }
        if self.loads.iter().any(|(at, _)| (0..3).any(|k| at.get(k).zip(self.size.get(k)).is_none_or(|(p, s)| !(-1e-9..=s + 1e-9).contains(p)))) {
            return Err("a load point lies outside the box".into());
        }
        let p = Problem {
            grid,
            volfrac: self.share,
            penal: 3.0,
            rmin: 1.5,
            e_mpa: self.e_mpa,
            nu: self.nu,
            fixed: Region::Side { axis: *axis, max: *max, depth: 0.1 * h },
            loads: self.loads.iter().map(|(at, f)| (Region::Ball { centre: *at, r: 1.1 * h }, *f)).collect(),
            max_iterations: self.iterations,
            change_tol: 0.01,
            beta_final: 16.0,
            beta_every: (self.iterations / 6).max(1),
            build,
        };
        p.check()?;
        if p.load_next_to_held() {
            return Err("a load point is on the held side or one cell from it".into());
        }
        Ok(p)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn more_loads_reads_up_to_three_loads() {
        assert_eq!(more_loads(" 60:0:60:0:100:0 ; 1:2:3:4:5:6").map(|v| v.len()), Ok(2));
        assert!(
            more_loads("1:2:3").is_err()
                && more_loads("a:2:3:4:5:6").is_err()
                && more_loads("1:1:1:1:1:1;1:1:1:1:1:1;1:1:1:1:1:1;1:1:1:1:1:1").is_err()
        );
        assert_eq!(more_loads("  "), Ok(vec![]));
    }

    #[test]
    fn one_new_body_then_joins() {
        // two runs: a full bottom layer, then one cell on top of it
        let grid = Grid { origin: [0.0; 3], h: 2.0, n: [2, 2, 2] };
        let solid: Vec<bool> = (0..8).map(|c| grid.cell_ijk(c)[2] == 0 || c == grid.cell_index(0, 0, 1)).collect();
        let density: Vec<f64> = solid.iter().map(|s| if *s { 1.0 } else { 0.0 }).collect();
        let (cmds, volume) = build_commands(&grid, &solid, &density, "B").unwrap_or_else(|e| unreachable!("{e}"));
        let ops: Vec<&Value> = cmds.iter().filter(|c| c.0 == "solid.extrude").map(|c| &c.1["operation"]).collect();
        assert_eq!(ops, [&json!("new"), &json!("join")]);
        assert!(volume > 0.0);
        assert!(build_commands(&grid, &[false; 8], &[0.0; 8], "B").is_err(), "nothing built");
    }
}
