//! The plugin's entries, written against [`Host`] so they run the same in SolidCraft (through the
//! WIT bindings in `component.rs`) and in native tests (through a fake host).
//!
//! Inputs are hostile: every parameter object refuses unknown fields, numbers are range-checked,
//! names are bounded, and nothing here panics.

use crate::library::{Library, Material};
use gde_core::linalg::Stop;
use gde_core::plate::{PlateGrid, plate_grid};
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::BTreeSet;

/// The largest number of bodies one call takes (SolidCraft's own commands cap lists at 10 000).
pub const MAX_BODIES: usize = 10_000;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Level {
    Debug,
    Info,
    Warn,
    Error,
}

/// Why an entry failed. `Host` carries the app's own error unchanged.
#[derive(Debug, PartialEq)]
pub enum Failure<E> {
    /// The input was refused: the field, a stable code, what was wrong, and how to fix it.
    Input {
        field: String,
        code: Code,
        reason: String,
        repair: String,
    },
    Host(E),
    Cancelled,
    Internal(String),
}

/// Why an input was refused, as a stable word a script can match on (the last `[...]` of the text).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Code {
    /// A number outside the field's declared range.
    OutOfRange,
    /// A word that is not one of the field's choices.
    NotAChoice,
    /// A material id that is not in the library.
    NotInLibrary,
    /// A body (or the only body) was not found, or more than one fits.
    NoSuchBody,
    /// A material without the values this entry needs.
    MissingValues,
    /// Text in the wrong form (a name, a face list, setup, holes).
    BadText,
    /// Fields that are fine alone but do not fit together.
    Conflict,
    /// More than one call may do (bodies, cells x iterations, triangles).
    TooMuch,
    /// The body's geometry cannot be analysed.
    BadGeometry,
    /// The parameters are not a JSON object of this entry's fields, or the entry is unknown.
    BadRequest,
    /// The input is valid but the solver or optimiser gave nothing usable.
    NoResult,
}

impl Code {
    pub fn as_str(self) -> &'static str {
        match self {
            Code::OutOfRange => "out_of_range",
            Code::NotAChoice => "not_a_choice",
            Code::NotInLibrary => "not_in_library",
            Code::NoSuchBody => "no_such_body",
            Code::MissingValues => "missing_values",
            Code::BadText => "bad_text",
            Code::Conflict => "conflict",
            Code::TooMuch => "too_much",
            Code::BadGeometry => "bad_geometry",
            Code::BadRequest => "bad_request",
            Code::NoResult => "no_result",
        }
    }
}

impl<E> Failure<E> {
    /// A refusal of `field`: `reason` says what was wrong (with the value that came in where it helps),
    /// `repair` what to change.
    fn refuse(field: &str, code: Code, reason: impl Into<String>, repair: impl Into<String>) -> Self {
        Self::Input { field: field.into(), code, reason: reason.into(), repair: repair.into() }
    }
}

/// The one text a refusal becomes for SolidCraft (its `field-failure` has only a field and a reason):
/// "<reason>. Fix: <repair>. [<code>]". The code in brackets is always last.
pub fn refusal_text(code: Code, reason: &str, repair: &str) -> String {
    let reason = reason.trim_end_matches('.');
    let repair = repair.trim_end_matches('.');
    format!("{reason}. Fix: {repair}. [{}]", code.as_str())
}

/// What a plugin call has used of its budgets so far (SolidCraft's `control.usage()`, 0.66.0 and newer).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Usage {
    pub fuel_used: u64,
    pub fuel_limit: u64,
    pub elapsed_ms: u64,
    pub deadline_ms: u64,
}

pub trait Host {
    type Error;
    /// Runs one app command. The result is the command's JSON reply.
    fn run(&mut self, command: &str, args: &Value) -> Result<Value, Failure<Self::Error>>;
    fn log(&mut self, level: Level, message: &str);
    fn progress(&mut self, fraction: f32, message: &str);
    fn cancelled(&mut self) -> bool;
    /// The call's budgets so far; `None` where nothing counts them (the command-line tools, tests).
    fn usage(&mut self) -> Option<Usage> {
        None
    }
}

/// A long run's budgets, read from SolidCraft's own counters ([`Host::usage`]) after each of its steps.
struct Watch {
    last: Option<Usage>,
    /// The dearest step so far: fuel, ms.
    dearest: [f64; 2],
}

impl Watch {
    fn start<H: Host>(host: &mut H) -> Self {
        Self { last: host.usage(), dearest: [0.0; 2] }
    }

    /// After a step: how many of the dearest step so far what is left still pays for, on the scarcer budget (a
    /// step too quick to time counts as 1 ms); `None` where nothing is counted.
    fn steps_left<H: Host>(&mut self, host: &mut H) -> Option<f64> {
        let (before, now) = (self.last?, host.usage()?);
        self.last = Some(now);
        let cost = [now.fuel_used.saturating_sub(before.fuel_used), now.elapsed_ms.saturating_sub(before.elapsed_ms)];
        self.dearest = [self.dearest[0].max(cost[0] as f64), self.dearest[1].max(cost[1] as f64)];
        let left = [now.fuel_limit.saturating_sub(now.fuel_used), now.deadline_ms.saturating_sub(now.elapsed_ms)];
        Some(left.iter().zip(self.dearest).map(|(l, c)| *l as f64 / c.max(1.0)).fold(f64::INFINITY, f64::min))
    }
}

/// Runs entry `entry` with JSON `params`, returning the JSON result.
pub fn execute<H: Host>(host: &mut H, entry: &str, params: &str) -> Result<String, Failure<H::Error>> {
    let library = Library::builtin().map_err(Failure::Internal)?;
    let result = match entry {
        "materials" => materials(&library, parse(params)?)?,
        "apply-material" => apply_material(host, &library, parse(params)?)?,
        "material-report" => material_report(host, &library, parse(params)?)?,
        "solver-benchmark" => solver_benchmark(host, parse(params)?)?,
        "stress-check" => stress_check(host, &library, parse(params)?)?,
        "flow-check" => flow_check(host, parse(params)?, FlowLimits::PLUGIN)?,
        "optimise-plate" => optimise_plate(host, &library, parse(params)?, PlateLimits::PLUGIN)?,
        "bar-bracket" => bar_bracket(host, &library, parse(params)?)?,
        "optimise-block" => optimise_block(host, &library, parse(params)?)?,
        "quick-design" => quick_design(host, &library, parse(params)?)?,
        other => {
            return Err(Failure::refuse(
                "entry",
                Code::BadRequest,
                format!("unknown entry {:?}", truncate(other, 64)),
                "use an entry listed in plugin.json",
            ));
        }
    };
    // lint-allow(flattened-error): the failure carries a message text that SolidCraft shows to the user
    serde_json::to_string(&result).map_err(|e| Failure::Internal(format!("could not encode the result: {e}")))
}

fn parse<T: for<'de> Deserialize<'de>, E>(params: &str) -> Result<T, Failure<E>> {
    let text = if params.trim().is_empty() { "{}" } else { params };
    // lint-allow(flattened-error): the failure carries a message text that SolidCraft shows to the user
    let value: Value =
        serde_json::from_str(text).map_err(|e| Failure::refuse("params", Code::BadRequest, format!("not JSON: {e}"), "send a JSON object"))?;
    if !value.is_object() {
        return Err(Failure::refuse("params", Code::BadRequest, "not a JSON object", "send a JSON object of this entry's fields"));
    }
    // lint-allow(flattened-error): the failure carries a message text that SolidCraft shows to the user
    serde_json::from_value(value).map_err(|e| {
        Failure::refuse("params", Code::BadRequest, e.to_string(), "use only the fields plugin.json lists for this entry, with their types")
    })
}

fn truncate(s: &str, max: usize) -> String {
    s.chars().take(max).collect()
}

// ---------------------------------------------------------------------------------------------
// Field checks from src/schema.rs (generated with plugin.json, so the engine accepts exactly the
// ranges and choices the dialog offers)

fn schema_kind<E>(entry: &str, name: &str) -> Result<crate::schema::Kind, Failure<E>> {
    crate::schema::FIELDS
        .iter()
        .find(|f| f.entry == entry && f.name == name)
        .map(|f| f.kind)
        .ok_or_else(|| Failure::Internal(format!("{entry}.{name} is not in plugin.json")))
}

/// The declared range of a number or integer field.
fn bounds<E>(entry: &str, name: &str) -> Result<(f64, f64), Failure<E>> {
    match schema_kind(entry, name)? {
        crate::schema::Kind::Number { min, max } => Ok((min, max)),
        crate::schema::Kind::Integer { min, max } => Ok((min as f64, max as f64)),
        other => Err(Failure::Internal(format!("{entry}.{name} is {other:?}, not a number"))),
    }
}

/// A number field within its declared range.
fn number<E>(entry: &str, name: &str, v: f64) -> Result<f64, Failure<E>> {
    let (lo, hi) = bounds(entry, name)?;
    number_within(name, v, lo, hi)
}

/// A number field within `lo..=hi`, for an entry that narrows or (for the native tools) widens the
/// declared range.
fn number_within<E>(name: &str, v: f64, lo: f64, hi: f64) -> Result<f64, Failure<E>> {
    if v.is_finite() && (lo..=hi).contains(&v) {
        Ok(v)
    } else {
        Err(Failure::refuse(name, Code::OutOfRange, format!("{name} is {v}, outside {lo} to {hi}"), format!("set {name} from {lo} to {hi}")))
    }
}

/// A whole-number field within its declared range, or `lo..=hi` when given.
fn integer<E>(entry: &str, name: &str, v: usize, within: Option<(usize, usize)>) -> Result<usize, Failure<E>> {
    let (lo, hi) = match within {
        Some(r) => r,
        None => {
            let (lo, hi) = bounds(entry, name)?;
            (lo as usize, hi as usize)
        }
    };
    if (lo..=hi).contains(&v) {
        Ok(v)
    } else {
        Err(Failure::refuse(name, Code::OutOfRange, format!("{name} is {v}, outside {lo} to {hi}"), format!("set {name} from {lo} to {hi}")))
    }
}

/// A choice field: one of its declared words.
fn choice<E>(entry: &str, name: &str, v: &str) -> Result<&'static str, Failure<E>> {
    let crate::schema::Kind::Choice(words) = schema_kind(entry, name)? else {
        return Err(Failure::Internal(format!("{entry}.{name} is not a choice")));
    };
    words.iter().copied().find(|w| *w == v).ok_or_else(|| {
        Failure::refuse(name, Code::NotAChoice, format!("{name} is {:?}, not one of its choices", truncate(v, 32)), format!("use {}", one_of(words)))
    })
}

/// A material field: the library entry for an id.
fn library_material<'l, E>(library: &'l Library, id: &str) -> Result<&'l Material, Failure<E>> {
    library.find(id.trim()).ok_or_else(|| {
        let ids: Vec<&str> = library.materials.iter().map(|m| m.id.as_str()).collect();
        Failure::refuse(
            "material",
            Code::NotInLibrary,
            format!("{:?} is not in the library", truncate(id.trim(), 64)),
            format!("use one of: {}", ids.join(", ")),
        )
    })
}

/// "a, b or c"
fn one_of(words: &[&str]) -> String {
    match words.split_last() {
        Some((last, rest)) if !rest.is_empty() => format!("{} or {last}", rest.join(", ")),
        Some((last, _)) => (*last).to_string(),
        None => String::new(),
    }
}

fn check_bodies<E>(bodies: &[String]) -> Result<(), Failure<E>> {
    if bodies.len() > MAX_BODIES {
        return Err(Failure::refuse(
            "bodies",
            Code::TooMuch,
            format!("more than {MAX_BODIES} bodies"),
            format!("name at most {MAX_BODIES} bodies per call"),
        ));
    }
    for b in bodies {
        if b.trim().is_empty() || b.chars().count() > 256 || b.chars().any(char::is_control) {
            return Err(Failure::refuse(
                "bodies",
                Code::BadText,
                "a body name is empty, too long or has control characters",
                "give each body name as 1-256 printable characters",
            ));
        }
    }
    let unique: BTreeSet<_> = bodies.iter().collect();
    if unique.len() != bodies.len() {
        return Err(Failure::refuse("bodies", Code::Conflict, "a body is named twice", "name each body once"));
    }
    Ok(())
}

/// `body` (one name, from the GUI's text field) and `bodies` (a list, from scripts) together.
fn merge_body<E>(mut bodies: Vec<String>, body: &str) -> Result<Vec<String>, Failure<E>> {
    let body = body.trim();
    if !body.is_empty() {
        if !bodies.is_empty() {
            return Err(Failure::refuse("body", Code::Conflict, "both body and bodies are given", "give body or bodies, not both"));
        }
        bodies.push(body.to_string());
    }
    Ok(bodies)
}

fn round(v: f64, digits: i32) -> f64 {
    let f = 10f64.powi(digits);
    (v * f).round() / f
}

// ---------------------------------------------------------------------------------------------
// materials: list the library (read, no app commands)

#[derive(Debug, Default, Deserialize)]
#[serde(deny_unknown_fields, default)]
struct MaterialsParams {
    family: Option<String>,
    safety_factor: Option<f64>,
}

fn materials<E>(library: &Library, p: MaterialsParams) -> Result<Value, Failure<E>> {
    let sf = number("materials", "safety_factor", p.safety_factor.unwrap_or(2.0))?;
    let family = choice("materials", "family", p.family.as_deref().unwrap_or("any"))?;
    let rows: Vec<Value> =
        library.materials.iter().filter(|m| family == "any" || m.family.as_str() == family).map(|m| material_row(library, m, sf)).collect();
    Ok(json!({ "safety_factor": sf, "count": rows.len(), "materials": rows }))
}

fn material_row(library: &Library, m: &Material, sf: f64) -> Value {
    let s = m.strengths();
    let allowable = s.allowable_mpa(sf);
    let sources: BTreeSet<&str> = m.properties.iter().map(|p| p.source_id.as_str()).collect();
    let illustrative = sources.iter().any(|id| library.sources.get(*id).is_some_and(|src| src.kind == crate::library::SourceKind::Illustrative));
    json!({
        "id": m.id,
        "name": m.name,
        "family": m.family,
        "designation": m.designation,
        "density_g_cm3": s.density_kg_m3.map(|d| round(d / 1000.0, 4)),
        "young_modulus_gpa": s.young_modulus_gpa.map(|v| round(v, 2)),
        "poisson_ratio": s.poisson_ratio,
        "yield_mpa": s.yield_mpa.map(|v| round(v, 1)),
        "tensile_mpa": s.tensile_mpa.map(|v| round(v, 1)),
        "shear_mpa": s.shear_mpa.map(|v| round(v, 1)),
        "across_layers_tensile_mpa": s.z_tensile_mpa.map(|v| round(v, 1)),
        "across_layers_young_modulus_gpa": s.z_young_modulus_gpa.map(|v| round(v, 2)),
        "endurance_limit_mpa": m.endurance().map(|(e, _)| round(e.mpa, 1)),
        "endurance_basis": m.endurance().map(|(e, _)| e.basis),
        "allowable_mpa": allowable.map(|(a, _)| round(a, 1)),
        "allowable_basis": allowable.map(|(_, b)| b),
        "illustrative_values": illustrative,
        "sources": sources,
        "notes": m.notes,
    })
}

// ---------------------------------------------------------------------------------------------
// apply-material: create the library material in the design (once) and assign it (edit)

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct ApplyParams {
    material: String,
    #[serde(default)]
    bodies: Vec<String>,
    /// One body by name (the GUI dialog draws text, not lists). Empty: see `bodies`.
    #[serde(default)]
    body: String,
}

fn apply_material<H: Host>(host: &mut H, library: &Library, mut p: ApplyParams) -> Result<Value, Failure<H::Error>> {
    p.bodies = merge_body(std::mem::take(&mut p.bodies), &p.body)?;
    let material = library_material(library, &p.material)?;
    check_bodies(&p.bodies)?;

    let existing_bodies = body_names(host)?;
    if existing_bodies.is_empty() {
        return Err(Failure::refuse("bodies", Code::NoSuchBody, "the design has no bodies", "make a body first"));
    }
    let bodies = if p.bodies.is_empty() {
        if existing_bodies.len() > MAX_BODIES {
            return Err(Failure::refuse(
                "bodies",
                Code::TooMuch,
                format!("the design has {} bodies, more than the {MAX_BODIES} one call handles", existing_bodies.len()),
                "name the bodies to use",
            ));
        }
        existing_bodies
    } else {
        let known: BTreeSet<&String> = existing_bodies.iter().collect();
        let missing: Vec<&str> = p.bodies.iter().filter(|b| !known.contains(b)).map(String::as_str).take(10).collect();
        if !missing.is_empty() {
            return Err(Failure::refuse(
                "bodies",
                Code::NoSuchBody,
                format!("no body named {}", missing.join(", ")),
                "use the names the design's body list shows",
            ));
        }
        p.bodies
    };

    if host.cancelled() {
        return Err(Failure::Cancelled);
    }
    let (created, material_name) = ensure_material(host, library, material)?;
    if host.cancelled() {
        return Err(Failure::Cancelled);
    }
    host.progress(0.8, "Assigning the material");
    let assigned = host.run("material.assign", &json!({ "bodies": bodies, "material": material_name }))?;
    let assigned_bodies = assigned.get("bodies").cloned().unwrap_or(Value::Array(Vec::new()));
    host.log(Level::Info, &format!("{} assigned to {} bodies", material.name, assigned_bodies.as_array().map_or(0, Vec::len)));
    Ok(json!({
        "material": material.name,
        "material_id": material.id,
        "created": created,
        "bodies": assigned_bodies,
    }))
}

fn body_names<H: Host>(host: &mut H) -> Result<Vec<String>, Failure<H::Error>> {
    let doc = host.run("document.inspect", &json!({ "bodies": "names", "timeline": false }))?;
    let names = doc
        .get("bodies")
        .and_then(Value::as_array)
        .ok_or_else(|| Failure::Internal("document.inspect gave no body list".into()))?
        .iter()
        .filter_map(|b| b.as_str().map(str::to_owned).or_else(|| b.get("name").and_then(Value::as_str).map(str::to_owned)))
        .collect();
    Ok(names)
}

/// Makes sure the design has `material` with exactly the library's card. Returns whether it was
/// created now. A design material of the same name with other values is never overwritten.
/// Makes sure the design has the material; returns whether it was created and the name to assign
/// (the design's own spelling when it already has it under another case or with spaces).
fn ensure_material<H: Host>(host: &mut H, library: &Library, material: &Material) -> Result<(bool, String), Failure<H::Error>> {
    let list = host.run("material.list", &json!({}))?;
    let existing = list
        .get("materials")
        .and_then(Value::as_array)
        .and_then(|all| all.iter().find(|m| m.get("name").and_then(Value::as_str).is_some_and(|n| n.trim().eq_ignore_ascii_case(&material.name))));
    if let Some(existing) = existing {
        if same_material(existing, library, material) {
            host.log(Level::Info, &format!("{} is already in the design", material.name));
            let name = existing.get("name").and_then(Value::as_str).unwrap_or(&material.name).to_string();
            return Ok((false, name));
        }
        return Err(Failure::refuse(
            "material",
            Code::Conflict,
            format!("the design already has a material named {:?} with other values", material.name),
            "rename or delete that material in the design, then apply again",
        ));
    }
    let params = material.create_params(library).ok_or_else(|| Failure::Internal(format!("{} has no density", material.id)))?;
    host.progress(0.4, "Creating the material");
    host.run("material.create", &params)?;
    host.log(Level::Info, &format!("Created material {}", material.name));
    Ok((true, material.name.clone()))
}

/// Whether a `material.list` row carries the same density and card as the library entry.
fn same_material(row: &Value, library: &Library, material: &Material) -> bool {
    let Some(density) = material.density_kg_m3() else { return false };
    let row_density = row.get("density_g_cm3").and_then(Value::as_f64);
    if row_density.is_none_or(|d| (d * 1000.0 - density).abs() > 1e-6 * density) {
        return false;
    }
    let Some(card) = row.get("physical_card") else { return false };
    let ours = material.card(library);
    let props = |c: &Value| -> Option<Vec<crate::library::Property>> { serde_json::from_value(c.get("properties")?.clone()).ok() };
    card.get("designation") == ours.get("designation")
        && card.get("family") == ours.get("family")
        && props(card).is_some()
        && props(card) == props(&ours)
}

// ---------------------------------------------------------------------------------------------
// material-report: mass, material and allowable stress per body (read)

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct ReportParams {
    #[serde(default)]
    bodies: Vec<String>,
    #[serde(default)]
    body: String,
    #[serde(default = "default_sf")]
    safety_factor: f64,
}

fn default_sf() -> f64 {
    2.0
}

fn material_report<H: Host>(host: &mut H, library: &Library, mut p: ReportParams) -> Result<Value, Failure<H::Error>> {
    p.bodies = merge_body(std::mem::take(&mut p.bodies), &p.body)?;
    let sf = number("material-report", "safety_factor", p.safety_factor)?;
    check_bodies(&p.bodies)?;
    let args = if p.bodies.is_empty() { json!({}) } else { json!({ "bodies": p.bodies }) };
    let measured = host.run("inspect.measure", &args)?;
    let rows = measured.get("bodies").and_then(Value::as_array).ok_or_else(|| Failure::Internal("inspect.measure gave no body list".into()))?;

    let mut total_mass = 0.0;
    let mut report = Vec::with_capacity(rows.len());
    for b in rows {
        let name = b.get("name").and_then(Value::as_str).unwrap_or("?");
        if let Some(error) = b.get("error").and_then(Value::as_str) {
            report.push(json!({ "body": name, "error": error }));
            continue;
        }
        let material = b.get("material").and_then(Value::as_str);
        let mass = b.get("mass_g").and_then(Value::as_f64);
        total_mass += mass.unwrap_or(0.0);
        // Strengths come from the library, matched by the material's name. SolidCraft 0.42 does
        // not class material.list or material.inspect as read-only, so a read entry can't read the
        // design's card. The density SolidCraft measured with guards against a same-named
        // material whose values were changed in the design.
        let entry = material.and_then(|m| library.materials.iter().find(|l| l.name.eq_ignore_ascii_case(m.trim())));
        let density = b.get("density_g_cm3").and_then(Value::as_f64);
        let (s, note) = match entry {
            None => (Default::default(), Some("not a library material, so no strength values; apply one with apply-material")),
            Some(l) => match (l.density_kg_m3(), density) {
                (Some(lib), Some(d)) if (d * 1000.0 - lib).abs() <= 1e-6 * lib => (l.strengths(), None),
                _ => (Default::default(), Some("this material's density differs from the library entry of that name; strengths left out")),
            },
        };
        let allowable = s.allowable_mpa(sf);
        report.push(json!({
            "body": name,
            "material": material,
            "library_id": entry.map(|l| l.id.as_str()),
            "closed": b.get("closed"),
            "volume_mm3": b.get("volume_mm3"),
            "mass_g": mass,
            "young_modulus_gpa": s.young_modulus_gpa.map(|v| round(v, 2)),
            "yield_mpa": s.yield_mpa.map(|v| round(v, 1)),
            "tensile_mpa": s.tensile_mpa.map(|v| round(v, 1)),
            "allowable_mpa": allowable.map(|(a, _)| round(a, 1)),
            "allowable_basis": allowable.map(|(_, b)| b),
            "note": note,
        }));
    }
    Ok(json!({
        "safety_factor": sf,
        "body_count": report.len(),
        "total_mass_g": round(total_mass, 3),
        "bodies": report,
        "stress_analysis": "not done: this report gives allowable stress only; no solver has run",
    }))
}

// ---------------------------------------------------------------------------------------------
// solver-benchmark: run 2D SIMP on a standard test case and report the work done (read, no app
// commands). Time is measured outside (solidcraft-cli --timings): without the clock permission
// the plugin's clock is a fixed epoch.

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields, default)]
pub struct BenchParams {
    pub nx: usize,
    pub ny: usize,
    pub iterations: usize,
    pub load: String,
    pub volfrac: f64,
    pub rmin: f64,
    pub cg_tol: f64,
    pub cg_max: usize,
    pub picture: bool,
    pub solver: String,
    /// Profiling: run only one part `repeat` times ("apply", "setup", "vcycle") instead of SIMP.
    pub part: String,
    pub repeat: usize,
}

impl Default for BenchParams {
    fn default() -> Self {
        Self {
            nx: 60,
            ny: 30,
            iterations: 50,
            load: "cantilever".into(),
            volfrac: 0.5,
            rmin: 1.5,
            cg_tol: 1e-6,
            cg_max: 20_000,
            picture: true,
            solver: "multigrid".into(),
            part: String::new(),
            repeat: 1,
        }
    }
}

impl BenchParams {
    pub fn problem<E>(&self) -> Result<gde_core::topo2d::Problem, Failure<E>> {
        use gde_core::topo2d::{LoadCase, Problem, Solver};
        const E: &str = "solver-benchmark";
        let solver = if choice(E, "solver", &self.solver)? == "jacobi" { Solver::Jacobi } else { Solver::Multigrid };
        let load = if choice(E, "load", &self.load)? == "mbb" { LoadCase::Mbb } else { LoadCase::Cantilever };
        for (field, v) in [("nx", self.nx), ("ny", self.ny), ("iterations", self.iterations), ("cg_max", self.cg_max)] {
            integer(E, field, v, None)?;
        }
        for (field, v) in [("volfrac", self.volfrac), ("rmin", self.rmin), ("cg_tol", self.cg_tol)] {
            number(E, field, v)?;
        }
        let p = Problem {
            nx: self.nx,
            ny: self.ny,
            volfrac: self.volfrac,
            penal: 3.0,
            rmin: self.rmin,
            nu: 0.3,
            load,
            max_iterations: self.iterations,
            change_tol: 0.0,
            cg_tol: self.cg_tol,
            cg_max: self.cg_max,
            solver,
            beta_final: 0.0,
            beta_every: 30,
            tip_rows: 0,
            coarse_budget: 0,
            pad_rows: 0,
            custom: Default::default(),
            mirror_x: false,
            mirror_y: false,
            repeat_x: 1,
            repeat_y: 1,
            build: gde_core::overhang::Build::None,
            goal: gde_core::topo2d::Goal::default(),
        };
        p.check().map_err(|reason| Failure::refuse("params", Code::Conflict, reason, "change the fields the message names"))?;
        Ok(p)
    }
}

/// The benchmark's JSON report for a finished run.
pub fn bench_report(p: &gde_core::topo2d::Problem, out: &gde_core::topo2d::Outcome, picture: bool) -> Value {
    let cg: Vec<usize> = out.history.iter().map(|i| i.cg_iterations).collect();
    let total_cg: usize = cg.iter().sum();
    let elements = p.nx * p.ny;
    let compliance: Vec<f64> = out.history.iter().map(|i| round(i.compliance, 4)).collect();
    json!({
        "elements": elements,
        "dofs": p.ndof(),
        "design_iterations": out.history.len(),
        "cg_iterations_total": total_cg,
        "cg_iterations_per_design_iteration": cg,
        "all_solves_converged": out.history.iter().all(|i| i.cg_stop == Stop::Converged),
        "solver": match p.solver { gde_core::topo2d::Solver::Jacobi => "jacobi", gde_core::topo2d::Solver::Multigrid => "multigrid", gde_core::topo2d::Solver::Gpu => "gpu" },
        "multigrid_levels": out.history.first().map(|i| i.levels),
        // One stiffness product touches every element once: 8x8 multiply-adds per element.
        "element_products": (total_cg + out.history.len()) * elements,
        "compliance_first": compliance.first(),
        "compliance_last": compliance.last(),
        "volume_last": out.history.last().map(|i| round(i.volume, 4)),
        "change_last": out.history.last().map(|i| round(i.change, 4)),
        "cancelled": out.cancelled,
        "picture": if picture { json!(gde_core::topo2d::ascii(&out.density, p.nx, p.ny, 60)) } else { Value::Null },
    })
}

/// Cells x iterations one benchmark call may do inside SolidCraft (1e11 fuel, 30 s), measured 22 Nov
/// 2026 at cg_tol 1e-6: multigrid 160x80x100 fits and 240x80x100 runs out; Jacobi 60x30x100 just fits.
/// shortcut: a tighter cg_tol than 1e-6 costs more than this counts; measure again if that is needed.
const MAX_BENCH_WORK_MULTIGRID: usize = 1_500_000;
const MAX_BENCH_WORK_JACOBI: usize = 150_000;
/// Cells x repeats of one part (`part`): a set-up costs about 16 000 fuel per cell, the dearest part.
const MAX_BENCH_PART_WORK: usize = 3_000_000;

fn solver_benchmark<H: Host>(host: &mut H, b: BenchParams) -> Result<Value, Failure<H::Error>> {
    let p = b.problem()?;
    let cells = p.nx * p.ny;
    if !b.part.is_empty() {
        if !(1..=10_000).contains(&b.repeat) {
            return Err(Failure::refuse(
                "repeat",
                Code::OutOfRange,
                format!("repeat is {}, outside 1 to 10000", b.repeat),
                "set repeat from 1 to 10000",
            ));
        }
        if cells.saturating_mul(b.repeat) > MAX_BENCH_PART_WORK {
            return Err(Failure::refuse(
                "repeat",
                Code::TooMuch,
                format!("nx x ny x repeat is over {MAX_BENCH_PART_WORK}, more than the fuel allows"),
                "lower repeat, nx or ny",
            ));
        }
        let levels = gde_core::topo2d::profile_part(&p, &b.part, b.repeat)
            .map_err(|reason| Failure::refuse("part", Code::NotAChoice, reason, "use apply, setup or vcycle"))?;
        return Ok(json!({ "part": b.part, "repeat": b.repeat, "elements": p.nx * p.ny, "dofs": p.ndof(), "multigrid_levels": levels }));
    }
    let max_work = if p.solver == gde_core::topo2d::Solver::Jacobi { MAX_BENCH_WORK_JACOBI } else { MAX_BENCH_WORK_MULTIGRID };
    if cells.saturating_mul(p.max_iterations) > max_work {
        return Err(Failure::refuse(
            "iterations",
            Code::TooMuch,
            format!("nx x ny x iterations is over {max_work}, more than the fuel allows with this solver"),
            "lower iterations, nx or ny",
        ));
    }
    if host.cancelled() {
        return Err(Failure::Cancelled);
    }
    let total = p.max_iterations;
    let out = gde_core::topo2d::optimise(&p, |it, i| {
        host.progress((it + 1) as f32 / total as f32, &format!("Iteration {} of {total}, compliance {:.3}", it + 1, i.compliance));
        !host.cancelled()
    });
    if out.cancelled {
        return Err(Failure::Cancelled);
    }
    Ok(bench_report(&p, &out, b.picture))
}

// ---------------------------------------------------------------------------------------------
// stress-check: plane-stress analysis of a flat body under one load (read)

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields, default)]
pub struct StressParams {
    pub body: String,
    pub fixed: String,
    pub load: String,
    pub force_x: f64,
    pub force_y: f64,
    pub force_z: f64,
    pub safety_factor: f64,
    pub material: String,
    pub plane: String,
    pub resolution: usize,
    pub picture: bool,
    /// Solve again at half the resolution and say whether the answer has settled with the grid.
    pub verify: bool,
    /// Fatigue check: none, pulsating (0 to the full force) or reversed (the full force both ways).
    pub cycling: String,
}

impl Default for StressParams {
    fn default() -> Self {
        Self {
            body: String::new(),
            fixed: String::new(),
            load: String::new(),
            force_x: 0.0,
            force_y: -100.0,
            force_z: 0.0,
            safety_factor: 2.0,
            material: "body".into(),
            plane: "auto".into(),
            resolution: 240,
            picture: true,
            verify: false,
            cycling: "none".into(),
        }
    }
}

/// A fatigue check of the peak: the stress amplitude and mean of the cycling load, Goodman against
/// the material's endurance limit.
#[derive(Debug, Clone, PartialEq)]
pub struct FatigueCheck {
    pub cycling: &'static str,
    pub amplitude_mpa: f64,
    pub mean_mpa: f64,
    pub endurance_mpa: Option<f64>,
    pub cycles: Option<f64>,
    pub basis: Option<&'static str>,
    pub source: Option<String>,
    pub tensile_mpa: Option<f64>,
    /// None when the material has no fatigue data.
    pub safety_factor: Option<f64>,
}

impl FatigueCheck {
    fn to_json(&self, needed: f64) -> Value {
        json!({
            "cycling": self.cycling,
            "amplitude_mpa": round(self.amplitude_mpa, 3),
            "mean_mpa": round(self.mean_mpa, 3),
            "endurance_limit_mpa": self.endurance_mpa.map(|v| round(v, 1)),
            "endurance_cycles": self.cycles,
            "endurance_basis": self.basis,
            "endurance_source": self.source,
            "tensile_strength_mpa": self.tensile_mpa.map(|v| round(v, 1)),
            "safety_factor": self.safety_factor.map(|v| round(v, 3)),
            "passes": self.safety_factor.map(|v| v >= needed),
            "method": "Goodman line, tensile mean stress only: safety factor = 1 / (amplitude / endurance limit + mean / tensile strength); with no mean stress (reversed) it is endurance limit / amplitude. Amplitude and mean come from the peak von Mises stress of this check, scaled linearly; von Mises has no sign, so the mean counts as tensile (conservative). High-cycle fatigue of the smooth material only: no notch, surface, size or reliability factors, no printed-metal effects (roughness, porosity). With no fatigue data for the material there is no fatigue check and no pass.",
        })
    }
}

/// The fatigue check of a peak von Mises stress `peak_mpa` under `cycling` ("none" gives None).
pub fn fatigue_check(cycling: &'static str, peak_mpa: f64, material: &Material) -> Option<FatigueCheck> {
    let (amplitude, mean) = match cycling {
        "pulsating" => gde_core::fatigue::cycle(peak_mpa, false),
        "reversed" => gde_core::fatigue::cycle(peak_mpa, true),
        _ => return None,
    };
    let tensile = material.strengths().tensile_mpa;
    let endurance = material.endurance();
    let safety_factor = endurance.and_then(|(e, _)| gde_core::fatigue::goodman(amplitude, mean, e.mpa, tensile));
    Some(FatigueCheck {
        cycling,
        amplitude_mpa: amplitude,
        mean_mpa: mean,
        endurance_mpa: endurance.map(|(e, _)| e.mpa),
        cycles: endurance.map(|(e, _)| e.cycles),
        basis: endurance.map(|(e, _)| e.basis),
        source: endurance.map(|(_, s)| s.to_string()),
        tensile_mpa: tensile,
        safety_factor,
    })
}

/// The lowest grid the stress check solves on; verify needs twice this.
const VERIFY_MIN_RESOLUTION: usize = 10;

/// How much the peak stress and the largest displacement may move between half and full resolution for
/// the check to count as settled with the grid.
const VERIFY_PEAK_TOL: f64 = 0.05;
const VERIFY_DISP_TOL: f64 = 0.02;

/// Compares a check with the same check at half the resolution: `converged` only when both the peak
/// stress and the largest displacement moved less than their tolerance, else `unverifiable` with the
/// reason (then no pass/fail verdict is given).
fn verify_report(fine: &gde_core::stress2d::Output, coarse: &gde_core::stress2d::Output, coarse_resolution: usize) -> Value {
    let change = |a: f64, b: f64| if a.abs() > 0.0 { (a - b).abs() / a.abs() } else { f64::INFINITY };
    let (peak, disp) = (change(fine.max_vm, coarse.max_vm), change(fine.max_disp, coarse.max_disp));
    let reason = if !(fine.converged() && coarse.converged()) {
        Some("a solve did not converge".to_string())
    } else if disp.is_nan() || disp > VERIFY_DISP_TOL {
        Some(format!(
            "the largest displacement moves {:.1} % between the two resolutions (at most {:.0} % allowed)",
            100.0 * disp,
            100.0 * VERIFY_DISP_TOL
        ))
    } else if peak.is_nan() || peak > VERIFY_PEAK_TOL {
        Some(format!(
            "the peak stress moves {:.1} % between the two resolutions (at most {:.0} % allowed): likely a sharp inside corner or the load or support edge; round the corner, or raise the resolution",
            100.0 * peak,
            100.0 * VERIFY_PEAK_TOL
        ))
    } else {
        None
    };
    json!({
        "status": if reason.is_none() { "converged" } else { "unverifiable" },
        "reason": reason,
        "coarse_resolution": coarse_resolution,
        "coarse_max_von_mises_mpa": round(coarse.max_vm, 3),
        "coarse_max_displacement_mm": round(coarse.max_disp, 5),
        "peak_stress_change": round(peak, 4),
        "displacement_change": round(disp, 4),
        "tolerance": { "peak_stress": VERIFY_PEAK_TOL, "displacement": VERIFY_DISP_TOL },
    })
}

/// The body a read entry checks: the one named, or the design's only body; it must be closed.
/// Gives its name and its `inspect.measure` row.
pub fn one_body<H: Host>(host: &mut H, name: &str) -> Result<(String, Value), Failure<H::Error>> {
    if name.chars().count() > 256 || name.chars().any(char::is_control) {
        return Err(Failure::refuse(
            "body",
            Code::BadText,
            "the body name is too long or has control characters",
            "give the body name as at most 256 printable characters",
        ));
    }

    let args = if name.trim().is_empty() { json!({}) } else { json!({ "bodies": [name.trim()] }) };
    let measured = host.run("inspect.measure", &args)?;
    let rows: Vec<&Value> = measured.get("bodies").and_then(Value::as_array).map(|r| r.iter().collect()).unwrap_or_default();
    let row = match rows.as_slice() {
        [one] => *one,
        [] if name.trim().is_empty() => return Err(Failure::refuse("body", Code::NoSuchBody, "the design has no bodies", "make the part first")),
        [] => {
            return Err(Failure::refuse(
                "body",
                Code::NoSuchBody,
                format!("no body named {}", truncate(name.trim(), 64)),
                "use a name from the design's body list",
            ));
        }
        many => {
            let names: Vec<&str> = many.iter().filter_map(|b| b.get("name").and_then(Value::as_str)).take(10).collect();
            return Err(Failure::refuse("body", Code::NoSuchBody, "the design has several bodies", format!("name one: {}", names.join(", "))));
        }
    };
    let body = row.get("name").and_then(Value::as_str).unwrap_or_default().to_string();
    if let Some(error) = row.get("error").and_then(Value::as_str) {
        return Err(Failure::refuse("body", Code::BadGeometry, format!("{body} cannot be measured: {error}"), "repair or rebuild the body"));
    }
    if row.get("closed").and_then(Value::as_bool) == Some(false) {
        return Err(Failure::refuse(
            "body",
            Code::BadGeometry,
            format!("{body} is not closed, so it has no inside to analyse"),
            "close the body (a solid, not a surface)",
        ));
    }
    Ok((body, row.clone()))
}

/// The body's triangle mesh, at a tolerance from its size; at most `max_triangles` triangles.
pub fn body_mesh<H: Host>(
    host: &mut H,
    body: &str,
    row: &Value,
    max_triangles: usize,
) -> Result<(Vec<gde_core::stress2d::P3>, Vec<[u32; 3]>), Failure<H::Error>> {
    let longest = row
        .get("bbox")
        .and_then(|b| Some((b.get("min")?.as_array()?.clone(), b.get("max")?.as_array()?.clone())))
        .map(|(lo, hi)| lo.iter().zip(&hi).filter_map(|(l, h)| Some(h.as_f64()? - l.as_f64()?)).fold(0.0, f64::max))
        .unwrap_or(100.0);
    let mesh = host.run("model.mesh", &json!({ "body": body, "tolerance": (longest / 400.0).max(0.05) }))?;
    let positions: Vec<gde_core::stress2d::P3> = mesh
        .get("positions")
        .and_then(Value::as_array)
        // all or nothing: a skipped vertex would shift every later index and give a wrong shape without an error
        .map(|ps| ps.iter().map(|p| Some([p.get(0)?.as_f64()?, p.get(1)?.as_f64()?, p.get(2)?.as_f64()?])).collect::<Option<Vec<_>>>())
        .unwrap_or(Some(Vec::new()))
        .ok_or_else(|| {
            Failure::refuse("body", Code::BadGeometry, format!("{body}'s mesh has a vertex that is not three numbers"), "repair or rebuild the body")
        })?;
    let triangles: Vec<[u32; 3]> = mesh
        .get("triangles")
        .and_then(Value::as_array)
        .map(|ts| {
            ts.iter()
                .map(|t| {
                    let i = |k: usize| t.get(k)?.as_u64().and_then(|v| u32::try_from(v).ok());
                    Some([i(0)?, i(1)?, i(2)?])
                })
                .collect::<Option<Vec<_>>>()
        })
        .unwrap_or(Some(Vec::new()))
        .ok_or_else(|| {
            Failure::refuse(
                "body",
                Code::BadGeometry,
                format!("{body}'s mesh has a triangle that is not three vertex numbers"),
                "repair or rebuild the body",
            )
        })?;
    if triangles.len() > max_triangles {
        return Err(Failure::refuse(
            "body",
            Code::TooMuch,
            format!("{body}'s mesh has {} triangles, more than the {max_triangles} this check handles", triangles.len()),
            "simplify the body",
        ));
    }
    Ok((positions, triangles))
}

fn stress_check<H: Host>(host: &mut H, library: &Library, p: StressParams) -> Result<Value, Failure<H::Error>> {
    use gde_core::stress2d::{Face, FaceGeom, Input, PlaneChoice, check};
    const E: &str = "stress-check";
    let sf = number(E, "safety_factor", p.safety_factor)?;
    integer(E, "resolution", p.resolution, None)?;
    // verify compares with half the cells; below 20 that half would be clamped to the lowest grid (10), so
    // at 10 the check would compare the grid with itself and always read "converged"
    if p.verify && p.resolution < 2 * VERIFY_MIN_RESOLUTION {
        return Err(Failure::refuse(
            "resolution",
            Code::OutOfRange,
            format!(
                "verify solves again at half the cells, so it needs a resolution of at least {} (got {})",
                2 * VERIFY_MIN_RESOLUTION,
                p.resolution
            ),
            "raise the resolution, or check without verify",
        ));
    }
    let plane = match choice(E, "plane", &p.plane)? {
        "xy" => PlaneChoice::Xy,
        "xz" => PlaneChoice::Xz,
        "yz" => PlaneChoice::Yz,
        _ => PlaneChoice::Auto,
    };
    for (field, value) in [("fixed", &p.fixed), ("load", &p.load)] {
        if value.trim().is_empty() || value.chars().count() > 2048 || value.chars().any(char::is_control) {
            return Err(Failure::refuse(
                field,
                Code::BadText,
                format!("{field} is empty, too long or has control characters"),
                "name a face (e.g. F1:-x), its number, or a side such as -x; several with commas",
            ));
        }
    }
    let force = [number(E, "force_x", p.force_x)?, number(E, "force_y", p.force_y)?, number(E, "force_z", p.force_z)?];
    let cycling = choice("stress-check", "cycling", &p.cycling)?;
    // The body and its material.
    host.progress(0.05, "Reading the body");
    let (body, row) = one_body(host, &p.body)?;
    let body_material = row.get("material").and_then(Value::as_str).unwrap_or("");
    let (material, source) = if p.material == "body" {
        let entry = library.materials.iter().find(|m| m.name.eq_ignore_ascii_case(body_material.trim())).ok_or_else(|| {
            Failure::refuse(
                "material",
                Code::MissingValues,
                format!("{body}'s material ({body_material}) has no strength values"),
                "apply a library material first, or pick one here",
            )
        })?;
        // the same rule as material-report: a name alone is not enough, the measured density must match
        let density = row.get("density_g_cm3").and_then(Value::as_f64);
        let matches = matches!((entry.density_kg_m3(), density), (Some(lib), Some(d)) if (d * 1000.0 - lib).abs() <= 1e-6 * lib);
        if !matches {
            return Err(Failure::refuse(
                "material",
                Code::MissingValues,
                format!("{body}'s material is named {} but its values do not match the library's", entry.name),
                "pick the material here",
            ));
        }
        (entry, "the body's material")
    } else {
        let entry = library_material(library, &p.material)?;
        (entry, "chosen for this check")
    };
    let s = material.strengths();
    let (Some(e_gpa), Some(nu)) = (s.young_modulus_gpa, s.poisson_ratio) else {
        return Err(Failure::refuse(
            "material",
            Code::MissingValues,
            format!("{} has no stiffness values", material.name),
            "pick a material with a Young's modulus",
        ));
    };
    let (strength, basis) = match (s.yield_mpa, s.tensile_mpa) {
        (Some(y), _) => (y, "yield_strength"),
        (None, Some(t)) => (t, "tensile_strength"),
        _ => {
            return Err(Failure::refuse(
                "material",
                Code::MissingValues,
                format!("{} has no strength values", material.name),
                "pick a material with a yield or tensile strength",
            ));
        }
    };

    // Geometry and faces.
    if host.cancelled() {
        return Err(Failure::Cancelled);
    }
    host.progress(0.15, "Reading the mesh and faces");
    let (positions, triangles) = body_mesh(host, &body, &row, MAX_STRESS_TRIANGLES)?;
    let faces_json = host.run("model.faces", &json!({ "body": body }))?;
    let p3 = |v: Option<&Value>| -> Option<gde_core::stress2d::P3> {
        let a = v?.as_array()?;
        Some([a.first()?.as_f64()?, a.get(1)?.as_f64()?, a.get(2)?.as_f64()?])
    };
    let faces: Vec<Face> = faces_json
        .get("faces")
        .and_then(Value::as_array)
        .map(|fs| {
            fs.iter()
                .filter_map(|f| {
                    let geom = if let Some(n) = p3(f.get("plane_normal")) {
                        FaceGeom::Plane { normal: n }
                    } else if let Some(c) = f.get("cylinder") {
                        FaceGeom::Cylinder { axis: p3(c.get("axis"))?, origin: p3(c.get("origin"))?, radius: c.get("radius")?.as_f64()? }
                    } else {
                        FaceGeom::Other
                    };
                    Some(Face {
                        index: usize::try_from(f.get("index")?.as_u64()?).ok()?,
                        name: f.get("name")?.as_str()?.to_string(),
                        centroid: p3(f.get("centroid"))?,
                        area: f.get("area")?.as_f64()?,
                        geom,
                    })
                })
                .collect()
        })
        .unwrap_or_default();
    if host.cancelled() {
        return Err(Failure::Cancelled);
    }
    host.progress(0.3, "Solving");
    let input = Input {
        positions: &positions,
        triangles: &triangles,
        faces: &faces,
        plane,
        resolution: p.resolution,
        fixed: &p.fixed,
        load: &p.load,
        force,
        e_mpa: e_gpa * 1000.0,
        nu,
    };
    let out = check(&input)
        .map_err(|reason| Failure::refuse("check", Code::Conflict, reason, "change the faces, the force or the plane the message names"))?;
    // verify: the same case at half the resolution; settled when peak and displacement barely move
    let verification = if p.verify {
        if host.cancelled() {
            return Err(Failure::Cancelled);
        }
        host.progress(0.8, "Verifying at half the resolution");
        let coarse_resolution = p.resolution / 2;
        let coarse = check(&Input { resolution: coarse_resolution, ..input })
            // lint-allow(flattened-error): the failure carries a message text that SolidCraft shows to the user
            .map_err(|reason| {
                Failure::refuse(
                    "verify",
                    Code::NoResult,
                    format!("the check at half the resolution failed: {reason}"),
                    "raise the resolution, or check without verify",
                )
            })?;
        Some(verify_report(&out, &coarse, coarse_resolution))
    } else {
        None
    };
    host.progress(1.0, "Done");

    let found_sf = if out.max_vm > 0.0 { strength / out.max_vm } else { f64::INFINITY };
    let fatigue = fatigue_check(cycling, out.max_vm, material);
    // a pass needs a real check: a converged solve, a measured peak, and a force that mostly lies in the plate
    let total = force.iter().map(|f| f * f).sum::<f64>().sqrt();
    let through = force.get(out.axes[2]).copied().unwrap_or(0.0).abs();
    let unverified = verification.as_ref().filter(|v| v["status"] != "converged").map(|v| v["reason"].as_str().unwrap_or("").to_string());
    let not_checked = if !out.converged() {
        Some(format!("the solver did not converge ({})", out.stop.name()))
    } else if let Some(why) = unverified {
        Some(format!("verify: {why}"))
    } else if !(out.max_vm.is_finite() && out.max_vm > 0.0) {
        Some("no stress was measured".to_string())
    } else if through > MAX_THROUGH_SHARE * total {
        Some(format!("{:.0} % of the force points through the plate, which a plane-stress check does not cover", 100.0 * through / total))
    } else if let Some(f) = &fatigue
        && f.safety_factor.is_none()
    {
        Some(format!("no fatigue data for {}, so the cycling load cannot be checked", material.name))
    } else {
        None
    };
    let fatigue_passes = fatigue.as_ref().is_none_or(|f| f.safety_factor.is_some_and(|v| v >= sf));
    let passes = not_checked.is_none() && found_sf >= sf && fatigue_passes;
    let axis = |k: usize| ["x", "y", "z"].get(k).copied().unwrap_or("?");
    let plane_name = format!("{}{}", axis(out.axes[0]), axis(out.axes[1]));
    let pt = |v: [f64; 3]| v.map(|c| round(c, 2));
    let verdict = format!(
        "{}: peak {:.1} MPa against {:.0} MPa {} gives a safety factor of {:.2} (needed {:.2})",
        match &not_checked {
            Some(why) => format!("Not checked ({why})"),
            None if passes => "Passes".to_string(),
            None => "Does not pass".to_string(),
        },
        out.max_vm,
        strength,
        if basis == "yield_strength" { "yield" } else { "tensile strength" },
        found_sf,
        sf
    ) + &match fatigue.as_ref().and_then(|f| f.safety_factor.map(|v| (f, v))) {
        Some((f, v)) => {
            format!("; fatigue ({}): safety factor {v:.2} against an endurance limit of {:.0} MPa", f.cycling, f.endurance_mpa.unwrap_or(0.0))
        }
        None => String::new(),
    };
    host.log(Level::Info, &verdict);
    Ok(json!({
        "verdict": verdict,
        "passes": passes,
        "body": body,
        "material": material.name,
        "material_source": source,
        "strength_mpa": strength,
        "strength_basis": basis,
        "safety_factor_needed": sf,
        "safety_factor_found": if found_sf.is_finite() { json!(round(found_sf, 3)) } else { Value::Null },
        "max_von_mises_mpa": round(out.max_vm, 3),
        "max_von_mises_at_mm": pt(out.max_vm_at),
        "peak_read": match out.peak_read {
            gde_core::stress2d::PeakRead::Surface => json!({ "method": "surface" }),
            gde_core::stress2d::PeakRead::Extrapolated { r_mm } => json!({ "method": "extrapolated to the edge of a support", "r_mm": round(r_mm, 3) }),
        },
        "singular_peak_mpa": out.singular_peak.map(|v| round(v, 3)),
        "fatigue": fatigue.as_ref().map(|f| f.to_json(sf)),
        "p99_von_mises_mpa": round(out.p99_vm, 3),
        "max_displacement_mm": round(out.max_disp, 5),
        "max_displacement_at_mm": pt(out.max_disp_at),
        "plane": plane_name,
        "thickness_mm": round(out.thickness, 4),
        "grid": { "cells_x": out.nx, "cells_y": out.ny, "cell_mm": round(out.cell, 4), "material_cells": out.solid_cells },
        "supports": { "faces": p.fixed.trim(), "grid_nodes": out.fixed_nodes },
        "load": { "faces": p.load.trim(), "grid_nodes": out.load_nodes, "force_n": force },
        "solver": { "cg_iterations": out.cg_iterations, "converged": out.converged(), "stop": out.stop.name() },
        "warnings": out.warnings,
        "verification": verification,
        "picture": if p.picture { json!(out.picture) } else { Value::Null },
        "method": "2D plane stress on a grid through the part's plane: linear elastic, small deflections, rigid supports, the load spread evenly over the load face (on a hole: over the side the force pushes toward, as a pin bears). The peak is read at the surface of the part (a plane fitted to the stress of the cells next to an edge, evaluated on the edge), so it does not depend on where a round edge falls on the grid. Where a flat support meets a free edge (the corners of a clamped edge) the stress is singular: it grows with every finer grid. There the peak is extrapolated to that point from the peaks beyond r and 2r of it (2 P(r) - P(2r), r = 0.6 x the support face's length in the plane), and the singular value is only reported (singular_peak_mpa). A support on a hole keeps the surface peak. A design check, not a certified analysis.",
    }))
}

// ---------------------------------------------------------------------------------------------
// flow-check: Stokes flow through a flat fluid passage (read)

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields, default)]
pub struct FlowParams {
    pub body: String,
    pub inlet: String,
    pub outlet: String,
    pub mean_speed: f64,
    pub viscosity: f64,
    pub density: f64,
    pub plane: String,
    pub resolution: usize,
    pub picture: bool,
}

impl Default for FlowParams {
    fn default() -> Self {
        Self {
            body: String::new(),
            inlet: "-x".into(),
            outlet: "+x".into(),
            mean_speed: 1.0,
            viscosity: 0.1,
            density: 900.0,
            plane: "auto".into(),
            resolution: 128,
            picture: true,
        }
    }
}

/// How far one flow check may go: inside SolidCraft (plugin.json's resolution, a grid cap and the fuel) or
/// outside it, in the `flowcheck` tool (no fuel, a grid up to flow2d's own cap).
#[derive(Clone, Copy, Debug)]
pub struct FlowLimits {
    pub max_resolution: usize,
    pub check: gde_core::flowcheck::Limits,
}

impl FlowLimits {
    pub const PLUGIN: FlowLimits = FlowLimits { max_resolution: 1024, check: gde_core::flowcheck::Limits::PLUGIN };
    /// Any resolution whose grid fits (the raster gives each side at least 8 cells).
    pub const NATIVE: FlowLimits = FlowLimits { max_resolution: gde_core::flow2d::MAX_CELLS / 8, check: gde_core::flowcheck::Limits::NATIVE };
}

/// The `flowcheck` command line that runs these settings outside SolidCraft, without the plugin's fuel.
fn flowcheck_command(p: &FlowParams, body: &str) -> String {
    let words = [
        "flowcheck design=DESIGN.sc".to_string(),
        shell_word(&format!("body={body}")),
        format!("inlet={} outlet={}", p.inlet, p.outlet),
        format!("mean_speed={} viscosity={} density={}", p.mean_speed, p.viscosity, p.density),
        format!("plane={} resolution={}", p.plane, p.resolution),
    ];
    format!(
        "save the design (DESIGN.sc), then run {} (build flowcheck once with cargo build --release in the plugin's repository; a higher resolution works there too)",
        words.join(" ")
    )
}

pub fn flow_check<H: Host>(host: &mut H, p: FlowParams, limits: FlowLimits) -> Result<Value, Failure<H::Error>> {
    use gde_core::flowcheck::{Input, check};
    use gde_core::stress2d::PlaneChoice;
    const E: &str = "flow-check";
    let inlet = choice(E, "inlet", &p.inlet)?;
    let outlet = choice(E, "outlet", &p.outlet)?;
    let mean_speed = number(E, "mean_speed", p.mean_speed)?;
    let viscosity = number(E, "viscosity", p.viscosity)?;
    let density = number(E, "density", p.density)?;
    // the native tool widens plugin.json's maximum (FlowLimits::PLUGIN's)
    integer(E, "resolution", p.resolution, Some((bounds(E, "resolution")?.0 as usize, limits.max_resolution)))?;
    let plane = match choice(E, "plane", &p.plane)? {
        "xy" => PlaneChoice::Xy,
        "xz" => PlaneChoice::Xz,
        "yz" => PlaneChoice::Yz,
        _ => PlaneChoice::Auto,
    };
    host.progress(0.05, "Reading the body");
    let (body, row) = one_body(host, &p.body)?;
    if host.cancelled() {
        return Err(Failure::Cancelled);
    }
    host.progress(0.15, "Reading the mesh");
    let (positions, triangles) = body_mesh(host, &body, &row, MAX_STRESS_TRIANGLES)?;
    if host.cancelled() {
        return Err(Failure::Cancelled);
    }
    host.progress(0.3, "Solving the flow");
    let input = Input {
        positions: &positions,
        triangles: &triangles,
        plane,
        resolution: p.resolution,
        inlet,
        outlet,
        viscosity,
        density,
        mean_speed,
        limits: limits.check,
    };
    let in_plugin = limits.check.fuel.is_some();
    let out = check(&input).map_err(|reason| {
        if !reason.contains("cells") {
            Failure::refuse("check", Code::Conflict, reason, "change the sides, the plane or the resolution the message names")
        } else if in_plugin {
            Failure::refuse("check", Code::TooMuch, reason, format!("lower the resolution, or {}", flowcheck_command(&p, &body)))
        } else {
            Failure::refuse("check", Code::TooMuch, reason, "lower the resolution")
        }
    })?;
    host.progress(1.0, "Done");
    let converged = out.stop == Stop::Converged;
    // the plugin stops the solver where its fuel would run out; outside SolidCraft there is no fuel
    let out_of_fuel = in_plugin && out.stop == Stop::IterationLimit;
    let axis = |k: usize| ["x", "y", "z"].get(k).copied().unwrap_or("?");
    let verdict = if converged {
        format!(
            "Pressure loss {:.4} Pa at {:.4} mm³/s ({} to {}, Reynolds {:.3})",
            out.pressure_drop,
            out.flow_per_depth * out.depth,
            inlet,
            outlet,
            out.reynolds
        )
    } else if out_of_fuel {
        format!(
            "Not checked: the flow solver needs more than the {} steps the plugin's fuel pays for; check it outside SolidCraft (see outside)",
            out.iterations
        )
    } else {
        format!("Not checked: the flow solver did not converge ({})", out.stop.name())
    };
    host.log(Level::Info, &verdict);
    let measured = |v: f64, digits: i32| if converged { json!(round(v, digits)) } else { Value::Null };
    Ok(json!({
        "verdict": verdict,
        "converged": converged,
        "body": body,
        "pressure_drop_pa": measured(out.pressure_drop, 6),
        "flow_rate_mm3_s": measured(out.flow_per_depth * out.depth, 6),
        "flow_per_mm_depth_mm2_s": measured(out.flow_per_depth, 6),
        "max_speed_mm_s": measured(out.max_speed, 6),
        "reynolds": round(out.reynolds, 4),
        "inlet": { "side": inlet, "width_mm": round(out.inlet_width, 4), "mean_speed_mm_s": mean_speed },
        "outlet": { "side": outlet, "width_mm": round(out.outlet_width, 4) },
        "fluid": { "viscosity_pa_s": viscosity, "density_kg_m3": density },
        "plane": format!("{}{}", axis(out.axes[0]), axis(out.axes[1])),
        "depth_mm": round(out.depth, 4),
        "grid": { "cells_x": out.nx, "cells_y": out.ny, "cell_mm": round(out.cell, 4), "fluid_cells": out.fluid_cells, "max_cells": limits.check.max_cells },
        "solver": { "iterations": out.iterations, "converged": converged, "stop": out.stop.name(), "divergence": out.divergence },
        "warnings": out.warnings,
        "outside": if out_of_fuel { json!(flowcheck_command(&p, &body)) } else { Value::Null },
        "picture": if p.picture { json!(out.picture) } else { Value::Null },
        "method": "Steady Stokes flow (no inertia) in 2D on a grid through the passage's plane: the body is the fluid, everything outside it is a no-slip wall (a Brinkman term that stops the flow), the inlet gets a parabolic speed profile with the mean you give, the outlet is open with no back pressure. The passage counts as infinitely deep: its floor and lid add no friction, so a shallow passage loses more than reported. The pressure loss is the power turned into heat divided by the flow rate. Valid for Reynolds numbers well below 1. A design check, not a certified analysis.",
    }))
}

// ---------------------------------------------------------------------------------------------
// optimise-plate: topology-optimise a flat plate and draw the result as a sketch + extrude (edit)

/// Most cells the optimiser gets inside the plugin (240 x 120): measured in SolidCraft after speed
/// round 2, 100 iterations take about 4 s and stay well inside the 1e11 fuel and the 30 s deadline.
pub const MAX_PLATE_CELLS: usize = 30_000;
/// Triangles stress-check reads from the body's mesh (the reply and the rasteriser must fit the
/// plugin's memory).
pub const MAX_STRESS_TRIANGLES: usize = 200_000;
/// Share of the force that may point through the plate before stress-check gives no verdict (plane stress ignores it).
const MAX_THROUGH_SHARE: f64 = 0.05;
/// Cells x design iterations one call may do: 240 x 120 x 100 uses most of the 1e11 fuel, and 120
/// iterations at that size run out, so this leaves about a sixth to spare for other shapes.
pub const MAX_PLATE_WORK: usize = 2_400_000;
const MAX_PLATE_LOOPS: usize = 400;
/// Fewest design iterations goal lightest runs with (the projection needs five steps of at least 8).
const MIN_LIGHTEST_ITERATIONS: usize = 60;
const MAX_PLATE_POINTS: usize = 20_000;

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields, default)]
pub struct PlateParams {
    pub width_mm: f64,
    pub height_mm: f64,
    pub thickness_mm: f64,
    pub material: String,
    pub load_case: String,
    pub force_n: f64,
    pub volume_share: f64,
    pub cells: usize,
    pub iterations: usize,
    pub filter_radius: f64,
    /// Fillet radius where members meet, mm (0 = none).
    pub round_mm: f64,
    pub name: String,
    /// For load_case "custom": `fixed=bottom,left; load=x:y:fx:fy,...; keep=x0:y0:x1:y1,...;
    /// hole=x:y:d:ring,...` in mm (from the plate's lower-left corner) and N.
    pub setup: String,
    /// Symmetry the shape keeps whatever the loads: none, left-right, top-bottom or both.
    pub symmetry: String,
    /// Printing limit: the way the part grows from its baseplate, as drawn in the sketch: none, up
    /// (baseplate along the bottom edge), down, left (baseplate along the right edge) or right. With
    /// one set, no wall leans more than 45 degrees from that direction and nothing floats.
    pub build_direction: String,
    /// Safety factor the strength estimate is checked against (stress = yield / safety factor).
    pub safety_factor: f64,
    /// stiffness: the stiffest plate at `volume_share`. lightest: the least material whose stress stays
    /// under yield / safety_factor in every load case (volume_share is then not used).
    pub goal: String,
    /// With several load cases and goal stiffness: sum (their compliances added) or worst (the worst one).
    pub combine: String,
    /// Goal lightest: the largest load-weighted deflection allowed in every load case, mm (0 = no limit).
    /// With goal stiffness it is only checked.
    pub max_deflection_mm: f64,
    /// Pattern repetition: equal sections along the width and the height (1 = none).
    pub repeat_x: usize,
    pub repeat_y: usize,
    /// Also report the drawn shape in every library material (mass, deflection, safety factor).
    pub compare_materials: bool,
}

/// How big a plate run may get: the plugin's limits (fuel and 30 s inside SolidCraft) or larger
/// ones for the native refine pass, which may also solve on the GPU.
#[derive(Clone, Copy, Debug)]
pub struct PlateLimits {
    pub max_cells: usize,
    pub max_work: usize,
    pub max_across: usize,
    pub max_iterations: usize,
    /// Largest filter radius (smallest member) in cells.
    pub max_filter: f64,
    pub solver: gde_core::topo2d::Solver,
}

impl PlateLimits {
    pub const PLUGIN: PlateLimits = PlateLimits {
        max_cells: MAX_PLATE_CELLS,
        max_work: MAX_PLATE_WORK,
        max_across: 240,
        max_iterations: 150,
        max_filter: 4.0,
        solver: gde_core::topo2d::Solver::Multigrid,
    };
}

impl Default for PlateParams {
    fn default() -> Self {
        Self {
            width_mm: 200.0,
            height_mm: 100.0,
            thickness_mm: 10.0,
            material: "aluminium-6061-t6".into(),
            load_case: "cantilever".into(),
            force_n: 500.0,
            volume_share: 0.4,
            cells: 80,
            iterations: 60,
            filter_radius: 2.0,
            round_mm: 0.0,
            name: "Optimised plate".into(),
            setup: String::new(),
            symmetry: "none".into(),
            build_direction: "none".into(),
            safety_factor: 2.0,
            goal: "stiffness".into(),
            combine: "sum".into(),
            max_deflection_mm: 0.0,
            repeat_x: 1,
            repeat_y: 1,
            compare_materials: false,
        }
    }
}

const MAX_SETUP_ITEMS: usize = 64;

/// How the `setup` text reads, for refusals and the form.
const SETUP_HELP: &str = "write setup as fixed=left (or x0:y0:x1:y1); roller=bottom (or x0:y0:x1:y1:x|y); pin=x:y:d:ring; load=x:y:fx:fy; line=x0:y0:x1:y1:fx:fy; bearing=x:y:d:ring:fx:fy; moment=x:y:d:ring:Nmm; keep=x0:y0:x1:y1; hole=x:y:d:ring (mm from the lower-left corner, | before the next load case in the load lists)";

/// `N` numbers joined by ':' in one setup item.
fn setup_numbers<const N: usize, E>(item: &str) -> Result<[f64; N], Failure<E>> {
    // lint-allow(result-to-default): a bad number becomes NaN and the finite check right after rejects it
    let v: Vec<f64> = item.split(':').map(|t| t.trim().parse::<f64>().unwrap_or(f64::NAN)).collect();
    match <[f64; N]>::try_from(v) {
        Ok(v) if v.iter().all(|x| x.is_finite()) => Ok(v),
        _ => Err(Failure::refuse("setup", Code::BadText, format!("{item:?}: expected {N} numbers joined by ':'"), SETUP_HELP)),
    }
}

/// Reads the `setup` text of a custom plate onto the grid (`nx` x `ny` cells of `cell` mm). In the
/// load lists (`load`, `line`, `bearing`, `moment`), `|` starts the next load case (each acts on its
/// own). The second value is the sum of the force sizes of each load case, N (0 for a case that
/// only has a moment). The text and the refusals are here; where each item lands on the grid and how
/// a load spreads is [`gde_core::plate`].
fn plate_setup<E>(text: &str, nx: usize, ny: usize, cell: f64) -> Result<(gde_core::topo2d::Custom, Vec<f64>), Failure<E>> {
    let bad = |why: String| Failure::refuse("setup", Code::BadText, why, SETUP_HELP);
    let g = PlateGrid { nx, ny, cell };
    let mut c = gde_core::topo2d::Custom::default();
    let mut totals: Vec<f64> = vec![0.0];
    // load cases with a moment (they count as loaded without a force)
    let mut turning: Vec<bool> = vec![false];
    let inside = |x: f64, y: f64, what: &str| -> Result<(), Failure<E>> {
        if g.contains(x, y) { Ok(()) } else { Err(bad(format!("{what} at {x}:{y} is outside the {:.2} x {:.2} mm plate", g.width(), g.height()))) }
    };
    let edge_nodes = |name: &str| -> Option<Vec<usize>> {
        Some(match name {
            "bottom" => g.edge_nodes(1, false),
            "top" => g.edge_nodes(1, true),
            "left" => g.edge_nodes(0, false),
            "right" => g.edge_nodes(0, true),
            _ => return None,
        })
    };
    let box_nodes = |corners: [f64; 4], what: &str| -> Result<Vec<usize>, Failure<E>> {
        let [ax, ay, bx, by] = corners;
        inside(ax, ay, what)?;
        inside(bx, by, what)?;
        let found = g.box_nodes(corners);
        if found.is_empty() { Err(bad(format!("{what} {ax}:{ay}:{bx}:{by} holds no grid node"))) } else { Ok(found) }
    };
    let ring_ok = |hx: f64, hy: f64, d: f64, ring_w: f64, what: &str| -> Result<(), Failure<E>> {
        inside(hx, hy, what)?;
        if d <= 0.0 || ring_w < 0.0 {
            return Err(bad(format!("{what} at {hx}:{hy}: the diameter must be above 0 and the ring at least 0")));
        }
        Ok(())
    };
    let hole = |[hx, hy, d, ring_w]: [f64; 4], what: &str| -> Result<gde_core::plate::Hole, Failure<E>> {
        ring_ok(hx, hy, d, ring_w, what)?;
        let found = g.hole(hx, hy, d, ring_w);
        if found.empty.is_empty() || found.rim.is_empty() {
            return Err(Failure::refuse(
                "setup",
                Code::BadText,
                format!("{what} at {hx}:{hy} of {d} mm is smaller than the grid can show (cells of {cell:.2} mm)"),
                "make the hole at least two cells across, or raise cells",
            ));
        }
        Ok(found)
    };
    for part in text.split(';').map(str::trim).filter(|p| !p.is_empty()) {
        let Some((key, list)) = part.split_once('=') else { return Err(bad(format!("{part:?}: expected key=values"))) };
        let key = key.trim();
        let load_kind = matches!(key, "load" | "line" | "bearing" | "moment");
        if !load_kind && list.contains('|') {
            return Err(bad(format!("{key}: '|' only separates load cases in load, line, bearing and moment")));
        }
        // (load case, item): `|` in a load list starts the next case
        let groups: Vec<&str> = list.split('|').collect();
        if groups.len() > gde_core::topo2d::MAX_CASES {
            return Err(bad(format!("{key}: at most {} load cases", gde_core::topo2d::MAX_CASES)));
        }
        let items: Vec<(usize, &str)> =
            groups.iter().enumerate().flat_map(|(g, l)| l.split(',').map(str::trim).filter(|i| !i.is_empty()).map(move |i| (g, i))).collect();
        if items.len() > MAX_SETUP_ITEMS {
            return Err(bad(format!("{key}: at most {MAX_SETUP_ITEMS} items")));
        }
        for k in 1..groups.len() {
            if !items.iter().any(|(case, _)| *case == k) {
                return Err(bad(format!("{key}: load case {} has no load", k + 1)));
            }
        }
        for (case, item) in items {
            // the forces of one item: (node, fx, fy), added to its load case
            let mut forces: Vec<(usize, f64, f64)> = Vec::new();
            let mut total = 0.0;
            match key {
                "fixed" => {
                    let nodes = match edge_nodes(item) {
                        Some(n) => n,
                        None if item.contains(':') => box_nodes(setup_numbers::<4, E>(item)?, "a fixed box")?,
                        None => return Err(bad(format!("fixed: {item:?} is not bottom, top, left, right or a box x0:y0:x1:y1"))),
                    };
                    c.fixed_nodes.extend(nodes);
                }
                "roller" => {
                    // held across the edge (a bottom roller holds y), free to slide along it
                    let (nodes, axis) = match item {
                        "bottom" | "top" => (edge_nodes(item).unwrap_or_default(), 1),
                        "left" | "right" => (edge_nodes(item).unwrap_or_default(), 0),
                        _ => {
                            let Some((nums, axis)) = item.rsplit_once(':') else {
                                return Err(bad(format!("roller: {item:?} is not an edge or x0:y0:x1:y1:x|y")));
                            };
                            let axis = match axis.trim() {
                                "x" => 0,
                                "y" => 1,
                                other => return Err(bad(format!("roller: {other:?} is not x or y (the direction it is held in)"))),
                            };
                            (box_nodes(setup_numbers::<4, E>(nums)?, "a roller box")?, axis)
                        }
                    };
                    c.fixed_dofs.extend(nodes.iter().map(|n| 2 * n + axis));
                }
                "pin" => {
                    let h = hole(setup_numbers::<4, E>(item)?, "a pin")?;
                    c.void.extend(h.empty);
                    c.keep.extend(h.kept);
                    c.fixed_nodes.extend(h.rim);
                }
                "load" => {
                    let [x, y, fx, fy] = setup_numbers::<4, E>(item)?;
                    inside(x, y, "a load")?;
                    forces.push((g.nearest_node(x, y), fx, fy));
                    total = fx.hypot(fy);
                }
                "line" => {
                    let [ax, ay, bx, by, fx, fy] = setup_numbers::<6, E>(item)?;
                    inside(ax, ay, "a line load")?;
                    inside(bx, by, "a line load")?;
                    let (on, pad) = g.line_load((ax, ay), (bx, by), (fx, fy));
                    if on.is_empty() {
                        return Err(bad(format!("line {item:?} touches no grid node")));
                    }
                    forces.extend(on);
                    c.keep.extend(pad);
                    total = fx.hypot(fy);
                }
                "bearing" => {
                    let [hx, hy, d, ring_w, fx, fy] = setup_numbers::<6, E>(item)?;
                    let h = hole([hx, hy, d, ring_w], "a bearing load")?;
                    forces.extend(g.bearing_load(&h.rim, (hx, hy), (fx, fy)));
                    c.void.extend(h.empty);
                    c.keep.extend(h.kept);
                    total = fx.hypot(fy);
                }
                "moment" => {
                    let [hx, hy, d, ring_w, torque] = setup_numbers::<5, E>(item)?;
                    let h = hole([hx, hy, d, ring_w], "a moment")?;
                    c.void.extend(h.empty);
                    c.keep.extend(h.kept);
                    let Some(turn) = g.moment_load(&h.rim, torque) else {
                        return Err(bad(format!("moment {item:?}: the hole is too small to turn")));
                    };
                    forces.extend(turn);
                    if torque != 0.0 {
                        while turning.len() <= case {
                            turning.push(false);
                        }
                        if let Some(t) = turning.get_mut(case) {
                            *t = true;
                        }
                    }
                }
                "keep" => {
                    let [ax, ay, bx, by] = setup_numbers::<4, E>(item)?;
                    inside(ax, ay, "a keep corner")?;
                    inside(bx, by, "a keep corner")?;
                    c.keep.extend(g.box_cells([ax, ay, bx, by]));
                }
                "hole" => {
                    let [hx, hy, d, ring_w] = setup_numbers::<4, E>(item)?;
                    inside(hx, hy, "a hole")?;
                    if d <= 0.0 || ring_w < 0.0 {
                        return Err(bad(format!("hole {item:?}: the diameter must be above 0 and the ring at least 0")));
                    }
                    let (empty, kept) = g.disc(hx, hy, d, ring_w);
                    c.void.extend(empty);
                    c.keep.extend(kept);
                }
                other => return Err(bad(format!("{other:?}: expected fixed, roller, pin, load, line, bearing, moment, keep or hole"))),
            }
            if load_kind {
                if case == 0 {
                    c.loads.extend(forces);
                } else {
                    while c.cases.len() < case {
                        c.cases.push(Vec::new());
                    }
                    if let Some(list) = c.cases.get_mut(case - 1) {
                        list.extend(forces);
                    }
                }
                while totals.len() <= case {
                    totals.push(0.0);
                }
                if let Some(t) = totals.get_mut(case) {
                    *t += total;
                }
            }
        }
    }
    turning.resize(totals.len(), false);
    let loaded = |k: usize| totals.get(k).copied().unwrap_or(0.0) > 0.0 || turning.get(k).copied().unwrap_or(false);
    if (c.fixed_nodes.is_empty() && c.fixed_dofs.is_empty()) || c.loads.is_empty() || !(0..totals.len()).all(loaded) {
        return Err(bad("a custom plate needs at least one support (fixed, roller or pin), and every load case a load above 0 N or a moment".into()));
    }
    // rollers alone may leave the part free to slide or turn
    if !gde_core::plate::held_enough(&c.fixed_nodes, &c.fixed_dofs) {
        return Err(Failure::refuse(
            "setup",
            Code::Conflict,
            "the supports leave the plate free to slide or turn: rollers hold one direction only",
            "add a fixed edge or box, a pin, or rollers that hold both x and y at two places or more",
        ));
    }
    if totals.len() > gde_core::topo2d::MAX_CASES {
        return Err(bad(format!("load: at most {} load cases", gde_core::topo2d::MAX_CASES)));
    }
    Ok((c, totals))
}

/// The drawn shape in every library material that has a density, a stiffness and a strength: its mass,
/// its deflection (it goes with 1 / Young's modulus; Poisson's ratio taken as the same) and its safety
/// factor (plane stress with loads given in N does not depend on the modulus). The lightest that holds
/// `needed_sf` first, then the others by mass.
#[allow(clippy::too_many_arguments)]
fn material_options(
    library: &Library,
    current: &crate::library::Material,
    volume_mm3: f64,
    deflection_mm: f64,
    max_deflection: f64,
    peak_mpa: f64,
    needed_sf: f64,
    thickness: f64,
) -> Value {
    let e_now = current.strengths().young_modulus_gpa.unwrap_or(0.0);
    let mut rows: Vec<(bool, f64, Value)> = library
        .materials
        .iter()
        .filter_map(|m| {
            let s = m.strengths();
            let (e, rho, (strength, based_on)) = (s.young_modulus_gpa?, s.density_kg_m3?, s.allowable_mpa(1.0)?);
            let mass = volume_mm3 * rho * 1e-6;
            let sf = if peak_mpa > 0.0 { strength / peak_mpa } else { f64::INFINITY };
            let deflection = if e > 0.0 && e_now > 0.0 { deflection_mm * e_now / e } else { 0.0 };
            let stiff_enough = max_deflection <= 0.0 || deflection <= max_deflection;
            let passes = sf >= needed_sf && stiff_enough;
            Some((
                passes,
                mass,
                json!({
                    "material": m.id,
                    "name": m.name,
                    "mass_g": round(mass, 2),
                    "deflection_mm": round(deflection, 4),
                    "safety_factor": if sf.is_finite() { json!(round(sf, 2)) } else { Value::Null },
                    "passes": passes,
                    "deflection_passes": (max_deflection > 0.0).then_some(stiff_enough),
                    "based_on": based_on,
                    // in-plane stress goes with 1 / thickness
                    "thickness_for_sf_mm": (sf.is_finite() && sf > 0.0).then(|| round(thickness * needed_sf / sf, 2)),
                    "current": m.id == current.id,
                }),
            ))
        })
        .collect();
    rows.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.total_cmp(&b.1)));
    json!({
        "safety_factor_needed": needed_sf,
        "max_deflection_mm": (max_deflection > 0.0).then_some(max_deflection),
        "options": rows.into_iter().map(|r| r.2).collect::<Vec<_>>(),
        "note": "The same shape in each material, the lightest that holds the safety factor (and the deflection limit, when set) first. The shape was optimised for the chosen material; with goal stiffness it is the same in any material (one linear material), with goal lightest another material's stress limit would give another shape. Deflection scales with 1 / Young's modulus (Poisson's ratio taken as the same), the safety factor is the material's yield (or tensile) strength over the same peak stress; thickness_for_sf_mm is the thickness that reaches the safety factor needed. Printed plastics are weaker across their layers, which this does not model.",
    })
}

/// Optimises a plate and draws it in the design. `limits` are the plugin's inside SolidCraft; the
/// native refine pass (`plate_refine`) passes larger ones and the GPU solver.
pub fn optimise_plate<H: Host>(host: &mut H, library: &Library, p: PlateParams, limits: PlateLimits) -> Result<Value, Failure<H::Error>> {
    use gde_core::outline::{Mask, Piece, Shape, smooth_outlines};
    use gde_core::topo2d::{LoadCase, Problem, optimise};

    const E: &str = "optimise-plate";
    let width = number(E, "width_mm", p.width_mm)?;
    let height = number(E, "height_mm", p.height_mm)?;
    let thickness = number(E, "thickness_mm", p.thickness_mm)?;
    let force = number(E, "force_n", p.force_n)?;
    // goal lightest finds its own share (volume_share is not used): no refusal for a field without effect
    let share = if p.goal == "lightest" { 0.5 } else { number(E, "volume_share", p.volume_share)? };
    // the native refine pass widens the plugin's limits (plugin.json's maxima are PlateLimits::PLUGIN's)
    let radius = number_within("filter_radius", p.filter_radius, bounds(E, "filter_radius")?.0, limits.max_filter)?;
    let round_mm = number(E, "round_mm", p.round_mm)?;
    let needed_sf = number(E, "safety_factor", p.safety_factor)?;
    let goal_word = choice(E, "goal", &p.goal)?;
    let combine_word = choice(E, "combine", &p.combine)?;
    let lightest = goal_word == "lightest";
    let (mirror_x, mirror_y) = match choice(E, "symmetry", &p.symmetry)? {
        "left-right" => (true, false),
        "top-bottom" => (false, true),
        "both" => (true, true),
        _ => (false, false),
    };
    let build = gde_core::overhang::Build::parse(choice(E, "build_direction", &p.build_direction)?)
        .ok_or_else(|| Failure::Internal(format!("build direction {:?} is in plugin.json but not known", p.build_direction)))?;
    if (build.along_y() && mirror_y) || (build.along_x() && mirror_x) {
        return Err(Failure::refuse(
            "build_direction",
            Code::Conflict,
            "a mirror plane across the build direction cannot be printed",
            "pick another symmetry, or a build direction along the mirror plane",
        ));
    }
    let max_deflection = number(E, "max_deflection_mm", p.max_deflection_mm)?;
    let repeat_x = integer(E, "repeat_x", p.repeat_x, None)?;
    let repeat_y = integer(E, "repeat_y", p.repeat_y, None)?;
    if (build.along_y() && repeat_y > 1) || (build.along_x() && repeat_x > 1) {
        return Err(Failure::refuse(
            "build_direction",
            Code::Conflict,
            "a pattern along the build direction cannot be printed as equal sections",
            "repeat across the build direction only, or pick another build direction",
        ));
    }
    integer(E, "cells", p.cells, Some((bounds(E, "cells")?.0 as usize, limits.max_across)))?;
    integer(E, "iterations", p.iterations, Some((bounds(E, "iterations")?.0 as usize, limits.max_iterations)))?;
    let name = p.name.trim().to_string();
    if name.is_empty() || name.chars().count() > 64 || name.chars().any(char::is_control) {
        return Err(Failure::refuse(
            "name",
            Code::BadText,
            "the body name is empty, too long or has control characters",
            "give the body name as 1 to 64 printable characters",
        ));
    }
    let load = match choice(E, "load_case", &p.load_case)? {
        "mbb" => LoadCase::Mbb,
        "custom" => LoadCase::Custom,
        _ => LoadCase::Cantilever,
    };
    if load != LoadCase::Custom && !p.setup.trim().is_empty() {
        return Err(Failure::refuse(
            "setup",
            Code::Conflict,
            "setup is only read with load_case custom",
            "set load_case to custom, or leave setup empty",
        ));
    }
    let material = library_material(library, &p.material)?;
    let strengths = material.strengths();
    let (Some(e_gpa), Some(nu), Some(density)) = (strengths.young_modulus_gpa, strengths.poisson_ratio, strengths.density_kg_m3) else {
        return Err(Failure::Internal(format!("{} lacks density or elasticity", material.id)));
    };

    // a pattern needs whole sections: the nearest cell count whose grid divides into them
    let mut cells_used = p.cells;
    if repeat_x > 1 || repeat_y > 1 {
        let fits = |c: usize| {
            let (gx, gy, _) = plate_grid(width, height, c, limits.max_cells);
            gx % repeat_x == 0 && gy % repeat_y == 0 && gx / repeat_x >= 4 && gy / repeat_y >= 4
        };
        let lo = bounds(E, "cells")?.0 as usize;
        cells_used = (0..=limits.max_across)
            .flat_map(|d| [p.cells.checked_sub(d), p.cells.checked_add(d)])
            .flatten()
            .filter(|c| (lo..=limits.max_across).contains(c))
            .find(|&c| fits(c))
            .ok_or_else(|| {
                Failure::refuse(
                    "repeat_x",
                    Code::Conflict,
                    format!("no grid of this plate divides into {repeat_x} x {repeat_y} equal sections of at least 4 cells"),
                    "use fewer sections, or a plate whose sides fit them",
                )
            })?;
    }
    let (nx, ny, cell) = plate_grid(width, height, cells_used, limits.max_cells);
    if height / cell < 3.5 {
        return Err(Failure::refuse(
            "height_mm",
            Code::Conflict,
            "too thin for the grid: the plate needs at least 4 cells across its height",
            "raise cells, or make the plate taller",
        ));
    }
    if !gde_core::mg2d::coarsest_is_direct_for(nx, ny) {
        return Err(Failure::refuse(
            "height_mm",
            Code::Conflict,
            "too tall and narrow for the solver",
            "make the plate wider compared with its height, or lower the cells",
        ));
    }
    if lightest && p.iterations < MIN_LIGHTEST_ITERATIONS {
        return Err(Failure::refuse(
            "iterations",
            Code::OutOfRange,
            format!(
                "goal lightest needs at least {MIN_LIGHTEST_ITERATIONS} iterations (given {}): the stress limit is reached step by step",
                p.iterations
            ),
            format!("set iterations to {MIN_LIGHTEST_ITERATIONS} or more, with fewer cells if the work limit stops it"),
        ));
    }
    let height_used = ny as f64 * cell;
    let (custom, case_totals) = if load == LoadCase::Custom { plate_setup(&p.setup, nx, ny, cell)? } else { (Default::default(), vec![force]) };
    let cases = case_totals.len();
    let custom_force = case_totals.first().copied().unwrap_or(0.0);
    let e_mpa = e_gpa * 1000.0;
    // the deflection limit in the grid's units: compliance = load-weighted deflection x total force x E x t
    // (custom loads in N; the built-in cases use a unit force). A load case with only a moment has no force
    // to weigh a deflection with, so it gets no limit.
    let mut compliance_limits = [0.0; gde_core::topo2d::MAX_CASES];
    if max_deflection > 0.0 {
        for (slot, total) in compliance_limits.iter_mut().zip(&case_totals) {
            *slot = if load == LoadCase::Custom { max_deflection * e_mpa * thickness * total } else { max_deflection * e_mpa * thickness / force };
        }
    }
    // the layer filter of a build direction runs inside every volume trial of every iteration: 1.5 to 1.7 times the
    // time measured natively, counted double here so the fuel (a sixth spare at the limit) still holds. Each load
    // case counts per iteration: once for a single case; twice with the sum of several (their solves need more
    // steps); three times with the worst case (MMA with a row per case); four times with goal lightest (its stress
    // adjoint, the stress sensitivities, MMA, and sharper designs that take more solver steps late in the run).
    // Measured in SolidCraft on 28 Nov, optimised tier: lightest 120 cells x 100 iterations fit the 1e11 fuel,
    // x 107 did not; worst case with 3 cases 240 x 13 fit, 160 x 31 did not; sum of 3 cases 240 x 27 did not.
    let weight = if build == gde_core::overhang::Build::None { 1 } else { 2 };
    let worst_case = !lightest && combine_word == "worst" && cases > 1;
    let per_case = if lightest {
        4
    } else if worst_case {
        3
    } else if cases > 1 {
        2
    } else {
        1
    };
    let solves = cases * per_case;
    // lightest: the checks of the run's designs (every 5 iterations over the second half, 3 cuts each, one solve
    // per load case): about iterations / 12 + 2 iterations' work
    let checks = if lightest { p.iterations / 12 + 2 } else { 0 };
    if nx * ny * (p.iterations + checks) * weight * solves > limits.max_work {
        return Err(Failure::refuse(
            "iterations",
            Code::TooMuch,
            format!(
                "{nx} x {ny} cells times {} iterations{}{} is more work than this run allows ({} cell-iterations at most)",
                p.iterations,
                if weight > 1 { " (counted double with a build direction)" } else { "" },
                if solves > 1 {
                    format!(
                        " times {solves} for {cases} load case{}{}",
                        if cases > 1 { "s" } else { "" },
                        if lightest {
                            " with goal lightest (4 per load case)"
                        } else if worst_case {
                            " with the worst case (3 per load case)"
                        } else if cases > 1 {
                            " (2 per load case)"
                        } else {
                            ""
                        }
                    )
                } else {
                    String::new()
                },
                limits.max_work,
            ),
            format!("lower the iterations or the cells{}", if weight > 1 { ", or drop the build direction" } else { "" }),
        ));
    }
    // Cells the cleanup keeps everything joined to: the fixed edge (left, or the custom held nodes).
    let seeds: Vec<usize> = if load == LoadCase::Custom {
        custom
            .fixed_nodes
            .iter()
            .copied()
            .chain(custom.fixed_dofs.iter().map(|d| d / 2))
            .flat_map(|n| {
                let (i, j) = (n / (ny + 1), n % (ny + 1));
                [(i, j), (i.wrapping_sub(1), j), (i, j.wrapping_sub(1)), (i.wrapping_sub(1), j.wrapping_sub(1))]
            })
            .filter(|&(i, j)| i < nx && j < ny)
            .map(|(i, j)| i * ny + j)
            .collect()
    } else {
        (0..ny).collect()
    };

    // Everything is checked before the first edit.
    if body_names(host)?.iter().any(|b| b == &name) {
        return Err(Failure::refuse(
            "name",
            Code::Conflict,
            format!("the design already has a body named {name:?}"),
            "give the new body another name",
        ));
    }
    // custom loads are in N already; the built-in cases use a unit force
    let to_mpa = if load == LoadCase::Custom { 1.0 } else { force } / (thickness * cell);
    let goal = if lightest {
        let Some((allowed_mpa, _)) = strengths.allowable_mpa(needed_sf) else {
            return Err(Failure::refuse(
                "material",
                Code::MissingValues,
                format!("{} has no yield or tensile strength for a stress limit", material.name),
                "pick a material with a strength",
            ));
        };
        gde_core::topo2d::Goal::Lightest { limit: allowed_mpa / to_mpa, p_norm: 8.0, compliance_limits }
    } else {
        gde_core::topo2d::Goal::Stiffness { worst: worst_case }
    };
    // stress: projection to beta 6 in steps of 1 (the optimiser's linear schedule), the last step about 70 %
    // of the way through the iterations after the first third
    let ramp = (p.iterations / 3).clamp(10, 100);
    // (sharper, beta 10 or 16 in steps this fast, collapsed the design in a test on 28 Nov)
    // at least 8 iterations per step: at 3 (20 iterations in all) the design collapsed in SolidCraft on 28 Nov
    let (beta_final, beta_every) = if lightest { (6.0, ((p.iterations.saturating_sub(ramp) as f64 * 0.7 / 5.0) as usize).max(8)) } else { (0.0, 30) };
    let problem = Problem {
        nx,
        ny,
        volfrac: share,
        penal: 3.0,
        rmin: radius,
        nu,
        load,
        max_iterations: p.iterations,
        change_tol: 0.01,
        // 1e-4 gives the same design as 1e-6 (mean density difference 2e-5, no cell flips at
        // 160 x 80) with half the solver steps; measured in speed round 2.
        cg_tol: 1e-4,
        cg_max: 20_000,
        solver: limits.solver,
        beta_final,
        beta_every,
        tip_rows: 0,
        coarse_budget: 0,
        pad_rows: 0,
        custom,
        mirror_x,
        mirror_y,
        repeat_x,
        repeat_y,
        build,
        goal,
    };
    problem.check().map_err(|reason| Failure::refuse("params", Code::Conflict, reason, "change the fields the message names"))?;

    let total = problem.max_iterations;
    let out = optimise(&problem, |it, i| {
        let what = if lightest {
            format!("material {:.0} %, peak stress {:.0} % of the limit", 100.0 * i.volume, 100.0 * i.stress_ratio)
        } else {
            format!("compliance {:.3}", i.compliance)
        };
        host.progress(0.05 + 0.65 * (it + 1) as f32 / total as f32, &format!("Iteration {} of {total}, {what}", it + 1));
        !host.cancelled()
    });
    if out.cancelled {
        return Err(Failure::Cancelled);
    }

    // Goal lightest: where to cut the density field. The optimiser holds its stress on a field with grey
    // edges; cut at 0.5 those edges harden and the drawn part reads higher (a 120 x 60 cantilever on 28 Nov:
    // safety factor 1.64 for 2 needed). So the cut is lowered in steps of 0.05 (down to 0.2) until the drawn
    // part holds the limit on the grid, every load case, away from the point cells: the least material that
    // passes. One solve per load case per try.
    let singular_cells = problem.singular_cells();
    // None when a solve did not converge: its peak is no measurement, so the design is no candidate.
    // A part whose every solid cell lies next to a point reads its near-point peak (as the estimate does),
    // not 0, which would pass any limit.
    let grid_peak = |m: &Mask| -> Option<(f64, f64)> {
        let solid: Vec<bool> = (0..nx * ny).map(|e| m.get((e / ny) as i64, (e % ny) as i64)).collect();
        let modulus: Vec<f64> = solid.iter().map(|s| if *s { 1.0 } else { 1e-9 }).collect();
        let prep = gde_core::topo2d::Prepared::new(&problem, &modulus, &|| 0.0);
        let mut worst = 0.0f64;
        let mut bent = 0.0f64;
        for (k, f) in problem.load_vectors().iter().enumerate() {
            let a = prep.solve(f, None, &|| 0.0);
            if !a.converged() {
                return None;
            }
            if let Some(&limit) = compliance_limits.get(k).filter(|l| **l > 0.0) {
                bent = bent.max(a.compliance / limit);
            }
            let vm = gde_core::topo2d::cell_von_mises(&problem, &a.u, &solid);
            let peak_of = |away: bool| {
                vm.iter()
                    .enumerate()
                    .filter(|&(e, _)| solid.get(e).copied().unwrap_or(false) && singular_cells.get(e).copied().unwrap_or(false) != away)
                    .map(|(_, v)| v * to_mpa)
                    .fold(None, |acc: Option<f64>, v| Some(acc.map_or(v, |a| a.max(v))))
            };
            worst = worst.max(peak_of(true).or_else(|| peak_of(false))?);
        }
        Some((worst, bent))
    };
    // Goal lightest: which design to draw. The run's designs (every 5 iterations over its second half, and the
    // last) are each cut at 0.5, 0.4 and 0.3 and checked as drawn, all load cases: the lightest that holds the
    // limit is drawn; when none does, the one with the highest safety factor, and the reply says so.
    // every node with a force in some load case, and whether a part touches all of them
    let load_nodes: Vec<usize> = {
        let mut v: Vec<usize> = problem
            .load_vectors()
            .iter()
            .flat_map(|f| {
                (0..f.len() / 2).filter(move |&nd| f.get(2 * nd).copied().unwrap_or(0.0) != 0.0 || f.get(2 * nd + 1).copied().unwrap_or(0.0) != 0.0)
            })
            .collect();
        v.sort_unstable();
        v.dedup();
        v
    };
    let off_part_count = |m: &Mask| -> usize {
        load_nodes
            .iter()
            .filter(|&&nd| {
                let (i, j) = ((nd / (ny + 1)) as i64, (nd % (ny + 1)) as i64);
                ![(i, j), (i - 1, j), (i, j - 1), (i - 1, j - 1)]
                    .iter()
                    .any(|&(a, b)| a >= 0 && b >= 0 && (a as usize) < nx && (b as usize) < ny && m.get(a, b))
            })
            .count()
    };
    let mut cut = 0.5;
    let mut chosen_iteration = out.history.len().saturating_sub(1);
    let mut checked = 0usize;
    let mut verified = false;
    let mut drawn: Option<Vec<f64>> = None;
    if lightest && let Some((allowed, _)) = strengths.allowable_mpa(needed_sf) {
        host.progress(0.71, "Checking the run's designs as drawn");
        let void_cells = problem.void_cells();
        let mut candidates: Vec<(usize, &[f64])> = out.snapshots.iter().map(|s| (s.iteration, s.density.as_slice())).collect();
        if out.snapshots.last().is_none_or(|s| s.iteration + 1 != out.history.len()) {
            candidates.push((out.history.len().saturating_sub(1), out.density.as_slice()));
        }
        // (share, peak, iteration, cut, density) of the lightest passing, and of the strongest
        let mut lightest_ok: Option<(f64, f64, usize, f64, &[f64])> = None;
        let mut strongest: Option<(f64, f64, usize, f64, &[f64])> = None;
        for &(iteration, density) in &candidates {
            if host.cancelled() {
                return Err(Failure::Cancelled);
            }
            for t in [0.5, 0.4, 0.3] {
                // the part as it will be drawn: the same clean-up, rounding and refill as below
                let Some(mut m) = Mask::from_density(density, nx, ny, t) else { continue };
                m.keep_connected_to(&seeds);
                if m.count() == 0 {
                    continue;
                }
                m.round_inside_corners(round_mm / cell);
                m.clear(&void_cells);
                if m.close_diagonal_contacts().is_err() {
                    continue;
                }
                // a part that lost a load point carries nothing there: its low stress is no pass
                if off_part_count(&m) > 0 {
                    continue;
                }
                let Some((peak, bent)) = grid_peak(&m) else { continue };
                checked += 1;
                let share = m.count() as f64 / (nx * ny) as f64;
                // how far over its limits: the stress or the deflection, whichever is worse (1 = at a limit)
                let over = (peak / allowed).max(bent);
                let row = (share, over, iteration, t, density);
                if over <= 1.0 && lightest_ok.is_none_or(|b| share < b.0) {
                    lightest_ok = Some(row);
                }
                if strongest.is_none_or(|b| over < b.1) {
                    strongest = Some(row);
                }
            }
        }
        verified = lightest_ok.is_some();
        if let Some((_, _, iteration, t, density)) = lightest_ok.or(strongest) {
            cut = t;
            chosen_iteration = iteration;
            drawn = Some(density.to_vec());
        }
    }
    let drawn_density: &[f64] = drawn.as_deref().unwrap_or(&out.density);

    // Density -> solid cells connected to the fixed edge -> outlines.
    host.progress(0.72, "Tracing the outline");
    let mut mask = Mask::from_density(drawn_density, nx, ny, cut).ok_or_else(|| Failure::Internal("density grid has the wrong size".into()))?;
    let dropped = mask.keep_connected_to(&seeds);
    let kept_lost = problem.custom.keep.iter().filter(|&&c| !mask.get((c / ny) as i64, (c % ny) as i64)).count();
    if mask.count() == 0 {
        return Err(Failure::refuse(
            "params",
            Code::NoResult,
            "the optimiser left no material at the fixed edge",
            "raise volume_share or iterations",
        ));
    }
    let rounded = mask.round_inside_corners(round_mm / cell);
    // the rounding only adds material, so it fills holes narrower than the fillet: the setup's own holes stay empty
    let refilled = mask.clear(&problem.void_cells());
    let filled = mask.close_diagonal_contacts().map_err(Failure::Internal)?;
    let loops = smooth_outlines(&mask).map_err(Failure::Internal)?;
    let points: usize = loops.iter().map(|o| o.drawn_points()).sum();
    if loops.is_empty() || loops.len() > MAX_PLATE_LOOPS || points > MAX_PLATE_POINTS {
        return Err(Failure::refuse(
            "params",
            Code::NoResult,
            format!("the result has {} outlines and {points} points, too many to draw", loops.len()),
            "raise volume_share or filter_radius, or lower cells",
        ));
    }
    let holes = loops.iter().filter(|o| o.area < 0.0).count();
    let curves = loops.iter().filter(|o| !matches!(o.shape, Shape::Polygon(_))).count();
    let area_cells: f64 = loops.iter().map(|o| o.area).sum();
    let area_mm2 = area_cells * cell * cell;
    let volume_mm3 = area_mm2 * thickness;
    let mass_g = volume_mm3 * density * 1e-6;

    // Stiffness of the final black-and-white design (not the penalised one the optimiser used).
    host.progress(0.78, "Checking the stiffness of the result");
    let mut modulus = vec![1e-9; nx * ny];
    for i in 0..nx {
        for j in 0..ny {
            if mask.get(i as i64, j as i64)
                && let Some(m) = modulus.get_mut(i * ny + j)
            {
                *m = 1.0;
            }
        }
    }
    // every load case of the result, solved on one prepared stiffness; the strength estimate reports the
    // case with the lowest safety factor
    let prepared = gde_core::topo2d::Prepared::new(&problem, &modulus, &|| 0.0);
    let solid: Vec<bool> = (0..nx * ny).map(|e| mask.get((e / ny) as i64, (e % ny) as i64)).collect();
    let singular = problem.singular_cells();
    let at_mm = |at: usize| json!([round(((at / ny) as f64 + 0.5) * cell, 2), round(((at % ny) as f64 + 0.5) * cell, 2)]);
    let strength = strengths.allowable_mpa(1.0);
    let estimate = |solved: &gde_core::topo2d::Analysis| {
        // Strength estimate on the grid: stress at the cell centres of the result, the peak taken away from
        // point loads and point supports (there a grid stress only grows with refinement).
        let vm = gde_core::topo2d::cell_von_mises(&problem, &solved.u, &solid);
        // Cells away from the points (the estimate) and the cells left out next to them: their peak grows
        // as the cells shrink (a point force has no finite stress), so it is reported beside the estimate,
        // with the cell size, not hidden.
        let (mut counted, mut near): (Vec<_>, Vec<_>) = vm
            .iter()
            .enumerate()
            .filter(|&(e, _)| solid.get(e).copied().unwrap_or(false))
            .map(|(e, v)| (v * to_mpa, e))
            .partition(|&(_, e)| !singular.get(e).copied().unwrap_or(false));
        counted.sort_by(|a, b| a.0.total_cmp(&b.0));
        near.sort_by(|a, b| a.0.total_cmp(&b.0));
        // every solid cell next to a point: the near-point peak is all there is, and it says so
        let near_only = counted.is_empty() && !near.is_empty();
        if near_only {
            std::mem::swap(&mut counted, &mut near);
        }
        match (counted.last().copied(), strength) {
            (Some((peak, at)), Some((strength_mpa, based_on))) if peak > 0.0 && solved.converged() => {
                let p99 = counted.get((counted.len() * 99 / 100).min(counted.len() - 1)).map_or(peak, |c| c.0);
                let sf = strength_mpa / peak;
                let near_peak = near.last().copied();
                let near_sf = near_peak.map(|(v, _)| strength_mpa / v);
                Some((
                    json!({
                        "peak_von_mises_mpa": round(peak, 3),
                        "p99_von_mises_mpa": round(p99, 3),
                        "at_mm": at_mm(at),
                        "peak_read": if near_only { "near_points_only" } else { "away_from_points" },
                        "cell_mm": round(cell, 3),
                        "strength_mpa": round(strength_mpa, 1),
                        "based_on": based_on,
                        "safety_factor": round(sf, 2),
                        "needed": needed_sf,
                        "passes": sf >= needed_sf,
                        "near_points": near_peak.zip(near_sf).map(|((v, at), nsf)| json!({
                            "peak_von_mises_mpa": round(v, 3),
                            "at_mm": at_mm(at),
                            "safety_factor": round(nsf, 2),
                            "passes": nsf >= needed_sf,
                            "note": "The largest stress in the cells within 2.5 cells of a point load or point support. A force on one point has no finite stress, so this grows on finer grids and is not a real value: it shows how much the part depends on the load or support being spread.",
                        })),
                        "note": if near_only {
                            "Every solid cell lies within 2.5 cells of a point load or point support, so this peak is read there: it grows on finer grids and is not a real value. Spread the loads (a pad or hole ring in the setup) or use more cells, and rely on stress-check on the drawn body."
                        } else {
                            "Plane stress at the cell centres of the optimiser's grid, read away from the cells within 2.5 cells of a point load or point support; the peak in those cells is in near_points. A quick estimate: it can differ from stress-check on its finer grid, which reads round edges at the surface and extrapolates the peak to the corners of a held edge (120 x 60 cantilever, 500 N: peak 16.6 MPa here, 13.9 MPa in stress-check; 99th percentile 10.0 and 9.8 MPa), so rely on stress-check on the drawn body."
                        },
                    }),
                    sf,
                    near_peak.zip(near_sf),
                ))
            }
            _ => None,
        }
    };
    let mut per_case = Vec::with_capacity(cases);
    for (k, f) in problem.load_vectors().iter().enumerate() {
        let solved = prepared.solve(f, None, &|| 0.0);
        // Custom loads are in N already: compliance / total force is the work-weighted movement.
        let case_force = case_totals.get(k).copied().unwrap_or(1.0);
        // a case with only a moment has no force to weigh its deflection with (0)
        let deflection = if load != LoadCase::Custom {
            solved.compliance * force / (e_mpa * thickness)
        } else if case_force > 0.0 {
            solved.compliance / (e_mpa * thickness * case_force)
        } else {
            0.0
        };
        let est = estimate(&solved);
        per_case.push((solved, deflection, est));
    }
    let all_converged = per_case.iter().all(|c| c.0.converged());
    // (load case, deflection) of the cases over the deflection limit
    let too_bent: Vec<(usize, f64)> = per_case
        .iter()
        .enumerate()
        .filter(|(k, c)| {
            max_deflection > 0.0 && (load != LoadCase::Custom || case_totals.get(*k).copied().unwrap_or(0.0) > 0.0) && c.1 > max_deflection
        })
        .map(|(k, c)| (k + 1, c.1))
        .collect();
    let peak_mpa =
        per_case.iter().filter_map(|c| c.2.as_ref()).filter_map(|e| e.0.get("peak_von_mises_mpa").and_then(Value::as_f64)).fold(0.0, f64::max);
    let deflection_max = per_case.iter().map(|c| c.1).fold(0.0, f64::max);
    let case_rows: Vec<Value> = per_case
        .iter()
        .enumerate()
        .map(|(k, (a, d, e))| {
            let forced = load != LoadCase::Custom || case_totals.get(k).copied().unwrap_or(0.0) > 0.0;
            json!({
                "load_case": k + 1,
                "force_n": round(case_totals.get(k).copied().unwrap_or(0.0), 3),
                "deflection_mm": forced.then(|| round(*d, 4)),
                "deflection_passes": (max_deflection > 0.0 && forced).then_some(*d <= max_deflection),
                "safety_factor": e.as_ref().map(|e| round(e.1, 2)),
                "solver_converged": a.converged(),
            })
        })
        .collect();
    // the case with the lowest safety factor (the first when none has an estimate)
    let worst = per_case.iter().enumerate().filter_map(|(k, c)| c.2.as_ref().map(|e| (k, e.1))).min_by(|a, b| a.1.total_cmp(&b.1)).map_or(0, |w| w.0);
    let Some((solved, deflection_mm, mut strength_estimate)) = per_case.into_iter().nth(worst) else {
        return Err(Failure::Internal("no load case to check".into()));
    };
    if cases > 1
        && let Some((Value::Object(obj), _, _)) = strength_estimate.as_mut()
    {
        obj.insert("load_case".into(), json!(worst + 1));
    }

    if host.cancelled() {
        return Err(Failure::Cancelled);
    }
    // The edits: material, sketch, extrude, assign. One transaction (undo step).
    let (created_material, material_name) = ensure_material(host, library, material)?;
    host.progress(0.85, "Drawing the outline");
    host.run("sketch.create", &json!({ "plane": "XY", "name": format!("{name} outline") }))?;
    for outline in &loops {
        if host.cancelled() {
            return Err(Failure::Cancelled);
        }
        let mm = |pts: &[(f64, f64)]| -> Vec<Value> { pts.iter().map(|&(x, y)| json!([round(x * cell, 4), round(y * cell, 4)])).collect() };
        match &outline.shape {
            Shape::Polygon(p) => host.run("sketch.line", &json!({ "points": mm(p), "closed": true }))?,
            Shape::Spline(p) => host.run("sketch.spline.fit_point", &json!({ "points": mm(p), "periodic": true }))?,
            Shape::Mixed(pieces) => {
                for piece in pieces {
                    match piece {
                        Piece::Line(p) => host.run("sketch.line", &json!({ "points": mm(p) }))?,
                        Piece::Curve(p) => host.run("sketch.spline.fit_point", &json!({ "points": mm(p) }))?,
                    };
                }
                Value::Null
            }
        };
    }
    host.run("sketch.finish", &json!({}))?;
    host.progress(0.93, "Extruding");
    let extruded = host.run("solid.extrude", &json!({ "distance": thickness, "operation": "new", "body_name": name, "name": name }))?;
    let body = extruded
        .get("created_bodies")
        .and_then(Value::as_array)
        .and_then(|b| b.first())
        .and_then(Value::as_str)
        .map(str::to_owned)
        .ok_or_else(|| Failure::Internal("the extrude made no body".into()))?;
    host.run("material.assign", &json!({ "bodies": [body], "material": material_name }))?;
    host.progress(1.0, "Done");

    let mut warnings: Vec<String> = Vec::new();
    if (height_used - height).abs() > 0.03 * height {
        warnings.push(format!("The grid has whole cells in steps of 4 to 16, so the plate is {:.1} mm high instead of {height:.1} mm; more cells follow the height more closely.", height_used));
    } else if load == LoadCase::Custom && (height_used - height).abs() > 0.01 {
        // a setup on the top edge (y = height) then sits inside the plate, not on its edge
        warnings.push(format!("The plate is {height_used:.2} mm high, not {height:.2} mm (whole grid cells): the setup's points on the top edge sit {:.2} mm from it; give y = {height_used:.2} for the top edge, or change cells.", (height_used - height).abs()));
    }
    // only when the cap made it smaller, not for the rounding to whole steps
    if nx < p.cells && (p.cells as f64 * p.cells as f64 * height / width) > limits.max_cells as f64 {
        warnings.push(format!("Used {nx} cells across (not {}) so that the grid stays at {} cells.", p.cells, limits.max_cells));
    }
    if !out.converged {
        warnings.push(format!("The optimiser had not settled after {} iterations; more iterations may change the shape.", out.history.len()));
    }
    let unsolved = out.history.iter().filter(|i| i.cg_stop != Stop::Converged).count();
    if unsolved > 0 {
        let breakdowns = out.history.iter().filter(|i| i.cg_stop == Stop::Breakdown).count();
        let why = if breakdowns > 0 { format!(" ({breakdowns} broke down)") } else { String::new() };
        warnings.push(format!("{unsolved} of the optimiser's {} stiffness solves did not converge{why}; the shape may be off.", out.history.len()));
    }
    if !all_converged {
        warnings.push(
            "The stiffness check of the result did not converge; its deflection and strength estimate are unreliable (no strength estimate given)."
                .into(),
        );
    }
    let last_ratio = out.history.last().map_or(0.0, |i| i.stress_ratio);
    if cells_used != p.cells {
        warnings.push(format!(
            "Used {cells_used} cells across (not {}) so that the grid divides into the {repeat_x} x {repeat_y} equal sections of the pattern.",
            p.cells
        ));
    }
    // the setup's keep areas and holes repeat only when the user put them in every section
    let repeats = |cells: &[usize]| -> bool {
        let set: std::collections::BTreeSet<usize> = cells.iter().copied().collect();
        let (sx, sy) = (nx / repeat_x.max(1), ny / repeat_y.max(1));
        set.iter().all(|&c| {
            let (i, j) = (c / ny, c % ny);
            (0..repeat_x).all(|a| (0..repeat_y).all(|b| set.contains(&(((i % sx) + a * sx) * ny + (j % sy) + b * sy))))
        })
    };
    if (repeat_x > 1 || repeat_y > 1) && load == LoadCase::Custom && !(repeats(&problem.custom.keep) && repeats(&problem.custom.void)) {
        warnings.push("The pattern repeats the optimised shape, not the setup's keep areas, holes and rings: put those in every section yourself if they should repeat.".into());
    }
    for (k, d) in &too_bent {
        warnings.push(format!(
            "Load case {k} deflects {d:.3} mm, more than the {max_deflection} mm limit{}.",
            if lightest {
                " on the drawn part: give it more iterations or cells, or a thicker plate"
            } else {
                ": goal lightest keeps to the limit, or raise the material share or the thickness"
            }
        ));
    }
    if max_deflection > 0.0 && load == LoadCase::Custom && case_totals.iter().any(|t| *t <= 0.0) {
        warnings.push("A load case with only a moment has no force to weigh a deflection with: the deflection limit does not apply to it.".into());
    }
    if lightest && !verified {
        warnings.push(format!(
            "None of the {checked} designs checked from this run held the stress limit (yield / {needed_sf}) once drawn; the strongest is drawn. Give it more cells or iterations, a thicker plate, or a lower safety factor."
        ));
    }
    if let Some((_, _, Some(((v, at), nsf)))) = &strength_estimate
        && *nsf < needed_sf
    {
        let (x, y) = (((*at / ny) as f64 + 0.5) * cell, ((*at % ny) as f64 + 0.5) * cell);
        warnings.push(format!(
            "Next to a point load or point support the grid reads {v:.1} MPa at ({x:.1}, {y:.1}) mm: safety factor {nsf:.2}, below the {needed_sf} needed (cells of {cell:.2} mm). A force on one point has no finite stress, so this grows on finer grids: spread the load or support (a pad, or a hole ring in the setup) and run stress-check on the body to read it."
        ));
    }
    if let Some((_, sf, _)) = &strength_estimate
        && *sf < needed_sf
    {
        // in-plane stress goes with 1 / thickness
        warnings.push(format!(
            "Estimated safety factor {sf:.2} is below the {needed_sf} needed: make the plate about {:.1} mm thick, or raise the material share.",
            thickness * needed_sf / sf
        ));
    }
    // Printing check of the finished shape: solid cells with nothing solid under them (45 degrees, as
    // the optimiser limited it). The outline smoothing and the fillets can still leave a few.
    let unsupported = (build != gde_core::overhang::Build::None)
        .then(|| gde_core::overhang::Overhang::new(nx, ny, build, vec![gde_core::overhang::Kind::Free; nx * ny]).unsupported(&solid));
    if let Some(u) = unsupported
        && u > 0
    {
        warnings.push(format!(
            "{u} solid cells ({:.1} mm of cell width) still have nothing under them for the build direction {}: lower round_mm, raise the cells, or print this part with a little support.",
            u as f64 * cell,
            build.name()
        ));
    }
    let share_found = mask.count() as f64 / (nx * ny) as f64;
    if !lightest && (share_found - share).abs() > 0.05 {
        warnings.push(format!("The result holds {:.0} % of the cells, the target was {:.0} %.", share_found * 100.0, share * 100.0));
    }
    // a load whose node touches no solid cell acts on nothing: the deflection and stresses mean nothing
    let off_part = off_part_count(&mask);
    if off_part > 0 {
        warnings.push(format!("{off_part} load point(s) are not on the drawn part (the material there was dropped or never formed): its deflection and stresses mean nothing. Give the optimiser more iterations, more material or a keep area at the load."));
    }
    if kept_lost > 0 {
        warnings.push(format!("{kept_lost} cells of the keep areas or hole rings were not joined to a held edge and were dropped: put a load on them or join them with a keep area."));
    }
    if dropped > 0 {
        warnings.push(format!("Dropped {dropped} cells that were not connected to the fixed edge."));
    }
    let load_note = match p.load_case.as_str() {
        "mbb" => {
            "MBB half beam: the left edge is a symmetry plane (cannot move sideways), the bottom-right corner rolls, the force acts down at the top-left corner"
        }
        "custom" => {
            "Custom: the setup's edges are held, its loads act on the nearest grid nodes, its keep areas and hole rings stay solid and its holes stay empty"
        }
        _ => "Cantilever: the left edge is fixed, the force acts down at the middle of the right edge",
    };
    host.log(Level::Info, &format!("{name}: {} outlines, {mass_g:.1} g, {deflection_mm:.3} mm deflection (estimate)", loops.len()));
    Ok(json!({
        "body": body,
        "material": material.name,
        "material_created": created_material,
        "plate": { "width_mm": round(width, 4), "height_mm": round(height_used, 4), "thickness_mm": round(thickness, 4), "cell_mm": round(cell, 4), "cells_x": nx, "cells_y": ny },
        "load_case": load_note,
        "force_n": if load == LoadCase::Custom { custom_force } else { force },
        "goal": if lightest {
            json!({
                "goal": "lightest",
                "stress_limit_mpa": strengths.allowable_mpa(needed_sf).map(|a| round(a.0, 2)),
                "optimiser_peak_over_limit": round(last_ratio, 3),
                "drawn_from_iteration": chosen_iteration + 1,
                "density_cut": cut,
                "designs_checked": checked,
                "holds_limit_on_grid": verified,
                "note": "The least material whose stress stays under yield (or tensile strength) / safety_factor in every load case: one p-norm of the cell stresses per load case (exponent 8, stress relaxation 0.5), scaled to the true peak every 10 iterations, and MMA. The run keeps its design every 5 iterations over its second half; each is cut at 0.5, 0.4 and 0.3 and checked as drawn in every load case, and the lightest that holds the limit is drawn (drawn_from_iteration, density_cut; holds_limit_on_grid false: none did, and the strongest is drawn). The fillets of round_mm are added after the optimisation and can raise the stress where members meet a held edge. The cells at a point load or point support are left out of the stress and kept solid (a small load pad), so check them with stress-check. volume_share is not used.",
            })
        } else {
            json!({ "goal": "stiffness", "combine": if cases > 1 { combine_word } else { "single load case" } })
        },
        "load_cases": case_rows,
        "design": {
            "volume_share_target": if lightest { Value::Null } else { json!(share) },
            "volume_share_found": round(share_found, 4),
            "area_mm2": round(area_mm2, 2),
            "volume_mm3": round(volume_mm3, 1),
            "mass_g": round(mass_g, 2),
            "outlines": loops.len(),
            "holes": holes,
            "curved_outlines": curves,
            "outline_points": points,
        },
        "optimiser": {
            "iterations": out.history.len(),
            "converged": out.converged,
            "compliance_first": out.history.first().map(|i| round(i.compliance, 4)),
            "compliance_last": out.history.last().map(|i| round(i.compliance, 4)),
        },
        "estimate": {
            "load_point_deflection_mm": round(deflection_mm, 4),
            "solver_converged": solved.converged(),
            "solver_stop": solved.stop.name(),
            "note": "Linear elastic plane stress on the grid, the force on one node: a rough figure, and a point load makes it larger than a real load spread over a face.",
        },
        "strength_estimate": strength_estimate.as_ref().map(|s| s.0.clone()),
        "symmetry": p.symmetry,
        "pattern": (repeat_x > 1 || repeat_y > 1).then(|| json!({ "repeat_x": repeat_x, "repeat_y": repeat_y, "section_mm": [round(nx as f64 / repeat_x as f64 * cell, 3), round(ny as f64 / repeat_y as f64 * cell, 3)] })),
        "deflection_limit": (max_deflection > 0.0).then(|| json!({
            "max_deflection_mm": max_deflection,
            "largest_mm": round(deflection_max, 4),
            "passes": too_bent.is_empty(),
            "kept_by_optimiser": lightest,
            "note": "The load-weighted deflection of each load case (its compliance over its total force: for one point load, how far the load point moves along the force), on the grid. With goal lightest it is a limit the optimiser keeps; with goal stiffness it is only checked.",
        })),
        "material_options": p.compare_materials.then(|| material_options(library, material, volume_mm3, deflection_max, max_deflection, peak_mpa, needed_sf, thickness)),
        "build_direction": p.build_direction,
        "overhang": unsupported.map(|u| json!({
            "build_direction": build.name(),
            "limit_deg": 45,
            "unsupported_cells": u,
            "self_supporting": u == 0,
            "note": "Limit of 45 degrees from the build direction on square cells, measured on the grid before the outline is smoothed; the baseplate is the whole edge the part grows from. Printing orientation also changes strength (layers are weaker across), which this limit does not model.",
        })),
        "filled_diagonal_cells": filled,
        "rounding": { "fillet_mm": round_mm, "cells_added": rounded.saturating_sub(refilled) },
        "refine": "For a finer, rounder result, run the refine pass: plate_refine (a command-line tool in this repository) with the same values; it solves on the GPU at up to 800 cells across, keeps members at least min_member mm wide, rounds the inside corners (round, mm) and writes a script that builds the body.",
        "dropped_cells": dropped,
        "warnings": warnings,
        "next": format!("{} {}", if lightest { "The shape is the lightest the optimiser found under the stress limit, on its grid; the stress at the load and support points and buckling are NOT checked." } else { "The shape is optimised for stiffness; its strength is only estimated on the grid and buckling is NOT checked." }, match load {
            LoadCase::Mbb => "The half beam stands on a symmetry plane and a roller, which stress-check holds rigidly: mirror it to the full beam and run stress-check on that, held at its two supports, before relying on it.",
            LoadCase::Custom => "Run stress-check on the new body, held where the setup holds it and loaded where it is loaded, before relying on it.",
            _ => "Run stress-check on the new body (fixed: -x, and the load face) before relying on it.",
        }),
        "method": "2D SIMP topology optimisation (density filter, optimality criteria, multigrid solver) of a plate of one thickness; with a build direction set, a layer filter limits overhangs to 45 degrees (a cell can only be as dense as the densest of the three cells under it); cells above 0.5 density are material; only what is joined to the fixed edge is kept; where round_mm is set, the inside corners get fillets of that radius (a morphological closing, which only adds material); the cell boundary is smoothed (Taubin's method, the plate's own edges kept straight) and drawn as sketch splines, with straight lines along the plate's edges, then extruded. A design aid, not a certified analysis.",
    }))
}

// ---------------------------------------------------------------------------------------------
// bar-bracket: a wall bracket of round bars, chosen and sized by a truss solver, built as features (edit)

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields, default)]
pub struct BarBracketParams {
    pub reach_mm: f64,
    pub plate_width_mm: f64,
    pub plate_height_mm: f64,
    pub plate_thickness_mm: f64,
    pub pad_mm: f64,
    /// Screw holes on the plate, "y:z,y:z" in mm (empty: none).
    pub holes: String,
    pub hole_mm: f64,
    pub sink_mm: f64,
    pub force_down_n: f64,
    pub force_side_n: f64,
    pub knock: f64,
    pub material: String,
    pub safety_factor: f64,
    pub min_diameter_mm: f64,
    /// Printed with the layers stacked along x, y or z ("none": a material as strong in every direction).
    pub print: String,
    pub grid: usize,
    pub layers: usize,
    /// How the bars are sized: "gradient" (strength and buckling constraints, load shifting counted; the
    /// fully stressed design stays as fallback) or "fsd" (fully stressed design only).
    pub sizing: String,
    pub name: String,
}

impl Default for BarBracketParams {
    fn default() -> Self {
        Self {
            reach_mm: 150.0,
            plate_width_mm: 80.0,
            plate_height_mm: 100.0,
            plate_thickness_mm: 5.0,
            pad_mm: 20.0,
            holes: "-6.5:41,-6.5:-41".into(),
            hole_mm: 5.5,
            sink_mm: 10.4,
            force_down_n: 50.0,
            force_side_n: 15.0,
            knock: 1.5,
            material: "petg-printed".into(),
            safety_factor: 4.0,
            min_diameter_mm: 5.0,
            print: "x".into(),
            grid: 3,
            layers: 3,
            sizing: "gradient".into(),
            name: "Bar bracket".into(),
        }
    }
}

/// Designs a bar bracket with [`gde_core::truss`] and builds it: plate, pad, every bar a cylinder, a ball
/// at every joint, countersunk screw holes, the library material. One undo step.
pub fn bar_bracket<H: Host>(host: &mut H, library: &Library, p: BarBracketParams) -> Result<Value, Failure<H::Error>> {
    use gde_core::truss::{Spec, design};
    let name = p.name.trim().to_string();
    if name.is_empty() || name.chars().count() > 64 || name.chars().any(char::is_control) {
        return Err(Failure::refuse(
            "name",
            Code::BadText,
            "the body name is empty, too long or has control characters",
            "give the body name as 1 to 64 printable characters",
        ));
    }
    const E: &str = "bar-bracket";
    for (field, v) in [
        ("reach_mm", p.reach_mm),
        ("plate_width_mm", p.plate_width_mm),
        ("plate_height_mm", p.plate_height_mm),
        ("plate_thickness_mm", p.plate_thickness_mm),
        ("pad_mm", p.pad_mm),
        ("min_diameter_mm", p.min_diameter_mm),
    ] {
        number(E, field, v)?;
    }
    integer(E, "grid", p.grid, None)?;
    integer(E, "layers", p.layers, None)?;
    // rules across fields (truss::check holds the same as a net under the native callers)
    let plate_side = p.plate_width_mm.min(p.plate_height_mm);
    if p.pad_mm > plate_side {
        return Err(Failure::refuse(
            "pad_mm",
            Code::Conflict,
            format!("the {} mm pad is larger than the plate's {plate_side} mm side", p.pad_mm),
            "a smaller pad_mm or a larger plate",
        ));
    }
    let gap = p.reach_mm - p.pad_mm - p.plate_thickness_mm;
    if gap < 10.0 {
        return Err(Failure::refuse(
            "reach_mm",
            Code::Conflict,
            format!("{gap} mm between plate and pad, at least 10 needed"),
            "a longer reach_mm, or a smaller pad_mm or plate_thickness_mm",
        ));
    }
    let down = number(E, "force_down_n", p.force_down_n)?;
    let side = number(E, "force_side_n", p.force_side_n)?;
    let knock = number(E, "knock", p.knock)?;
    let sf = number(E, "safety_factor", p.safety_factor)?;
    let hole = number(E, "hole_mm", p.hole_mm)?;
    let sink = number(E, "sink_mm", p.sink_mm)?;
    if sink < hole {
        return Err(Failure::refuse(
            "sink_mm",
            Code::Conflict,
            format!("the countersink ({sink} mm) is narrower than the hole ({hole} mm)"),
            "make sink_mm at least hole_mm",
        ));
    }
    // a 90 degree countersink is (sink - hole) / 2 deep: deeper than the plate, the head cannot sit flush
    let sink_depth = 0.5 * (sink - hole);
    if p.plate_thickness_mm.is_finite() && sink_depth >= p.plate_thickness_mm {
        return Err(Failure::refuse(
            "sink_mm",
            Code::Conflict,
            format!("the countersink is {sink_depth:.2} mm deep, not less than the {} mm plate", p.plate_thickness_mm),
            "a smaller sink_mm or a thicker plate",
        ));
    }
    if down + side <= 0.0 {
        return Err(Failure::refuse("force_down_n", Code::Conflict, "both forces are 0 N", "give a down or a side force"));
    }
    let mut holes = Vec::new();
    for t in p.holes.split(',').map(str::trim).filter(|t| !t.is_empty()) {
        let parsed = t.split_once(':').and_then(|(y, z)| Some([y.trim().parse::<f64>().ok()?, z.trim().parse::<f64>().ok()?]));
        match parsed {
            Some(h) if h.iter().all(|v| v.is_finite()) => holes.push(h),
            _ => {
                return Err(Failure::refuse(
                    "holes",
                    Code::BadText,
                    format!("{:?} is not a hole position", truncate(t, 32)),
                    "write each hole as y:z in mm, several with commas",
                ));
            }
        }
    }
    let material = library_material(library, &p.material)?;
    let st = material.strengths();
    let (Some(e_gpa), Some(density)) = (st.young_modulus_gpa, st.density_kg_m3) else {
        return Err(Failure::Internal(format!("{} lacks density or elasticity", material.id)));
    };
    let strength = st.yield_mpa.or(st.tensile_mpa).ok_or_else(|| Failure::Internal(format!("{} has no strength", material.id)))?;
    let mut warnings: Vec<String> = Vec::new();
    let layers = match choice(E, "print", &p.print)? {
        "none" => None,
        print => {
            let axis = match print {
                "x" => 0,
                "y" => 1,
                _ => 2,
            };
            match st.z_tensile_mpa {
                Some(z) => Some((axis, (strength / z).max(1.0))),
                // metals, wrought or powder bed: no across-layer value in the library, so no layer check
                None => {
                    warnings.push(format!(
                        "{} has no strength across the layers in the library, so the print layers are not checked (as print none).",
                        material.name
                    ));
                    None
                }
            }
        }
    };
    let mut cases = Vec::new();
    if side > 0.0 {
        cases.push(("down+side".to_string(), [0.0, side * knock, -down * knock]));
        cases.push(("down-side".to_string(), [0.0, -side * knock, -down * knock]));
    } else {
        cases.push(("down".to_string(), [0.0, 0.0, -down * knock]));
    }
    let gradient_sizing = choice(E, "sizing", &p.sizing)? == "gradient";
    let spec = Spec {
        reach: p.reach_mm,
        plate_w: p.plate_width_mm,
        plate_h: p.plate_height_mm,
        plate_t: p.plate_thickness_mm,
        pad: p.pad_mm,
        cases,
        e_mpa: e_gpa * 1000.0,
        strength_mpa: strength,
        layers,
        sf,
        d_min: p.min_diameter_mm,
        buckle_k: 1.0,
        grid: p.grid,
        layers_n: p.layers,
        holes: holes.clone(),
        hole_clear: 0.5 * sink + 4.0,
        gradient: gradient_sizing,
    };
    gde_core::truss::check(&spec).map_err(|reason| Failure::refuse("params", Code::Conflict, reason, "change the fields the message names"))?;
    // the design below is the long part: a cancel before it starts takes effect now
    if host.cancelled() {
        return Err(Failure::Cancelled);
    }
    if holes.iter().any(|h| h[0].abs() > 0.5 * spec.plate_w - 0.5 * sink || h[1].abs() > 0.5 * spec.plate_h - 0.5 * sink) {
        return Err(Failure::refuse(
            "holes",
            Code::Conflict,
            "a hole or its countersink is not on the plate",
            "move the hole inside the plate, or make the plate larger",
        ));
    }
    if body_names(host)?.iter().any(|b| b == &name) {
        return Err(Failure::refuse(
            "name",
            Code::Conflict,
            format!("the design already has a body named {name:?}"),
            "give the new body another name",
        ));
    }
    host.progress(0.05, "Choosing and sizing the bars");
    let d = design(&spec).map_err(|reason| Failure::refuse("params", Code::NoResult, reason, "change the loads, the material or the sizes"))?;
    if host.cancelled() {
        return Err(Failure::Cancelled);
    }

    // The edits, one transaction: material, plate, pad, bars, joints, holes, assign.
    let (created_material, material_name) = ensure_material(host, library, material)?;
    let (t, w, h, pad, reach) = (spec.plate_t, spec.plate_w, spec.plate_h, spec.pad, spec.reach);
    host.progress(0.5, "Building the plate, its screw holes and the pad");
    // The screw holes go into the bare plate (cheap); the pad does not touch the plate.
    host.run("solid.box", &json!({"length": t, "width": w, "height": h, "corner": [0.0, -0.5 * w, -0.5 * h], "operation": "new", "body_name": name, "name": format!("{name} plate")}))?;
    for (k, hh) in holes.iter().enumerate() {
        host.run("solid.hole", &json!({"position": [t, hh[0], hh[1]], "direction": [-1.0, 0.0, 0.0], "diameter": hole, "type": "countersink", "cs_diameter": sink, "cs_angle": 90.0, "targets": [name], "name": format!("{name} hole {k}")}))?;
    }
    host.run("solid.box", &json!({"length": pad, "width": pad, "height": pad, "corner": [reach - pad, -0.5 * pad, -0.5 * pad], "operation": "join", "targets": [name], "name": format!("{name} pad")}))?;
    let node = |i: usize| d.nodes.get(i).copied().unwrap_or([0.0; 3]);
    let pieces = bar_bracket_pieces(&d, t, pad);
    // Each join costs more as the body grows (seconds each on SolidCraft 0.47), and a plugin call may run
    // 30 s: join while the time spent stays in budget, then make the rest separate bodies for one Combine.
    let mut spent_ms = 0.0;
    let mut joined = 0usize;
    let mut tools: Vec<String> = Vec::new();
    let total = pieces.len().max(1);
    for (i, piece) in pieces.iter().enumerate() {
        if host.cancelled() {
            return Err(Failure::Cancelled);
        }
        host.progress(0.55 + 0.4 * i as f32 / total as f32, &format!("Piece {} of {total}", i + 1));
        let join = tools.is_empty() && spent_ms < JOIN_BUDGET_MS && joined < JOIN_MAX_PIECES;
        let mut args = piece.args.clone();
        if let Some(o) = args.as_object_mut() {
            if join {
                o.insert("operation".into(), json!("join"));
                o.insert("targets".into(), json!([name]));
            } else {
                let part = format!("{name} part {}", tools.len() + 1);
                o.insert("operation".into(), json!("new"));
                o.insert("body_name".into(), json!(part));
                tools.push(part);
            }
            o.insert("name".into(), json!(format!("{name} {}", piece.label)));
        }
        let out = host.run(piece.command, &args)?;
        if join {
            joined += 1;
            // the host reports each feature's time; without it, count a join as a second
            spent_ms += out.get("ms").or_else(|| out.get("result").and_then(|r| r.get("ms"))).and_then(Value::as_f64).unwrap_or(1000.0);
        }
    }
    let mut all_bodies = vec![name.clone()];
    all_bodies.extend(tools.iter().cloned());
    host.run("material.assign", &json!({ "bodies": all_bodies, "material": material_name }))?;
    let measured = host.run("inspect.measure", &json!({ "bodies": [name] }))?;
    let volume = if tools.is_empty() {
        measured.get("bodies").and_then(Value::as_array).and_then(|b| b.first()).and_then(|b| b.get("volume_mm3")).and_then(Value::as_f64)
    } else {
        None
    };
    let combine = (!tools.is_empty()).then(|| {
        warnings.push(format!(
            "{} of {} pieces are separate bodies ({name} part 1..{}): joining them all would run past SolidCraft's 30 s plugin limit. Join them with one Combine: target {name}, tools the parts, operation join (the \"combine\" field of this result has it ready to run).",
            tools.len(),
            pieces.len(),
            tools.len()
        ));
        json!({"command": "solid.combine", "params": {"target": name, "tools": tools, "operation": "join", "touching": "one_body"}})
    });
    if d.crossings > 0 {
        warnings.push(format!("{} pair(s) of bars cross without a joint (a joint there left the truss unsolvable); they fuse where they cross, which the truss check does not count.", d.crossings));
    }
    host.progress(1.0, "Done");

    let worst = |f: &dyn Fn(&gde_core::truss::Bar) -> f64| d.bars.iter().map(f).fold(f64::INFINITY, f64::min);
    // the sizing stops after a fixed number of rounds; in a truss that is not settled, forces move between bars
    let below = d.bars.iter().filter(|b| b.sf_strength.min(b.sf_buckling) < 0.995 * sf).count();
    if below > 0 {
        warnings.push(format!(
            "The bar sizing did not fully settle: {below} bar(s) end below the safety factor {sf} (lowest {:.2} strength, {:.2} buckling); check those bars before printing.",
            worst(&|b| b.sf_strength),
            worst(&|b| b.sf_buckling)
        ));
    }
    let bars: Vec<Value> = d.bars.iter().enumerate().map(|(i, b)| json!({
        "bar": i, "from": node(b.a).map(|v| round(v, 2)), "to": node(b.b).map(|v| round(v, 2)),
        "diameter_mm": round(b.d, 2), "length_mm": round(b.length, 1),
        "force_n": b.forces.iter().map(|f| round(*f, 1)).collect::<Vec<_>>(),
        "sf_strength": round(b.sf_strength.min(1e6), 2), "sf_buckling": if b.sf_buckling.is_finite() { json!(round(b.sf_buckling, 2)) } else { json!("not pushed") },
    })).collect();
    host.log(Level::Info, &format!("{name}: {} bars of {} candidates", d.bars.len(), d.candidates));
    Ok(json!({
        "body": name,
        "material": material.name,
        "material_created": created_material,
        "loads": spec.cases.iter().map(|(n, f)| json!({"case": n, "force_n": f.map(|v| round(v, 2))})).collect::<Vec<_>>(),
        "printed": layers.map(|(a, r)| { let axis = ["x", "y", "z"].get(a).copied().unwrap_or("z"); json!({"layers_along": axis, "in_layer_over_across": round(r, 3)}) }),
        "warnings": warnings,
        "combine": combine,
        "bars": bars,
        "summary": {
            "bars": d.bars.len(), "candidates": d.candidates, "iterations": d.iterations,
            "lowest_sf_strength": round(worst(&|b| b.sf_strength).min(1e6), 2),
            "lowest_sf_buckling": round(worst(&|b| b.sf_buckling).min(1e6), 2),
            "tip_moves_mm": d.tip_moves.iter().map(|m| round(*m, 3)).collect::<Vec<_>>(),
            "bar_volume_mm3": round(d.bar_volume, 0),
            "body_volume_mm3": volume.map(|v| round(v, 0)),
            "mass_g": volume.map(|v| round(v * density * 1e-6, 1)),
            "pieces": pieces.len(), "joined": joined, "separate": tools.len(),
            "sizing": d.sizing, "fsd_bar_volume_mm3": round(d.fsd_volume, 0), "gradient_rounds": d.gradient_iterations,
            "gradient_saving_percent": round(100.0 * (1.0 - d.bar_volume / d.fsd_volume.max(1e-30)), 2),
        },
        "next": "The bars are checked as a pin-jointed truss: only push and pull along each bar, every bar buckling over its full length. The plate, the pad and the joints themselves are NOT checked; for a 3D check of the whole part export it as STL and run stress3d or eso3d check=.",
        "method": "Ground structure (a grid of nodes on the plate's front face, layers of grids shrinking towards the pad, one node at the pad, every pair as a candidate bar), minimum-compliance layout over the load cases (optimality criteria), bars that carry next to nothing dropped and bars in line merged, then every bar sized to its strength (with the print layers) and Euler buckling under the worst case, never under the smallest diameter (fully stressed design); with sizing gradient, a second pass minimises the bar volume with a strength and a buckling constraint per bar and load case, the load that moves between bars counted (adjoint sensitivities, convex approximation), and keeps the result only when it meets every limit and is lighter. A design aid, not a certified analysis.",
    }))
}

/// Above this much join time the remaining bar-bracket pieces become separate bodies (of the 30 s limit).
const JOIN_BUDGET_MS: f64 = 10_000.0;
/// At most this many joins in one call, whatever the host reports.
const JOIN_MAX_PIECES: usize = 40;

/// One bar or joint of a bar bracket, as the solid command that makes it (operation and names added later).
struct Piece {
    command: &'static str,
    args: Value,
    label: String,
}

/// The solids of [`gde_core::truss::solids`] as SolidCraft commands.
fn bar_bracket_pieces(d: &gde_core::truss::Design, plate_t: f64, pad: f64) -> Vec<Piece> {
    use gde_core::truss::Solid;
    gde_core::truss::solids(d, plate_t, pad)
        .into_iter()
        .map(|solid| match solid {
            Solid::Bar { bar, base, axis, length, diameter } => Piece {
                command: "solid.cylinder",
                args: json!({"diameter": round(diameter, 3), "height": round(length, 3), "base": base.map(|v| round(v, 4)), "axis": axis.map(|v| round(v, 6))}),
                label: format!("bar {bar}"),
            },
            Solid::Ball { node, centre, diameter } => Piece {
                command: "solid.sphere",
                args: json!({"diameter": round(diameter, 3), "center": centre.map(|v| round(v, 4))}),
                label: format!("joint {node}"),
            },
        })
        .collect()
}

// ---------------------------------------------------------------------------------------------
// optimise-block: coarse 3D topology optimisation of a box, built as one body of smoothed layers (edit)

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields, default)]
pub struct BlockParams {
    pub width_mm: f64,
    pub depth_mm: f64,
    pub height_mm: f64,
    pub material: String,
    pub fixed_side: String,
    /// "opposite" (middle of the face opposite the held one) or "point" (load_x/y/z_mm).
    pub load_at: String,
    pub load_x_mm: f64,
    pub load_y_mm: f64,
    pub load_z_mm: f64,
    pub force_x_n: f64,
    pub force_y_n: f64,
    pub force_z_n: f64,
    /// Further load cases, `X:Y:Z:FX:FY:FZ` per load, split by `;` (empty = none).
    pub more_loads: String,
    pub volume_share: f64,
    pub cells: usize,
    pub iterations: usize,
    /// "none" or the face on the printer's build plate (a held-face name).
    pub build_plate: String,
    pub safety_factor: f64,
    pub name: String,
    /// Do not calculate here: refuse with the `topo3d` command for these settings.
    pub outside: bool,
}

impl Default for BlockParams {
    fn default() -> Self {
        Self {
            width_mm: 120.0,
            depth_mm: 40.0,
            height_mm: 60.0,
            material: "aluminium-6061-t6".into(),
            fixed_side: "left".into(),
            load_at: "opposite".into(),
            load_x_mm: 120.0,
            load_y_mm: 20.0,
            load_z_mm: 30.0,
            force_x_n: 0.0,
            force_y_n: 0.0,
            force_z_n: -500.0,
            more_loads: String::new(),
            volume_share: 0.3,
            cells: 24,
            iterations: 60,
            build_plate: "none".into(),
            safety_factor: 2.0,
            name: "Block design".into(),
            outside: false,
        }
    }
}

/// Inside SolidCraft: grids up to 2,400 cells. Measured on SolidCraft 0.69.1 (the default box, one load): an
/// iteration costs 0.76e9 fuel at 640 cells, 2.9e9 at 1,400 and 7.3e9 at 2,304, the same from the first to the
/// last, so the 1e11 a call gets pays for 12 iterations at 2,304 cells and fewer than 12 past about 2,400; the
/// first iteration with four loads stays far inside it.
const BLOCK_MAX_CELLS: usize = 2_400;
/// Fewest design iterations worth building when the fuel cuts the plan. Runs of the default box asked for 12 to
/// 15 iterations end nearly as stiff as one asked for 60 (0.018 against 0.017 mm under the load); one asked for
/// 11 lost its load point, one asked for 10 bent 0.12 mm.
const BLOCK_MIN_ITERATIONS: usize = 12;
/// The plan keeps this many of its dearest iteration for the check (a quarter of one), the build and a margin.
const BLOCK_SPARE: f64 = 1.5;

/// One shell word: as it is when safe, else in single quotes.
fn shell_word(s: &str) -> String {
    if !s.is_empty() && s.chars().all(|c| c.is_ascii_alphanumeric() || "-_.:,/+=".contains(c)) {
        s.to_string()
    } else {
        format!("'{}'", s.replace('\'', "'\\''"))
    }
}

/// The `topo3d` command line that runs these settings outside SolidCraft, then how to build its script.
fn topo3d_command(spec: &crate::block::Spec, more: &str, material: &str, name: &str) -> String {
    let three = |v: [f64; 3]| format!("{}:{}:{}", v[0], v[1], v[2]);
    let (load, force) = spec.loads.first().copied().unwrap_or_default();
    let mut words = vec![
        "topo3d".to_string(),
        format!("size={}", three(spec.size)),
        format!("cells={}", spec.cells),
        format!("iterations={}", spec.iterations),
        format!("fixed={}", spec.fixed_side),
        format!("load={}", three(load)),
        format!("force={}", three(force)),
        format!("share={}", spec.share),
        format!("material={material}"),
        format!("plate={}", spec.build_plate),
    ];
    if !more.trim().is_empty() {
        words.push(shell_word(&format!("more={}", more.trim())));
    }
    words.push(shell_word(&format!("name={name}")));
    words.push("out=block".into());
    format!(
        "{}, then solidcraft-cli run block/script.json --save block.sc and open block.sc (build topo3d once with cargo build --release in the plugin's repository)",
        words.join(" ")
    )
}

/// Optimises a box with [`gde_core::topo3d`] and builds the cells it keeps: one sketch and extrude per run of
/// equal layers, the library material, a stress check of the cells as built. One undo step. Inside SolidCraft
/// it reads its fuel after every iteration and cuts its plan to what is left, keeping enough for the check and
/// the build; where nothing is counted it runs the iterations asked.
pub fn optimise_block<H: Host>(host: &mut H, library: &Library, p: BlockParams) -> Result<Value, Failure<H::Error>> {
    use crate::block::{SIDES, Spec, build_commands, more_loads};
    use gde_core::topo3d::{check_solid, optimise_within, solid_cells, unsupported};
    const E: &str = "optimise-block";
    /// Why a run ended before its plan did.
    enum End {
        Cancelled,
        TooBig,
    }
    let name = p.name.trim().to_string();
    if name.is_empty() || name.chars().count() > 64 || name.chars().any(char::is_control) {
        return Err(Failure::refuse(
            "name",
            Code::BadText,
            "the body name is empty, too long or has control characters",
            "give the body name as 1 to 64 printable characters",
        ));
    }
    let size = [number(E, "width_mm", p.width_mm)?, number(E, "depth_mm", p.depth_mm)?, number(E, "height_mm", p.height_mm)?];
    let force = [number(E, "force_x_n", p.force_x_n)?, number(E, "force_y_n", p.force_y_n)?, number(E, "force_z_n", p.force_z_n)?];
    if force.iter().all(|f| *f == 0.0) {
        return Err(Failure::refuse("force_z_n", Code::Conflict, "all three forces are 0 N", "give a force along at least one axis"));
    }
    let share = number(E, "volume_share", p.volume_share)?;
    let sf = number(E, "safety_factor", p.safety_factor)?;
    let cells = integer(E, "cells", p.cells, None)?;
    let iterations = integer(E, "iterations", p.iterations, None)?;
    let side = choice(E, "fixed_side", &p.fixed_side)?;
    let (_, axis, max) =
        SIDES.iter().find(|s| s.0 == side).copied().ok_or_else(|| Failure::Internal(format!("side {side} is in plugin.json but not known")))?;
    // checked even when hidden (load_at opposite), as every declared field is
    let given = [number(E, "load_x_mm", p.load_x_mm)?, number(E, "load_y_mm", p.load_y_mm)?, number(E, "load_z_mm", p.load_z_mm)?];
    let load_point = match choice(E, "load_at", &p.load_at)? {
        "point" => given,
        // the middle of the face opposite the held one
        _ => std::array::from_fn(|k| {
            if k == axis { if max { 0.0 } else { size.get(k).copied().unwrap_or(0.0) } } else { 0.5 * size.get(k).copied().unwrap_or(0.0) }
        }),
    };
    if load_point.iter().zip(&size).any(|(l, s)| *l > *s) {
        return Err(Failure::refuse(
            "load_x_mm",
            Code::Conflict,
            "the load point lies outside the box",
            "give a load point inside the box (0 to width, depth, height)",
        ));
    }
    let material = library_material(library, &p.material)?;
    let st = material.strengths();
    let (Some(e_gpa), Some(density)) = (st.young_modulus_gpa, st.density_kg_m3) else {
        return Err(Failure::Internal(format!("{} lacks density or elasticity", material.id)));
    };
    let strength = st.yield_mpa.or(st.tensile_mpa).ok_or_else(|| Failure::Internal(format!("{} has no strength", material.id)))?;
    if p.more_loads.chars().count() > 400 || p.more_loads.chars().any(char::is_control) {
        return Err(Failure::refuse(
            "more_loads",
            Code::BadText,
            "the further loads are too long or have control characters",
            "give each load as X:Y:Z:FX:FY:FZ, loads split by ;",
        ));
    }
    let extra = more_loads(&p.more_loads)
        .map_err(|reason| Failure::refuse("more_loads", Code::BadText, reason, "give each load as X:Y:Z:FX:FY:FZ (mm, N), at most 3, split by ;"))?;
    if extra.iter().any(|(_, f)| f.iter().all(|v| *v == 0.0)) {
        return Err(Failure::refuse(
            "more_loads",
            Code::Conflict,
            "a further load has no force",
            "give each further load a force along at least one axis",
        ));
    }
    if extra.iter().any(|(at, _)| at.iter().zip(&size).any(|(l, s)| *l < 0.0 || *l > *s)) {
        return Err(Failure::refuse(
            "more_loads",
            Code::Conflict,
            "a further load point lies outside the box",
            "give load points inside the box (0 to width, depth, height)",
        ));
    }
    let loads: Vec<([f64; 3], [f64; 3])> = std::iter::once((load_point, force)).chain(extra).collect();
    let plate = choice(E, "build_plate", &p.build_plate)?;
    let spec = Spec {
        size,
        cells,
        fixed_side: side.to_string(),
        loads: loads.clone(),
        share,
        e_mpa: e_gpa * 1000.0,
        nu: st.poisson_ratio.unwrap_or(0.33),
        iterations,
        build_plate: plate.to_string(),
    };
    let problem =
        spec.problem().map_err(|reason| Failure::refuse("params", Code::Conflict, reason, "change the box, the held face or the load point"))?;
    let command = topo3d_command(&spec, &p.more_loads, &p.material, &name);
    let cells = problem.grid.cells();
    if p.outside {
        return Err(Failure::refuse(
            "outside",
            Code::NoResult,
            "Calculate outside SolidCraft is ticked, so nothing was calculated here",
            format!("run {command}"),
        ));
    }
    if cells > BLOCK_MAX_CELLS {
        return Err(Failure::refuse(
            "cells",
            Code::TooMuch,
            format!("{cells} cells, more than the {BLOCK_MAX_CELLS} one plugin call can optimise"),
            format!("lower Cells, or calculate it outside SolidCraft: {command}"),
        ));
    }
    let before = body_names(host)?;
    if before.iter().any(|b| b == &name) {
        return Err(Failure::refuse(
            "name",
            Code::Conflict,
            format!("the design already has a body named {name:?}"),
            "give the new body another name",
        ));
    }
    if host.cancelled() {
        return Err(Failure::Cancelled);
    }
    let [nx, ny, nz] = problem.grid.n;
    host.progress(0.02, &format!("Optimising {nx} x {ny} x {nz} cells"));
    // the plan shrinks to what the fuel left pays for, at the dearest iteration so far (SolidCraft's own count)
    let least = iterations.min(BLOCK_MIN_ITERATIONS);
    let mut watch = Watch::start(host);
    let (mut planned, mut end) = (iterations, None);
    let outcome = optimise_within(&problem, |i, row| {
        host.progress(
            0.02 + 0.8 * (i + 1) as f32 / planned.max(1) as f32,
            &format!("Iteration {} of {planned}, material share {:.2}", i + 1, row.volume),
        );
        if host.cancelled() {
            end = Some(End::Cancelled);
            return None;
        }
        if let Some(left) = watch.steps_left(host) {
            planned = planned.min(i + 1 + (left - BLOCK_SPARE).clamp(0.0, iterations as f64) as usize);
            if i == 0 && planned < least {
                end = Some(End::TooBig);
                return None;
            }
        }
        Some(planned)
    })
    .map_err(|reason| Failure::refuse("params", Code::NoResult, reason, "change the box, the held face or the load point"))?;
    match end {
        Some(End::Cancelled) => return Err(Failure::Cancelled),
        Some(End::TooBig) => {
            return Err(Failure::refuse(
                "cells",
                Code::TooMuch,
                format!(
                    "{cells} cells x {} load case(s): the plugin's fuel pays for about {planned} design iterations, fewer than the {least} a usable shape needs",
                    loads.len()
                ),
                format!("lower Cells or the number of loads, or calculate it outside SolidCraft: {command}"),
            ));
        }
        None => {}
    }
    let shortened = planned < iterations && !outcome.settled;
    let (solid, added) = solid_cells(&problem, &outcome);
    let loose = unsupported(&problem, &solid);
    host.progress(0.84, "Checking the design as built");
    let checks =
        check_solid(&problem, &solid).map_err(|reason| Failure::refuse("params", Code::NoResult, reason, "a larger material share or more cells"))?;
    let cases: Vec<&gde_core::stress3d::CaseResult> = checks.iter().filter_map(|a| a.cases.first()).collect();
    if cases.len() != loads.len() {
        return Err(Failure::Internal("the check returned no result".into()));
    }
    // the worst load case
    let case = cases
        .iter()
        .copied()
        .max_by(|a, b| a.max_vm_away.total_cmp(&b.max_vm_away))
        .ok_or_else(|| Failure::Internal("the check returned no result".into()))?;
    let (commands, _) = build_commands(&problem.grid, &solid, &outcome.density, &name)
        .map_err(|reason| Failure::refuse("params", Code::NoResult, reason, "a larger material share or more cells"))?;
    if host.cancelled() {
        return Err(Failure::Cancelled);
    }

    // The edits, one transaction: material, the layers, assign.
    let (created_material, material_name) = ensure_material(host, library, material)?;
    let total = commands.len().max(1);
    for (i, (command, args)) in commands.iter().enumerate() {
        if host.cancelled() {
            return Err(Failure::Cancelled);
        }
        if *command == "solid.extrude" {
            host.progress(0.86 + 0.12 * i as f32 / total as f32, "Building the layers");
        }
        if args["operation"] == "join" {
            // only into the bodies built here: a join into every touched body merged a body already in the box
            let ours: Vec<String> = body_names(host)?.into_iter().filter(|b| !before.contains(b)).collect();
            let mut args = args.clone();
            if let Some(o) = args.as_object_mut() {
                o.insert("targets".into(), json!(ours));
            }
            host.run(command, &args)?;
        } else {
            host.run(command, args)?;
        }
    }
    // pieces that only meet at the held face (two feet that never join higher up) stay separate bodies
    let extra: Vec<String> = body_names(host)?.into_iter().filter(|b| !before.contains(b) && *b != name).collect();
    let built_bodies: Vec<&String> = std::iter::once(&name).chain(&extra).collect();
    host.run("material.assign", &json!({ "bodies": built_bodies, "material": material_name }))?;
    let measured = host.run("inspect.measure", &json!({ "bodies": [name] }))?;
    let volume = measured.get("bodies").and_then(Value::as_array).and_then(|b| b.first()).and_then(|b| b.get("volume_mm3")).and_then(Value::as_f64);
    host.progress(1.0, "Done");

    let built = solid.iter().filter(|s| **s).count();
    let cell_volume = problem.grid.h.powi(3);
    let found_sf = strength / case.max_vm_away.max(1e-12);
    let mut warnings: Vec<String> = outcome.warnings.clone();
    warnings.extend(checks.iter().flat_map(|c| c.warnings.iter().cloned()));
    if shortened {
        warnings.push(format!(
            "The plugin's fuel paid for {planned} of the {iterations} design iterations asked, so the run was planned for {planned}: a usable shape, though more iterations may give a cleaner one. For all {iterations} see outside."
        ));
    } else if !outcome.settled {
        warnings.push(format!("The design was still changing after {} iterations; more iterations may give a cleaner shape.", outcome.history.len()));
    }
    let grid_size = problem.grid.n.map(|n| n as f64 * problem.grid.h);
    if grid_size.iter().zip(&size).any(|(g, s)| (g - s).abs() > 0.03 * s) {
        warnings.push(format!("The box was rounded to whole cells: {:.1} x {:.1} x {:.1} mm.", grid_size[0], grid_size[1], grid_size[2]));
    }
    if added > 0 {
        warnings.push(format!("{added} cells were added where pieces met only at an edge or a corner, so the body can be built."));
    }
    if cases.iter().any(|c| !c.converged()) {
        warnings.push("The check solve did not fully converge: treat its stress and movement as rough.".into());
    }
    if let Some(n) = loose.filter(|n| *n > 0) {
        warnings.push(format!("{n} cells have nothing under them when printed on the {plate} face (often cells kept at the load, or added where pieces met at an edge); they need support."));
    }
    if !extra.is_empty() {
        warnings.push(format!(
            "The design is {} separate pieces that meet only at the held face: {name} and {}. Mass and volume are for {name} alone.",
            extra.len() + 1,
            extra.join(", ")
        ));
    }
    host.log(Level::Info, &format!("{name}: {built} of {} cells", problem.grid.cells()));
    Ok(json!({
        "body": name,
        "material": material.name,
        "material_created": created_material,
        "verdict": if cases.iter().all(|c| c.converged()) && found_sf >= sf { format!("Holds: safety factor {:.1} (needed {sf}) away from the load and the support.", found_sf) } else { format!("Check it: safety factor {:.1} (needed {sf}) away from the load and the support.", found_sf) },
        "warnings": warnings,
        "summary": {
            "grid": [nx, ny, nz], "cell_mm": round(problem.grid.h, 3),
            "cells_built": built, "cells_added_for_edges": added,
            "iterations": outcome.history.len(), "iterations_asked": iterations, "shortened_by_fuel": shortened, "settled": outcome.settled,
            "stiffness_gain": outcome.history.first().zip(outcome.history.last()).map(|(a, b)| round(a.compliance / b.compliance.max(1e-30), 2)),
            "cells_volume_mm3": round(built as f64 * cell_volume, 0),
            "body_volume_mm3": volume.map(|v| round(v, 0)),
            "mass_g": volume.map(|v| round(v * density * 1e-6, 1)),
            "peak_mpa_away": round(case.max_vm_away, 3), "peak_mpa": round(case.max_vm, 3),
            "safety_factor_away": round(found_sf.min(1e6), 2),
            "max_move_mm": round(cases.iter().fold(0.0f64, |m, c| m.max(c.max_disp)), 5),
            "check_converged": cases.iter().all(|c| c.converged()),
            "load_point_mm": load_point.map(|v| round(v, 3)),
            "load_cases": loads.iter().zip(&cases).map(|((at, f), c)| json!({"point_mm": at.map(|v| round(v, 3)), "force_n": f, "peak_mpa_away": round(c.max_vm_away, 3), "max_move_mm": round(c.max_disp, 5)})).collect::<Vec<_>>(),
        },
        "overhang": loose.map(|u| json!({"build_plate": plate, "limit_deg": 45, "unsupported_cells": u})),
        "outside": if shortened { json!(command) } else { Value::Null },
        "next": "A coarse first shape: smooth around each layer, stepped one cell at a time in height. Use it as a guide to model over, or run again with more cells. The check is a voxel solve of the cells before smoothing; peaks right at the load and the support depend on the grid and are left out of the safety factor. For finer grids than the plugin can run, the topo3d command-line tool writes the same build as a script.",
        "method": "3D SIMP topology optimisation (cube cells, density filter, optimality criteria, a smoothed Heaviside step that sharpens during the run, multigrid solver); several loads are separate load cases (the sum of their compliances is minimised, the check reports the worst); cells touching a load are kept solid; with a build plate set, a layer filter limits overhangs to 45 degrees from the print direction (a cell can only be as dense as the densest of the five cells under it: straight below and its four side neighbours); cells above 0.5 are material, only what joins the held face through shared faces is kept, and cells are added where pieces would meet only at an edge or a corner; each run of equal layers is drawn as a sketch, its outline smoothed where the density crosses 0.5 (straight only along the box sides), and extruded. A design aid, not a certified analysis.",
    }))
}

// ---------------------------------------------------------------------------------------------
// quick-design: weight + material + size; picks every other value and runs bar-bracket or optimise-plate (edit)

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields, default)]
pub struct QuickParams {
    /// wall-bracket (bar-bracket, the weight at the tip) or shelf (optimise-plate, the weight along the top).
    pub kind: String,
    pub weight_kg: f64,
    pub material: String,
    /// How far it sticks out from the wall, mm.
    pub size_mm: f64,
}

impl Default for QuickParams {
    fn default() -> Self {
        Self { kind: "wall-bracket".into(), weight_kg: 5.0, material: "petg-printed".into(), size_mm: 150.0 }
    }
}

/// Margin on the weight for knocks and someone leaning on it.
const QUICK_KNOCK: f64 = 1.5;
/// Peak stress of the quick shelf shape x thickness x size / force, measured 18.8-19.5 (sizes 100-400 mm,
/// aluminium, PETG, steel); test quick_design_makes_both_kinds_and_numbers_the_names holds it.
const SHELF_STRESS: f64 = 20.0;

/// The few-fields way in: turns kg into N, picks a safety factor by material family (plastics 4: layers,
/// creep; metals 2; wood and the rest 3), a free body name, and every other value, then runs the full entry and adds a
/// plain-words verdict on top of its reply.
pub fn quick_design<H: Host>(host: &mut H, library: &Library, p: QuickParams) -> Result<Value, Failure<H::Error>> {
    const E: &str = "quick-design";
    let kind = choice(E, "kind", &p.kind)?;
    let kg = number(E, "weight_kg", p.weight_kg)?;
    let size = number(E, "size_mm", p.size_mm)?;
    let material = library_material(library, &p.material)?;
    use crate::library::Family;
    let plastic = material.family == Family::Polymer;
    let sf = match material.family {
        Family::Polymer => 4.0,
        Family::Metal => 2.0,
        _ => 3.0,
    };
    let newtons = kg * 9.81;
    let base = if kind == "shelf" { "Shelf bracket" } else { "Wall bracket" };
    let taken = body_names(host)?;
    let name = std::iter::once(base.to_string()).chain((2..).map(|n| format!("{base} {n}"))).find(|n| !taken.contains(n)).unwrap_or_default();

    let (inner, mass, sf_found) = if kind == "shelf" {
        // A plate in the sketch plane: wall along the left edge, the shelf on the top edge (one cell kept solid
        // so it sits flat). Goal stiffness at a fixed share is linear, so the shape is the same for every
        // weight, material and size, and its peak stress is SHELF_STRESS x force / (thickness x size): the
        // thickness for the safety factor follows before anything is drawn.
        // shortcut: the wall edge is held whole (screws + wall contact as one), add pin= holes when screw loads matter
        let cell = size / 64.0;
        let height = 52.0 * cell;
        let force = newtons * QUICK_KNOCK;
        let strength = material.strengths().allowable_mpa(1.0).map(|a| a.0).ok_or_else(|| {
            Failure::refuse(
                "material",
                Code::MissingValues,
                format!("{} has no strength in the library", material.name),
                "choose a material with a yield or tensile strength",
            )
        })?;
        let thickness = round((SHELF_STRESS * 1.05 * force * sf / (strength * size)).max(3.0), 1);
        let setup = format!("fixed=left; keep=0:{}:{size}:{height}; line=0:{height}:{size}:{height}:0:{}", height - cell, -force);
        let r = optimise_plate(
            host,
            library,
            PlateParams {
                width_mm: size,
                height_mm: height,
                thickness_mm: thickness,
                material: material.id.clone(),
                load_case: "custom".into(),
                setup,
                goal: "stiffness".into(),
                volume_share: 0.3,
                safety_factor: sf,
                cells: 64,
                iterations: 150,
                round_mm: (0.02 * size).max(2.0),
                name: name.clone(),
                ..PlateParams::default()
            },
            PlateLimits::PLUGIN,
        )?;
        let mass = r.pointer("/design/mass_g").and_then(Value::as_f64);
        let sf_found = r.pointer("/strength_estimate/safety_factor").and_then(Value::as_f64);
        (r, mass, sf_found)
    } else {
        let r = bar_bracket(
            host,
            library,
            BarBracketParams {
                reach_mm: size,
                force_down_n: newtons,
                force_side_n: 0.3 * newtons,
                knock: QUICK_KNOCK,
                material: material.id.clone(),
                safety_factor: sf,
                print: if plastic { "x".into() } else { "none".into() },
                name: name.clone(),
                ..BarBracketParams::default()
            },
        )?;
        let mass = r.pointer("/summary/mass_g").and_then(Value::as_f64);
        let sf_found = r
            .pointer("/summary/lowest_sf_strength")
            .and_then(Value::as_f64)
            .zip(r.pointer("/summary/lowest_sf_buckling").and_then(Value::as_f64))
            .map(|(a, b)| a.min(b));
        (r, mass, sf_found)
    };
    let strong = match sf_found {
        Some(f) if f > 20.0 => format!(
            "more than 20 times stronger than {kg} kg needs, because it is built at the thinnest size allowed ({})",
            if kind == "shelf" { "3 mm plate" } else { "5 mm bars" }
        ),
        Some(f) if f >= sf => {
            format!("{} times stronger than {kg} kg needs (asked for {sf}x, the weight already times {QUICK_KNOCK} for knocks)", round(f, 1))
        }
        Some(f) => {
            format!("only {} times stronger than {kg} kg needs, under the {sf}x asked for: choose a stronger material or less weight", round(f, 1))
        }
        None => "its strength could not be estimated".into(),
    };
    let weighs = mass.map_or(String::new(), |m| format!(", weighs {} g", round(m, 0)));
    let thick = inner.pointer("/plate/thickness_mm").and_then(Value::as_f64).map_or(String::new(), |t| format!(", a {t} mm plate"));
    let how = if kind == "shelf" {
        "Drawn flat in the XY plane: the wall is the left edge, the shelf rests on the top edge. Stand it up (rotate 90 degrees about X) and screw it through the left edge."
    } else {
        "The plate goes against the wall with two countersunk screw holes for 5 mm screws; the weight hangs on the pad at the tip."
    };
    Ok(json!({
        "verdict": format!("{name} in {}{thick}: holds {kg} kg at {size} mm out, {strong}{weighs}.", material.name),
        "how_to_use": how,
        "picked_for_you": { "safety_factor": sf, "knock": QUICK_KNOCK, "force_n": round(newtons, 2), "why": "plastics 4x (weak layers, creep), metals 2x, other materials 3x" },
        "details": inner,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A fake SolidCraft holding bodies and design materials, recording every command.
    #[derive(Default)]
    struct Fake {
        bodies: Vec<(String, f64, String)>, // name, volume mm3, material
        materials: Vec<Value>,              // design materials as material.list rows
        calls: Vec<String>,
        cancel: bool,
        lines: Vec<Value>,
        extrudes: Vec<Value>,
        features: Vec<Value>,
        feature_ms: Option<f64>,
        /// What usage() reports; each read adds the next of fuel_steps (the last one repeats).
        budget: Option<Usage>,
        fuel_steps: Vec<u64>,
    }

    impl Fake {
        fn with_bodies(names: &[&str]) -> Self {
            Self { bodies: names.iter().map(|n| (n.to_string(), 1000.0, "Default".to_string())).collect(), ..Default::default() }
        }
        fn density(&self, material: &str) -> f64 {
            match material {
                "Default" => 1.29,
                other => self.materials.iter().find(|m| m["name"] == other).and_then(|m| m["density_g_cm3"].as_f64()).unwrap_or(1.0),
            }
        }
    }

    impl Host for Fake {
        type Error = String;
        fn run(&mut self, command: &str, args: &Value) -> Result<Value, Failure<String>> {
            // SolidCraft refuses a command the manifest does not declare
            let declared: Value = serde_json::from_str(include_str!("../plugin.json")).unwrap();
            assert!(
                declared["runtime"]["commands"].as_array().unwrap().iter().any(|c| c == command),
                "{command} is not in plugin.json runtime.commands"
            );
            self.calls.push(command.to_string());
            match command {
                "document.inspect" => Ok(json!({ "bodies": self.bodies.iter().map(|b| b.0.clone()).collect::<Vec<_>>() })),
                "material.list" => {
                    let mut all = vec![json!({"name": "Default", "density_g_cm3": 1.29}), json!({"name": "Steel", "density_g_cm3": 7.85})];
                    all.extend(self.materials.iter().cloned());
                    Ok(json!({ "materials": all }))
                }
                "material.create" => {
                    let mut row = args.clone();
                    row["user"] = json!(true);
                    self.materials.push(row);
                    Ok(json!({}))
                }
                "material.assign" => {
                    let names: Vec<String> = serde_json::from_value(args["bodies"].clone()).unwrap();
                    let material = args["material"].as_str().unwrap().to_string();
                    for b in &mut self.bodies {
                        if names.contains(&b.0) {
                            b.2 = material.clone();
                        }
                    }
                    Ok(json!({ "bodies": names, "material": material }))
                }
                "inspect.measure" => {
                    let wanted: Option<Vec<String>> = args.get("bodies").map(|b| serde_json::from_value(b.clone()).unwrap());
                    let rows: Vec<Value> = self
                        .bodies
                        .iter()
                        .filter(|b| wanted.as_ref().is_none_or(|w| w.contains(&b.0)))
                        .map(|b| {
                            let d = self.density(&b.2);
                            json!({"name": b.0, "volume_mm3": b.1, "mass_g": b.1 * d / 1000.0, "density_g_cm3": d, "material": b.2, "closed": true,
                                   "bbox": {"min": [0.0, 0.0, 0.0], "max": [100.0, 10.0, 5.0]}})
                        })
                        .collect();
                    Ok(json!({ "bodies": rows }))
                }
                "material.inspect" => {
                    let name = args["material"].as_str().unwrap();
                    Ok(self.materials.iter().find(|m| m["name"] == name).cloned().unwrap_or(json!({"name": name, "density_g_cm3": 1.29})))
                }
                "model.mesh" => {
                    let (p, tr, _) = gde_core::stress2d::box_mesh([100.0, 10.0, 5.0]);
                    Ok(json!({ "body": args["body"], "positions": p, "triangles": tr }))
                }
                "model.faces" => {
                    let (_, _, faces) = gde_core::stress2d::box_mesh([100.0, 10.0, 5.0]);
                    let list: Vec<Value> = faces
                        .iter()
                        .map(|f| {
                            let normal = match &f.geom {
                                gde_core::stress2d::FaceGeom::Plane { normal } => json!(normal),
                                _ => Value::Null,
                            };
                            json!({"index": f.index, "name": f.name, "centroid": f.centroid, "area": f.area, "plane_normal": normal})
                        })
                        .collect();
                    Ok(json!({ "faces": list }))
                }
                "sketch.create" | "sketch.finish" => Ok(json!({})),
                "sketch.line" | "sketch.spline.fit_point" => {
                    self.lines.push(json!({ "command": command, "args": args }));
                    Ok(json!({}))
                }
                "solid.box" | "solid.cylinder" | "solid.sphere" | "solid.hole" => {
                    self.features.push(json!({ "command": command, "args": args }));
                    if args["operation"] == "new" {
                        self.bodies.push((args["body_name"].as_str().unwrap().to_string(), 50_000.0, "Default".to_string()));
                    }
                    Ok(self.feature_ms.map_or(json!({}), |ms| json!({ "ms": ms })))
                }
                "solid.extrude" => {
                    self.extrudes.push(args.clone());
                    if args["operation"] == "join" {
                        match args["targets"].as_array() {
                            Some(t) => assert!(t.iter().all(|t| self.bodies.iter().any(|b| b.0 == *t)), "join into a body that does not exist"),
                            None => {
                                assert!(args["all_bodies_touched"] == true && !self.bodies.is_empty(), "a join needs targets or all_bodies_touched")
                            }
                        }
                        return Ok(json!({ "created_bodies": [] }));
                    }
                    let name = args["body_name"].as_str().unwrap().to_string();
                    self.bodies.push((name.clone(), 1000.0, "Default".to_string()));
                    Ok(json!({ "created_bodies": [name] }))
                }
                other => Err(Failure::Host(format!("unexpected command {other}"))),
            }
        }
        fn log(&mut self, _: Level, _: &str) {}
        fn progress(&mut self, _: f32, _: &str) {}
        fn cancelled(&mut self) -> bool {
            self.cancel
        }
        fn usage(&mut self) -> Option<Usage> {
            let step = if self.fuel_steps.len() > 1 { self.fuel_steps.remove(0) } else { self.fuel_steps.first().copied().unwrap_or(0) };
            let u = self.budget.as_mut()?;
            u.fuel_used += step;
            Some(*u)
        }
    }

    fn run(host: &mut Fake, entry: &str, params: Value) -> Result<Value, Failure<String>> {
        execute(host, entry, &params.to_string()).map(|s| serde_json::from_str(&s).unwrap())
    }

    #[test]
    fn optimise_block_refuses_past_its_cap_and_when_ticked() {
        // past the cap, or ticked: refused before any work, with the topo3d command for the same settings
        let Err(Failure::Input { code, repair, .. }) = run(&mut Fake::default(), "optimise-block", json!({"cells": 80})) else {
            panic!("80 cells along the box should be past the cap")
        };
        assert_eq!(code, Code::TooMuch);
        assert!(repair.contains("topo3d size=120:40:60 cells=80 iterations=60 fixed=left load=120:20:30 force=0:0:-500 share=0.3 material=aluminium-6061-t6 plate=none 'name=Block design' out=block"), "{repair}");
        let Err(Failure::Input { code, repair, .. }) =
            run(&mut Fake::default(), "optimise-block", json!({"cells": 12, "outside": true, "more_loads": "60:0:60:0:200:0", "name": "it's"}))
        else {
            panic!("outside should not calculate")
        };
        assert_eq!(code, Code::NoResult);
        assert!(repair.contains("cells=12") && repair.contains("more=60:0:60:0:200:0") && repair.contains("'name=it'\\''s'"), "{repair}");
    }

    /// In SolidCraft the run reads its fuel after each iteration and plans for what is left.
    #[test]
    fn optimise_block_plans_for_the_fuel_it_has() {
        let budget = Usage { fuel_used: 0, fuel_limit: 100_000_000_000, elapsed_ms: 0, deadline_ms: 600_000 };
        // 4e9 an iteration: after the first, the 92e9 left pays for 23, less the spare
        let mut host = Fake { budget: Some(budget), fuel_steps: vec![4_000_000_000], ..Fake::default() };
        let out = run(&mut host, "optimise-block", json!({"cells": 12, "iterations": 60})).unwrap();
        let fit = 1 + (92.0 / 4.0 - BLOCK_SPARE) as u64;
        let s = &out["summary"];
        assert_eq!(
            (s["iterations"].as_u64(), s["iterations_asked"].as_u64(), s["shortened_by_fuel"].as_bool()),
            (Some(fit), Some(60), Some(true)),
            "{out}"
        );
        assert!(out["outside"].as_str().unwrap_or_default().contains("topo3d size="), "{out}");
        assert!(out["warnings"].to_string().contains(&format!("paid for {fit} of the 60")), "{out}");
        // the first iteration shows that too few fit: refused, nothing built
        let mut big = Fake { budget: Some(budget), fuel_steps: vec![20_000_000_000], ..Fake::default() };
        let Err(Failure::Input { code, reason, repair, .. }) = run(&mut big, "optimise-block", json!({"cells": 12})) else {
            panic!("too few iterations fit")
        };
        assert_eq!(code, Code::TooMuch);
        assert!(reason.contains(&format!("fewer than the {BLOCK_MIN_ITERATIONS}")) && repair.contains("topo3d size="), "{reason} {repair}");
        assert!(big.extrudes.is_empty());
    }

    #[test]
    fn optimise_block_builds_one_body_of_layers_with_the_material() {
        let mut host = Fake::default();
        let out = run(&mut host, "optimise-block", json!({"cells": 12, "iterations": 30})).unwrap();
        assert_eq!(out["summary"]["grid"], json!([12, 4, 6]));
        assert!(out["summary"]["stiffness_gain"].as_f64().unwrap() > 2.0, "{out}");
        assert!(out["summary"]["check_converged"].as_bool().unwrap());
        assert!(out["overhang"].is_null(), "no build plate, no report");
        let printed =
            run(&mut Fake::default(), "optimise-block", json!({"cells": 12, "iterations": 30, "build_plate": "bottom", "name": "P"})).unwrap();
        assert_eq!(printed["overhang"]["limit_deg"], 45);
        assert_eq!(printed["overhang"]["unsupported_cells"], 0, "{}", printed["overhang"]);
        // one new body, every later layer joined into it, each sketch at its own height
        let new: Vec<_> = host.extrudes.iter().filter(|e| e["operation"] == "new").collect();
        assert_eq!(new.len(), 1);
        assert_eq!(new[0]["body_name"], "Block design");
        assert!(host.extrudes.len() > 1);
        assert!(host.calls.contains(&"material.assign".to_string()));
        // a body already in the box is never a join target
        let mut there = Fake::with_bodies(&["Wall bracket"]);
        run(&mut there, "optimise-block", json!({"cells": 12, "iterations": 20})).unwrap();
        let joins: Vec<_> = there.extrudes.iter().filter(|e| e["operation"] == "join").collect();
        assert!(!joins.is_empty() && joins.iter().all(|e| e["targets"] == json!(["Block design"])), "{joins:?}");
        // the same name again is refused before any edit
        let mut again = Fake::with_bodies(&["Block design"]);
        assert!(matches!(run(&mut again, "optimise-block", json!({"cells": 6, "iterations": 10})), Err(Failure::Input { .. })));
        assert!(!again.calls.iter().any(|c| c.starts_with("sketch.") || c.starts_with("solid.")));
        // a load point on the held face is refused
        assert!(matches!(
            run(&mut Fake::default(), "optimise-block", json!({"load_at": "point", "load_x_mm": 0, "cells": 6})),
            Err(Failure::Input { .. })
        ));
        // a second load case: both reported, the check is the worse of the two
        let two = run(&mut Fake::default(), "optimise-block", json!({"cells": 12, "iterations": 20, "more_loads": "60:0:60:0:300:0"})).unwrap();
        let cases = two["summary"]["load_cases"].as_array().unwrap();
        assert_eq!(cases.len(), 2);
        let worst = cases.iter().map(|c| c["peak_mpa_away"].as_f64().unwrap()).fold(0.0, f64::max);
        assert_eq!(two["summary"]["peak_mpa_away"].as_f64().unwrap(), worst);
        for bad in ["1:2:3", "60:0:60:0:0:0", "500:0:60:0:1:0", "0:20:30:0:0:1", "x"] {
            assert!(
                matches!(
                    run(&mut Fake::default(), "optimise-block", json!({"cells": 6, "iterations": 10, "more_loads": bad})),
                    Err(Failure::Input { .. })
                ),
                "{bad}"
            );
        }
    }

    /// Every entry the manifest marks `read` runs to the end calling only commands that read.
    #[test]
    fn read_entries_only_call_read_commands() {
        const READS: [&str; 5] = ["document.inspect", "inspect.measure", "material.list", "model.faces", "model.mesh"];
        let manifest: Value = serde_json::from_str(include_str!("../plugin.json")).unwrap();
        let reads: Vec<&str> = manifest["runtime"]["entries"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|e| e["effect"] == "read")
            .map(|e| e["name"].as_str().unwrap())
            .collect();
        assert!(reads.len() >= 4, "{reads:?}");
        for entry in reads {
            let params = match entry {
                "materials" | "material-report" => json!({}),
                "stress-check" => json!({"fixed": "-x", "load": "+x", "force_y": -100, "material": "steel-s235jr", "resolution": 50}),
                "solver-benchmark" => json!({"nx": 40, "ny": 20, "iterations": 5}),
                "flow-check" => json!({"resolution": 40, "picture": false}),
                other => panic!("new read entry {other}: add its parameters here"),
            };
            let mut host = Fake::with_bodies(&["Bar"]);
            run(&mut host, entry, params).unwrap_or_else(|e| panic!("{entry}: {e:?}"));
            let edits: Vec<&String> = host.calls.iter().filter(|c| !READS.contains(&c.as_str())).collect();
            assert!(edits.is_empty(), "{entry} called {edits:?}");
        }
    }

    #[test]
    fn quick_design_makes_both_kinds_and_numbers_the_names() {
        let mut host = Fake::default();
        let wall = run(&mut host, "quick-design", json!({"weight_kg": 5})).unwrap();
        println!("{}", wall["verdict"]);
        assert_eq!(wall["details"]["body"], "Wall bracket");
        assert_eq!(wall["details"]["loads"][0]["force_n"][2], json!(round(-5.0 * 9.81 * QUICK_KNOCK, 2)));
        assert!(wall["details"]["summary"]["lowest_sf_strength"].as_f64().unwrap() >= 3.99);
        assert!(wall["verdict"].as_str().unwrap().contains("times stronger"));
        let again = run(&mut host, "quick-design", json!({"weight_kg": 5})).unwrap();
        assert_eq!(again["details"]["body"], "Wall bracket 2");
        // the thickness comes from SHELF_STRESS: every weight, material and size must reach its safety factor
        for (kg, mat, size, sf) in [
            (10.0, "aluminium-6061-t6", 200.0, 2.0),
            (30.0, "steel-s235jr", 300.0, 2.0),
            (3.0, "petg-printed", 150.0, 4.0),
            (50.0, "aluminium-6061-t6", 400.0, 2.0),
        ] {
            let shelf = run(&mut host, "quick-design", json!({"kind": "shelf", "weight_kg": kg, "material": mat, "size_mm": size})).unwrap();
            println!("{}", shelf["verdict"]);
            assert_eq!(shelf["picked_for_you"]["safety_factor"], sf);
            let found = shelf["details"]["strength_estimate"]["safety_factor"].as_f64().unwrap();
            let floored = shelf["details"]["plate"]["thickness_mm"] == 3.0;
            assert!(found >= sf && (floored || found < 1.5 * sf), "{mat}: SF {found} for {sf}");
        }
        assert_eq!(host.bodies.iter().filter(|b| b.0.starts_with("Shelf bracket")).count(), 4);
        assert!(run(&mut host, "quick-design", json!({"kind": "shelf", "weight_kg": 0})).is_err());
    }

    #[test]
    fn bar_bracket_builds_a_checked_truss() {
        let mut host = Fake::default();
        let out = run(&mut host, "bar-bracket", json!({})).unwrap();
        let n = out["summary"]["bars"].as_u64().unwrap() as usize;
        assert!((3..60).contains(&n), "{n} bars");
        assert!(out["summary"]["lowest_sf_strength"].as_f64().unwrap() >= 3.99 && out["summary"]["lowest_sf_buckling"].as_f64().unwrap() >= 3.99);
        let count = |c: &str| host.features.iter().filter(|f| f["command"] == c).count();
        assert_eq!((count("solid.box"), count("solid.cylinder"), count("solid.hole")), (2, n, 2));
        assert!(count("solid.sphere") >= 1);
        // plate first (new body), then its holes, then the pad joins it
        assert_eq!(host.features[0]["args"]["operation"], "new");
        assert!(host.features[1..3].iter().all(|f| f["command"] == "solid.hole"));
        assert_eq!(host.features[3]["args"]["operation"], "join");
        // pieces join while the (fake) host's time stays in budget: the fake reports no time, so a second each
        let pieces = &host.features[4..];
        let joined = pieces.iter().take_while(|f| f["args"]["operation"] == "join" && f["args"]["targets"] == json!(["Bar bracket"])).count();
        let parts: Vec<&str> = pieces[joined..].iter().map(|f| f["args"]["body_name"].as_str().unwrap()).collect();
        assert!(pieces[joined..].iter().all(|f| f["args"]["operation"] == "new"));
        assert_eq!(joined, 10, "join budget 10 s at 1 s a piece");
        assert_eq!(out["summary"]["joined"], joined);
        assert_eq!(out["summary"]["separate"], parts.len());
        assert_eq!(out["combine"]["params"]["tools"], json!(parts));
        assert_eq!(out["combine"]["params"]["target"], "Bar bracket");
        assert!(out["summary"]["mass_g"].is_null(), "no mass before the Combine");
        // bar ends never sit flat on the plate's front face (x = 5) or the pad's back face (x = 130)
        for f in pieces.iter().filter(|f| f["command"] == "solid.cylinder") {
            let (a, ax) = (&f["args"]["base"], &f["args"]["axis"]);
            for x in [a[0].as_f64().unwrap(), a[0].as_f64().unwrap() + ax[0].as_f64().unwrap()] {
                assert!((x - 5.0).abs() > 0.1 && (x - 130.0).abs() > 0.1, "bar end at x {x}");
            }
        }
        // a fast host: everything joins, nothing to combine
        let mut fast = Fake { feature_ms: Some(50.0), ..Default::default() };
        let quick = run(&mut fast, "bar-bracket", json!({})).unwrap();
        assert!(
            quick["combine"].is_null() && quick["summary"]["separate"] == 0 && quick["summary"]["mass_g"].as_f64().unwrap() > 0.0,
            "{}",
            quick["summary"]
        );
        assert!(
            host.bodies.iter().any(|b| b.0 == "Bar bracket" && b.2 == "PETG (3D printed, generic)")
                || host.bodies.iter().any(|b| b.0 == "Bar bracket")
        );
        assert_eq!(out["printed"]["layers_along"], "x");
        // refused before any edit
        let mut clean = Fake::default();
        for bad in [
            json!({"holes": "1:x"}),
            json!({"print": "w"}),
            json!({"force_down_n": 0, "force_side_n": 0}),
            json!({"grid": 9}),
            json!({"holes": "0:49"}),
            json!({"bogus": 1}),
        ] {
            assert!(matches!(run(&mut clean, "bar-bracket", bad.clone()), Err(Failure::Input { .. })), "{bad}");
        }
        assert!(clean.features.is_empty() && clean.materials.is_empty());
        // a metal with the default print=x: built without the layer check, and it says so
        let mut metal = Fake::default();
        let out = run(&mut metal, "bar-bracket", json!({"material": "aluminium-6061-t6"})).unwrap();
        assert!(out["printed"].is_null());
        assert!(out["warnings"][0].as_str().unwrap().contains("not checked"), "{}", out["warnings"]);
        assert_eq!(run(&mut Fake { feature_ms: Some(50.0), ..Default::default() }, "bar-bracket", json!({})).unwrap()["warnings"], json!([]));
    }

    /// The README's benchmark: the MBB half beam of Andreassen et al.'s top88 (60 x 20, volume 0.5,
    /// penalty 3, filter radius 1.5, 200 iterations). top88 ends at compliance 218.587; this solver must stay
    /// within 0.05 %.
    #[test]
    fn mbb_benchmark_matches_reference() {
        let b = BenchParams { nx: 60, ny: 20, iterations: 200, load: "mbb".into(), ..BenchParams::default() };
        let p = b.problem::<String>().unwrap();
        let out = gde_core::topo2d::optimise(&p, |_, _| true);
        let c = out.history.last().unwrap().compliance;
        assert!((c / 218.587 - 1.0).abs() < 5e-4, "compliance {c}, reference 218.587");
    }

    /// The defaults the dialog shows (plugin.json) are the defaults the code uses.
    #[test]
    fn schema_defaults_are_the_code_defaults() {
        let m: Value = serde_json::from_str(include_str!("../plugin.json")).unwrap();
        let defaults = |entry: &str| -> String {
            let e = m["runtime"]["entries"].as_array().unwrap().iter().find(|e| e["name"] == entry).unwrap();
            let props = e["input_schema"]["properties"].as_object().unwrap();
            let obj: serde_json::Map<String, Value> = props.iter().filter_map(|(k, v)| Some((k.clone(), v.get("default")?.clone()))).collect();
            Value::Object(obj).to_string()
        };
        let same = |entry: &str, from_schema: String, code: String| assert_eq!(from_schema, code, "{entry}: schema defaults differ from Default");
        same(
            "bar-bracket",
            format!("{:?}", parse::<BarBracketParams, String>(&defaults("bar-bracket")).unwrap()),
            format!("{:?}", BarBracketParams::default()),
        );
        same(
            "optimise-block",
            format!("{:?}", parse::<BlockParams, String>(&defaults("optimise-block")).unwrap()),
            format!("{:?}", BlockParams::default()),
        );
        same(
            "quick-design",
            format!("{:?}", parse::<QuickParams, String>(&defaults("quick-design")).unwrap()),
            format!("{:?}", QuickParams::default()),
        );
        same(
            "optimise-plate",
            format!("{:?}", parse::<PlateParams, String>(&defaults("optimise-plate")).unwrap()),
            format!("{:?}", PlateParams::default()),
        );
        same(
            "stress-check",
            format!("{:?}", parse::<StressParams, String>(&defaults("stress-check")).unwrap()),
            format!("{:?}", StressParams::default()),
        );
        same(
            "solver-benchmark",
            format!("{:?}", parse::<BenchParams, String>(&defaults("solver-benchmark")).unwrap()),
            format!("{:?}", BenchParams::default()),
        );
    }

    #[test]
    fn inputs_the_entries_used_to_fix_quietly_are_refused() {
        let mut host = Fake::default();
        for sf in [json!(0.5), json!(11)] {
            assert!(matches!(run(&mut host, "materials", json!({"safety_factor": sf})), Err(Failure::Input { .. })), "{sf}");
        }
        assert_eq!(run(&mut host, "materials", json!({})).unwrap()["safety_factor"], 2.0);
        // more work than the fuel allows is an input error before it starts, not a trap in SolidCraft
        for (nx, ny, its, solver) in [(240, 80, 100, "multigrid"), (100, 30, 100, "jacobi")] {
            let r = run(&mut host, "solver-benchmark", json!({"nx": nx, "ny": ny, "iterations": its, "solver": solver}));
            assert!(matches!(r, Err(Failure::Input { .. })), "{nx}x{ny} {solver}");
        }
    }

    #[test]
    fn materials_lists_the_library_without_app_commands() {
        let mut host = Fake::default();
        let out = run(&mut host, "materials", json!({})).unwrap();
        assert!(out["count"].as_u64().unwrap() >= 10);
        assert!(host.calls.is_empty());
        let metals = run(&mut host, "materials", json!({"family": "metal"})).unwrap();
        assert!(metals["materials"].as_array().unwrap().iter().all(|m| m["family"] == "metal"));
    }

    #[test]
    fn empty_params_mean_defaults() {
        let mut host = Fake::default();
        assert!(execute(&mut host, "materials", "").is_ok());
        assert!(execute(&mut host, "materials", "  ").is_ok());
    }

    #[test]
    fn apply_creates_once_then_reuses() {
        let mut host = Fake::with_bodies(&["Bracket", "Plate"]);
        let out = run(&mut host, "apply-material", json!({"material": "aluminium-6061-t6"})).unwrap();
        assert_eq!(out["created"], true);
        assert_eq!(out["bodies"], json!(["Bracket", "Plate"]));
        assert_eq!(host.bodies[0].2, "Aluminium 6061-T6");

        let again = run(&mut host, "apply-material", json!({"material": "aluminium-6061-t6", "bodies": ["Plate"]})).unwrap();
        assert_eq!(again["created"], false);
        assert_eq!(host.calls.iter().filter(|c| *c == "material.create").count(), 1);
    }

    #[test]
    fn apply_refuses_a_same_named_material_with_other_values() {
        let mut host = Fake::with_bodies(&["Bracket"]);
        host.materials.push(json!({"name": "aluminium 6061-t6", "density_g_cm3": 2.5, "user": true}));
        let err = run(&mut host, "apply-material", json!({"material": "aluminium-6061-t6"})).unwrap_err();
        assert!(matches!(err, Failure::Input { ref field, .. } if field == "material"));
        assert!(!host.calls.contains(&"material.create".to_string()));
        assert!(!host.calls.contains(&"material.assign".to_string()));
    }

    #[test]
    fn apply_checks_input_before_editing() {
        let mut host = Fake::with_bodies(&["Bracket"]);
        for params in [
            json!({"material": "unobtainium"}),
            json!({"material": "steel-s235jr", "bodies": ["Nope"]}),
            json!({"material": "steel-s235jr", "bodies": ["Bracket", "Bracket"]}),
            json!({"material": "steel-s235jr", "bodies": [""]}),
            json!({"material": "steel-s235jr", "bodies": ["a\u{7}b"]}),
            json!({"material": "steel-s235jr", "typo": 1}),
            json!({"bodies": ["Bracket"]}),
            json!({"material": 5}),
        ] {
            let err = run(&mut host, "apply-material", params.clone()).unwrap_err();
            assert!(matches!(err, Failure::Input { .. }), "{params}: {err:?}");
        }
        assert!(!host.calls.iter().any(|c| c.starts_with("material.create") || c == "material.assign"));
    }

    #[test]
    fn apply_on_empty_design_is_refused() {
        let mut host = Fake::default();
        let err = run(&mut host, "apply-material", json!({"material": "steel-s235jr"})).unwrap_err();
        assert!(matches!(err, Failure::Input { .. }));
    }

    #[test]
    fn cancel_stops_before_editing() {
        let mut host = Fake::with_bodies(&["Bracket"]);
        host.cancel = true;
        assert_eq!(run(&mut host, "apply-material", json!({"material": "steel-s235jr"})).unwrap_err(), Failure::Cancelled);
        assert!(!host.calls.contains(&"material.create".to_string()));
    }

    #[test]
    fn report_gives_mass_and_allowable_stress() {
        let mut host = Fake::with_bodies(&["Bracket", "Plate"]);
        run(&mut host, "apply-material", json!({"material": "steel-s235jr", "bodies": ["Bracket"]})).unwrap();
        let out = run(&mut host, "material-report", json!({"safety_factor": 1.5})).unwrap();
        let bracket = &out["bodies"][0];
        assert_eq!(bracket["material"], "Steel S235JR");
        assert_eq!(bracket["library_id"], "steel-s235jr");
        assert!((bracket["mass_g"].as_f64().unwrap() - 7.85).abs() < 1e-9);
        assert!((bracket["allowable_mpa"].as_f64().unwrap() - 156.7).abs() < 1e-9);
        assert_eq!(bracket["allowable_basis"], "yield_strength");
        let plate = &out["bodies"][1];
        assert!(plate["allowable_mpa"].is_null());
        assert!(plate["note"].is_string());
        assert!(out["stress_analysis"].as_str().unwrap().starts_with("not done"));
    }

    #[test]
    fn report_leaves_out_strengths_of_a_changed_same_named_material() {
        let mut host = Fake::with_bodies(&["Bracket"]);
        run(&mut host, "apply-material", json!({"material": "steel-s235jr"})).unwrap();
        host.materials[0]["density_g_cm3"] = json!(7.0);
        let out = run(&mut host, "material-report", json!({})).unwrap();
        assert!(out["bodies"][0]["allowable_mpa"].is_null());
        assert!(out["bodies"][0]["note"].as_str().unwrap().contains("differs"));
    }

    #[test]
    fn report_only_reads() {
        let mut host = Fake::with_bodies(&["Bracket"]);
        run(&mut host, "material-report", json!({})).unwrap();
        assert_eq!(host.calls, ["inspect.measure"]);
    }

    #[test]
    fn report_checks_safety_factor() {
        let mut host = Fake::with_bodies(&["Bracket"]);
        for sf in [json!(0.5), json!(11), json!("2"), json!(null)] {
            assert!(run(&mut host, "material-report", json!({"safety_factor": sf})).is_err(), "{sf}");
        }
    }

    #[test]
    fn unknown_entry_and_bad_json_are_input_errors() {
        let mut host = Fake::default();
        assert!(matches!(execute(&mut host, "optimize", "{}"), Err(Failure::Input { .. })));
        assert!(matches!(execute(&mut host, "materials", "{"), Err(Failure::Input { .. })));
        assert!(matches!(execute(&mut host, "materials", "[]"), Err(Failure::Input { .. })));
    }

    #[test]
    fn host_errors_pass_through_unchanged() {
        struct Broken;
        impl Host for Broken {
            type Error = &'static str;
            fn run(&mut self, _: &str, _: &Value) -> Result<Value, Failure<&'static str>> {
                Err(Failure::Host("denied"))
            }
            fn log(&mut self, _: Level, _: &str) {}
            fn progress(&mut self, _: f32, _: &str) {}
            fn cancelled(&mut self) -> bool {
                false
            }
        }
        assert_eq!(execute(&mut Broken, "material-report", "{}"), Err(Failure::Host("denied")));
    }

    #[test]
    fn benchmark_runs_and_checks_its_input() {
        let mut host = Fake::default();
        let out = run(&mut host, "solver-benchmark", json!({"nx": 20, "ny": 10, "iterations": 5})).unwrap();
        assert_eq!(out["design_iterations"], 5);
        assert_eq!(out["elements"], 200);
        assert!(host.calls.is_empty());
        for bad in [json!({"nx": 1}), json!({"load": "x"}), json!({"nx": 2000, "ny": 2000}), json!({"volfrac": 2})] {
            assert!(matches!(run(&mut host, "solver-benchmark", bad.clone()), Err(Failure::Input { .. })), "{bad}");
        }
    }

    #[test]
    fn stress_check_on_a_cantilever() {
        let mut host = Fake::with_bodies(&["Bar"]);
        run(&mut host, "apply-material", json!({"material": "aluminium-6061-t6", "body": "Bar"})).unwrap();
        let out = run(&mut host, "stress-check", json!({"fixed": "-x", "load": "+x", "force_y": -100, "resolution": 200})).unwrap();
        let p99 = out["p99_von_mises_mpa"].as_f64().unwrap();
        assert!((100.0..=135.0).contains(&p99), "p99 {p99}");
        assert_eq!(out["material"], "Aluminium 6061-T6");
        assert_eq!(out["plane"], "xy");
        assert_eq!(out["strength_basis"], "yield_strength");
        assert!(out["verdict"].as_str().unwrap().contains("safety factor"));
        assert!(host.calls.ends_with(&["inspect.measure".to_string(), "model.mesh".into(), "model.faces".into()]));
    }

    #[test]
    fn flow_check_through_a_straight_passage() {
        let mut host = Fake::with_bodies(&["Channel"]);
        let out = run(&mut host, "flow-check", json!({"resolution": 160, "picture": false})).unwrap();
        assert_eq!(out["converged"], true, "{out}");
        assert_eq!(out["plane"], "xy");
        // 100 x 10 mm, μ 0.1 Pa·s, 1 mm/s: 12 μ U L / W² = 1.2 Pa (less 1/n² for the grid's parabola)
        let dp = out["pressure_drop_pa"].as_f64().unwrap();
        assert!((1.18..=1.21).contains(&dp), "{dp}");
        assert!(out["picture"].is_null());
        assert!(host.calls.ends_with(&["inspect.measure".to_string(), "model.mesh".into()]));
        for (bad, field) in [
            (json!({"inlet": "x"}), "inlet"),
            (json!({"viscosity": 0}), "viscosity"),
            (json!({"resolution": 2000}), "resolution"),
            (json!({"inlet": "-z"}), "check"),
            (json!({"speed": 1}), "params"),
        ] {
            match run(&mut host, "flow-check", bad.clone()) {
                Err(Failure::Input { field: f, .. }) => assert_eq!(f, field, "{bad}"),
                other => panic!("{bad}: {other:?}"),
            }
        }
    }

    #[test]
    fn the_watch_counts_the_dearest_step_on_the_scarcer_budget() {
        let start = Usage { fuel_used: 30, fuel_limit: 100, elapsed_ms: 1_000, deadline_ms: 3_000 };
        // each read adds the next step: 0 at the start, then steps of 10 and 5 fuel; the fake's clock stands still
        let mut host = Fake { budget: Some(start), fuel_steps: vec![0, 10, 5], ..Fake::default() };
        let mut watch = Watch::start(&mut host);
        // fuel: 60 left / 10; time: 2000 ms left / 1 ms (a step too quick to time)
        assert_eq!(watch.steps_left(&mut host), Some(6.0));
        // the cheaper step still counts at the dearest: 55 / 10
        assert_eq!(watch.steps_left(&mut host), Some(5.5));
        // time can be the scarcer budget: 2000 ms left / a 1000 ms step
        let mut slow = Watch { last: Some(Usage { elapsed_ms: 0, ..start }), dearest: [1.0, 0.0] };
        assert_eq!(slow.steps_left(&mut Fake { budget: Some(start), ..Fake::default() }), Some(2.0));
        // nothing counted, nothing to say
        assert_eq!(Watch::start(&mut Fake::default()).steps_left(&mut Fake::default()), None);
    }

    /// Past the plugin's grid cap or fuel the reply gives the flowcheck command; its native limits take both.
    #[test]
    fn flow_check_points_past_the_plugin_limits_to_the_native_tool() {
        use gde_core::flowcheck::Limits;
        let mut host = Fake::with_bodies(&["Channel"]);
        let params = |resolution: usize| FlowParams { resolution, picture: false, ..FlowParams::default() };
        let small = |max_cells: usize, fuel: f64| FlowLimits { max_resolution: 256, check: Limits { max_cells, fuel: Some(fuel) } };
        match flow_check(&mut host, params(160), small(1000, 8e10)) {
            Err(Failure::Input { field, code: Code::TooMuch, repair, .. }) => {
                assert_eq!(field, "check");
                assert!(repair.contains("flowcheck design=DESIGN.sc body=Channel inlet=-x outlet=+x"), "{repair}");
                assert!(repair.contains("resolution=160"), "{repair}");
            }
            other => panic!("{other:?}"),
        }
        // fuel for 10 steps at 160 x 16 cells
        let out = flow_check(&mut host, params(160), small(16_384, 10.0 * 4_200.0 * 2_560.0)).unwrap();
        assert_eq!((out["converged"].as_bool(), out["solver"]["iterations"].as_u64()), (Some(false), Some(10)), "{out}");
        assert!(out["verdict"].as_str().unwrap_or_default().contains("outside SolidCraft"), "{out}");
        assert!(out["outside"].as_str().unwrap_or_default().contains("flowcheck design="), "{out}");
        // the native limits: no fuel, and a resolution over plugin.json's maximum (not solved here: too slow unoptimised)
        let out = flow_check(&mut host, params(260), FlowLimits::NATIVE).unwrap();
        assert_eq!((out["converged"].as_bool(), out["grid"]["cells_x"].as_u64()), (Some(true), Some(260)), "{out}");
        assert!(out["outside"].is_null());
        let over = FlowLimits::PLUGIN.max_resolution + 8;
        assert!(over <= FlowLimits::NATIVE.max_resolution && flow_check(&mut host, params(over), FlowLimits::PLUGIN).is_err());
    }

    #[test]
    fn fatigue_check_follows_goodman_and_needs_data() {
        let lib = Library::builtin().unwrap();
        let s235 = lib.find("steel-s235jr").unwrap();
        // Su 360 MPa, Se = 180 MPa; peak 100 MPa
        let rev = fatigue_check("reversed", 100.0, s235).unwrap();
        assert_eq!((rev.amplitude_mpa, rev.mean_mpa), (100.0, 0.0));
        assert!((rev.safety_factor.unwrap() - 1.8).abs() < 1e-12);
        let pul = fatigue_check("pulsating", 100.0, s235).unwrap();
        // 1 / (50/180 + 50/360) = 2.4
        assert!((pul.safety_factor.unwrap() - 2.4).abs() < 1e-12, "{pul:?}");
        assert!(fatigue_check("none", 100.0, s235).is_none());
        // no fatigue data: a check with no safety factor (printed plastic, aluminium, printed metal)
        for id in ["petg-printed", "aluminium-6061-t6", "stainless-316l-pbf", "maraging-1-2709-aged"] {
            let f = fatigue_check("pulsating", 100.0, lib.find(id).unwrap()).unwrap();
            assert!(f.safety_factor.is_none() && f.endurance_mpa.is_none(), "{id}");
        }
        // only wrought steels carry the half-tensile shortcut
        for m in &lib.materials {
            if m.endurance().is_some() {
                assert!(m.id.starts_with("steel-") || m.id.starts_with("stainless-"), "{}", m.id);
                assert!(!m.id.ends_with("-pbf"), "{}", m.id);
            }
        }
    }

    #[test]
    fn stress_check_with_cycling() {
        let check = |material: &str, cycling: &str| {
            let mut host = Fake::with_bodies(&["Bar"]);
            run(
                &mut host,
                "stress-check",
                json!({"fixed": "-x", "load": "+x", "force_y": -100, "resolution": 80, "material": material, "cycling": cycling}),
            )
            .unwrap()
        };
        let stat = check("steel-s235jr", "none");
        assert!(stat["fatigue"].is_null());
        let pul = check("steel-s235jr", "pulsating");
        let f = &pul["fatigue"];
        let peak = pul["max_von_mises_mpa"].as_f64().unwrap();
        assert!((f["amplitude_mpa"].as_f64().unwrap() - 0.5 * peak).abs() < 1e-2);
        assert_eq!(f["endurance_limit_mpa"], 180.0);
        let fsf = f["safety_factor"].as_f64().unwrap();
        // Goodman, pulsating: 1 / (0.5 peak / 180 + 0.5 peak / 360) = 240 / peak (static: 235 / peak)
        assert!((fsf * peak / 240.0 - 1.0).abs() < 0.01, "{fsf} {peak}");
        let rev = check("steel-s235jr", "reversed");
        let rsf = rev["fatigue"]["safety_factor"].as_f64().unwrap();
        assert!(rsf < rev["safety_factor_found"].as_f64().unwrap(), "reversed fatigue (180 / peak) is below the static SF (235 / peak)");
        assert_eq!(pul["passes"].as_bool().unwrap(), stat["passes"].as_bool().unwrap() && fsf >= 2.0);
        assert!(pul["verdict"].as_str().unwrap().contains("fatigue (pulsating)"), "{}", pul["verdict"]);
        // no data: no pass, and the verdict says why
        let petg = check("petg-printed", "reversed");
        assert_eq!(petg["passes"], false);
        assert!(petg["verdict"].as_str().unwrap().contains("no fatigue data"), "{}", petg["verdict"]);
        // a wrong word is refused before any work
        let mut host = Fake::with_bodies(&["Bar"]);
        assert!(matches!(
            run(&mut host, "stress-check", json!({"fixed": "-x", "load": "+x", "material": "steel-s235jr", "cycling": "often"})),
            Err(Failure::Input { .. })
        ));
        assert!(host.calls.is_empty(), "{:?}", host.calls);
    }

    #[test]
    fn stress_check_gives_no_verdict_for_a_force_through_the_plate() {
        let mut host = Fake::with_bodies(&["Bar"]);
        run(&mut host, "apply-material", json!({"material": "aluminium-6061-t6", "body": "Bar"})).unwrap();
        // 1 N in the plane, 1000 N through it: the in-plane part alone would pass easily
        let out = run(&mut host, "stress-check", json!({"fixed": "-x", "load": "+x", "force_y": -1, "force_z": -1000, "resolution": 100})).unwrap();
        assert_eq!(out["passes"], false);
        assert!(out["verdict"].as_str().unwrap().starts_with("Not checked"), "{}", out["verdict"]);
    }

    #[test]
    fn bar_bracket_refuses_a_countersink_deeper_than_the_plate() {
        let mut host = Fake::default();
        let err = run(&mut host, "bar-bracket", json!({"plate_thickness_mm": 2.0})).unwrap_err();
        assert!(format!("{err:?}").contains("countersink"), "{err:?}");
        assert!(host.features.is_empty());
    }

    #[test]
    fn stress_check_needs_strength_values_and_one_body() {
        let mut host = Fake::with_bodies(&["Bar"]);
        let err = run(&mut host, "stress-check", json!({"fixed": "-x", "load": "+x"})).unwrap_err();
        assert!(
            matches!(err, Failure::Input { ref field, code: Code::MissingValues, ref repair, .. } if field == "material" && repair.contains("apply a library material")),
            "{err:?}"
        );
        let ok = run(&mut host, "stress-check", json!({"fixed": "-x", "load": "+x", "material": "steel-s235jr"})).unwrap();
        assert_eq!(ok["material_source"], "chosen for this check");

        let mut two = Fake::with_bodies(&["A", "B"]);
        let err = run(&mut two, "stress-check", json!({"fixed": "-x", "load": "+x", "material": "steel-s235jr"})).unwrap_err();
        assert!(matches!(err, Failure::Input { code: Code::NoSuchBody, ref repair, .. } if repair.contains("A, B")), "{err:?}");
    }

    #[test]
    fn stress_check_refuses_bad_input_before_reading() {
        let mut host = Fake::with_bodies(&["Bar"]);
        for bad in [
            json!({"fixed": "", "load": "+x"}),
            json!({"fixed": "-x", "load": "+x", "resolution": 5}),
            json!({"fixed": "-x", "load": "+x", "plane": "ab"}),
            json!({"fixed": "-x", "load": "+x", "force_x": 1e20}),
            json!({"fixed": "-x", "load": "+x", "safety_factor": 0}),
            json!({"fixed": "-x", "load": "+x", "unknown": 1}),
        ] {
            assert!(matches!(run(&mut host, "stress-check", bad.clone()), Err(Failure::Input { .. })), "{bad}");
        }
        assert!(host.calls.is_empty());
    }

    #[test]
    fn body_field_and_bodies_list_are_alternatives() {
        let mut host = Fake::with_bodies(&["A", "B"]);
        let out = run(&mut host, "apply-material", json!({"material": "steel-s235jr", "body": "B"})).unwrap();
        assert_eq!(out["bodies"], json!(["B"]));
        assert!(run(&mut host, "apply-material", json!({"material": "steel-s235jr", "body": "B", "bodies": ["A"]})).is_err());
        let report = run(&mut host, "material-report", json!({"body": "A"})).unwrap();
        assert_eq!(report["body_count"], 1);
    }

    #[test]
    // lint-allow(smoke-test): smoke test that only proves hostile input never panics
    fn hostile_params_never_panic() {
        let mut host = Fake::with_bodies(&["Bracket"]);
        let long = "x".repeat(100_000);
        let samples = [
            "null".to_string(),
            "1e999".to_string(),
            "{\"bodies\": null}".to_string(),
            "{\"safety_factor\": 1e308}".to_string(),
            format!("{{\"material\": \"{long}\"}}"),
            format!("{{\"bodies\": [\"{long}\"]}}"),
            "{\"bodies\": [1,2,3]}".to_string(),
            "\u{0}".to_string(),
            "[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[".to_string(),
        ];
        for entry in ["materials", "apply-material", "material-report", "solver-benchmark", "stress-check", "", &long] {
            for s in &samples {
                // lint-allow(drop-call-result): only a panic matters here, the reply to hostile input is not checked
                let _ = execute(&mut host, entry, s);
            }
        }
    }

    // ---- optimise-plate ----

    fn small_plate() -> Value {
        json!({"cells": 24, "iterations": 12, "width_mm": 120.0, "height_mm": 60.0, "thickness_mm": 8.0})
    }

    #[test]
    fn optimise_plate_draws_loops_extrudes_and_assigns() {
        let mut host = Fake::default();
        let out = run(&mut host, "optimise-plate", small_plate()).unwrap();
        assert_eq!(out["body"], "Optimised plate");
        assert_eq!(out["material"], "Aluminium 6061-T6");
        let order: Vec<&str> = host
            .calls
            .iter()
            .map(String::as_str)
            .filter(|c| c.starts_with("sketch.") || c.starts_with("solid.") || c.starts_with("material.assign"))
            .collect();
        assert_eq!(order.first(), Some(&"sketch.create"));
        assert!(order.contains(&"sketch.finish") && order.contains(&"solid.extrude"));
        assert_eq!(order.last(), Some(&"material.assign"));
        assert!(!host.lines.is_empty());
        assert!(host.lines.len() as u64 >= out["design"]["outlines"].as_u64().unwrap());
        assert!(host.lines.iter().any(|l| l["command"] == "sketch.spline.fit_point"), "the outline is drawn with curves");
        assert!(out["design"]["curved_outlines"].as_u64().unwrap() >= 1);
        for line in &host.lines {
            for pt in line["args"]["points"].as_array().unwrap() {
                let (x, y) = (pt[0].as_f64().unwrap(), pt[1].as_f64().unwrap());
                assert!((-1e-6..=120.0 + 1e-6).contains(&x) && (-1e-6..=60.0 + 1e-6).contains(&y), "({x}, {y}) is outside the plate");
            }
        }
        assert_eq!(host.extrudes[0]["distance"], 8.0);
        assert_eq!(host.extrudes[0]["operation"], "new");
        let d = &out["design"];
        assert!(d["mass_g"].as_f64().unwrap() > 0.0);
        let share = d["volume_share_found"].as_f64().unwrap();
        assert!((0.2..=0.6).contains(&share), "{share}");
        assert!(out["estimate"]["load_point_deflection_mm"].as_f64().unwrap() > 0.0);
        assert!(out["next"].as_str().unwrap().contains("stress-check"));
        // The assigned material is the library's.
        assert_eq!(host.bodies.last().unwrap().2, "Aluminium 6061-T6");
    }

    #[test]
    fn optimise_plate_rounds_inside_corners_when_asked() {
        let mut plain = Fake::default();
        let a = run(&mut plain, "optimise-plate", small_plate()).unwrap();
        let mut round = Fake::default();
        let mut p = small_plate();
        p["round_mm"] = json!(10.0);
        let b = run(&mut round, "optimise-plate", p).unwrap();
        assert_eq!(a["rounding"]["cells_added"], 0);
        assert!(b["rounding"]["cells_added"].as_u64().unwrap() > 0, "{}", b["rounding"]);
        assert!(b["design"]["area_mm2"].as_f64().unwrap() > a["design"]["area_mm2"].as_f64().unwrap());
        let mut bad = small_plate();
        bad["round_mm"] = json!(-1.0);
        assert!(run(&mut Fake::default(), "optimise-plate", bad).is_err());
    }

    #[test]
    fn optimise_plate_limits_overhangs_for_a_build_direction() {
        let mut free = small_plate();
        free["iterations"] = json!(30);
        let a = run(&mut Fake::default(), "optimise-plate", free.clone()).unwrap();
        assert!(a["overhang"].is_null(), "no build direction, no report");
        assert_eq!(a["build_direction"], "none");
        for dir in ["up", "right"] {
            let mut p = free.clone();
            p["build_direction"] = json!(dir);
            let b = run(&mut Fake::default(), "optimise-plate", p).unwrap();
            assert_eq!(b["overhang"]["build_direction"], dir);
            assert_eq!(b["overhang"]["limit_deg"], 45);
            let loose = b["overhang"]["unsupported_cells"].as_u64().unwrap();
            assert!(loose <= 2, "{dir}: {loose} cells still need support: {}", b["warnings"]);
        }
        // the layer filter slows every iteration, so the same grid and iterations that pass freely can be too much
        // 240 x 120 x 50 = 1.44 million cell-iterations pass freely (not run here) and are double with a build direction
        const _: () = assert!(240 * 120 * 50 <= MAX_PLATE_WORK && 240 * 120 * 50 * 2 > MAX_PLATE_WORK);
        let big = json!({"cells": 240, "iterations": 50, "width_mm": 240.0, "height_mm": 120.0, "thickness_mm": 8.0, "build_direction": "up"});
        let refused = run(&mut Fake::default(), "optimise-plate", big).unwrap_err();
        assert!(format!("{refused:?}").contains("counted double"), "{refused:?}");
        let mut bad = free.clone();
        bad["build_direction"] = json!("sideways");
        assert!(run(&mut Fake::default(), "optimise-plate", bad).is_err());
        let mut clash = free.clone();
        clash["build_direction"] = json!("up");
        clash["symmetry"] = json!("top-bottom");
        let e = run(&mut Fake::default(), "optimise-plate", clash).unwrap_err();
        assert!(format!("{e:?}").contains("build_direction"), "{e:?}");
        let mut fine = free;
        fine["build_direction"] = json!("up");
        fine["symmetry"] = json!("left-right");
        assert!(run(&mut Fake::default(), "optimise-plate", fine).is_ok());
    }

    #[test]
    fn optimise_plate_estimates_strength_and_says_how_thick_to_go() {
        let sf = |force: f64, needed: f64, symmetry: &str| {
            let mut p = small_plate();
            p["force_n"] = json!(force);
            p["safety_factor"] = json!(needed);
            p["symmetry"] = json!(symmetry);
            let out = run(&mut Fake::default(), "optimise-plate", p).unwrap();
            let s = &out["strength_estimate"];
            assert_eq!(s["based_on"], "yield_strength");
            assert_eq!(s["strength_mpa"], 240.0);
            (s["safety_factor"].as_f64().unwrap(), s["passes"].as_bool().unwrap(), out["warnings"].to_string(), out["symmetry"].clone())
        };
        let (a, pass_a, _, _) = sf(500.0, 2.0, "none");
        let (b, pass_b, warn_b, _) = sf(50_000.0, 2.0, "none");
        // linear: 100 times the force, a hundredth of the safety factor (to the 2 decimals reported)
        assert!((a / b / 100.0 - 1.0).abs() < 0.05, "{a} vs {b}");
        assert!(pass_a && !pass_b);
        assert!(warn_b.contains("mm thick"), "{warn_b}");
        let (_, _, _, sym) = sf(500.0, 2.0, "both");
        assert_eq!(sym, "both");
    }

    #[test]
    fn optimise_plate_reports_the_peak_next_to_the_points() {
        // the cantilever's tip force sits on one node: its cells are left out of the estimate, and
        // their (grid-dependent) peak is reported beside it with the cell size
        let mut p = small_plate();
        p["load_case"] = json!("mbb");
        p["force_n"] = json!(500.0);
        p["safety_factor"] = json!(2.0);
        let out = run(&mut Fake::default(), "optimise-plate", p.clone()).unwrap();
        let s = &out["strength_estimate"];
        assert_eq!(s["peak_read"], "away_from_points");
        assert!(s["cell_mm"].as_f64().unwrap() > 0.0);
        let near = &s["near_points"];
        let (peak, near_peak) = (s["peak_von_mises_mpa"].as_f64().unwrap(), near["peak_von_mises_mpa"].as_f64().unwrap());
        assert!(near_peak > peak, "{near_peak} vs {peak}");
        assert!(near["safety_factor"].as_f64().unwrap() < s["safety_factor"].as_f64().unwrap());
        // a force where the estimate passes but the point does not: the estimate stays, a warning names the point
        let needed = (s["safety_factor"].as_f64().unwrap() + near["safety_factor"].as_f64().unwrap()) / 2.0;
        p["safety_factor"] = json!(needed);
        let out = run(&mut Fake::default(), "optimise-plate", p).unwrap();
        let s = &out["strength_estimate"];
        assert!(s["passes"].as_bool().unwrap() && !s["near_points"]["passes"].as_bool().unwrap());
        let warnings = out["warnings"].to_string();
        assert!(warnings.contains("Next to a point load or point support"), "{warnings}");
        assert!(!warnings.contains("mm thick"), "{warnings}");
        // the cantilever peaks at its clamped corner, away from the tip force: near_points is still
        // reported, lower, and gives no warning
        let out = run(&mut Fake::default(), "optimise-plate", small_plate()).unwrap();
        let s = &out["strength_estimate"];
        assert!(s["near_points"]["peak_von_mises_mpa"].as_f64().unwrap() < s["peak_von_mises_mpa"].as_f64().unwrap());
        assert!(!out["warnings"].to_string().contains("Next to a point load"));
    }

    #[test]
    fn optimise_plate_lightest_needs_more_material_for_more_safety() {
        let run_sf = |sf: f64| {
            let mut p = json!({"cells": 60, "iterations": 70, "width_mm": 120.0, "height_mm": 60.0, "thickness_mm": 8.0, "force_n": 1500.0, "goal": "lightest"});
            p["safety_factor"] = json!(sf);
            run(&mut Fake::default(), "optimise-plate", p).unwrap()
        };
        let (low, high) = (run_sf(2.0), run_sf(3.0));
        let share = |o: &Value| o["design"]["volume_share_found"].as_f64().unwrap();
        assert!(share(&low) < share(&high), "{} vs {}", share(&low), share(&high));
        assert!(share(&low) < 0.3, "{}", share(&low));
        assert_eq!(low["goal"]["goal"], "lightest");
        assert!(low["design"]["volume_share_target"].is_null());
        // yield 240 MPa / 2
        assert_eq!(low["goal"]["stress_limit_mpa"], 120.0);
        assert!(low["goal"]["optimiser_peak_over_limit"].as_f64().unwrap() <= 1.1, "{}", low["goal"]);
        // the drawn part, checked on its own grid, holds the safety factor asked for (within 10 %)
        for (o, want) in [(&low, 2.0), (&high, 3.0)] {
            let sf = o["strength_estimate"]["safety_factor"].as_f64().unwrap();
            assert!(sf >= 0.9 * want, "estimated SF {sf} for {want}");
        }
    }

    /// The forces of one load case of a parsed setup: (sum fx, sum fy, moment about `about`).
    fn setup_forces(c: &gde_core::topo2d::Custom, case: usize, ny: usize, cell: f64, about: (f64, f64)) -> (f64, f64, f64) {
        let list = if case == 0 { &c.loads } else { &c.cases[case - 1] };
        list.iter().fold((0.0, 0.0, 0.0), |(sx, sy, m), &(nd, fx, fy)| {
            let (x, y) = ((nd / (ny + 1)) as f64 * cell - about.0, (nd % (ny + 1)) as f64 * cell - about.1);
            (sx + fx, sy + fy, m + x * fy - y * fx)
        })
    }

    #[test]
    fn setup_reads_supports_and_spread_loads() {
        let (nx, ny, cell) = (60, 30, 2.0);
        // a box support on part of the left edge, a roller on the bottom, a pin
        let (c, _) = plate_setup::<String>("fixed=0:20:0:40; roller=bottom; pin=100:30:8:2; load=120:60:0:-10", nx, ny, cell).unwrap();
        let held: Vec<(usize, usize)> = c.fixed_nodes.iter().map(|n| (n / (ny + 1), n % (ny + 1))).collect();
        assert!(held.contains(&(0, 10)) && held.contains(&(0, 20)) && !held.contains(&(0, 0)) && !held.contains(&(0, 25)), "{held:?}");
        // the roller holds y only (odd DOFs), along the whole bottom edge
        assert_eq!(c.fixed_dofs.len(), nx + 1);
        assert!(c.fixed_dofs.iter().all(|d| d % 2 == 1 && (d / 2) % (ny + 1) == 0));
        // the pin holds its rim: nodes about 4 mm from the centre, and the hole inside is empty
        let rim: Vec<f64> = c
            .fixed_nodes
            .iter()
            .filter(|n| *n / (ny + 1) > 5)
            .map(|n| ((n / (ny + 1)) as f64 * cell - 100.0).hypot((n % (ny + 1)) as f64 * cell - 30.0))
            .collect();
        assert!(!rim.is_empty() && rim.iter().all(|r| (2.0..=6.0).contains(r)), "{rim:?}");
        assert!(!c.void.is_empty() && !c.keep.is_empty());

        // a line load: the whole force, spread, its cells kept solid
        let (c, totals) = plate_setup::<String>("fixed=left; line=60:60:120:60:0:-300", nx, ny, cell).unwrap();
        let (fx, fy, _) = setup_forces(&c, 0, ny, cell, (0.0, 0.0));
        assert!(fx.abs() < 1e-9 && (fy + 300.0).abs() < 1e-9, "{fx} {fy}");
        assert_eq!(c.loads.len(), 31);
        assert!((totals[0] - 300.0).abs() < 1e-9);
        assert!(c.keep.len() >= 30);
        // the middle nodes take a full cell's share, the ends half
        let shares: Vec<f64> = c.loads.iter().map(|l| l.2).collect();
        assert!((shares[0] - shares[15] / 2.0).abs() < 1e-9, "{shares:?}");

        // a bearing load: the whole force, only on the side of the hole it points to
        let (c, _) = plate_setup::<String>("fixed=left; bearing=90:30:10:3:0:-200", nx, ny, cell).unwrap();
        let (fx, fy, _) = setup_forces(&c, 0, ny, cell, (0.0, 0.0));
        assert!(fx.abs() < 1e-9 && (fy + 200.0).abs() < 1e-9, "{fx} {fy}");
        assert!(c.loads.iter().all(|&(nd, _, _)| (nd % (ny + 1)) as f64 * cell < 30.0 + 1e-9), "a downward bearing load pushes on the lower half");

        // a moment: no net force, the moment asked for (about any point, as there is no net force)
        let (c, totals) = plate_setup::<String>("fixed=left; moment=90:30:10:3:5000", nx, ny, cell).unwrap();
        let (fx, fy, m) = setup_forces(&c, 0, ny, cell, (17.0, 3.0));
        assert!(fx.abs() < 1e-9 && fy.abs() < 1e-9 && (m - 5000.0).abs() < 1e-6, "{fx} {fy} {m}");
        assert_eq!(totals[0], 0.0, "a moment adds no force");

        // load cases across the load lists
        let (c, totals) = plate_setup::<String>("fixed=left; load=120:30:0:-10 | 120:30:10:0; line=0:60:120:60:0:-5", nx, ny, cell).unwrap();
        assert_eq!(totals.len(), 2);
        assert!((setup_forces(&c, 1, ny, cell, (0.0, 0.0)).0 - 10.0).abs() < 1e-9);

        // refusals
        for (setup, why) in [
            ("roller=bottom; load=120:30:0:-10", "free to slide"),
            ("roller=0:0:0:60:q; load=120:30:0:-10", "is not x or y"),
            ("fixed=200:0:220:10; load=120:30:0:-10", "outside"),
            ("fixed=left; pin=60:30:0.5:1; load=120:30:0:-10", "smaller than the grid"),
            ("fixed=left; keep=0:0:10:10 | 0:0:5:5; load=120:30:0:-10", "only separates load cases"),
            ("fixed=left; bearing=60:30:10:2:0; load=120:30:0:-10", "expected 6 numbers"),
        ] {
            let e = plate_setup::<String>(setup, nx, ny, cell).unwrap_err();
            assert!(format!("{e:?}").contains(why), "{setup}: {e:?}");
        }
        // two rollers at right angles hold the plate
        assert!(plate_setup::<String>("roller=bottom; roller=left; load=120:30:0:-10", nx, ny, cell).is_ok());
    }

    #[test]
    fn optimise_plate_pattern_deflection_limit_and_materials() {
        // a pattern of 3: the cells are moved to fit, and the shape repeats
        let mut p = small_plate();
        p["cells"] = json!(20);
        p["repeat_x"] = json!(3);
        p["load_case"] = json!("custom");
        p["setup"] = json!("fixed=bottom; line=0:60:120:60:0:-900");
        let out = run(&mut Fake::default(), "optimise-plate", p.clone()).unwrap();
        let nx = out["plate"]["cells_x"].as_u64().unwrap();
        assert_eq!(nx % 3, 0, "{}", out["plate"]);
        assert_eq!(out["pattern"]["repeat_x"], 3);
        assert!(
            out["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().contains("equal sections of the pattern")),
            "{}",
            out["warnings"]
        );
        // refused along the build direction
        let mut up = p.clone();
        up["build_direction"] = json!("left");
        let e = run(&mut Fake::default(), "optimise-plate", up).unwrap_err();
        assert!(format!("{e:?}").contains("pattern along the build direction"), "{e:?}");

        // goal lightest with a deflection limit: tighter limit, more material, and the drawn part keeps it
        let mut q = small_plate();
        q["goal"] = json!("lightest");
        q["iterations"] = json!(70);
        q["cells"] = json!(40);
        q["force_n"] = json!(1500.0);
        let free = run(&mut Fake::default(), "optimise-plate", q.clone()).unwrap();
        let d_free = free["load_cases"][0]["deflection_mm"].as_f64().unwrap();
        q["max_deflection_mm"] = json!(round(0.5 * d_free, 4));
        let held = run(&mut Fake::default(), "optimise-plate", q.clone()).unwrap();
        let d_held = held["load_cases"][0]["deflection_mm"].as_f64().unwrap();
        assert!(d_held <= 0.5 * d_free * 1.05, "{d_held} for a limit of {}", 0.5 * d_free);
        assert!(held["design"]["mass_g"].as_f64().unwrap() > free["design"]["mass_g"].as_f64().unwrap());
        assert_eq!(held["deflection_limit"]["kept_by_optimiser"], true);
        assert!(free["deflection_limit"].is_null());

        // goal stiffness only checks it; compare the materials
        let mut s = small_plate();
        s["max_deflection_mm"] = json!(1e-6);
        s["compare_materials"] = json!(true);
        let out = run(&mut Fake::default(), "optimise-plate", s).unwrap();
        assert_eq!(out["deflection_limit"]["passes"], false);
        assert_eq!(out["load_cases"][0]["deflection_passes"], false);
        let options = out["material_options"]["options"].as_array().unwrap();
        assert!(options.len() >= 20, "{}", options.len());
        let me = options.iter().find(|o| o["current"] == true).unwrap();
        assert!((me["mass_g"].as_f64().unwrap() - out["design"]["mass_g"].as_f64().unwrap()).abs() < 0.02);
        assert!((me["deflection_mm"].as_f64().unwrap() - out["load_cases"][0]["deflection_mm"].as_f64().unwrap()).abs() < 1e-3);
        // passing ones first, lightest first among them
        let first_fail = options.iter().position(|o| o["passes"] == false).unwrap_or(options.len());
        assert!(options[first_fail..].iter().all(|o| o["passes"] == false));
        let masses: Vec<f64> = options[..first_fail].iter().map(|o| o["mass_g"].as_f64().unwrap()).collect();
        assert!(masses.windows(2).all(|w| w[0] <= w[1]), "{masses:?}");
    }

    #[test]
    fn optimise_plate_takes_load_cases() {
        let mut p = small_plate();
        p["load_case"] = json!("custom");
        p["setup"] = json!("fixed=left; load=120:60:0:-500 | 120:0:0:500");
        let sum = run(&mut Fake::default(), "optimise-plate", p.clone()).unwrap();
        let rows = sum["load_cases"].as_array().unwrap();
        assert_eq!(rows.len(), 2);
        assert_eq!(rows[1]["force_n"], 500.0);
        assert_eq!(sum["goal"]["combine"], "sum");
        assert!(sum["strength_estimate"]["load_case"].as_u64().is_some());
        p["combine"] = json!("worst");
        let worst = run(&mut Fake::default(), "optimise-plate", p.clone()).unwrap();
        assert_eq!(worst["goal"]["combine"], "worst");
        // mirrored loads: the worst-case design treats both alike
        let w = worst["load_cases"].as_array().unwrap();
        let (a, b) = (w[0]["deflection_mm"].as_f64().unwrap(), w[1]["deflection_mm"].as_f64().unwrap());
        assert!((a / b - 1.0).abs() < 0.15, "{a} vs {b}");
        // one case only: no load_case field, combine says so
        let mut one = p.clone();
        one["setup"] = json!("fixed=left; load=120:60:0:-500");
        let single = run(&mut Fake::default(), "optimise-plate", one).unwrap();
        assert_eq!(single["goal"]["combine"], "single load case");
        assert!(single["strength_estimate"]["load_case"].is_null());
        // refusals: | outside load, an empty case, too many cases, and the work counts every solve
        for (setup, why) in [
            ("fixed=left|bottom; load=120:60:0:-500", "only separates load cases"),
            ("fixed=left; load=120:60:0:-500 | ", "has no load"),
            ("fixed=left; load=1:1:0:1|2:2:0:1|3:3:0:1|4:4:0:1|5:5:0:1", "at most 4 load cases"),
        ] {
            let mut bad = p.clone();
            bad["setup"] = json!(setup);
            let e = run(&mut Fake::default(), "optimise-plate", bad).unwrap_err();
            assert!(format!("{e:?}").contains(why), "{setup}: {e:?}");
        }
        let mut big = p;
        big["cells"] = json!(240);
        big["iterations"] = json!(60);
        big["goal"] = json!("lightest");
        let e = run(&mut Fake::default(), "optimise-plate", big).unwrap_err();
        assert!(format!("{e:?}").contains("times 8 for 2 load cases with goal lightest"), "{e:?}");
    }

    #[test]
    fn optimise_plate_mbb_runs_too() {
        let mut host = Fake::default();
        let mut p = small_plate();
        p["load_case"] = json!("mbb");
        let out = run(&mut host, "optimise-plate", p).unwrap();
        assert!(out["design"]["outlines"].as_u64().unwrap() >= 1);
    }

    #[test]
    fn optimise_plate_custom_keeps_the_hole_and_reports_its_loads() {
        let mut host = Fake::default();
        let mut p = small_plate();
        p["load_case"] = json!("custom");
        p["setup"] = json!("fixed=bottom; load=30:60:0:-1, 90:60:0:-1, 60:40:0:-1; keep=0:55:120:60; hole=60:30:10:5");
        let out = run(&mut host, "optimise-plate", p).unwrap();
        assert!(out["load_case"].as_str().unwrap().starts_with("Custom"));
        assert_eq!(out["force_n"], 3.0);
        assert!(out["design"]["holes"].as_u64().unwrap() >= 1, "the hole stays open: {}", out["design"]);
        assert!(out["estimate"]["load_point_deflection_mm"].as_f64().unwrap() > 0.0);
    }

    #[test]
    fn optimise_plate_rounding_never_fills_a_setup_hole() {
        // the manual's example as tried in SolidCraft on 22 Nov 2026: a 1 mm fillet closed the 3.4 mm screw hole
        let p = json!({"width_mm": 103.5, "height_mm": 51.75, "thickness_mm": 5.0, "material": "petg-printed", "load_case": "custom",
            "setup": "fixed=bottom; load=22:51.75:0:-1, 88.5:51.75:0:-1; keep=0:48:103.5:51.75; hole=15.5:6:3.4:1.5",
            "cells": 104, "iterations": 30, "round_mm": 1.0});
        let out = run(&mut Fake::default(), "optimise-plate", p).unwrap();
        assert!(out["design"]["holes"].as_u64().unwrap() >= 1, "the hole stays open: {}", out["design"]);
    }

    #[test]
    fn optimise_plate_refuses_bad_input_before_any_edit() {
        let bad = [
            json!({"width_mm": 0}),
            json!({"width_mm": -5.0}),
            json!({"height_mm": 1e12}),
            json!({"thickness_mm": 0}),
            json!({"force_n": 0}),
            json!({"volume_share": 0.99}),
            json!({"cells": 5}),
            json!({"cells": 5000}),
            json!({"cells": 241}),
            json!({"iterations": 0}),
            json!({"iterations": 100000}),
            json!({"filter_radius": 0.1}),
            json!({"name": ""}),
            json!({"name": "a\nb"}),
            json!({"name": "x".repeat(65)}),
            json!({"load_case": "diagonal"}),
            json!({"symmetry": "diagonal"}),
            json!({"safety_factor": 0.5}),
            json!({"safety_factor": 11.0}),
            json!({"load_case": "custom"}),
            json!({"setup": "fixed=left; load=1:1:0:-1"}),
            json!({"load_case": "custom", "setup": "fixed=left"}),
            json!({"load_case": "custom", "setup": "fixed=side; load=1:1:0:-1"}),
            json!({"load_case": "custom", "setup": "fixed=left; load=500:1:0:-1"}),
            json!({"load_case": "custom", "setup": "fixed=left; load=1:1:x:-1"}),
            json!({"load_case": "custom", "setup": "fixed=left; load=1:1:0:-1; hole=5:5:0:1"}),
            json!({"load_case": "custom", "setup": "fixed=left; load=1:1:0:-1; bolt=5:5"}),
            json!({"material": "unobtainium"}),
            json!({"height_mm": 1.0, "width_mm": 10000.0, "cells": 20}),
            json!({"width_mm": 1.0, "height_mm": 10000.0}),
            json!({"unknown": 1}),
        ];
        for params in bad {
            let mut host = Fake::default();
            let err = run(&mut host, "optimise-plate", params.clone());
            assert!(matches!(err, Err(Failure::Input { .. })), "{params}: {err:?}");
            assert!(
                !host
                    .calls
                    .iter()
                    .any(|c| c.starts_with("sketch.") || c.starts_with("solid.") || c.starts_with("material.assign") || c == "material.create"),
                "{params}: edited {:?}",
                host.calls
            );
        }
        let mut nan = Fake::default();
        let err = execute(&mut nan, "optimise-plate", r#"{"width_mm": "x"}"#);
        assert!(matches!(err, Err(Failure::Input { .. })));
    }

    #[test]
    fn optimise_plate_refuses_a_name_that_is_taken() {
        let mut host = Fake::with_bodies(&["Optimised plate"]);
        let err = run(&mut host, "optimise-plate", small_plate());
        assert!(matches!(err, Err(Failure::Input { ref field, .. }) if field == "name"), "{err:?}");
        assert!(!host.calls.iter().any(|c| c.starts_with("sketch.")));
    }

    #[test]
    fn optimise_plate_cancel_edits_nothing() {
        let mut host = Fake { cancel: true, ..Default::default() };
        let err = run(&mut host, "optimise-plate", small_plate());
        assert_eq!(err, Err(Failure::Cancelled));
        assert!(!host.calls.iter().any(|c| c.starts_with("sketch.") || c.starts_with("solid.") || c == "material.create"));
    }

    #[test]
    fn plate_grid_keeps_the_cell_count_down() {
        for (w, h, c) in [(120.0, 120.0, 240), (10_000.0, 10_000.0, 240), (200.0, 100.0, 240), (10_000.0, 1.0, 20), (123.4, 77.7, 97)] {
            let (nx, ny, cell) = plate_grid(w, h, c, MAX_PLATE_CELLS);
            assert!(nx >= 1 && nx <= c);
            assert!(nx % 4 == 0 && ny % 4 == 0, "{w}x{h}: {nx} x {ny}");
            assert!(nx * ny <= MAX_PLATE_CELLS, "{w}x{h}: {nx} x {ny}");
            assert!(cell > 0.0 && cell.is_finite());
        }
        assert_eq!(plate_grid(200.0, 100.0, 80, MAX_PLATE_CELLS), (80, 40, 2.5));
        assert!(gde_core::mg2d::coarsest_is_direct_for(80, 40) && gde_core::mg2d::coarsest_is_direct_for(240, 120));
        assert!(!gde_core::mg2d::coarsest_is_direct_for(100, 3000));
        let (nx, ny, _) = plate_grid(1.0, 10_000.0, 120, MAX_PLATE_CELLS);
        assert!(ny > 2000 || !gde_core::mg2d::coarsest_is_direct_for(nx, ny), "a needle is refused by the entry: {nx} x {ny}");
    }

    #[test]
    fn host_errors_in_the_drawing_pass_through() {
        struct Broken(Fake);
        impl Host for Broken {
            type Error = String;
            fn run(&mut self, command: &str, args: &Value) -> Result<Value, Failure<String>> {
                if command == "solid.extrude" {
                    return Err(Failure::Host("extrude failed".into()));
                }
                self.0.run(command, args)
            }
            fn log(&mut self, _: Level, _: &str) {}
            fn progress(&mut self, _: f32, _: &str) {}
            fn cancelled(&mut self) -> bool {
                false
            }
        }
        let mut host = Broken(Fake::default());
        let err = execute(&mut host, "optimise-plate", &small_plate().to_string());
        assert_eq!(err, Err(Failure::Host("extrude failed".into())));
    }

    /// Hostile and random parameters never panic or hang: every entry gives Ok or a clean error,
    /// and an edit entry that fails leaves no sketch or extrude behind unless the host itself failed.
    #[test]
    fn entries_survive_random_and_hostile_params() {
        let weird_numbers = [
            json!(0),
            json!(-1),
            json!(1),
            json!(1e308),
            json!(-1e308),
            json!(1e-300),
            json!(24),
            json!(10),
            json!(150),
            json!(9007199254740993_i64),
            json!(0.5),
            json!(null),
        ];
        let weird_strings = [
            json!(""),
            json!("x"),
            json!("body"),
            json!("-x"),
            json!("F1:-x"),
            json!("a\u{0}b"),
            json!("\u{202e}rtl"),
            json!("\u{1F980}"),
            json!("x".repeat(5000)),
            json!("aluminium-6061-t6"),
            json!("steel-s235jr"),
            json!("cantilever"),
            json!("mbb"),
            json!("auto"),
            json!("xy"),
            json!("any"),
            json!("Box"),
            json!("none"),
            json!("-6.5:41"),
            json!("0:0,1e400:2"),
            json!("petg-printed"),
        ];
        let weird_other = [json!(true), json!([]), json!({}), json!([1, 2]), json!({"a": 1}), json!(["Box"]), json!([null])];
        let fields = [
            "body",
            "bodies",
            "material",
            "safety_factor",
            "fixed",
            "load",
            "force_x",
            "force_y",
            "force_z",
            "plane",
            "resolution",
            "picture",
            "family",
            "nx",
            "ny",
            "iterations",
            "volfrac",
            "rmin",
            "cg_tol",
            "cg_max",
            "solver",
            "part",
            "repeat",
            "width_mm",
            "height_mm",
            "thickness_mm",
            "load_case",
            "force_n",
            "volume_share",
            "cells",
            "filter_radius",
            "name",
            "unknown",
            "reach_mm",
            "plate_width_mm",
            "plate_height_mm",
            "plate_thickness_mm",
            "pad_mm",
            "holes",
            "hole_mm",
            "sink_mm",
            "force_down_n",
            "force_side_n",
            "knock",
            "min_diameter_mm",
            "print",
            "grid",
            "layers",
            "kind",
            "weight_kg",
            "size_mm",
        ];
        let entries = [
            "materials",
            "apply-material",
            "material-report",
            "stress-check",
            "optimise-plate",
            "bar-bracket",
            "optimise-block",
            "quick-design",
            "solver-benchmark",
            "no-such-entry",
        ];
        let mut seed = 0x9E3779B97F4A7C15_u64;
        let mut next = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for case in 0..200 {
            let entry = entries[(next() % entries.len() as u64) as usize];
            let mut obj = serde_json::Map::new();
            for _ in 0..(next() % 5) {
                let f = fields[(next() % fields.len() as u64) as usize];
                let v = match next() % 3 {
                    0 => weird_numbers[(next() % weird_numbers.len() as u64) as usize].clone(),
                    1 => weird_strings[(next() % weird_strings.len() as u64) as usize].clone(),
                    _ => weird_other[(next() % weird_other.len() as u64) as usize].clone(),
                };
                obj.insert(f.to_string(), v);
            }
            // Keep the heavy solvers small so the test stays fast in a debug build.
            for (k, cap) in [("nx", 16), ("ny", 12), ("iterations", 4), ("resolution", 20)] {
                if let Some(n) = obj.get(k).and_then(Value::as_u64)
                    && n > cap
                    && (entry == "solver-benchmark" || k == "resolution" || (entry == "optimise-plate" && k == "iterations"))
                {
                    obj.insert(k.to_string(), json!(cap));
                }
            }
            if entry == "optimise-block" {
                obj.insert("cells".to_string(), json!(6));
                obj.insert("iterations".to_string(), json!(10));
            }
            if entry == "optimise-plate" {
                obj.insert("cells".to_string(), json!(20));
                obj.entry("iterations".to_string()).or_insert(json!(10));
            }
            let params = Value::Object(obj).to_string();
            let mut host = Fake::with_bodies(&["Box"]);
            let result = execute(&mut host, entry, &params);
            if let Err(Failure::Internal(m)) = &result {
                panic!("case {case}: {entry} {params} gave an internal error: {m}");
            }
            if result.is_err()
                && matches!(entry, "optimise-plate" | "bar-bracket" | "optimise-block" | "quick-design")
                && !matches!(result, Err(Failure::Host(_)))
            {
                assert!(
                    !host.calls.iter().any(|c| c.starts_with("sketch.") || c.starts_with("solid.")),
                    "case {case}: {params} edited before failing"
                );
            }
        }
        // And the entry parameters as plain garbage text.
        for junk in ["{", "[]", "null", "\"x\"", "{\"a\":", "\u{0}", "{\"body\": 1e999}"] {
            for entry in entries {
                let mut host = Fake::default();
                let r = execute(&mut host, entry, junk);
                assert!(!matches!(r, Err(Failure::Internal(_))), "{entry} {junk:?}: {r:?}");
            }
        }
    }

    /// `expected` holds for `actual`: every key of an expected object is there (a missing key counts as
    /// null), arrays match element by element at the same length, numbers within 1e-9 relative.
    fn holds(expected: &Value, actual: &Value) -> bool {
        match (expected, actual) {
            (Value::Object(e), Value::Object(a)) => e.iter().all(|(k, v)| holds(v, a.get(k).unwrap_or(&Value::Null))),
            (Value::Array(e), Value::Array(a)) => e.len() == a.len() && e.iter().zip(a).all(|(x, y)| holds(x, y)),
            (Value::Number(e), Value::Number(a)) => {
                let (e, a) = (e.as_f64().unwrap(), a.as_f64().unwrap());
                (e - a).abs() <= 1e-9 * e.abs().max(a.abs()).max(1.0)
            }
            (e, a) => e == a,
        }
    }

    /// The fake's stand-in for a design file a case opens.
    fn fake_design(design: Option<&str>) -> Fake {
        match design {
            None => Fake::default(),
            Some("bar.sc") => Fake::with_bodies(&["Bar"]),
            Some("bar-6061.sc") => {
                let mut host = Fake::with_bodies(&["Bar"]);
                run(&mut host, "apply-material", json!({"material": "aluminium-6061-t6", "body": "Bar"})).unwrap();
                host
            }
            Some(other) => panic!("plugin-tests uses design {other}: add a stand-in for it to fake_design"),
        }
    }

    /// verify solves again at half the resolution: too coarse a grid (40 cells: the displacement moves
    /// 8.2 %) is unverifiable and gets no verdict; at 400 cells it has settled. The clamped corners are a
    /// stress singularity (138 MPa there at 400 cells and growing), so the peak is extrapolated to them
    /// and the singular value is only reported.
    #[test]
    fn verify_says_when_the_answer_has_not_settled_with_the_grid() {
        let check = |res: usize| {
            let mut host = Fake::with_bodies(&["Bar"]);
            run(
                &mut host,
                "stress-check",
                json!({"fixed": "-x", "load": "+x", "material": "steel-s235jr", "resolution": res, "verify": true, "picture": false}),
            )
            .unwrap()
        };
        let coarse = check(40);
        let v = &coarse["verification"];
        assert_eq!(v["status"], "unverifiable", "{v}");
        assert!(v["reason"].as_str().unwrap().contains("displacement"), "{v}");
        assert_eq!(coarse["passes"], false);
        assert!(coarse["verdict"].as_str().unwrap().starts_with("Not checked (verify:"));
        let fine = check(400);
        assert_eq!(fine["verification"]["status"], "converged", "{}", fine["verification"]);
        assert_eq!(fine["peak_read"]["method"], "extrapolated to the edge of a support");
        assert!(fine["singular_peak_mpa"].as_f64().unwrap() > 130.0, "{}", fine["singular_peak_mpa"]);
        // without verify nothing changes
        let mut host = Fake::with_bodies(&["Bar"]);
        let plain = run(&mut host, "stress-check", json!({"fixed": "-x", "load": "+x", "material": "steel-s235jr", "resolution": 120})).unwrap();
        assert!(plain["verification"].is_null());
    }

    /// A refusal reaches SolidCraft as "<reason>. Fix: <repair>. [<code>]", the code always last.
    #[test]
    fn a_refusal_carries_its_code_and_repair() {
        assert_eq!(
            refusal_text(Code::OutOfRange, "x is 5, outside 1 to 4.", "set x from 1 to 4"),
            "x is 5, outside 1 to 4. Fix: set x from 1 to 4. [out_of_range]"
        );
        let mut host = Fake::default();
        let err = run(&mut host, "optimise-plate", json!({"volume_share": 0.95})).unwrap_err();
        let Failure::Input { field, code, reason, repair } = err else { panic!("{err:?}") };
        assert_eq!((field.as_str(), code), ("volume_share", Code::OutOfRange));
        assert_eq!(
            refusal_text(code, &reason, &repair),
            "volume_share is 0.95, outside 0.1 to 0.9. Fix: set volume_share from 0.1 to 0.9. [out_of_range]"
        );
        let err = run(&mut host, "bar-bracket", json!({"print": "sideways"})).unwrap_err();
        assert!(matches!(err, Failure::Input { code: Code::NotAChoice, ref repair, .. } if repair == "use x, y, z or none"), "{err:?}");
        let err = run(&mut host, "bar-bracket", json!({"material": "unobtainium"})).unwrap_err();
        assert!(matches!(err, Failure::Input { code: Code::NotInLibrary, ref repair, .. } if repair.contains("petg-printed")), "{err:?}");
    }

    /// verify at a resolution under 20 would compare the grid with itself (half of 10 is clamped to 10)
    /// and always read converged: refused, naming resolution. 20 is the lowest that verifies.
    #[test]
    fn verify_needs_a_grid_it_can_halve() {
        for res in [10, 19] {
            let err = run(
                &mut Fake::with_bodies(&["Bar"]),
                "stress-check",
                json!({"fixed": "-x", "load": "+x", "material": "steel-s235jr", "resolution": res, "verify": true}),
            )
            .unwrap_err();
            assert!(matches!(err, Failure::Input { ref field, code: Code::OutOfRange, .. } if field == "resolution"), "{res}: {err:?}");
        }
        let out = run(
            &mut Fake::with_bodies(&["Bar"]),
            "stress-check",
            json!({"fixed": "-x", "load": "+x", "material": "steel-s235jr", "resolution": 20, "verify": true, "picture": false}),
        )
        .unwrap();
        assert_eq!(out["verification"]["coarse_resolution"], 10);
    }

    /// goal lightest does not use volume_share, so a value outside its range is no refusal there
    #[test]
    fn lightest_ignores_volume_share() {
        for share in [0.0, 1.0] {
            let mut host = Fake { cancel: true, ..Default::default() };
            let r = run(&mut host, "optimise-plate", json!({"cells": 20, "iterations": 10, "goal": "lightest", "volume_share": share}));
            assert!(!matches!(r, Err(Failure::Input { ref field, .. }) if field == "volume_share"), "{share}: {r:?}");
        }
        assert_eq!(any_refusal_of("optimise-plate", "volume_share", json!(0.0)).map(|r| r.0), Some(Code::OutOfRange));
    }

    /// The base parameters and design for trying one field of `entry`: the rest at defaults.
    fn base_for(entry: &str) -> (Fake, Value) {
        match entry {
            "stress-check" => (Fake::with_bodies(&["Bar"]), json!({"fixed": "-x", "load": "+x", "material": "steel-s235jr", "resolution": 40})),
            "apply-material" => (Fake::with_bodies(&["Bar"]), json!({"material": "steel-s235jr"})),
            "material-report" => (Fake::with_bodies(&["Bar"]), json!({})),
            "optimise-plate" => (Fake::default(), json!({"cells": 20, "iterations": 10})),
            "solver-benchmark" => (Fake::default(), json!({"nx": 20, "ny": 10, "iterations": 1, "picture": false})),
            _ => (Fake::default(), json!({})),
        }
    }

    /// Runs `entry` with `field` = `value`; a cancelling host stops the heavy entries right after their
    /// checks. Some(reason) when the engine refused the value against the field's own range or choices
    /// (codes out_of_range / not_a_choice; not a rule that combines it with other fields, such as a
    /// plate too thin for its grid: code conflict).
    fn refusal_of(entry: &str, field: &str, value: Value) -> Option<String> {
        let (mut host, mut params) = base_for(entry);
        params[field] = value;
        host.cancel = true;
        match run(&mut host, entry, params) {
            Err(Failure::Input { field: f, code: Code::OutOfRange | Code::NotAChoice, reason, .. }) if f == field => Some(reason),
            // a generic check deeper in (truss::check, Problem::check) refusing a value the dialog
            // allows is drift too: report it as a refusal of this field
            Err(Failure::Input { field: f, reason, .. }) if f == "params" => Some(format!("(params) {reason}")),
            _ => None,
        }
    }

    /// Any refusal naming `field`, with its code.
    fn any_refusal_of(entry: &str, field: &str, value: Value) -> Option<(Code, String)> {
        let (mut host, mut params) = base_for(entry);
        params[field] = value;
        host.cancel = true;
        match run(&mut host, entry, params) {
            Err(Failure::Input { field: f, code, reason, .. }) if f == field => Some((code, reason)),
            _ => None,
        }
    }

    /// The engine enforces every range and choice that plugin.json declares, at exactly the declared
    /// value: just outside a bound is refused naming the field, the bound itself is not, every listed
    /// word is accepted and any other word refused. src/schema.rs is generated with plugin.json, so a
    /// field the engine does not check, or checks against another limit, fails here.
    #[test]
    fn the_engine_enforces_every_declared_bound() {
        use crate::schema::{FIELDS, Kind};
        let mut tried = 0;
        for f in FIELDS {
            let (entry, name) = (f.entry, f.name);
            match f.kind {
                Kind::Number { min, max } => {
                    let step = |v: f64| (v.abs() * 1e-6).max(1e-9);
                    for (value, refused) in [(min - step(min), true), (min, false), (max, false), (max + step(max), true)] {
                        let got = refusal_of(entry, name, json!(value));
                        assert_eq!(got.is_some(), refused, "{entry}.{name} = {value} (declared {min} to {max}): {got:?}");
                    }
                }
                Kind::Integer { min, max } => {
                    let mut cases = vec![(min, false), (max, false), (max + 1, true)];
                    if min > 0 {
                        cases.push((min - 1, true));
                    }
                    for (value, refused) in cases {
                        let got = refusal_of(entry, name, json!(value));
                        assert_eq!(got.is_some(), refused, "{entry}.{name} = {value} (declared {min} to {max}): {got:?}");
                    }
                }
                Kind::Choice(words) => {
                    for w in words {
                        let got = refusal_of(entry, name, json!(w));
                        assert!(got.is_none(), "{entry}.{name} = {w:?} is declared but refused: {got:?}");
                    }
                    assert!(refusal_of(entry, name, json!("no-such-word")).is_some(), "{entry}.{name} accepts any word");
                }
                Kind::Material { .. } => {
                    assert_eq!(
                        any_refusal_of(entry, name, json!("unobtainium")).map(|r| r.0),
                        Some(Code::NotInLibrary),
                        "{entry}.{name} accepts any material"
                    );
                }
                Kind::Text | Kind::Bool => continue,
            }
            tried += 1;
        }
        assert!(tried >= 40, "{tried} fields tried");
    }

    /// The plugin's flow-check resolution is the maximum plugin.json declares (the flowcheck tool widens it).
    #[test]
    fn flow_limits_match_the_manifest() {
        assert_eq!(FlowLimits::PLUGIN.max_resolution as f64, bounds::<String>("flow-check", "resolution").unwrap().1);
    }

    /// The plugin's plate limits are the maxima plugin.json declares (the native refine pass widens them).
    #[test]
    fn plate_limits_match_the_manifest() {
        let max = |name| bounds::<String>("optimise-plate", name).unwrap().1;
        let l = PlateLimits::PLUGIN;
        assert_eq!((l.max_across as f64, l.max_iterations as f64, l.max_filter), (max("cells"), max("iterations"), max("filter_radius")));
    }

    /// Every shipped case in plugin-tests/ (the ones `solidcraft-cli plugin test` runs in the real app)
    /// also runs here: its reply and error expectations must hold on the fake host, and running it
    /// twice must draw exactly the same geometry. Expectations about the model (body count, volume)
    /// need the real kernel and stay with tests/cli-test.sh.
    #[test]
    fn shipped_plugin_test_cases_pass_natively() {
        let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/plugin-tests");
        let mut paths: Vec<_> =
            std::fs::read_dir(dir).unwrap().map(|e| e.unwrap().path()).filter(|p| p.extension().is_some_and(|x| x == "json")).collect();
        paths.sort();
        assert!(paths.len() >= 12, "{} cases", paths.len());
        let manifest: Value = serde_json::from_str(include_str!("../plugin.json")).unwrap();
        let entries: Vec<&str> = manifest["runtime"]["entries"].as_array().unwrap().iter().map(|e| e["name"].as_str().unwrap()).collect();
        let mut covered = BTreeSet::new();
        for path in &paths {
            let name = path.file_name().unwrap().to_string_lossy().to_string();
            let case: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
            let entry = case["entry"].as_str().unwrap();
            assert!(entries.contains(&entry), "{name}: entry {entry} is not in plugin.json");
            covered.insert(entry.to_string());
            let design = case["design"].as_str();
            if let Some(d) = design {
                assert!(std::path::Path::new(dir).join(d).is_file(), "{name}: design file {d} is missing");
            }
            let expect = &case["expect"];
            let drawn = |host: &Fake| serde_json::to_string(&json!([host.lines, host.features, host.extrudes])).unwrap();
            let mut first = fake_design(design);
            let reply = run(&mut first, entry, case["params"].clone());
            if expect.get("error").is_some() {
                let err = reply.err().unwrap_or_else(|| panic!("{name}: expected a refusal"));
                let message = expect["message"].as_str().unwrap_or("");
                assert!(format!("{err:?}").contains(message), "{name}: {err:?} does not say {message:?}");
                continue;
            }
            let reply = reply.unwrap_or_else(|e| panic!("{name}: {e:?}"));
            if let Some(want) = expect.get("reply") {
                assert!(holds(&want["result"], &reply), "{name}: reply {reply} does not hold {}", want["result"]);
            }
            // a hash-stable export: the same input draws the same sketch lines, features and extrudes
            let mut second = fake_design(design);
            run(&mut second, entry, case["params"].clone()).unwrap();
            let (a, b) = (drawn(&first), drawn(&second));
            assert!(a == b, "{name}: two runs drew different geometry");
            let mut hash = std::hash::DefaultHasher::new();
            std::hash::Hash::hash(&a, &mut hash);
            eprintln!("{name}: ok, geometry {:016x} ({} bytes)", std::hash::Hasher::finish(&hash), a.len());
        }
        let missing: Vec<&&str> = entries.iter().filter(|e| !covered.contains(**e)).collect();
        assert!(missing.is_empty(), "entries without a shipped test case: {missing:?}");
    }
}
