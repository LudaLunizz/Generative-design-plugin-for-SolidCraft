//! Strict `key=value` arguments for the command-line tools: an unknown or repeated key, a value that
//! is not a number, or a flag other than 0/1 is an error, never a silent default.
use std::collections::HashMap;

#[derive(Debug)]
pub struct Args {
    kv: HashMap<String, String>,
}

impl Args {
    /// Parses `args` (without the program name); every key must be in `known`.
    pub fn parse(args: impl IntoIterator<Item = String>, known: &[&str]) -> Result<Args, String> {
        let mut kv = HashMap::new();
        for a in args {
            let (k, v) = a.split_once('=').ok_or(format!("{a}: use key=value (a path with spaces needs quotes)"))?;
            if !known.contains(&k) {
                return Err(format!("unknown key {k}= (known: {})", known.join(", ")));
            }
            if kv.insert(k.to_string(), v.to_string()).is_some() {
                return Err(format!("{k}= given twice"));
            }
        }
        Ok(Args { kv })
    }

    pub fn get(&self, k: &str) -> Option<&String> {
        self.kv.get(k)
    }

    pub fn contains_key(&self, k: &str) -> bool {
        self.kv.contains_key(k)
    }

    /// A finite number, or `d` when the key is not given.
    pub fn num(&self, k: &str, d: f64) -> Result<f64, String> {
        match self.kv.get(k) {
            None => Ok(d),
            Some(v) => v.parse::<f64>().ok().filter(|x| x.is_finite()).ok_or(format!("{k}={v}: not a number")),
        }
    }

    /// A whole number of at least 0, or `d`.
    pub fn count(&self, k: &str, d: usize) -> Result<usize, String> {
        match self.kv.get(k) {
            None => Ok(d),
            Some(v) => v.parse::<usize>().map_err(|_| format!("{k}={v}: a whole number of 0 or more")),
        }
    }

    /// 0 or 1, or `d`.
    pub fn flag(&self, k: &str, d: bool) -> Result<bool, String> {
        match self.kv.get(k).map(String::as_str) {
            None => Ok(d),
            Some("0") => Ok(false),
            Some("1") => Ok(true),
            Some(v) => Err(format!("{k}={v}: use 0 or 1")),
        }
    }

    /// A comma-separated list of finite numbers, or `None` when the key is not given.
    pub fn list(&self, k: &str) -> Result<Option<Vec<f64>>, String> {
        self.kv
            .get(k)
            .map(|v| {
                v.split(',').map(|x| x.trim().parse::<f64>().ok().filter(|n| n.is_finite()).ok_or(format!("{k}={v}: {x} is not a number"))).collect()
            })
            .transpose()
    }
}

/// `n` finite numbers separated by commas.
pub fn numbers(s: &str, n: usize, what: &str) -> Result<Vec<f64>, String> {
    let v: Vec<f64> = s
        .split(',')
        .map(|x| x.trim().parse::<f64>().ok().filter(|v| v.is_finite()).ok_or(format!("{what}: {x:?} is not a number")))
        .collect::<Result<_, _>>()?;
    if v.len() != n {
        return Err(format!("{what}: expected {n} numbers"));
    }
    Ok(v)
}

/// x, y or z as 0, 1, 2.
pub fn axis(s: &str) -> Result<usize, String> {
    ["x", "y", "z"].iter().position(|a| *a == s).ok_or(format!("axis {s:?}: expected x, y or z"))
}

/// A load case `NAME:FX,FY,FZ[:MX,MY,MZ]` (N, N mm).
pub fn case(v: &str) -> Result<gde_core::stress3d::Case, String> {
    let parts: Vec<&str> = v.split(':').collect();
    let (name, f, m) = match parts.as_slice() {
        [n, f] => (*n, numbers(f, 3, "force")?, vec![0.0; 3]),
        [n, f, m] => (*n, numbers(f, 3, "force")?, numbers(m, 3, "moment")?),
        _ => return Err("--case NAME:FX,FY,FZ[:MX,MY,MZ]".into()),
    };
    // the name becomes part of the heat-map file names
    if name.is_empty() || !name.chars().all(|c| c.is_ascii_alphanumeric() || c == '-' || c == '_') {
        return Err("--case: give the case a name of letters, digits, - or _".into());
    }
    let three = |v: &[f64]| [v.first().copied().unwrap_or(0.0), v.get(1).copied().unwrap_or(0.0), v.get(2).copied().unwrap_or(0.0)];
    Ok(gde_core::stress3d::Case { name: name.to_string(), force: three(&f), moment: three(&m) })
}

/// A side of the part as `--fix` names it: (axis, at the max end).
pub fn side(s: &str) -> Result<(usize, bool), String> {
    match (axis(s.get(..1).unwrap_or("")), s.get(1..).unwrap_or("")) {
        (Ok(a), "min") => Ok((a, false)),
        (Ok(a), "max") => Ok((a, true)),
        _ => Err("--fix: xmin, xmax, ymin, ymax, zmin or zmax".into()),
    }
}

/// `--pin AXIS,C1,C2,R`: a point on the bore axis, its direction and the radius (above 0).
pub fn pin(s: &str) -> Result<([f64; 3], [f64; 3], f64), String> {
    let (a, rest) = s.split_once(',').ok_or("--pin AXIS,C1,C2,R")?;
    let pa = axis(a)?;
    let nums = numbers(rest, 3, "--pin")?;
    let mut point = [0.0; 3];
    for (k, v) in (0..3).filter(|k| *k != pa).zip(&nums) {
        if let Some(c) = point.get_mut(k) {
            *c = *v;
        }
    }
    let mut dir = [0.0; 3];
    if let Some(d) = dir.get_mut(pa) {
        *d = 1.0;
    }
    let r = nums.get(2).copied().unwrap_or(0.0);
    if r <= 0.0 {
        return Err("--pin: the radius must be above 0".into());
    }
    Ok((point, dir, r))
}

/// A number from an option value, finite and inside `lo..=hi`.
pub fn ranged(v: &str, name: &str, lo: f64, hi: f64) -> Result<f64, String> {
    v.parse::<f64>().ok().filter(|x| x.is_finite() && (lo..=hi).contains(x)).ok_or(format!("{name} {v}: a number from {lo} to {hi}"))
}

/// Runs `commands` (`{command, params}` each) on a saved design in one `solidcraft-cli run` (on PATH); with
/// `save`, the changed design is written to that file (`design` itself is only read). One result per command.
#[cfg(not(target_arch = "wasm32"))]
pub fn solidcraft(design: &str, commands: &[serde_json::Value], save: Option<&str>) -> Result<Vec<serde_json::Value>, String> {
    use serde_json::Value;
    use std::io::Write;
    use std::process::{Command, Stdio};
    let mut args = vec!["run", "-", "--in", design, "--results", "--quiet"];
    args.extend(save.into_iter().flat_map(|out| ["--save", out]));
    let mut child = Command::new("solidcraft-cli")
        .args(&args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .map_err(|e| format!("{e} (is SolidCraft installed?)"))?;
    let script = serde_json::json!({ "commands": commands }).to_string();
    // written in full (and stdin closed) before the reply is read: solidcraft-cli reads the whole script first
    child.stdin.take().ok_or("no stdin")?.write_all(script.as_bytes()).map_err(|e| e.to_string())?;
    let out = child.wait_with_output().map_err(|e| e.to_string())?;
    let stderr = || String::from_utf8_lossy(&out.stderr).trim().to_string();
    // one result per step on success; {error, results} when a step fails
    match serde_json::from_slice::<Value>(&out.stdout) {
        Ok(Value::Array(results)) if out.status.success() && results.len() == commands.len() => Ok(results),
        Ok(reply) => Err(reply.get("error").map_or_else(stderr, Value::to_string)),
        Err(_) => Err(stderr()),
    }
}

/// The plugin's host for the command-line tools: each command runs on the saved design through [`solidcraft`].
#[cfg(not(target_arch = "wasm32"))]
pub struct SavedDesign {
    pub path: String,
}

#[cfg(not(target_arch = "wasm32"))]
impl crate::engine::Host for SavedDesign {
    type Error = String;
    fn run(&mut self, command: &str, args: &serde_json::Value) -> Result<serde_json::Value, crate::engine::Failure<String>> {
        let step = serde_json::json!({ "command": command, "params": args });
        solidcraft(&self.path, &[step], None)
            .and_then(|mut results| results.pop().ok_or_else(|| "no result".into()))
            .map_err(|e| crate::engine::Failure::Host(format!("solidcraft-cli {command}: {e}")))
    }
    fn log(&mut self, _: crate::engine::Level, message: &str) {
        crate::note!("{message}");
    }
    fn progress(&mut self, _: f32, message: &str) {
        crate::note!("{message}");
    }
    fn cancelled(&mut self) -> bool {
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(a: &[&str]) -> Result<Args, String> {
        Args::parse(a.iter().map(|s| s.to_string()), &["target", "creep", "its", "thick"])
    }

    #[test]
    fn typos_and_bad_values_are_errors() {
        assert!(args(&["targt=0.2"]).unwrap_err().contains("unknown key targt"));
        assert!(args(&["target=0.2", "target=0.3"]).unwrap_err().contains("twice"));
        assert!(args(&["bare"]).is_err());
        let a = args(&["target=1OO", "creep=no", "its=-5", "thick=8,x"]).unwrap();
        assert!(a.num("target", 0.12).is_err());
        assert!(a.flag("creep", false).is_err(), "creep=no must not switch creep on");
        assert!(a.count("its", 80).is_err());
        assert!(a.list("thick").is_err());
        let a = args(&["target=0.2", "creep=1", "its=5", "thick=8, 10"]).unwrap();
        assert_eq!((a.num("target", 0.0).unwrap(), a.flag("creep", false).unwrap(), a.count("its", 0).unwrap()), (0.2, true, 5));
        assert_eq!(a.list("thick").unwrap(), Some(vec![8.0, 10.0]));
        assert!(args(&["target=nan"]).unwrap().num("target", 0.0).is_err());
    }

    #[test]
    fn options_of_the_stress_tools() {
        assert!(case("a:nan,0,0").is_err() && case("a:1,2").is_err() && case(":1,2,3").is_err());
        let c = case("down:0,0,-50:1,2,3").unwrap();
        assert_eq!((c.name.as_str(), c.force, c.moment), ("down", [0.0, 0.0, -50.0], [1.0, 2.0, 3.0]));
        assert_eq!(side("zmin"), Ok((2, false)));
        assert_eq!(side("xmax"), Ok((0, true)));
        assert!(side("wmin").is_err() && side("z").is_err() && side("").is_err() && side("ümin").is_err());
        assert_eq!(pin("y,10,20,3"), Ok(([10.0, 0.0, 20.0], [0.0, 1.0, 0.0], 3.0)));
        assert!(pin("y,10,20,-3").is_err() && pin("q,1,2,3").is_err() && pin("x,1,2").is_err());
        assert!(ranged("0", "--walls", 1.0, 50.0).is_err() && ranged("inf", "--sf", 0.1, 100.0).is_err());
        assert_eq!(ranged("8", "--walls", 1.0, 50.0), Ok(8.0));
    }
}
