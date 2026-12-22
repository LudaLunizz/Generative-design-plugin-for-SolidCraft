//! `cargo xtask ui-test`: press the plugin's buttons in the real SolidCraft app, the way a person would.
//!
//! Starts a hidden GNOME Shell (headless, a virtual monitor nobody sees), starts a second SolidCraft
//! in it with its own scratch settings and the plugin package just built, and drives the real window
//! over SolidCraft's control channel: real pointer clicks on the ribbon groups, the menu rows, the
//! dialog fields, dropdown options and Run / Cancel, and typed text. It checks that
//!
//!   - every ribbon group is there and its menu lists its entries, in order, by their titles
//!   - every entry's dialog opens from its menu row, shows the fields it should, in the declared
//!     order (fields hidden by a condition stay hidden), and Cancel closes it without changing anything
//!   - Run works for every entry with values typed and picked in the dialog: read entries show a
//!     result, edit entries change the design, and the part built from the dialog is the same as a
//!     direct call with the same values (so the dialog sent what was typed and the defaults agree)
//!   - one Undo takes a whole run back
//!   - no error message, and no plugin icon drawn as a placeholder
//!
//! Your own SolidCraft, its settings, plugins and designs are never touched, and no window appears
//! on your desktop. Screenshots of every dialog and result go to the log folder.
//!
//!   cargo xtask ui-test              (after cargo xtask build or run-all's package stage; 1 to 2 minutes)
//!   cargo xtask ui-test --keep       keep the scratch folder (settings, logs of the hidden shell and app)
//!   cargo xtask ui-test --only quick-design,materials
//!   cargo xtask ui-test --package DIR --logs DIR
//!
//! Fails unless every check passed.

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Write};
use std::net::{TcpListener, TcpStream};
use std::os::unix::fs::{DirBuilderExt, MetadataExt};
use std::os::unix::process::CommandExt;
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

use serde_json::{Map, Value, json};

const USAGE: &str = "usage: cargo xtask ui-test [--keep] [--only ENTRY,ENTRY] [--package DIR] [--logs DIR]";
const PLUGIN: &str = "gen-design-engine";
/// Tall, so the longest dialog (Optimise plate) fits without scrolling.
const SCREEN: &str = "2560x2000";
const RUN: &str = "plugin_dialog:run";
const CANCEL: &str = "plugin_dialog:cancel";

/// What each entry's Run does in the dialog: dropdowns to pick (field, option value) and text to
/// type (field, text); the direct call it is compared with gets the same values.
struct Spec {
    pick: &'static [(&'static str, &'static str)],
    typed: &'static [(&'static str, &'static str)],
}

const RUNS: &[(&str, Spec)] = &[
    ("stress-check", Spec { pick: &[], typed: &[("fixed", "-x"), ("load", "+x"), ("force_y", "-100"), ("resolution", "120")] }),
    ("material-report", Spec { pick: &[], typed: &[] }),
    ("materials", Spec { pick: &[("family", "metal")], typed: &[] }),
    ("flow-check", Spec { pick: &[], typed: &[("resolution", "64")] }),
    ("solver-benchmark", Spec { pick: &[], typed: &[("nx", "40"), ("ny", "20"), ("iterations", "10")] }),
    ("apply-material", Spec { pick: &[("material", "steel-s235jr")], typed: &[("body", "Bar")] }),
    ("quick-design", Spec { pick: &[("kind", "shelf")], typed: &[("weight_kg", "3")] }),
    ("bar-bracket", Spec { pick: &[], typed: &[("reach_mm", "120")] }),
    ("optimise-block", Spec { pick: &[], typed: &[("cells", "12"), ("iterations", "20")] }),
    ("optimise-plate", Spec { pick: &[], typed: &[("width_mm", "120"), ("height_mm", "60"), ("cells", "40"), ("iterations", "30")] }),
];

enum Fail {
    Failed(String),
    /// The dialog built something else than a direct call with the typed values: a value did not land.
    Mistyped(String),
}

impl Fail {
    fn text(&self) -> &str {
        match self {
            Fail::Failed(m) | Fail::Mistyped(m) => m,
        }
    }
}

impl From<String> for Fail {
    fn from(m: String) -> Self {
        Fail::Failed(m)
    }
}

type R<T> = Result<T, Fail>;

fn failed<T>(m: impl Into<String>) -> R<T> {
    Err(Fail::Failed(m.into()))
}

fn sleep(seconds: f64) {
    std::thread::sleep(Duration::from_secs_f64(seconds));
}

fn at_path<T>(path: &Path, r: std::io::Result<T>) -> Result<T, String> {
    r.map_err(|e| format!("{}: {e}", path.display()))
}

fn wait_for<T>(what: &str, timeout: f64, step: f64, mut probe: impl FnMut() -> R<Option<T>>) -> R<T> {
    let end = Instant::now() + Duration::from_secs_f64(timeout);
    loop {
        if let Some(got) = probe()? {
            return Ok(got);
        }
        if Instant::now() > end {
            return failed(format!("timed out after {timeout:.0} s waiting for {what}"));
        }
        sleep(step);
    }
}

fn runtime_dir() -> PathBuf {
    std::env::var_os("XDG_RUNTIME_DIR")
        .map_or_else(|| PathBuf::from(format!("/run/user/{}", std::fs::metadata("/proc/self").map_or(0, |m| m.uid()))), PathBuf::from)
}

/// `kill -KILL` (a pid, or `-PGID` for a whole process group): std cannot signal without unsafe.
fn kill(target: &str) {
    let _ = Command::new("kill").args(["-KILL", "--", target]).stdout(Stdio::null()).stderr(Stdio::null()).status();
}

fn exited_within(child: &mut Child, seconds: f64) -> bool {
    let end = Instant::now() + Duration::from_secs_f64(seconds);
    loop {
        if matches!(child.try_wait(), Ok(Some(_)) | Err(_)) {
            return true;
        }
        if Instant::now() > end {
            return false;
        }
        sleep(0.1);
    }
}

/// A new private folder in the temp dir, like Python's mkdtemp.
fn temp_dir(prefix: &str) -> Result<PathBuf, String> {
    let nanos = SystemTime::now().duration_since(UNIX_EPOCH).map_or(0, |d| d.subsec_nanos());
    let dir = std::env::temp_dir().join(format!("{prefix}{}-{nanos:09}", std::process::id()));
    at_path(&dir, std::fs::DirBuilder::new().mode(0o700).create(&dir))?;
    Ok(dir)
}

fn on_path(tool: &str) -> bool {
    std::env::var_os("PATH").is_some_and(|p| std::env::split_paths(&p).any(|d| d.join(tool).is_file()))
}

/// gnome-shell --headless on a virtual monitor, with its own dconf and folders.
struct HiddenShell {
    dir: PathBuf,
    display: String,
    proc: Option<Child>,
    real_dconf: Option<SystemTime>,
}

impl HiddenShell {
    fn new(scratch: &Path) -> Self {
        Self { dir: scratch.join("shell"), display: format!("wayland-gde-ui-{}", std::process::id()), proc: None, real_dconf: None }
    }

    fn start(&mut self) -> R<()> {
        let d = &self.dir;
        for sub in ["config", "data", "state", "cache"] {
            at_path(d, std::fs::create_dir_all(d.join(sub)))?;
        }
        let ext = d.join("data/gnome-shell/extensions/gde-ui-test@local");
        at_path(&ext, std::fs::create_dir_all(&ext))?;
        let metadata = json!({"uuid": "gde-ui-test@local", "name": "gde ui test", "description": "test only, hidden shell", "shell-version": ["50"]});
        crate::write(&ext.join("metadata.json"), &metadata.to_string())?;
        // No overview at start (it keeps windows off screen), and a stage repaint every 33 ms: a
        // headless virtual monitor only repaints on its own input, so an app driven over its
        // control channel would otherwise wait forever for its next frame.
        crate::write(
            &ext.join("extension.js"),
            "import GLib from 'gi://GLib';\n\
             import * as Main from 'resource:///org/gnome/shell/ui/main.js';\n\
             export default class {\n\
             \x20 enable() {\n\
             \x20   Main.sessionMode.hasOverview = false;\n\
             \x20   Main.layoutManager.connect('startup-complete', () => { Main.sessionMode.hasOverview = true; Main.overview.hide(); });\n\
             \x20   this._tick = GLib.timeout_add(GLib.PRIORITY_DEFAULT, 33, () => { global.stage.queue_redraw(); return GLib.SOURCE_CONTINUE; });\n\
             \x20 }\n\
             \x20 disable() { if (this._tick) GLib.source_remove(this._tick); }\n\
             }\n",
        )?;
        crate::write(
            &d.join("settings.ini"),
            "[org/gnome/shell]\nenabled-extensions=['gde-ui-test@local']\ndisable-user-extensions=false\n\
             welcome-dialog-last-shown-version='999'\n\n\
             [org/gnome/desktop/session]\nidle-delay=uint32 0\n\n\
             [org/gnome/desktop/screensaver]\nlock-enabled=false\n",
        )?;
        crate::write(&d.join("dconf-profile"), "user-db:gdeui\n")?;
        // The isolation must be in the environment BEFORE dbus-run-session starts, or the test's
        // dconf service writes the real ~/.config/dconf/user.
        let script = format!(
            "dconf load / < \"$0/settings.ini\" && echo $$ > \"$0/shell.pid\" && \
             exec gnome-shell --headless --virtual-monitor {SCREEN} --wayland-display {} > \"$0/shell.log\" 2>&1",
            self.display
        );
        let bus_log = at_path(&d.join("bus.log"), File::create(d.join("bus.log")))?;
        let mut c = Command::new("dbus-run-session");
        c.args(["--", "bash", "-c", &script])
            .arg(d)
            .env("XDG_CONFIG_HOME", d.join("config"))
            .env("XDG_DATA_HOME", d.join("data"))
            .env("XDG_STATE_HOME", d.join("state"))
            .env("XDG_CACHE_HOME", d.join("cache"))
            .env("DCONF_PROFILE", d.join("dconf-profile"))
            .env_remove("WAYLAND_DISPLAY")
            .env_remove("DISPLAY")
            .env_remove("DBUS_SESSION_BUS_ADDRESS")
            .stdin(Stdio::null())
            .stdout(Stdio::null())
            .stderr(bus_log)
            .process_group(0);
        self.real_dconf = real_dconf_mtime();
        self.proc = Some(c.spawn().map_err(|e| format!("dbus-run-session: {e}"))?);
        let socket = runtime_dir().join(&self.display);
        wait_for("the hidden shell's display", 40.0, 0.2, || Ok(socket.exists().then_some(())))?;
        sleep(2.0);
        Ok(())
    }

    fn stop(&mut self) {
        let pid = std::fs::read_to_string(self.dir.join("shell.pid")).ok().and_then(|p| p.trim().parse::<u32>().ok());
        if let Some(pid) = pid {
            let cmdline = std::fs::read(format!("/proc/{pid}/cmdline")).unwrap_or_default();
            if String::from_utf8_lossy(&cmdline).contains(&self.display) {
                kill(&pid.to_string()); // a headless gnome-shell ignores SIGTERM
            }
        }
        if let Some(mut p) = self.proc.take() {
            kill(&format!("-{}", p.id()));
            exited_within(&mut p, 10.0);
        }
        let runtime = runtime_dir();
        for leftover in [self.display.clone(), format!("{}.lock", self.display)] {
            let _ = std::fs::remove_file(runtime.join(leftover));
        }
        clear_crash_guard_flag();
        if real_dconf_mtime() != self.real_dconf {
            println!("WARNING: the real ~/.config/dconf/user changed while the hidden shell ran");
        }
    }
}

fn real_dconf_mtime() -> Option<SystemTime> {
    let home = PathBuf::from(std::env::var_os("HOME")?);
    std::fs::metadata(home.join(".config/dconf/user")).and_then(|m| m.modified()).ok()
}

/// Every gnome-shell writes $XDG_RUNTIME_DIR/gnome-shell-disable-extensions at start and removes it
/// after 60 s. A test shell stopped sooner leaves it, and the REAL shell's next failure would then
/// turn off all extensions. Remove it unless the real shell itself started under 70 s ago.
fn clear_crash_guard_flag() {
    let flag = runtime_dir().join("gnome-shell-disable-extensions");
    if !flag.exists() {
        return;
    }
    let uid = std::fs::metadata("/proc/self").map_or(0, |m| m.uid());
    let pids = Command::new("pgrep").args(["-u", &uid.to_string(), "-x", "gnome-shell"]).output().map(|o| o.stdout).unwrap_or_default();
    for pid in String::from_utf8_lossy(&pids).split_whitespace() {
        let Ok(cmdline) = std::fs::read(format!("/proc/{pid}/cmdline")) else { continue };
        if !String::from_utf8_lossy(&cmdline).contains("--mode=") {
            continue;
        }
        let age = Command::new("ps")
            .args(["-o", "etimes=", "-p", pid])
            .output()
            .ok()
            .and_then(|o| String::from_utf8_lossy(&o.stdout).trim().parse::<u64>().ok())
            .unwrap_or(999);
        if age < 70 {
            return;
        }
    }
    let _ = std::fs::remove_file(flag);
}

/// The design as the checks compare it: each body (name, then its volume and box, rounded) and the masses.
#[derive(PartialEq)]
struct State {
    bodies: Vec<(String, String)>,
    masses: String,
}

fn round3(v: &Value) -> Value {
    // + 0.0 turns -0.0 into 0.0, which prints the same as 0.0
    json!((v.as_f64().unwrap_or(f64::NAN) * 1000.0).round() / 1000.0 + 0.0)
}

/// The value with every object's keys in sorted order (serde_json keeps insertion order here).
fn sorted_keys(v: &Value) -> Value {
    match v {
        Value::Object(m) => {
            let mut keys: Vec<&String> = m.keys().collect();
            keys.sort();
            Value::Object(keys.into_iter().map(|k| (k.clone(), sorted_keys(&m[k]))).collect())
        }
        Value::Array(a) => Value::Array(a.iter().map(sorted_keys).collect()),
        other => other.clone(),
    }
}

/// Set and not false, empty or zero (Python's truth test on a JSON value).
fn truthy(v: &Value) -> bool {
    match v {
        Value::Null => false,
        Value::Bool(b) => *b,
        Value::Number(n) => n.as_f64() != Some(0.0),
        Value::String(s) => !s.is_empty(),
        Value::Array(a) => !a.is_empty(),
        Value::Object(o) => !o.is_empty(),
    }
}

fn text_of(v: &Value) -> String {
    v.as_str().map_or_else(|| v.to_string(), String::from)
}

/// A second SolidCraft in the hidden shell, with scratch settings and the built plugin, and what a
/// person does with it: look at the screen (published handles), click, type.
struct App {
    home: PathBuf,
    display: String,
    package: PathBuf,
    shots: PathBuf,
    port: u16,
    proc: Option<Child>,
    channel: Option<(TcpStream, BufReader<TcpStream>)>,
    token: String,
    n: u64,
    reclicks: usize,
}

impl App {
    fn new(scratch: &Path, display: &str, package: &Path, shots: &Path) -> Self {
        Self {
            home: scratch.join("app"),
            display: display.to_string(),
            package: package.to_path_buf(),
            shots: shots.to_path_buf(),
            port: 0,
            proc: None,
            channel: None,
            token: String::new(),
            n: 0,
            reclicks: 0,
        }
    }

    fn start(&mut self) -> R<()> {
        let h = self.home.clone();
        for sub in ["home", "config", "data", "state", "cache"] {
            at_path(&h, std::fs::create_dir_all(h.join(sub)))?;
        }
        let plugins = h.join("data/solidcraft/plugins");
        at_path(&plugins, std::fs::create_dir_all(&plugins))?;
        crate::copy_dir(&self.package, &plugins.join(PLUGIN))?; // the folder named after the id, as Install does
        self.port = TcpListener::bind("127.0.0.1:0").and_then(|l| l.local_addr()).map_err(|e| format!("a free port: {e}"))?.port();
        let log_path = h.join("app.log");
        let log = at_path(&log_path, File::create(&log_path))?;
        let log2 = at_path(&log_path, log.try_clone())?;
        let mut c = Command::new("solidcraft");
        // no session bus: nothing reaches your desktop's portals, notifications or the running app
        c.args(["--new-instance", "--control", &self.port.to_string()])
            .env_clear()
            .env("HOME", h.join("home"))
            .env("PATH", "/usr/bin:/bin")
            .env("XDG_RUNTIME_DIR", runtime_dir())
            .env("WAYLAND_DISPLAY", &self.display)
            .env("XDG_CONFIG_HOME", h.join("config"))
            .env("XDG_DATA_HOME", h.join("data"))
            .env("XDG_STATE_HOME", h.join("state"))
            .env("XDG_CACHE_HOME", h.join("cache"))
            .env("LANG", "C.UTF-8")
            .stdin(Stdio::null())
            .stdout(log)
            .stderr(log2)
            .process_group(0);
        self.proc = Some(c.spawn().map_err(|e| format!("solidcraft: {e}"))?);
        let token = h.join(format!("data/solidcraft/control/{}.token", self.port));
        let mut exited = false;
        wait_for("SolidCraft's control channel", 60.0, 0.2, || {
            exited = self.proc.as_mut().is_some_and(|p| matches!(p.try_wait(), Ok(Some(_))));
            Ok((exited || token.exists()).then_some(()))
        })?;
        if exited {
            return failed(format!("SolidCraft exited at start, log: {}", log_path.display()));
        }
        let sock = TcpStream::connect(("127.0.0.1", self.port)).map_err(|e| format!("control channel: {e}"))?;
        sock.set_read_timeout(Some(Duration::from_secs(900))).map_err(|e| e.to_string())?;
        let reader = BufReader::new(sock.try_clone().map_err(|e| e.to_string())?);
        self.channel = Some((sock, reader));
        self.token = crate::read(&token)?.trim().to_string();
        Ok(())
    }

    fn call(&mut self, method: &str, params: Value, ok: bool) -> R<Value> {
        self.n += 1;
        let shown: String = params.to_string().chars().take(200).collect();
        let mut req = json!({"id": self.n, "method": method, "params": params});
        if self.n == 1 {
            req["token"] = json!(self.token);
        }
        let log = self.home.join("app.log");
        let Some((writer, reader)) = self.channel.as_mut() else {
            return failed("SolidCraft's control channel is not open");
        };
        writeln!(writer, "{req}").and_then(|()| writer.flush()).map_err(|e| format!("{method}: {e}"))?;
        let mut line = String::new();
        reader.read_line(&mut line).map_err(|e| format!("{method}: {e}"))?;
        if line.is_empty() {
            return failed(format!("SolidCraft closed the control channel on {method}, log: {}", log.display()));
        }
        let reply: Value = serde_json::from_str(&line).map_err(|e| format!("{method}: {e}"))?;
        if ok && !truthy(&reply["ok"]) {
            return failed(format!("{method} {shown} refused: {}", text_of(&reply["error"])));
        }
        Ok(reply)
    }

    fn execute(&mut self, command: &str, params: Value) -> R<Value> {
        self.call("engine.execute", json!({"command": command, "params": params}), true)
    }

    fn key(&mut self, key: &str) {
        let _ = self.call("ui.key", json!({"key": key}), false);
    }

    fn stop(&mut self) {
        let Some(mut p) = self.proc.take() else { return };
        if matches!(p.try_wait(), Ok(None)) && self.channel.is_some() {
            let _ = self.call("app.quit", json!({}), false);
            exited_within(&mut p, 15.0);
        }
        if matches!(p.try_wait(), Ok(None)) {
            kill(&format!("-{}", p.id()));
            exited_within(&mut p, 10.0);
        }
        self.channel = None;
    }

    fn wait<T>(&mut self, what: &str, timeout: f64, step: f64, mut probe: impl FnMut(&mut Self) -> R<Option<T>>) -> R<T> {
        wait_for(what, timeout, step, || probe(self))
    }

    fn handles(&mut self, prefix: &str) -> R<HashMap<String, (f64, f64)>> {
        let reply = self.call("ui.handles", json!({"prefix": prefix}), true)?;
        let list = reply["result"].as_array().cloned().unwrap_or_default();
        Ok(list.iter().map(|h| (text_of(&h["name"]), (h["x"].as_f64().unwrap_or(0.0), h["y"].as_f64().unwrap_or(0.0)))).collect())
    }

    fn has(&mut self, name: &str) -> R<bool> {
        Ok(self.handles(name)?.contains_key(name))
    }

    /// Where a handle is. SolidCraft 0.64 now and then reports a tall dialog's handles 28 px off for
    /// a frame, and a click there misses the button: take a position only when two reads agree.
    fn at(&mut self, name: &str, timeout: f64) -> R<(f64, f64)> {
        self.wait(&format!("'{name}' on screen"), timeout, 0.2, |a| {
            let first = a.handles(name)?.get(name).copied();
            sleep(0.05);
            Ok(first.filter(|f| a.handles(name).is_ok_and(|h| h.get(name) == Some(f))))
        })
    }

    fn click(&mut self, name: &str) -> R<()> {
        let (x, y) = self.at(name, 10.0)?;
        self.call("ui.click", json!({"x": x, "y": y}), true)?;
        sleep(0.25);
        Ok(())
    }

    /// In long runs SolidCraft 0.64 now and then drops a click on a dialog's Run or Cancel: click
    /// again while nothing shows it landed. A Run click while one runs is ignored, so no double run.
    fn press(&mut self, button: &str, mut took: impl FnMut(&mut Self) -> R<bool>) -> R<()> {
        for i in 0..3 {
            if i > 0 {
                if !self.has(button)? {
                    return Ok(());
                }
                self.reclicks += 1;
            }
            self.click(button)?;
            if self.wait(&format!("'{button}' to take effect"), 3.0, 0.2, |a| Ok(took(a)?.then_some(()))).is_ok() {
                return Ok(());
            }
        }
        Ok(())
    }

    fn closed(&mut self) -> R<bool> {
        Ok(!self.has(RUN)?)
    }

    fn gone(&mut self, name: &str) -> R<()> {
        self.wait(&format!("'{name}' to go"), 10.0, 0.2, |a| Ok((!a.has(name)?).then_some(())))
    }

    fn close_dialog(&mut self) -> R<()> {
        self.press(CANCEL, Self::closed)?;
        self.gone(RUN)
    }

    fn type_text(&mut self, field: &str, text: &str) -> R<()> {
        // One input per frame or two: a key sent in the frame of the click lands before the field
        // has the keyboard and goes elsewhere.
        self.click(&format!("plugin_dialog:field:{field}"))?;
        for (method, params) in [("ui.key", json!({"key": "A", "ctrl": true})), ("ui.text", json!({"text": text})), ("ui.key", json!({"key": "Tab"}))]
        {
            self.call(method, params, true)?;
            sleep(0.15);
        }
        Ok(())
    }

    fn pick(&mut self, field: &str, option: &str) -> R<()> {
        self.click(&format!("plugin_dialog:field:{field}"))?;
        let suffix = format!(":{option}");
        let row = self.wait(&format!("option '{option}'"), 30.0, 0.2, |a| Ok(a.handles("dialog:")?.into_keys().find(|n| n.ends_with(&suffix))))?;
        self.click(&row)
    }

    fn shot(&mut self, name: &str) {
        let path = self.shots.join(format!("{name}.png"));
        let _ = self.call("ui.screenshot", json!({"path": path}), false);
        // SolidCraft 0.64.0 reports the handles of tall dialogs 28-42 px too high for ~0.3 s after a screenshot.
        sleep(0.5);
    }

    fn messages(&mut self) -> R<Vec<Value>> {
        Ok(self.call("ui.messages", json!({}), true)?["result"]["messages"].as_array().cloned().unwrap_or_default())
    }

    fn bodies(&mut self) -> R<Vec<(String, String)>> {
        let got = self.call("document.inspect", json!({"measure": true}), true)?;
        let mut out: Vec<(String, String)> = got["result"]["bodies"]
            .as_array()
            .map(|bs| {
                bs.iter()
                    .map(|b| {
                        let corners: Vec<Value> =
                            ["min", "max"].iter().flat_map(|k| b["bbox"][k].as_array().cloned().unwrap_or_default()).map(|v| round3(&v)).collect();
                        (text_of(&b["name"]), json!([round3(&b["volume_mm3"]), corners]).to_string())
                    })
                    .collect()
            })
            .unwrap_or_default();
        out.sort();
        Ok(out)
    }

    fn state(&mut self) -> R<State> {
        let bodies = self.bodies()?;
        let got = self.execute("inspect.measure", json!({}))?;
        let result = &got["result"];
        let masses = sorted_keys(result.get("bodies").unwrap_or(result)).to_string();
        Ok(State { bodies, masses })
    }
}

/// Whether a field shows, given the other fields' values (its `x-solidcraft-visible-when`).
fn visible(prop: &Value, values: &Map<String, Value>) -> bool {
    fn holds(c: &Value, values: &Map<String, Value>) -> bool {
        if let Some(inner) = c.get("not") {
            return !holds(inner, values);
        }
        values.get(c["field"].as_str().unwrap_or("")).unwrap_or(&Value::Null) == &c["eq"]
    }
    prop.get("x-solidcraft-visible-when").is_none_or(|c| holds(c, values))
}

fn option_title(prop: &Value, value: &str) -> R<String> {
    let options = prop["oneOf"].as_array().cloned().unwrap_or_default();
    match options.iter().find(|o| o["const"] == value) {
        Some(o) => Ok(o["title"].as_str().unwrap_or(value).to_string()),
        None => failed(format!("no option '{value}' in {}", text_of(&prop["title"]))),
    }
}

fn show_bodies(bodies: &[(String, String)]) -> String {
    bodies.iter().map(|(n, rest)| format!("{n} {rest}")).collect::<Vec<_>>().join(", ")
}

/// What the run needs from the manifest and the command line.
struct Plan {
    entries: HashMap<String, Value>,
    first_entry: String,
    groups: Vec<Value>,
    only: HashSet<String>,
    missing: Vec<String>,
    scratch: PathBuf,
    bar: PathBuf,
}

impl Plan {
    fn entry(&self, name: &str) -> &Value {
        self.entries.get(name).unwrap_or(&Value::Null)
    }

    fn title(&self, name: &str) -> String {
        text_of(&self.entry(name)["input_schema"]["title"])
    }
}

pub(crate) fn run(root: &Path, args: &[String]) -> Result<(), String> {
    let (mut keep, mut only, mut package, mut logs) = (false, None, root.join("target/package/gen-design-engine"), None);
    let mut it = args.iter();
    while let Some(a) = it.next() {
        let mut value = || it.next().cloned().ok_or_else(|| USAGE.to_string());
        match a.as_str() {
            "--keep" => keep = true,
            "--only" => only = Some(value()?),
            "--package" => package = PathBuf::from(value()?),
            "--logs" => logs = Some(PathBuf::from(value()?)),
            _ => return Err(USAGE.to_string()),
        }
    }
    if !package.join("plugin.wasm").exists() {
        return Err(format!("no package at {}: run cargo xtask build first", package.display()));
    }
    for tool in ["gnome-shell", "dbus-run-session", "dconf", "solidcraft"] {
        if !on_path(tool) {
            return Err(format!("missing: {tool}"));
        }
    }
    let manifest: Value = serde_json::from_str(&crate::read(&package.join("plugin.json"))?).map_err(|e| format!("plugin.json: {e}"))?;
    let entry_list = manifest["runtime"]["entries"].as_array().cloned().unwrap_or_default();
    let runs: HashSet<&str> = RUNS.iter().map(|(n, _)| *n).collect();
    let only: HashSet<String> = only.map_or_else(|| runs.iter().map(|n| (*n).to_string()).collect(), |o| o.split(',').map(String::from).collect());
    let mut unknown: Vec<&String> = only.iter().filter(|n| !runs.contains(n.as_str())).collect();
    if !unknown.is_empty() {
        unknown.sort();
        return Err(format!("unknown entries: {}", unknown.iter().map(|s| s.as_str()).collect::<Vec<_>>().join(", ")));
    }
    let mut missing: Vec<String> = entry_list.iter().map(|e| text_of(&e["name"])).filter(|n| !runs.contains(n.as_str())).collect();
    missing.sort();
    let logs = match logs {
        Some(l) => l,
        None => temp_dir("gde-ui-test-logs.")?,
    };
    at_path(&logs, std::fs::create_dir_all(&logs))?;
    let scratch = temp_dir("gde-ui-test.")?;
    let plan = Plan {
        first_entry: entry_list.first().map(|e| text_of(&e["name"])).unwrap_or_default(),
        entries: entry_list.iter().map(|e| (text_of(&e["name"]), e.clone())).collect(),
        groups: manifest["runtime"]["ribbon_groups"].as_array().cloned().unwrap_or_default(),
        only,
        missing,
        scratch: scratch.clone(),
        bar: root.join("plugin-tests/bar-6061.sc"), // 100 x 10 x 5 mm aluminium bar, body "Bar"
    };
    let version = Command::new("solidcraft-cli")
        .arg("--version")
        .output()
        .map(|o| String::from_utf8_lossy(&o.stdout).split_whitespace().last().unwrap_or("?").to_string())
        .unwrap_or_else(|_| "?".into());
    println!("SolidCraft {version}, plugin {}; screenshots: {}", text_of(&manifest["version"]), logs.display());

    let mut results: Vec<(String, bool)> = Vec::new();
    let mut shell = HiddenShell::new(&scratch);
    let mut app = App::new(&scratch, &shell.display, &package, &logs);
    if let Err(e) = checks(&mut shell, &mut app, &plan, &mut results) {
        results.push(("setup".into(), false));
        println!("FAIL  setup: {}", e.text());
    }
    app.stop();
    shell.stop();
    if keep {
        println!("scratch kept: {}", scratch.display());
    } else {
        let _ = std::fs::remove_dir_all(&scratch);
    }
    let fails = results.iter().filter(|(_, ok)| !ok).count();
    println!("\n{} passed, {fails} failed   (screenshots: {})", results.len() - fails, logs.display());
    if fails > 0 || results.is_empty() { Err(format!("{fails} UI check(s) failed")) } else { Ok(()) }
}

fn check(app: &mut App, results: &mut Vec<(String, bool)>, name: &str, f: impl FnOnce(&mut App) -> R<String>) {
    let t0 = Instant::now();
    let clicks = app.reclicks;
    match f(app) {
        Ok(mut note) => {
            let again = app.reclicks - clicks;
            if again > 0 {
                if !note.is_empty() {
                    note.push_str("; ");
                }
                note.push_str(&format!("{again} button click(s) repeated"));
            }
            results.push((name.to_string(), true));
            let note = if note.is_empty() { note } else { format!("  {note}") };
            println!("PASS  {name}  ({:.1} s){note}", t0.elapsed().as_secs_f64());
        }
        Err(e) => {
            results.push((name.to_string(), false));
            println!("FAIL  {name}: {}", e.text());
            app.shot(&format!("FAIL-{}", name.replace([' ', '/'], "-")));
            app.key("Escape"); // close a stuck menu or dialog before the next check
            app.key("Escape");
            if app.has(CANCEL).unwrap_or(false) {
                let _ = app.press(CANCEL, App::closed);
            }
        }
    }
}

fn checks(shell: &mut HiddenShell, app: &mut App, plan: &Plan, results: &mut Vec<(String, bool)>) -> R<()> {
    shell.start()?;
    app.start()?;
    app.call("ui.window", json!({"action": "maximize"}), true)?; // the tallest dialog fits without scrolling
    app.call("ui.icon_audit", json!({"reset": true}), false)?;
    let group_handles: Vec<String> = (0..plan.groups.len()).map(|i| format!("toolbar:plugin_group:{PLUGIN}:{i}")).collect();
    app.wait("the plugin's ribbon groups", 60.0, 0.2, |a| {
        let shown = a.handles("toolbar:plugin_group")?;
        Ok(group_handles.iter().all(|g| shown.contains_key(g)).then_some(()))
    })?;
    if !plan.missing.is_empty() {
        results.push(("every entry has a test here".into(), false));
        println!("FAIL  entries without a UI test in xtask/src/ui_test.rs RUNS: {}", plan.missing.join(", "));
    }
    let tools = app.execute("plugin.tools", json!({"name": format!("{PLUGIN}.{}", plan.first_entry)}))?;
    let approval = tools["result"]["tools"][0]["approval"].clone();
    app.shot("00-start");

    let mut place: HashMap<String, (String, String)> = HashMap::new(); // entry -> (group handle, menu row title)
    for (i, group) in plan.groups.iter().enumerate() {
        let names: Vec<String> = group["entries"].as_array().map(|es| es.iter().map(text_of).collect()).unwrap_or_default();
        let label = format!("ribbon group '{}' lists {} entries", text_of(&group["label"]), names.len());
        let handle = &group_handles[i];
        check(app, results, &label, |a| {
            a.click(handle)?;
            let titles: Vec<String> = names.iter().map(|e| plan.title(e)).collect();
            let mut rows: Vec<(f64, String)> = a
                .handles("menu:")?
                .into_iter()
                .filter_map(|(n, (_, y))| n.strip_prefix("menu:").filter(|t| titles.iter().any(|x| x == t)).map(|t| (y, t.to_string())))
                .collect();
            rows.sort_by(|p, q| p.0.total_cmp(&q.0));
            let shown: Vec<String> = rows.into_iter().map(|(_, t)| t).collect();
            if shown != titles {
                return failed(format!("menu shows {shown:?}, expected {titles:?}"));
            }
            for (e, t) in names.iter().zip(&titles) {
                place.insert(e.clone(), (handle.clone(), t.clone()));
            }
            a.shot(&format!("01-group-{i}"));
            a.call("ui.key", json!({"key": "Escape"}), true)?;
            a.gone(&format!("menu:{}", titles.first().map_or("", String::as_str)))?;
            Ok(String::new())
        });
    }

    // The bar every read entry works on (and that apply-material paints).
    let bar = plan.scratch.join("bar-6061.sc");
    at_path(&bar, std::fs::copy(&plan.bar, &bar))?;
    app.execute("doc.open", json!({"path": bar}))?;
    app.wait("the bar design", 30.0, 0.2, |a| Ok(a.bodies()?.iter().any(|(n, _)| n == "Bar").then_some(())))?;

    for (entry, spec) in RUNS {
        if !plan.only.contains(*entry) {
            continue;
        }
        let Some((group, title)) = place.get(*entry).cloned() else {
            results.push((format!("{entry}: in a ribbon group"), false));
            println!("FAIL  {entry}: not in any ribbon group");
            continue;
        };
        let open = |a: &mut App| -> R<()> {
            a.click(&group)?;
            a.click(&format!("menu:{title}"))?;
            a.at(RUN, 10.0).map(|_| ())
        };
        check(app, results, &format!("{entry}: dialog fields + Cancel"), |a| dialog_check(a, plan, entry, &open));
        check(app, results, &format!("{entry}: Run from the dialog"), |a| {
            // SolidCraft 0.64 cannot report a plugin dialog's field values over control, so the read-back is
            // the part built: if it differs from a direct call, a typed value was lost (seen in long runs).
            // Both runs are undone by then, so the dialog is opened, filled and run again, up to 3 tries.
            let mut lost: Vec<String> = Vec::new();
            for attempt in 1..=3 {
                match run_once(a, plan, entry, spec, &approval, &open) {
                    Ok(done) => {
                        let before = lost.last().map(|m| format!(" (passed on try {attempt}; before: {})", m.lines().next().unwrap_or("")));
                        return Ok(done + &before.unwrap_or_default());
                    }
                    Err(Fail::Mistyped(m)) => lost.push(m),
                    Err(e) => return Err(e),
                }
            }
            failed(lost.iter().enumerate().map(|(i, m)| format!("try {}: {m}", i + 1)).collect::<Vec<_>>().join("\n"))
        });
    }

    check(app, results, "plugin icons drawn", |a| {
        let audit = a.call("ui.icon_audit", json!({"stop": true}), false)?;
        if !truthy(&audit["ok"]) {
            return Ok("icon audit not available in this SolidCraft".into());
        }
        // every icon drawn since the start: {name, master, placeholder}
        let drawn = audit["result"]["requested"].as_array().cloned().unwrap_or_default();
        let ours: Vec<&Value> = drawn.iter().filter(|i| text_of(&i["name"]).contains(PLUGIN)).collect();
        if ours.is_empty() {
            return failed("none of the plugin's icons was drawn");
        }
        let bad: Vec<String> = ours.iter().filter(|i| truthy(&i["placeholder"])).map(|i| text_of(&i["name"])).collect();
        if !bad.is_empty() {
            return failed(format!("plugin icons drawn as placeholders: {bad:?}"));
        }
        Ok(format!("{} plugin icons drawn, none a placeholder", ours.len()))
    });
    Ok(())
}

fn dialog_check(a: &mut App, plan: &Plan, entry: &str, open: &dyn Fn(&mut App) -> R<()>) -> R<String> {
    let props = plan.entry(entry)["input_schema"]["properties"].as_object().cloned().unwrap_or_default();
    let defaults: Map<String, Value> = props.iter().map(|(k, p)| (k.clone(), p.get("default").cloned().unwrap_or(Value::Null))).collect();
    let expected: Vec<String> = props.iter().filter(|(_, p)| visible(p, &defaults)).map(|(k, _)| k.clone()).collect();
    let before = a.state()?;
    open(a)?;
    let mut fields: Vec<(String, (f64, f64))> = a.handles("plugin_dialog:field:")?.into_iter().collect();
    fields.sort_by(|p, q| p.1.1.total_cmp(&q.1.1));
    let shown: Vec<String> = fields.into_iter().filter_map(|(n, _)| n.splitn(3, ':').nth(2).map(String::from)).collect();
    a.shot(&format!("02-dialog-{entry}"));
    if shown != expected {
        return failed(format!("fields shown {shown:?}, expected {expected:?}"));
    }
    a.close_dialog()?;
    if a.state()? != before {
        return failed("Cancel changed the design");
    }
    Ok(format!("{} fields", shown.len()))
}

fn run_once(a: &mut App, plan: &Plan, entry: &str, spec: &Spec, approval: &Value, open: &dyn Fn(&mut App) -> R<()>) -> R<String> {
    let e = plan.entry(entry);
    let props = &e["input_schema"]["properties"];
    let before = a.state()?;
    let seen = a.messages()?.len();
    open(a)?;
    let fill = |a: &mut App| -> R<()> {
        for (field, value) in spec.pick {
            a.pick(field, &option_title(&props[*field], value)?)?;
        }
        for (field, text) in spec.typed {
            a.type_text(field, text)?;
        }
        Ok(())
    };
    if let Err(err) = fill(a) {
        // a field or option not on screen in time: close the dialog unchanged and fill it again
        // (Escape first closes an open dropdown list)
        a.key("Escape");
        sleep(0.3);
        if a.has(CANCEL)? {
            a.close_dialog()?;
        }
        if a.state()? != before {
            return failed(format!("filling the dialog failed ({}) and closing it changed the design", err.text()));
        }
        return Err(Fail::Mistyped(format!("filling the dialog failed: {}", err.text())));
    }
    a.shot(&format!("03-filled-{entry}"));
    // A read result adds a Result box above the buttons, so Run moves ~190 px (Close is always
    // there); more than the 28 px a handle jumps by now and then.
    let (_, run_y) = a.at(RUN, 10.0)?;
    let shown = |a: &mut App| -> R<bool> { Ok(a.handles(RUN)?.get(RUN).is_none_or(|now| (now.1 - run_y).abs() > 80.0)) };
    let filled = a.messages()?.len(); // filling can post messages too (picking a material creates it)
    a.press(RUN, |a| Ok(a.messages()?.len() > filled || a.state()? != before || shown(a)?))?;
    let edits = e["effect"] == "edit";
    let job = truthy(&e["job"]);
    a.wait(&format!("{entry} to finish"), 600.0, 0.5, |a| {
        let new: Vec<Value> = a.messages()?.into_iter().skip(seen).collect();
        if let Some(bad) = new.iter().find(|m| truthy(&m["error"])) {
            return failed(format!("error message: {}", text_of(&bad["text"])));
        }
        let done = if job {
            new.iter().any(|m| text_of(&m["text"]).contains("finished"))
        } else if edits {
            a.state()? != before
        } else {
            shown(a)?
        };
        Ok(done.then_some(()))
    })?;
    sleep(0.5);
    a.shot(&format!("04-result-{entry}"));
    if !edits {
        a.close_dialog()?; // the Close button
        if a.state()? != before {
            return failed("a read entry changed the design");
        }
        return Ok("result shown".into());
    }
    if a.has(CANCEL)? {
        a.press(CANCEL, App::closed)?;
    }
    let after_ui = a.state()?;
    if after_ui == before {
        return failed("Run finished but the design did not change");
    }
    a.execute("edit.undo", json!({}))?;
    if a.state()? != before {
        return failed("one Undo did not take the whole run back");
    }
    // The same values as a direct call: the dialog must have sent what was typed.
    let mut params = Map::new();
    for (field, value) in spec.pick {
        params.insert((*field).to_string(), json!(value));
    }
    for (field, text) in spec.typed {
        let number = || text.parse::<f64>().map_err(|err| Fail::Failed(format!("{field} = {text}: {err}")));
        let value = match props[*field]["type"].as_str() {
            Some("integer") => json!(number()? as i64),
            Some("number") => json!(number()?),
            _ => json!(text),
        };
        params.insert((*field).to_string(), value);
    }
    let params = Value::Object(params);
    a.execute(&format!("{PLUGIN}.{entry}"), json!({"approval": approval, "params": params}))?;
    let after_direct = a.state()?;
    a.execute("edit.undo", json!({}))?;
    if after_ui != after_direct {
        return Err(Fail::Mistyped(format!(
            "the dialog's result differs from a direct call with {params}:\n  dialog {}\n  direct {}",
            show_bodies(&after_ui.bodies),
            show_bodies(&after_direct.bodies)
        )));
    }
    let added = after_ui.bodies.len() as i64 - before.bodies.len() as i64;
    Ok(format!("{added} body(ies) added, same as a direct call, one Undo takes it back"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn helpers() {
        let values: Map<String, Value> = [("kind".to_string(), json!("shelf"))].into_iter().collect();
        assert!(visible(&json!({}), &values));
        assert!(visible(&json!({"x-solidcraft-visible-when": {"field": "kind", "eq": "shelf"}}), &values));
        assert!(!visible(&json!({"x-solidcraft-visible-when": {"not": {"field": "kind", "eq": "shelf"}}}), &values));
        assert!(!visible(&json!({"x-solidcraft-visible-when": {"field": "other", "eq": 1}}), &values));
        assert_eq!(round3(&json!(-0.0001)).to_string(), "0.0");
        assert_eq!(round3(&json!(1.23456)), json!(1.235));
        assert_eq!(sorted_keys(&json!({"b": 1, "a": {"d": 2, "c": 3}})).to_string(), r#"{"a":{"c":3,"d":2},"b":1}"#);
        assert!(truthy(&json!("x")) && !truthy(&json!("")) && !truthy(&Value::Null) && !truthy(&json!(0)));
    }
}
