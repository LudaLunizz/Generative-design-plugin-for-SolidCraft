#!/usr/bin/env python3
"""Press the plugin's buttons in the real SolidCraft app, the way a person would.

Starts a hidden GNOME Shell (headless, a virtual monitor nobody sees), starts a second SolidCraft
in it with its own scratch settings and the plugin package just built, and drives the real window
over SolidCraft's control channel: real pointer clicks on the ribbon groups, the menu rows, the
dialog fields, dropdown options and Run / Cancel, and typed text. It checks that

  - every ribbon group is there and its menu lists its entries, in order, by their titles
  - every entry's dialog opens from its menu row, shows the fields it should, in the declared
    order (fields hidden by a condition stay hidden), and Cancel closes it without changing anything
  - Run works for every entry with values typed and picked in the dialog: read entries show a
    result, edit entries change the design, and the part built from the dialog is the same as a
    direct call with the same values (so the dialog sent what was typed and the defaults agree)
  - one Undo takes a whole run back
  - no error message, and no plugin icon drawn as a placeholder

Your own SolidCraft, its settings, plugins and designs are never touched, and no window appears
on your desktop. Screenshots of every dialog and result go to the log folder.

  tests/ui-test.py              (after cargo xtask build or run-all's package stage; about 1 to 2 minutes)
  tests/ui-test.py --keep       keep the scratch folder (settings, logs of the hidden shell and app)
  tests/ui-test.py --only quick-design,materials
Exit status 0 only when every check passed.
"""
import argparse
import json
import os
import shutil
import signal
import socket
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PKG = ROOT / "target/package/gen-design-engine"
PLUGIN = "gen-design-engine"
BAR = ROOT / "plugin-tests/bar-6061.sc"  # 100 x 10 x 5 mm aluminium bar, body "Bar"
RUNTIME = Path(os.environ.get("XDG_RUNTIME_DIR", f"/run/user/{os.getuid()}"))
SCREEN = (2560, 2000)  # tall, so the longest dialog (Optimise plate) fits without scrolling

# What each entry's Run does in the dialog: dropdowns to pick (field -> option value), text to
# type (field -> text), and the same values for the direct call it is compared with.
RUNS = {
    "stress-check": {"type": {"fixed": "-x", "load": "+x", "force_y": "-100", "resolution": "120"}},
    "material-report": {},
    "materials": {"pick": {"family": "metal"}},
    "solver-benchmark": {"type": {"nx": "40", "ny": "20", "iterations": "10"}},
    "apply-material": {"pick": {"material": "steel-s235jr"}, "type": {"body": "Bar"}},
    "quick-design": {"pick": {"kind": "shelf"}, "type": {"weight_kg": "3"}},
    "bar-bracket": {"type": {"reach_mm": "120"}},
    "optimise-block": {"type": {"cells": "12", "iterations": "20"}},
    "optimise-plate": {"type": {"width_mm": "120", "height_mm": "60", "cells": "40", "iterations": "30"}},
}


class Failed(Exception):
    pass


class Mistyped(Failed):
    """The dialog built something else than a direct call with the typed values: a value did not land."""


def wait_for(what, probe, timeout=30.0, step=0.2):
    end = time.monotonic() + timeout
    while True:
        got = probe()
        if got:
            return got
        if time.monotonic() > end:
            raise Failed(f"timed out after {timeout:.0f} s waiting for {what}")
        time.sleep(step)


class HiddenShell:
    """gnome-shell --headless on a virtual monitor, with its own dconf and folders."""

    def __init__(self, scratch: Path):
        self.dir = scratch / "shell"
        self.display = f"wayland-gde-ui-{os.getpid()}"
        self.proc = None

    def start(self):
        d = self.dir
        for sub in ("config", "data", "state", "cache"):
            (d / sub).mkdir(parents=True, exist_ok=True)
        ext = d / "data/gnome-shell/extensions/gde-ui-test@local"
        ext.mkdir(parents=True)
        (ext / "metadata.json").write_text(json.dumps({"uuid": "gde-ui-test@local", "name": "gde ui test",
                                                       "description": "test only, hidden shell", "shell-version": ["50"]}))
        # No overview at start (it keeps windows off screen), and a stage repaint every 33 ms: a
        # headless virtual monitor only repaints on its own input, so an app driven over its
        # control channel would otherwise wait forever for its next frame.
        (ext / "extension.js").write_text(
            "import GLib from 'gi://GLib';\n"
            "import * as Main from 'resource:///org/gnome/shell/ui/main.js';\n"
            "export default class {\n"
            "  enable() {\n"
            "    Main.sessionMode.hasOverview = false;\n"
            "    Main.layoutManager.connect('startup-complete', () => { Main.sessionMode.hasOverview = true; Main.overview.hide(); });\n"
            "    this._tick = GLib.timeout_add(GLib.PRIORITY_DEFAULT, 33, () => { global.stage.queue_redraw(); return GLib.SOURCE_CONTINUE; });\n"
            "  }\n"
            "  disable() { if (this._tick) GLib.source_remove(this._tick); }\n"
            "}\n")
        (d / "settings.ini").write_text(
            "[org/gnome/shell]\nenabled-extensions=['gde-ui-test@local']\ndisable-user-extensions=false\n"
            "welcome-dialog-last-shown-version='999'\n\n"
            "[org/gnome/desktop/session]\nidle-delay=uint32 0\n\n"
            "[org/gnome/desktop/screensaver]\nlock-enabled=false\n")
        (d / "dconf-profile").write_text("user-db:gdeui\n")
        # The isolation must be in the environment BEFORE dbus-run-session starts, or the test's
        # dconf service writes the real ~/.config/dconf/user.
        env = dict(os.environ, XDG_CONFIG_HOME=str(d / "config"), XDG_DATA_HOME=str(d / "data"),
                   XDG_STATE_HOME=str(d / "state"), XDG_CACHE_HOME=str(d / "cache"), DCONF_PROFILE=str(d / "dconf-profile"))
        for k in ("WAYLAND_DISPLAY", "DISPLAY", "DBUS_SESSION_BUS_ADDRESS"):
            env.pop(k, None)
        self.real_dconf = self._real_dconf_mtime()
        script = ('dconf load / < "$0/settings.ini" && echo $$ > "$0/shell.pid" && '
                  f'exec gnome-shell --headless --virtual-monitor {SCREEN[0]}x{SCREEN[1]} --wayland-display {self.display} > "$0/shell.log" 2>&1')
        self.proc = subprocess.Popen(["dbus-run-session", "--", "bash", "-c", script, str(d)], env=env,
                                     stdout=subprocess.DEVNULL, stderr=open(d / "bus.log", "w"), start_new_session=True)
        wait_for("the hidden shell's display", lambda: (RUNTIME / self.display).exists(), 40)
        time.sleep(2)

    @staticmethod
    def _real_dconf_mtime():
        p = Path.home() / ".config/dconf/user"
        return p.stat().st_mtime if p.exists() else None

    def stop(self):
        pid_file = self.dir / "shell.pid"
        if pid_file.exists():
            pid = int(pid_file.read_text() or 0)
            try:
                if self.display in Path(f"/proc/{pid}/cmdline").read_bytes().replace(b"\0", b" ").decode():
                    os.kill(pid, signal.SIGKILL)  # a headless gnome-shell ignores SIGTERM
            except (OSError, ValueError):
                pass
        if self.proc:
            try:
                os.killpg(self.proc.pid, signal.SIGKILL)
            except OSError:
                pass
            self.proc.wait(10)
        for leftover in (RUNTIME / self.display, RUNTIME / f"{self.display}.lock"):
            leftover.unlink(missing_ok=True)
        clear_crash_guard_flag()
        if self._real_dconf_mtime() != self.real_dconf:
            print("WARNING: the real ~/.config/dconf/user changed while the hidden shell ran")


def clear_crash_guard_flag():
    """Every gnome-shell writes $XDG_RUNTIME_DIR/gnome-shell-disable-extensions at start and removes
    it after 60 s. A test shell stopped sooner leaves it, and the REAL shell's next failure would
    then turn off all extensions. Remove it unless the real shell itself started under 70 s ago."""
    flag = RUNTIME / "gnome-shell-disable-extensions"
    if not flag.exists():
        return
    for pid in subprocess.run(["pgrep", "-u", str(os.getuid()), "-x", "gnome-shell"], capture_output=True, text=True).stdout.split():
        try:
            if b"--mode=" not in Path(f"/proc/{pid}/cmdline").read_bytes():
                continue
            age = int(subprocess.run(["ps", "-o", "etimes=", "-p", pid], capture_output=True, text=True).stdout.strip() or 999)
        except (OSError, ValueError):
            continue
        if age < 70:
            return
    flag.unlink(missing_ok=True)


class App:
    """A second SolidCraft in the hidden shell, with scratch settings and the built plugin."""

    def __init__(self, scratch: Path, display: str, package: Path):
        self.package = package
        self.home = scratch / "app"
        self.display = display
        self.port = free_port()
        self.proc = None
        self.sock = None

    def start(self):
        h = self.home
        for sub in ("home", "config", "data", "state", "cache"):
            (h / sub).mkdir(parents=True, exist_ok=True)
        plugins = h / "data/solidcraft/plugins"
        plugins.mkdir(parents=True)
        shutil.copytree(self.package, plugins / PLUGIN)  # the folder named after the id, as Install does
        env = {"HOME": str(h / "home"), "PATH": "/usr/bin:/bin", "XDG_RUNTIME_DIR": str(RUNTIME),
               "WAYLAND_DISPLAY": self.display, "XDG_CONFIG_HOME": str(h / "config"), "XDG_DATA_HOME": str(h / "data"),
               "XDG_STATE_HOME": str(h / "state"), "XDG_CACHE_HOME": str(h / "cache"), "LANG": "C.UTF-8"}
        # no session bus: nothing reaches your desktop's portals, notifications or the running app
        self.proc = subprocess.Popen(["solidcraft", "--new-instance", "--control", str(self.port)], env=env,
                                     stdout=open(h / "app.log", "w"), stderr=subprocess.STDOUT, start_new_session=True)
        token = h / f"data/solidcraft/control/{self.port}.token"
        wait_for("SolidCraft's control channel", lambda: self.proc.poll() is not None or token.exists(), 60)
        if self.proc.poll() is not None:
            raise Failed(f"SolidCraft exited at start, log: {h / 'app.log'}")
        self.sock = socket.create_connection(("127.0.0.1", self.port), timeout=900)
        self.io = self.sock.makefile("rw")
        self.token = token.read_text().strip()
        self.n = 0

    def call(self, method, params=None, ok=True):
        self.n += 1
        req = {"id": self.n, "method": method, "params": params or {}}
        if self.n == 1:
            req["token"] = self.token
        self.io.write(json.dumps(req) + "\n")
        self.io.flush()
        line = self.io.readline()
        if not line:
            raise Failed(f"SolidCraft closed the control channel on {method}, log: {self.home / 'app.log'}")
        reply = json.loads(line)
        if ok and not reply.get("ok"):
            raise Failed(f"{method} {json.dumps(params)[:200]} refused: {reply.get('error')}")
        return reply

    def execute(self, command, params=None, ok=True):
        return self.call("engine.execute", {"command": command, "params": params or {}}, ok)

    def stop(self):
        if self.proc and self.proc.poll() is None:
            try:
                self.call("app.quit", ok=False)
                self.proc.wait(15)
            except (Failed, OSError, subprocess.TimeoutExpired, ValueError):
                pass
        if self.proc and self.proc.poll() is None:
            os.killpg(self.proc.pid, signal.SIGKILL)
            self.proc.wait(10)


def free_port():
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


class Ui:
    """What a person does: look at the screen (published handles), click, type."""

    def __init__(self, app: App, shots: Path):
        self.app = app
        self.shots = shots
        self.reclicks = 0

    def handles(self, prefix):
        return {h["name"]: (h["x"], h["y"]) for h in self.app.call("ui.handles", {"prefix": prefix})["result"]}

    def at(self, name, timeout=10):
        # SolidCraft 0.64 now and then reports a tall dialog's handles 28 px off for a frame, and a
        # click there misses the button: take a position only when two reads agree.
        def steady():
            first = self.handles(name).get(name)
            time.sleep(0.05)
            return first if first and first == self.handles(name).get(name) else None
        return wait_for(f"'{name}' on screen", steady, timeout)

    def click(self, name, timeout=10):
        x, y = self.at(name, timeout)
        self.app.call("ui.click", {"x": x, "y": y})
        time.sleep(0.25)

    def press(self, button, took, tries=3, wait=3.0):
        # In long runs SolidCraft 0.64 now and then drops a click on a dialog's Run or Cancel: click
        # again while nothing shows it landed. A Run click while one runs is ignored, so no double run.
        for i in range(tries):
            if i:
                if button not in self.handles(button):
                    return
                self.reclicks += 1
            self.click(button)
            try:
                wait_for(f"'{button}' to take effect", took, wait)
                return
            except Failed:
                pass

    def closed(self):
        return "plugin_dialog:run" not in self.handles("plugin_dialog:run")

    def gone(self, name, timeout=10):
        wait_for(f"'{name}' to go", lambda: name not in self.handles(name), timeout)

    def type(self, field, text):
        # One input per frame or two: a key sent in the frame of the click lands before the field
        # has the keyboard and goes elsewhere.
        self.click(f"plugin_dialog:field:{field}")
        for method, params in (("ui.key", {"key": "A", "ctrl": True}), ("ui.text", {"text": text}), ("ui.key", {"key": "Tab"})):
            self.app.call(method, params)
            time.sleep(0.15)

    def pick(self, field, option):
        self.click(f"plugin_dialog:field:{field}")
        row = wait_for(f"option '{option}'", lambda: next((n for n in self.handles("dialog:") if n.endswith(f":{option}")), None))
        self.click(row)

    def shot(self, name):
        self.app.call("ui.screenshot", {"path": str(self.shots / f"{name}.png")}, ok=False)
        # SolidCraft 0.64.0 reports the handles of tall dialogs 28-42 px too high for ~0.3 s after a screenshot.
        time.sleep(0.5)

    def messages(self):
        return self.app.call("ui.messages")["result"]["messages"]


def visible(prop, values):
    cond = prop.get("x-solidcraft-visible-when")

    def holds(c):
        if "not" in c:
            return not holds(c["not"])
        return values.get(c["field"]) == c["eq"]
    return cond is None or holds(cond)


def option_title(prop, value):
    for o in prop.get("oneOf", []):
        if o.get("const") == value:
            return o.get("title", value)
    raise Failed(f"no option {value!r} in {prop.get('title')}")


def state(app):
    """The design as the checks compare it: each body's name, volume and box, and the masses."""
    return bodies(app), masses(app)


def bodies(app):
    got = app.call("document.inspect", {"measure": True})["result"]
    return sorted((b["name"], round(b["volume_mm3"], 3), tuple(round(v, 3) for v in b["bbox"]["min"] + b["bbox"]["max"]))
                                   for b in got["bodies"])


def masses(app):
    got = app.execute("inspect.measure", {})["result"]
    return json.dumps(got.get("bodies", got), sort_keys=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--keep", action="store_true", help="keep the scratch folder")
    ap.add_argument("--only", help="comma-separated entry names")
    ap.add_argument("--package", type=Path, default=PKG, help=f"plugin folder to test (default: {PKG})")
    ap.add_argument("--logs", help="folder for screenshots (default: a new /tmp/gde-ui-test-logs.* folder)")
    args = ap.parse_args()
    if not (args.package / "plugin.wasm").exists():
        sys.exit(f"no package at {args.package}: run cargo xtask build first")
    for tool in ("gnome-shell", "dbus-run-session", "dconf", "solidcraft"):
        if not shutil.which(tool):
            sys.exit(f"missing: {tool}")
    manifest = json.loads((args.package / "plugin.json").read_text())
    entries = {e["name"]: e for e in manifest["runtime"]["entries"]}
    groups = manifest["runtime"]["ribbon_groups"]
    only = set(args.only.split(",")) if args.only else set(RUNS)
    if unknown := only - set(RUNS):
        sys.exit(f"unknown entries: {', '.join(sorted(unknown))}")
    missing = set(entries) - set(RUNS)
    logs = Path(args.logs) if args.logs else Path(tempfile.mkdtemp(prefix="gde-ui-test-logs."))
    logs.mkdir(parents=True, exist_ok=True)
    scratch = Path(tempfile.mkdtemp(prefix="gde-ui-test."))
    print(f"SolidCraft {subprocess.run(['solidcraft-cli', '--version'], capture_output=True, text=True).stdout.split()[-1]}, "
          f"plugin {manifest['version']}; screenshots: {logs}")
    results = []

    def check(name, fn):
        t0 = time.monotonic()
        clicks = ui.reclicks
        try:
            note = fn() or ""
            if again := ui.reclicks - clicks:
                note += f"{'; ' if note else ''}{again} button click(s) repeated"
            results.append((name, True))
            print(f"PASS  {name}  ({time.monotonic() - t0:.1f} s){'  ' + note if note else ''}")
        except Failed as e:
            results.append((name, False))
            print(f"FAIL  {name}: {e}")
            ui.shot(f"FAIL-{name.replace(' ', '-').replace('/', '-')}")
            for key in ("Escape", "Escape"):  # close a stuck menu or dialog before the next check
                app.call("ui.key", {"key": key}, ok=False)
            if "plugin_dialog:cancel" in ui.handles("plugin_dialog:cancel"):
                ui.press("plugin_dialog:cancel", ui.closed)

    shell = HiddenShell(scratch)
    app = App(scratch, shell.display, args.package)
    ui = Ui(app, logs)
    try:
        shell.start()
        app.start()
        app.call("ui.window", {"action": "maximize"})  # the tallest dialog fits without scrolling
        app.call("ui.icon_audit", {"reset": True}, ok=False)
        group_handles = [f"toolbar:plugin_group:{PLUGIN}:{i}" for i in range(len(groups))]
        wait_for("the plugin's ribbon groups", lambda: all(h in ui.handles("toolbar:plugin_group") for h in group_handles), 60)
        if missing:
            results.append(("every entry has a test here", False))
            print(f"FAIL  entries without a UI test in tests/ui-test.py RUNS: {', '.join(sorted(missing))}")
        approval = app.execute("plugin.tools", {"name": f"{PLUGIN}.{next(iter(entries))}"})["result"]["tools"][0]["approval"]
        ui.shot("00-start")

        where = {}  # entry -> (group handle, menu row title)

        def ribbon_group(i, group):
            def run():
                ui.click(group_handles[i])
                rows = ui.handles("menu:")
                titles = [entries[e]["input_schema"]["title"] for e in group["entries"]]
                shown = sorted((xy[1], n[len("menu:"):]) for n, xy in rows.items() if n[len("menu:"):] in titles)
                if [t for _, t in shown] != titles:
                    raise Failed(f"menu shows {[t for _, t in shown]}, expected {titles}")
                for e in group["entries"]:
                    where[e] = (group_handles[i], entries[e]["input_schema"]["title"])
                ui.shot(f"01-group-{i}")
                app.call("ui.key", {"key": "Escape"})
                ui.gone(f"menu:{titles[0]}")
            return run

        for i, g in enumerate(groups):
            check(f"ribbon group '{g['label']}' lists {len(g['entries'])} entries", ribbon_group(i, g))

        # The bar every read entry works on (and that apply-material paints).
        bar = scratch / "bar-6061.sc"
        shutil.copy(BAR, bar)
        app.execute("doc.open", {"path": str(bar)})
        wait_for("the bar design", lambda: any(b[0] == "Bar" for b in bodies(app)), 30)

        def open_dialog(entry):
            group, title = where[entry]
            ui.click(group)
            ui.click(f"menu:{title}")
            ui.at("plugin_dialog:run")

        def dialog_check(entry):
            def run():
                schema = entries[entry]["input_schema"]
                props = schema["properties"]
                defaults = {k: p.get("default") for k, p in props.items()}
                expected = [k for k in props if visible(props[k], defaults)]
                before = state(app)
                open_dialog(entry)
                fields = ui.handles("plugin_dialog:field:")
                shown = [n.split(":", 2)[2] for n, _ in sorted(fields.items(), key=lambda kv: kv[1][1])]
                ui.shot(f"02-dialog-{entry}")
                if shown != expected:
                    raise Failed(f"fields shown {shown}, expected {expected}")
                ui.press("plugin_dialog:cancel", ui.closed)
                ui.gone("plugin_dialog:run")
                if state(app) != before:
                    raise Failed("Cancel changed the design")
                return f"{len(shown)} fields"
            return run

        def run_check(entry):
            # SolidCraft 0.64 cannot report a plugin dialog's field values over control, so the read-back is
            # the part built: if it differs from a direct call, a typed value was lost (seen in long runs).
            # Both runs are undone by then, so the dialog is opened, filled and run again, up to 3 tries.
            def run():
                lost = []
                for attempt in range(1, 4):
                    try:
                        done = once()
                    except Mistyped as e:
                        lost.append(str(e))
                        if attempt == 3:
                            raise Failed("\n".join(f"try {i}: {m}" for i, m in enumerate(lost, 1))) from None
                        continue
                    return done + (f" (passed on try {attempt}; before: {lost[-1].splitlines()[0]})" if lost else "")

            def once():
                spec = RUNS[entry]
                e = entries[entry]
                props = e["input_schema"]["properties"]
                before = state(app)
                seen = len(ui.messages())
                open_dialog(entry)
                try:
                    for field, value in spec.get("pick", {}).items():
                        ui.pick(field, option_title(props[field], value))
                    for field, text in spec.get("type", {}).items():
                        ui.type(field, text)
                except Failed as e:
                    # a field or option not on screen in time: close the dialog unchanged and fill it again
                    # (Escape first closes an open dropdown list)
                    app.call("ui.key", {"key": "Escape"}, ok=False)
                    time.sleep(0.3)
                    if "plugin_dialog:cancel" in ui.handles("plugin_dialog:cancel"):
                        ui.press("plugin_dialog:cancel", ui.closed)
                        ui.gone("plugin_dialog:run")
                    if state(app) != before:
                        raise Failed(f"filling the dialog failed ({e}) and closing it changed the design") from None
                    raise Mistyped(f"filling the dialog failed: {e}") from None
                ui.shot(f"03-filled-{entry}")
                # A read result adds a Result box above the buttons, so Run moves ~190 px (Close is
                # always there); more than the 28 px a handle jumps by now and then.
                run_at = ui.at("plugin_dialog:run")

                def shown():
                    now = ui.handles("plugin_dialog:run").get("plugin_dialog:run")
                    return now is None or abs(now[1] - run_at[1]) > 80
                filled = len(ui.messages())  # filling can post messages too (picking a material creates it)
                ui.press("plugin_dialog:run", lambda: ui.messages()[filled:] or state(app) != before or shown())
                edits = e.get("effect") == "edit"
                job = bool(e.get("job"))

                def finished():
                    new = ui.messages()[seen:]
                    if bad := [m["text"] for m in new if m.get("error")]:
                        raise Failed(f"error message: {bad[0]}")
                    if job:
                        return any("finished" in m["text"] for m in new)
                    if edits:
                        return state(app) != before
                    return shown()
                wait_for(f"{entry} to finish", finished, 600, 0.5)
                time.sleep(0.5)
                ui.shot(f"04-result-{entry}")
                if not edits:
                    ui.press("plugin_dialog:cancel", ui.closed)  # the Close button
                    ui.gone("plugin_dialog:run")
                    if state(app) != before:
                        raise Failed("a read entry changed the design")
                    return "result shown"
                if "plugin_dialog:cancel" in ui.handles("plugin_dialog:cancel"):
                    ui.press("plugin_dialog:cancel", ui.closed)
                after_ui = state(app)
                if after_ui == before:
                    raise Failed("Run finished but the design did not change")
                app.execute("edit.undo")
                if state(app) != before:
                    raise Failed("one Undo did not take the whole run back")
                # The same values as a direct call: the dialog must have sent what was typed.
                params = {**spec.get("pick", {}), **{k: (float(v) if props[k].get("type") in ("number", "integer") else v)
                                                     for k, v in spec.get("type", {}).items()}}
                params = {k: (int(v) if props[k].get("type") == "integer" else v) for k, v in params.items()}
                app.execute(f"{PLUGIN}.{entry}", {"approval": approval, "params": params})
                after_direct = state(app)
                app.execute("edit.undo")
                if after_ui != after_direct:
                    raise Mistyped(f"the dialog's result differs from a direct call with {params}:\n  dialog {after_ui[0]}\n  direct {after_direct[0]}")
                added = len(after_ui[0]) - len(before[0])
                return f"{added} body(ies) added, same as a direct call, one Undo takes it back"
            return run

        for entry in RUNS:
            if entry in only and entry in where:
                check(f"{entry}: dialog fields + Cancel", dialog_check(entry))
                check(f"{entry}: Run from the dialog", run_check(entry))
            elif entry in only:
                results.append((f"{entry}: in a ribbon group", False))
                print(f"FAIL  {entry}: not in any ribbon group")

        def icons():
            audit = app.call("ui.icon_audit", {"stop": True}, ok=False)
            if not audit.get("ok"):
                return "icon audit not available in this SolidCraft"
            # every icon drawn since the start: {name, master, placeholder}
            ours = [i for i in audit["result"]["requested"] if PLUGIN in i["name"]]
            if not ours:
                raise Failed("none of the plugin's icons was drawn")
            if bad := [i["name"] for i in ours if i["placeholder"]]:
                raise Failed(f"plugin icons drawn as placeholders: {bad}")
            return f"{len(ours)} plugin icons drawn, none a placeholder"
        check("plugin icons drawn", icons)
    except Failed as e:
        results.append(("setup", False))
        print(f"FAIL  setup: {e}")
    finally:
        app.stop()
        shell.stop()
        if args.keep:
            print(f"scratch kept: {scratch}")
        else:
            shutil.rmtree(scratch, ignore_errors=True)
    fails = sum(1 for _, ok in results if not ok)
    print(f"\n{len(results) - fails} passed, {fails} failed   (screenshots: {logs})")
    sys.exit(1 if fails or not results else 0)


if __name__ == "__main__":
    main()
