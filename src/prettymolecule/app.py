"""Local browser app for prettymolecule.

`prettymolecule --interactive` (with no structure given) starts a small web
server on 127.0.0.1 and opens it in the browser. Type a SMILES or InChI string,
tweak the settings, and get the flat 2D view, the pseudo-3D ball-and-stick view
and an interactive 3D viewer side by side.

Only the standard library is used for the server. The interactive viewer loads
3Dmol.js from a CDN in the browser, so that panel needs internet access.
"""
from __future__ import annotations

import dataclasses
import functools
import json
import re
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

from .core import (
    VIEWER_JS_URL,
    _interactive_entry,
    _json_for_script,
    _parse_structure,
    molecule_from_smiles,
    render_svg,
)

MAX_INPUT_CHARS = 2000
MAX_HEAVY_ATOMS = 150          # conformer search gets slow beyond this
MAX_BODY_BYTES = 64 * 1024
_COLOR_RE = re.compile(r"^(#[0-9a-fA-F]{3,8}|[A-Za-z]{3,20})$")

DEFAULTS = {
    "hydrogens": "polar",
    "ball_size": 1.0,
    "rx": 22.0,
    "ry": -22.0,
    "rz": 0.0,
    "perspective": 0.25,
    "background": "",          # "" = transparent
    "confs": 20,
    "seed": 7,
    "width": 500,
    "height": 400,
}

# Single source of truth for both the form the browser builds and the
# server-side validation / clamping.
SETTINGS = [
    {"key": "hydrogens", "label": "Hydrogens", "kind": "select", "options": ["none", "polar", "all"]},
    {"key": "ball_size", "label": "Ball size", "kind": "range", "min": 0.2, "max": 2.5, "step": 0.05},
    {"key": "rx", "label": "Tilt X (deg)", "kind": "range", "min": -360, "max": 360, "step": 1},
    {"key": "ry", "label": "Tilt Y (deg)", "kind": "range", "min": -360, "max": 360, "step": 1},
    {"key": "rz", "label": "Rotate (deg)", "kind": "range", "min": -360, "max": 360, "step": 1},
    {"key": "perspective", "label": "Perspective", "kind": "range", "min": 0, "max": 1, "step": 0.01},
    {"key": "background", "label": "Background", "kind": "text", "placeholder": "transparent"},
    {"key": "confs", "label": "Conformers", "kind": "number", "min": 1, "max": 50, "step": 1, "int": True},
    {"key": "seed", "label": "Seed", "kind": "number", "min": 0, "max": 999999, "step": 1, "int": True},
    {"key": "width", "label": "Width (px)", "kind": "number", "min": 200, "max": 1600, "step": 10, "int": True},
    {"key": "height", "label": "Height (px)", "kind": "number", "min": 200, "max": 1600, "step": 10, "int": True},
]


# --------------------------------------------------------------------------
# Request handling (no HTTP here, so it can be tested directly)
# --------------------------------------------------------------------------
def clean_settings(raw: dict) -> dict:
    """Validate and clamp settings from the browser; missing keys use DEFAULTS."""
    out = {}
    for spec in SETTINGS:
        key = spec["key"]
        value = raw.get(key, DEFAULTS[key])
        kind = spec["kind"]
        if kind == "select":
            if value not in spec["options"]:
                raise ValueError(f"{spec['label']}: must be one of {', '.join(spec['options'])}")
            out[key] = value
        elif kind == "text":
            value = ("" if value is None else str(value)).strip()
            if value and not _COLOR_RE.match(value):
                raise ValueError(f"{spec['label']}: use a colour name or #hex value, or leave empty")
            out[key] = value or None
        else:
            try:
                num = float(value)
            except (TypeError, ValueError):
                raise ValueError(f"{spec['label']}: not a number") from None
            if num != num or num in (float("inf"), float("-inf")):
                raise ValueError(f"{spec['label']}: not a finite number")
            num = min(max(num, spec["min"]), spec["max"])
            out[key] = int(round(num)) if spec.get("int") else num
    return out


@functools.lru_cache(maxsize=32)
def _molecules(text: str, seed: int, confs: int):
    """Expensive part (conformer search), cached so slider drags stay fast."""
    from rdkit.Chem import rdMolDescriptors

    parsed = _parse_structure(text)
    heavy = parsed.GetNumHeavyAtoms()
    if heavy > MAX_HEAVY_ATOMS:
        raise ValueError(f"Molecule too large for the app ({heavy} heavy atoms, limit {MAX_HEAVY_ATOMS}).")
    formula = rdMolDescriptors.CalcMolFormula(parsed)
    mol3 = molecule_from_smiles(text, seed=seed, n_confs=confs)
    mol2 = molecule_from_smiles(text, flat=True)
    return mol3, mol2, formula, heavy


def render_request(payload: dict) -> dict:
    """Turn a browser request into the three views. Raises ValueError for bad input."""
    if not isinstance(payload, dict):
        raise ValueError("Bad request.")
    text = str(payload.get("structure") or "").strip()
    if not text:
        raise ValueError("Enter a SMILES or InChI string.")
    if len(text) > MAX_INPUT_CHARS:
        raise ValueError(f"Input too long (limit {MAX_INPUT_CHARS} characters).")
    raw_settings = payload.get("settings") or {}
    if not isinstance(raw_settings, dict):
        raise ValueError("Bad request.")
    s = clean_settings(raw_settings)
    name = re.sub(r"[\r\n]+", " ", str(payload.get("name") or "")).strip()[:80]

    mol3, mol2, formula, heavy = _molecules(text, s["seed"], s["confs"])
    mol3 = dataclasses.replace(mol3, name=name)
    mol2 = dataclasses.replace(mol2, name=name)

    common = dict(
        width=s["width"], height=s["height"], hydrogens=s["hydrogens"],
        background=s["background"], ball_size=s["ball_size"],
    )
    svg_3d = render_svg(mol3, rx=s["rx"], ry=s["ry"], rz=s["rz"], perspective=s["perspective"], **common)
    svg_2d = render_svg(mol2, flat=True, **common)
    viewer = _interactive_entry(mol3, s["hydrogens"], s["ball_size"])
    return {
        "name": name,
        "formula": formula,
        "heavy_atoms": heavy,
        "background": s["background"],
        "svg_2d": svg_2d,
        "svg_3d": svg_3d,
        "viewer": {"block": viewer["block"], "styles": viewer["styles"]},
    }


# --------------------------------------------------------------------------
# HTTP server
# --------------------------------------------------------------------------
_ALLOWED_HOSTS = {"127.0.0.1", "localhost"}


class _Handler(BaseHTTPRequestHandler):
    server_version = "prettymolecule"

    def log_message(self, format, *args):  # keep the terminal quiet
        pass

    # -- helpers --
    def _host_ok(self) -> bool:
        host = (self.headers.get("Host") or "").rsplit(":", 1)[0]
        if host not in _ALLOWED_HOSTS:           # blocks DNS-rebinding
            return False
        origin = self.headers.get("Origin")
        return origin is None or origin == f"http://{self.headers.get('Host')}"

    def _send(self, code: int, body: bytes, ctype: str):
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.end_headers()
        self.wfile.write(body)

    def _json(self, code: int, obj: dict):
        self._send(code, json.dumps(obj).encode(), "application/json")

    # -- routes --
    def do_GET(self):
        if not self._host_ok():
            return self._json(403, {"error": "forbidden"})
        if self.path.split("?", 1)[0] in ("/", "/index.html"):
            return self._send(200, self.server.page, "text/html; charset=utf-8")
        if self.path == "/favicon.ico":
            return self._send(204, b"", "image/x-icon")
        self._json(404, {"error": "not found"})

    def do_POST(self):
        if not self._host_ok():
            return self._json(403, {"error": "forbidden"})
        if self.path != "/api/render":
            return self._json(404, {"error": "not found"})
        if not (self.headers.get("Content-Type") or "").startswith("application/json"):
            return self._json(415, {"error": "expected application/json"})
        try:
            length = int(self.headers.get("Content-Length") or 0)
        except ValueError:
            return self._json(400, {"error": "bad Content-Length"})
        if length > MAX_BODY_BYTES:
            return self._json(413, {"error": "request too large"})
        try:
            payload = json.loads(self.rfile.read(length) or b"{}")
        except ValueError:
            return self._json(400, {"error": "invalid JSON"})
        try:
            self._json(200, render_request(payload))
        except ValueError as e:
            self._json(422, {"error": str(e)})
        except Exception as e:                    # e.g. embedding failure
            self._json(500, {"error": f"{type(e).__name__}: {e}"})


def make_server(defaults: dict | None = None, port: int = 0, viewer_src: str = VIEWER_JS_URL):
    """Create (but don't start) the server. port=0 picks a free port."""
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")      # parse errors go back to the browser, not the terminal
    cfg = {**DEFAULTS, **{k: v for k, v in (defaults or {}).items() if k in DEFAULTS}}
    if cfg.get("background") is None:
        cfg["background"] = ""
    httpd = ThreadingHTTPServer(("127.0.0.1", port), _Handler)
    httpd.page = build_page(cfg, viewer_src).encode()
    return httpd


def serve(defaults: dict | None = None, port: int = 0, open_browser: bool = True,
          viewer_src: str = VIEWER_JS_URL) -> None:
    """Run the app until Ctrl+C."""
    httpd = make_server(defaults, port, viewer_src)
    url = f"http://127.0.0.1:{httpd.server_address[1]}/"
    print(f"prettymolecule app running at {url}  (Ctrl+C to stop)", flush=True)
    if open_browser:
        threading.Timer(0.3, webbrowser.open, args=(url,)).start()
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\nstopped")
    finally:
        httpd.server_close()


# --------------------------------------------------------------------------
# The page
# --------------------------------------------------------------------------
def build_page(cfg: dict, viewer_src: str = VIEWER_JS_URL) -> str:
    import html as _html

    boot = _json_for_script({"defaults": cfg, "schema": SETTINGS})
    return (_PAGE
            .replace("__VIEWER_SRC__", _html.escape(viewer_src, quote=True))
            .replace("__BOOT__", boot))


_PAGE = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>prettymolecule</title>
<style>
  :root { --bg:#ffffff; --fg:#1b1b1b; --muted:#6b6b6b; --card:#f6f6f6; --line:#dcdcdc; --accent:#26A8DC; --err:#c0392b; color-scheme: light dark; }
  @media (prefers-color-scheme: dark) { :root { --bg:#17171a; --fg:#eee; --muted:#9a9a9a; --card:#222226; --line:#3a3a40; --err:#ff7b6b; } }
  * { box-sizing: border-box; }
  body { margin:0; padding:24px; background:var(--bg); color:var(--fg); font:15px/1.4 system-ui,sans-serif; }
  h1 { font-size:18px; margin:0 0 12px; }
  .card { background:var(--card); border-radius:12px; padding:14px; margin-bottom:16px; }
  .row { display:flex; gap:8px; flex-wrap:wrap; }
  input[type=text], input[type=number], select { background:var(--bg); color:var(--fg); border:1px solid var(--line); border-radius:8px; padding:8px 10px; font:inherit; min-width:0; }
  #structure { flex:1 1 380px; font-family:ui-monospace,monospace; }
  #name { flex:0 1 180px; }
  button { background:var(--accent); color:#fff; border:0; border-radius:8px; padding:8px 16px; font:inherit; cursor:pointer; }
  button.ghost { background:transparent; color:var(--fg); border:1px solid var(--line); padding:4px 10px; font-size:13px; }
  button:disabled { opacity:.45; cursor:default; }
  details { margin-top:12px; }
  summary { cursor:pointer; color:var(--muted); }
  .settings { display:grid; grid-template-columns:repeat(auto-fill,minmax(210px,1fr)); gap:10px 18px; margin:12px 0 8px; }
  .field { display:flex; flex-direction:column; gap:3px; font-size:13px; color:var(--muted); }
  .field .ctl { display:flex; gap:8px; align-items:center; color:var(--fg); }
  .field input[type=range] { flex:1; min-width:0; }
  .field output { min-width:3.2em; text-align:right; font-variant-numeric:tabular-nums; }
  .field input[type=text], .field input[type=number], .field select { width:100%; }
  #status { margin-top:10px; min-height:1.4em; font-size:13px; color:var(--muted); }
  #status.err { color:var(--err); }
  .views { display:grid; grid-template-columns:repeat(auto-fit,minmax(340px,1fr)); gap:16px; }
  figure { margin:0; background:var(--card); border-radius:12px; padding:12px; min-width:0; }
  figcaption { display:flex; justify-content:space-between; align-items:center; margin-bottom:8px; font-weight:600; }
  .fig svg { width:100%; height:auto; display:block; }
  .fig, .viewer { min-height:200px; }
  .viewer { position:relative; width:100%; height:420px; border-radius:8px; overflow:hidden; }
  .empty { color:var(--muted); font-size:13px; padding:12px 4px; }
  .hint { color:var(--muted); font-size:12px; margin-top:6px; }
</style>
<script src="__VIEWER_SRC__"></script>
</head>
<body>
<h1>prettymolecule</h1>

<section class="card">
  <div class="row">
    <input type="text" id="structure" autofocus autocomplete="off" spellcheck="false"
           placeholder="SMILES or InChI, e.g. CCC(C)N1C(=O)NC(C)=C(Br)C1=O">
    <input type="text" id="name" autocomplete="off" placeholder="name (optional)">
    <button id="go">Render</button>
  </div>
  <details open>
    <summary>Settings</summary>
    <div class="settings" id="settings"></div>
    <button class="ghost" id="reset" type="button">Reset to defaults</button>
  </details>
  <div id="status" role="status" aria-live="polite"></div>
</section>

<main class="views">
  <figure>
    <figcaption>2D <button class="ghost" id="dl2d" disabled>Download SVG</button></figcaption>
    <div class="fig" id="svg2d"><div class="empty">Enter a structure above.</div></div>
  </figure>
  <figure>
    <figcaption>3D style <button class="ghost" id="dl3d" disabled>Download SVG</button></figcaption>
    <div class="fig" id="svg3d"><div class="empty">Enter a structure above.</div></div>
  </figure>
  <figure>
    <figcaption>Interactive</figcaption>
    <div class="viewer" id="viewer"><div class="empty">Enter a structure above.</div></div>
    <div class="hint">Drag to rotate · scroll to zoom · right-drag to pan</div>
  </figure>
</main>

<script>
(function () {
  var BOOT = __BOOT__;
  var DEFAULTS = BOOT.defaults, SCHEMA = BOOT.schema;
  var byId = function (id) { return document.getElementById(id); };
  var controls = {};
  var last = null, lastViewerKey = null, viewer = null, seq = 0, timer = null;

  // ---- settings form, built from the server's schema ----
  function fmt(spec, v) {
    var step = String(spec.step || 1), dec = (step.split(".")[1] || "").length;
    return Number(v).toFixed(dec);
  }
  SCHEMA.forEach(function (spec) {
    var wrap = document.createElement("label");
    wrap.className = "field";
    wrap.appendChild(document.createTextNode(spec.label));
    var ctl = document.createElement("div");
    ctl.className = "ctl";
    var el, out = null;
    if (spec.kind === "select") {
      el = document.createElement("select");
      spec.options.forEach(function (o) {
        var opt = document.createElement("option");
        opt.value = opt.textContent = o;
        el.appendChild(opt);
      });
    } else {
      el = document.createElement("input");
      el.type = spec.kind === "range" ? "range" : spec.kind === "number" ? "number" : "text";
      if (spec.kind !== "text") { el.min = spec.min; el.max = spec.max; el.step = spec.step; }
      if (spec.placeholder) el.placeholder = spec.placeholder;
      if (spec.kind === "range") out = document.createElement("output");
    }
    el.id = "s_" + spec.key;
    controls[spec.key] = {el: el, spec: spec, out: out};
    ctl.appendChild(el);
    if (out) ctl.appendChild(out);
    wrap.appendChild(ctl);
    byId("settings").appendChild(wrap);
    el.addEventListener(spec.kind === "range" || spec.kind === "text" ? "input" : "change", function () {
      if (out) out.textContent = fmt(spec, el.value);
      schedule();
    });
  });

  function applyDefaults() {
    SCHEMA.forEach(function (spec) {
      var c = controls[spec.key], v = DEFAULTS[spec.key];
      c.el.value = v === null || v === undefined ? "" : v;
      if (c.out) c.out.textContent = fmt(spec, c.el.value);
    });
  }
  function readSettings() {
    var s = {};
    SCHEMA.forEach(function (spec) {
      var v = controls[spec.key].el.value;
      s[spec.key] = (spec.kind === "range" || spec.kind === "number") ? Number(v) : v;
    });
    return s;
  }

  // ---- status / errors ----
  function status(msg, isErr) {
    var el = byId("status");
    el.textContent = msg || "";
    el.className = isErr ? "err" : "";
  }

  // ---- rendering ----
  function schedule() {
    clearTimeout(timer);
    if (!byId("structure").value.trim()) return;
    timer = setTimeout(render, 300);
  }

  function render() {
    clearTimeout(timer);
    var structure = byId("structure").value.trim();
    if (!structure) { status("Enter a SMILES or InChI string.", true); return; }
    var mine = ++seq;
    status("Rendering…");
    fetch("/api/render", {
      method: "POST",
      headers: {"Content-Type": "application/json"},
      body: JSON.stringify({structure: structure, name: byId("name").value, settings: readSettings()})
    }).then(function (r) {
      return r.json().then(function (data) { return {ok: r.ok, data: data, text: r.statusText}; });
    }).then(function (res) {
      if (mine !== seq) return;                 // a newer request superseded this one
      if (!res.ok) { status(res.data.error || res.text, true); return; }
      show(res.data);
    }).catch(function (e) {
      if (mine === seq) status("Request failed: " + e, true);
    });
  }

  function show(d) {
    last = d;
    byId("svg2d").innerHTML = d.svg_2d;
    byId("svg3d").innerHTML = d.svg_3d;
    byId("dl2d").disabled = byId("dl3d").disabled = false;
    status(d.formula + " · " + d.heavy_atoms + " heavy atoms");
    var key = JSON.stringify(d.viewer) + "|" + (d.background || "");
    if (key !== lastViewerKey) { lastViewerKey = key; updateViewer(d); }  // keep the user's view when only the tilt changed
  }

  function updateViewer(d) {
    var el = byId("viewer");
    if (typeof $3Dmol === "undefined") {
      el.textContent = "The interactive viewer (3Dmol.js) could not be loaded. It needs internet access.";
      return;
    }
    if (!viewer) {                       // probe once, not on every update
      var probe = document.createElement("canvas");
      if (!(probe.getContext("webgl") || probe.getContext("experimental-webgl"))) {
        el.textContent = "The interactive viewer needs WebGL, which is not available in this browser.";
        return;
      }
    }
    try {
      var bg = d.background || "white", alpha = d.background ? 1 : 0;
      if (!viewer) { el.textContent = ""; viewer = $3Dmol.createViewer(el, {backgroundColor: bg, backgroundAlpha: alpha}); }
      viewer.removeAllModels();
      viewer.setBackgroundColor(bg, alpha);
      viewer.addModel(d.viewer.block, "sdf");
      d.viewer.styles.forEach(function (s) {
        viewer.setStyle({elem: s.elem}, {stick: {color: s.color, radius: 0.15}, sphere: {color: s.color, radius: s.radius}});
      });
      viewer.zoomTo();
      viewer.render();
    } catch (e) {
      viewer = null;
      el.textContent = "The interactive viewer failed to start: " + e;
    }
  }
  window.addEventListener("resize", function () { if (viewer) { viewer.resize(); viewer.render(); } });

  // ---- downloads ----
  function download(svg, suffix) {
    var base = (last && last.name) || "molecule";
    var a = document.createElement("a");
    a.href = URL.createObjectURL(new Blob([svg], {type: "image/svg+xml"}));
    a.download = base.replace(/[^A-Za-z0-9_.-]+/g, "_") + "_" + suffix + ".svg";
    document.body.appendChild(a); a.click(); a.remove();
    setTimeout(function () { URL.revokeObjectURL(a.href); }, 1000);
  }
  byId("dl2d").addEventListener("click", function () { if (last) download(last.svg_2d, "2d"); });
  byId("dl3d").addEventListener("click", function () { if (last) download(last.svg_3d, "3d"); });

  // ---- wiring ----
  byId("go").addEventListener("click", render);
  byId("structure").addEventListener("keydown", function (e) { if (e.key === "Enter") render(); });
  byId("name").addEventListener("input", schedule);
  byId("reset").addEventListener("click", function () { applyDefaults(); schedule(); });
  applyDefaults();
})();
</script>
</body></html>
"""
