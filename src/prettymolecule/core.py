#!/usr/bin/env python3
"""
prettymolecule - turn a SMILES string into a flat, "ball-and-stick" SVG / HTML figure.

Style (sampled from the reference images):
  * flat coloured circles with a thin black outline, no shading
  * thin bonds with a black outline, each bond coloured half-and-half by the
    two atoms it connects; double / triple bonds are drawn as parallel lines
  * only polar hydrogens (N-H, O-H, S-H) are shown, as small light-grey balls
  * drawn from a real 3D conformer with a slight tilt + depth sorting so the
    molecule looks 3D rather than like a flat 2D diagram

Requirements:  pip install rdkit numpy

Usage:
  python prettymolecule.py "CCC(C)N1C(=O)NC(C)=C(Br)C1=O" -o bromacil.svg
  python prettymolecule.py "SMILES1" "SMILES2" --html gallery.html
  python prettymolecule.py --file molecules.txt --outdir figures/      # "SMILES  optional name" per line
  python prettymolecule.py "<smiles>" --ball-size 0.7 -o small_balls.svg
  python prettymolecule.py "<smiles>" --2D -o flat.svg                 # flat, no 3D look
  python prettymolecule.py "<smiles>" --rx 30 --ry -40 --hydrogens all --png out.png

The renderer (render_svg) does not depend on RDKit; only molecule_from_smiles does.
"""
from __future__ import annotations

import argparse
import html as _html
import json
import math
import os
import re
import sys
from dataclasses import dataclass

import numpy as np

# --------------------------------------------------------------------------
# Colour scheme (sampled from the reference images)
# --------------------------------------------------------------------------
PALETTE = {
    "C": "#909090",
    "N": "#26A8DC",
    "O": "#DB3333",
    "Br": "#E4B158",
    "S": "#F3DB52",
    "Cl": "#00957D",
    "H": "#D1D1D1",
    # not in the references - chosen to sit well next to the above
    "F": "#8FD16B",
    "I": "#A06BC8",
    "P": "#E8873A",
    "B": "#E9A39A",
    "Si": "#B9A98C",
    "Se": "#D8A33D",
}
DEFAULT_COLOR = "#B07FD0"
OUTLINE = "#111111"
POLAR_H_PARENTS = {"N", "O", "S", "P", "Se"}

# radii in Angstrom-equivalent units (scaled together with the geometry)
R_HEAVY = 0.38
R_H = 0.23


# --------------------------------------------------------------------------
# Data model
# --------------------------------------------------------------------------
@dataclass
class Molecule:
    symbols: list          # element symbol per atom
    coords: np.ndarray     # (n, 3) in Angstrom
    bonds: list            # (i, j, order) with order in {1, 2, 3}
    name: str = ""

    def neighbours(self, i):
        return [b[1] if b[0] == i else b[0] for b in self.bonds if i in b[:2]]


# --------------------------------------------------------------------------
# RDKit front end: SMILES -> 3D molecule
# --------------------------------------------------------------------------
def _parse_structure(text: str):
    """RDKit mol (no explicit Hs, largest fragment only) from a SMILES or InChI string."""
    try:
        from rdkit import Chem
    except ImportError:
        sys.exit("RDKit is required for structure parsing:  pip install rdkit")

    text = text.strip()
    if text.startswith("InChI="):
        mol = Chem.MolFromInchi(text)
    else:
        mol = Chem.MolFromSmiles(text)
    if mol is None:
        raise ValueError(f"Could not parse SMILES/InChI: {text!r}")

    # keep only the largest fragment (strips counter-ions / solvent)
    frags = Chem.GetMolFrags(mol, asMols=True)
    if len(frags) > 1:
        mol = max(frags, key=lambda m: m.GetNumHeavyAtoms())
    return mol


def molecule_from_smiles(smiles: str, seed: int = 7, n_confs: int = 20, name: str = "", flat: bool = False) -> Molecule:
    """Build a Molecule from a SMILES or InChI string (the InChI is detected by its 'InChI=' prefix)."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = _parse_structure(smiles)

    mol = Chem.AddHs(mol)

    if flat:
        # 2D depiction: standard flat structure-diagram layout, no 3D conformer
        from rdkit.Chem import rdDepictor
        rdDepictor.SetPreferCoordGen(True)
        rdDepictor.Compute2DCoords(mol)
        best = 0
    else:
        params = AllChem.ETKDGv3()
        params.randomSeed = seed
        params.numThreads = 0
        cids = list(AllChem.EmbedMultipleConfs(mol, n_confs, params))
        if not cids:
            params.useRandomCoords = True
            cids = list(AllChem.EmbedMultipleConfs(mol, n_confs, params))
        if not cids:
            raise RuntimeError("3D embedding failed for this molecule")

        best = cids[0]
        try:
            if AllChem.MMFFHasAllMoleculeParams(mol):
                res = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=2000, numThreads=0)
            else:
                res = AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=2000, numThreads=0)
            energies = [e for _, e in res]
            best = cids[int(np.argmin(energies))]
        except Exception:
            pass  # keep the unoptimised conformer


    Chem.Kekulize(mol, clearAromaticFlags=True)   # aromatic -> explicit single/double
    xyz = np.array(mol.GetConformer(best).GetPositions(), dtype=float)
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    bonds = []
    for b in mol.GetBonds():
        order = int(round(b.GetBondTypeAsDouble()))
        bonds.append((b.GetBeginAtomIdx(), b.GetEndAtomIdx(), max(1, min(3, order))))
    return Molecule(symbols, xyz, bonds, name)


# --------------------------------------------------------------------------
# Geometry helpers
# --------------------------------------------------------------------------
def _rot(axis: str, deg: float) -> np.ndarray:
    a = math.radians(deg)
    c, s = math.cos(a), math.sin(a)
    if axis == "x":
        return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
    if axis == "y":
        return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def orient(xyz: np.ndarray, weights_mask: np.ndarray, rx: float, ry: float, rz: float) -> np.ndarray:
    """Centre, align principal axes (long axis -> x, short -> z), then tilt."""
    centre = xyz[weights_mask].mean(axis=0)
    c = xyz - centre
    cov = c[weights_mask].T @ c[weights_mask]
    w, v = np.linalg.eigh(cov)
    v = v[:, np.argsort(w)[::-1]]           # descending variance
    if np.linalg.det(v) < 0:                # keep handedness (don't mirror chirality)
        v[:, 2] *= -1
    p = c @ v
    R = _rot("z", rz) @ _rot("y", ry) @ _rot("x", rx)
    return p @ R.T


def _f(x: float) -> str:
    return f"{x:.2f}".rstrip("0").rstrip(".")


# --------------------------------------------------------------------------
# SVG renderer
# --------------------------------------------------------------------------
def _visible_atoms(mol: Molecule, hydrogens: str) -> list:
    """Per-atom visibility under the 'none' | 'polar' | 'all' hydrogen policy."""
    n = len(mol.symbols)
    show = [True] * n
    if hydrogens != "all":
        for i, s in enumerate(mol.symbols):
            if s != "H":
                continue
            nb = mol.neighbours(i)
            polar = hydrogens == "polar" and any(mol.symbols[j] in POLAR_H_PARENTS for j in nb)
            show[i] = polar
    return show


def render_svg(
    mol: Molecule,
    width: int = 500,
    height: int = 400,
    hydrogens: str = "polar",      # "none" | "polar" | "all"
    rx: float = 22.0,
    ry: float = -22.0,
    rz: float = 0.0,
    perspective: float = 0.25,
    background: str | None = None,  # None = transparent
    padding: int = 24,
    max_bond_px: float = 54.0,
    title: str | None = None,
    ball_size: float = 1.0,    # multiplier for atom radii (1.0 = default)
    flat: bool = False,        # True = pure 2D: no tilt, no perspective, no PCA rotation
) -> str:
    n = len(mol.symbols)

    # ---- which atoms to draw -------------------------------------------
    show = _visible_atoms(mol, hydrogens)
    shown_idx = [i for i in range(n) if show[i]]
    heavy_mask = np.array([mol.symbols[i] != "H" for i in range(n)])
    if not heavy_mask.any():
        heavy_mask[:] = True

    # ---- orient + perspective (all in Angstrom units) -------------------
    if flat:
        p = np.asarray(mol.coords, float).copy()
        p -= p[heavy_mask].mean(axis=0)
        p[:, 2] = 0.0
        perspective = 0.0
    else:
        p = orient(np.asarray(mol.coords, float), heavy_mask, rx, ry, rz)
    extent = max(np.ptp(p[shown_idx], axis=0).max(), 1.0)
    D = extent / max(perspective, 1e-6) if perspective > 0 else 1e9
    f = D / (D - p[:, 2])                      # perspective factor per atom
    x, y, z = p[:, 0] * f, -p[:, 1] * f, p[:, 2]   # SVG y points down
    rad = np.array([(R_H if s == "H" else R_HEAVY) for s in mol.symbols]) * f * ball_size

    # ---- fit to canvas ----------------------------------------------------
    sel = np.array(shown_idx)
    x0, x1 = (x[sel] - rad[sel]).min(), (x[sel] + rad[sel]).max()
    y0, y1 = (y[sel] - rad[sel]).min(), (y[sel] + rad[sel]).max()
    bw, bh = max(x1 - x0, 1e-3), max(y1 - y0, 1e-3)
    s = min((width - 2 * padding) / bw, (height - 2 * padding) / bh, max_bond_px / 1.5)
    ox = (width - s * (x0 + x1)) / 2
    oy = (height - s * (y0 + y1)) / 2
    X, Y, R = x * s + ox, y * s + oy, rad * s

    b_px = 1.5 * s                              # typical bond length in px
    atom_stroke = max(1.0, 0.032 * b_px)

    items = []   # (depth, kind, svg)   kind 0 = bond, 1 = atom

    # ---- bonds ----------------------------------------------------------
    for (i, j, order) in mol.bonds:
        if not (show[i] and show[j]):
            continue
        dx, dy = X[j] - X[i], Y[j] - Y[i]
        L = math.hypot(dx, dy)
        if L < 1e-6:
            continue
        ux, uy = dx / L, dy / L
        nx, ny = -uy, ux
        mid_f = (f[i] + f[j]) / 2

        # trim so the bond never paints into its own atom discs
        t_i, t_j = 0.8 * R[i], 0.8 * R[j]
        if t_i + t_j >= L:
            continue
        sx, sy = X[i] + ux * t_i, Y[i] + uy * t_i
        ex, ey = X[j] - ux * t_j, Y[j] - uy * t_j
        mx, my = (X[i] + X[j]) / 2, (Y[i] + Y[j]) / 2

        if order == 1:
            offs, w_in = [0.0], 0.050 * b_px
        elif order == 2:
            offs, w_in = [-0.085 * b_px, 0.085 * b_px], 0.045 * b_px
        else:
            offs, w_in = [-0.135 * b_px, 0.0, 0.135 * b_px], 0.040 * b_px
        w_in *= mid_f
        w_out = w_in + 2 * max(0.9, 0.022 * b_px)

        col_i = PALETTE.get(mol.symbols[i], DEFAULT_COLOR)
        col_j = PALETTE.get(mol.symbols[j], DEFAULT_COLOR)

        parts = []
        for o in offs:
            ax, ay = sx + nx * o, sy + ny * o
            bx, by = ex + nx * o, ey + ny * o
            cx, cy = mx + nx * o, my + ny * o
            parts.append(
                f'<line x1="{_f(ax)}" y1="{_f(ay)}" x2="{_f(bx)}" y2="{_f(by)}" '
                f'stroke="{OUTLINE}" stroke-width="{_f(w_out)}"/>'
            )
            parts.append(
                f'<line x1="{_f(ax)}" y1="{_f(ay)}" x2="{_f(cx)}" y2="{_f(cy)}" '
                f'stroke="{col_i}" stroke-width="{_f(w_in)}"/>'
            )
            parts.append(
                f'<line x1="{_f(cx)}" y1="{_f(cy)}" x2="{_f(bx)}" y2="{_f(by)}" '
                f'stroke="{col_j}" stroke-width="{_f(w_in)}"/>'
            )
        # outlines of all parallel lines first, then colour, so lines merge cleanly
        outlines = [q for q in parts if OUTLINE in q]
        colours = [q for q in parts if OUTLINE not in q]
        items.append(((z[i] + z[j]) / 2, 0, "<g>" + "".join(outlines + colours) + "</g>"))

    # ---- atoms ----------------------------------------------------------
    for i in shown_idx:
        col = PALETTE.get(mol.symbols[i], DEFAULT_COLOR)
        items.append(
            (
                z[i],
                1,
                f'<circle cx="{_f(X[i])}" cy="{_f(Y[i])}" r="{_f(R[i])}" fill="{col}" '
                f'stroke="{OUTLINE}" stroke-width="{_f(atom_stroke)}"/>',
            )
        )

    items.sort(key=lambda t: (t[0], t[1]))      # painter's algorithm: far -> near

    # ---- assemble ---------------------------------------------------------
    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
        f'width="{width}" height="{height}" stroke-linecap="butt" stroke-linejoin="round">'
    ]
    t = title if title is not None else mol.name
    if t:
        out.append(f"<title>{_html.escape(t)}</title>")
    if background:
        out.append(f'<rect width="100%" height="100%" fill="{background}"/>')
    out.extend(item[2] for item in items)
    out.append("</svg>")
    return "\n".join(out)


# --------------------------------------------------------------------------
# HTML wrapper (single figure or gallery)
# --------------------------------------------------------------------------
def render_html(entries: list[tuple[str, str, str]]) -> str:
    """entries: (name, smiles, svg)"""
    cards = []
    for name, smi, svg in entries:
        cards.append(
            f'<figure><div class="fig">{svg}</div>'
            f"<figcaption><strong>{_html.escape(name)}</strong>"
            f"<code>{_html.escape(smi)}</code></figcaption></figure>"
        )
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Molecules</title>
<style>
  :root {{ --bg:#ffffff; --fg:#1b1b1b; --muted:#6b6b6b; --card:#f6f6f6; color-scheme: light dark; }}
  @media (prefers-color-scheme: dark) {{ :root {{ --bg:#17171a; --fg:#eee; --muted:#9a9a9a; --card:#222226; }} }}
  body {{ margin:0; padding:24px; background:var(--bg); color:var(--fg); font:15px/1.4 system-ui,sans-serif; }}
  .grid {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(320px,1fr)); gap:16px; }}
  figure {{ margin:0; background:var(--card); border-radius:12px; padding:12px; }}
  .fig svg {{ width:100%; height:auto; display:block; }}
  figcaption {{ display:flex; flex-direction:column; gap:2px; margin-top:6px; }}
  code {{ color:var(--muted); font-size:12px; overflow-wrap:anywhere; }}
</style></head>
<body><div class="grid">
{chr(10).join(cards)}
</div></body></html>
"""


# --------------------------------------------------------------------------
# Interactive HTML (rotate / zoom / pan in the browser, via 3Dmol.js)
# --------------------------------------------------------------------------
VIEWER_JS_URL = "https://3dmol.csb.pitt.edu/build/3Dmol-min.js"
_INTERACTIVE_DEFAULT = "prettymolecule.html"


def _json_for_script(obj) -> str:
    """JSON that is safe to embed in a <script> element: no '<' can end the tag or open '<!--'."""
    return json.dumps(obj).replace("<", "\\u003c")


def _molblock(symbols: list, xyz: np.ndarray, bonds: list, name: str) -> str:
    """MDL V2000 mol block, so the viewer gets the real bond orders."""
    clean = re.sub(r"[\r\n]+", " ", name)[:80]
    lines = [clean, "  prettymolecule    3D", "",
             f"{len(symbols):3d}{len(bonds):3d}  0  0  0  0  0  0  0  0999 V2000"]
    for s, (x, y, z) in zip(symbols, xyz):
        lines.append(f"{x:10.4f}{y:10.4f}{z:10.4f} {s:<3} 0  0  0  0  0  0  0  0  0  0  0  0")
    for i, j, order in bonds:
        lines.append(f"{i + 1:3d}{j + 1:3d}{order:3d}  0")
    lines.append("M  END")
    return "\n".join(lines) + "\n"


def _interactive_entry(mol: Molecule, hydrogens: str, ball_size: float) -> dict:
    show = _visible_atoms(mol, hydrogens)
    heavy_mask = np.array([s != "H" for s in mol.symbols])
    if not heavy_mask.any():
        heavy_mask[:] = True
    # centre and align principal axes; the viewer's trackball handles the rest
    xyz = orient(np.asarray(mol.coords, float), heavy_mask, 0.0, 0.0, 0.0)

    keep = [i for i in range(len(mol.symbols)) if show[i]]
    remap = {old: new for new, old in enumerate(keep)}
    symbols = [mol.symbols[i] for i in keep]
    bonds = [(remap[i], remap[j], order) for (i, j, order) in mol.bonds
             if i in remap and j in remap]

    styles, seen = [], set()
    for s in symbols:
        if s in seen:
            continue
        seen.add(s)
        is_h = s == "H"
        styles.append({
            "elem": s,
            "color": PALETTE.get(s, DEFAULT_COLOR),
            "radius": (R_H if is_h else R_HEAVY) * ball_size,
        })
    return {
        "name": mol.name,
        "block": _molblock(symbols, xyz[keep], bonds, mol.name),
        "styles": styles,
    }


_INTERACTIVE_JS = """
(function () {
  var MOLS = __DATA__;
  MOLS.forEach(function (m) {
    var viewer = $3Dmol.createViewer(document.getElementById(m.id), {
      backgroundColor: m.background,
      backgroundAlpha: m.alpha
    });
    viewer.addModel(m.block, "sdf");
    m.styles.forEach(function (s) {
      viewer.setStyle({elem: s.elem}, {
        stick: {color: s.color, radius: 0.15},
        sphere: {color: s.color, radius: s.radius}
      });
    });
    viewer.zoomTo();
    viewer.render();
  });
})();
"""


def render_html_3d(
    mols: list,
    hydrogens: str = "polar",       # "none" | "polar" | "all"
    ball_size: float = 1.0,
    background: str | None = None,  # None = transparent page background
    title: str = "Molecules",
    height: int = 420,
    viewer_src: str = VIEWER_JS_URL,
) -> str:
    """Self-contained HTML page with one interactive 3D viewer per molecule.

    Drag to rotate, scroll to zoom, right-drag to pan. The page loads 3Dmol.js
    from `viewer_src` at view time, so it needs network access (or pass a local
    copy of 3Dmol-min.js as `viewer_src`).
    """
    if isinstance(mols, Molecule):
        mols = [mols]
    entries = [_interactive_entry(m, hydrogens, ball_size) for m in mols]
    for k, e in enumerate(entries):
        e["id"] = f"mol-{k}"
        e["background"] = background or "white"
        e["alpha"] = 1.0 if background else 0.0

    data = _json_for_script(entries)
    cards = "\n".join(
        f'<figure><div id="{e["id"]}" class="viewer"></div>'
        f"<figcaption><strong>{_html.escape(e['name'] or e['id'])}</strong></figcaption></figure>"
        for e in entries
    )
    bg_css = background or "transparent"
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{_html.escape(title)}</title>
<style>
  :root {{ --bg:#ffffff; --fg:#1b1b1b; --muted:#6b6b6b; --card:#f6f6f6; color-scheme: light dark; }}
  @media (prefers-color-scheme: dark) {{ :root {{ --bg:#17171a; --fg:#eee; --muted:#9a9a9a; --card:#222226; }} }}
  body {{ margin:0; padding:24px; background:var(--bg); color:var(--fg); font:15px/1.4 system-ui,sans-serif; }}
  .grid {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(320px,1fr)); gap:16px; }}
  figure {{ margin:0; background:var(--card); border-radius:12px; padding:12px; }}
  .viewer {{ position:relative; width:100%; height:{int(height)}px; background:{_html.escape(bg_css)}; border-radius:8px; overflow:hidden; }}
  figcaption {{ margin-top:6px; }}
  .hint {{ color:var(--muted); font-size:12px; margin:0 0 12px; }}
</style>
<script src="{_html.escape(viewer_src)}"></script>
</head>
<body>
<h1 style="font-size:18px;margin:0 0 4px">{_html.escape(title)}</h1>
<p class="hint">Drag to rotate · scroll to zoom · right-drag to pan</p>
<div class="grid">
{cards}
</div>
<noscript><p>Interactive view needs JavaScript and the 3Dmol.js viewer.</p></noscript>
<script>{_INTERACTIVE_JS.replace("__DATA__", data)}</script>
</body></html>
"""


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------
def _slug(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", s).strip("_")[:60] or "molecule"


def _read_file(path: str):
    items = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split(None, 1)
            items.append((parts[0], parts[1] if len(parts) > 1 else ""))
    return items


def main(argv=None):
    ap = argparse.ArgumentParser(description="SMILES -> stylised 3D ball-and-stick SVG/HTML")
    ap.add_argument("smiles", nargs="*", help="one or more SMILES or InChI strings")
    ap.add_argument("--file", help="text file: one 'SMILES [name]' per line")
    ap.add_argument("--name", action="append", help="name for each SMILES (repeatable)")
    ap.add_argument("-o", "--out", help="output .svg path (single molecule)")
    ap.add_argument("--outdir", default=".", help="directory for SVGs when several molecules")
    ap.add_argument("--html", help="also write an HTML page (gallery) to this path")
    ap.add_argument("--interactive", nargs="?", const=_INTERACTIVE_DEFAULT, metavar="PATH",
                    help="with a structure: write an interactive 3D HTML page (drag to rotate, scroll "
                         "to zoom); relative paths and the default name go in the current directory. "
                         "With no structure: open the browser app (2D, 3D and interactive views)")
    ap.add_argument("--port", type=int, default=0,
                    help="port for the browser app (default: pick a free one)")
    ap.add_argument("--no-browser", action="store_true",
                    help="browser app: print the URL instead of opening a browser")
    ap.add_argument("--png", help="also write a PNG (needs cairosvg: pip install cairosvg)")
    ap.add_argument("--width", type=int, default=500)
    ap.add_argument("--height", type=int, default=400)
    ap.add_argument("--hydrogens", choices=["none", "polar", "all"], default="polar")
    ap.add_argument("--rx", type=float, default=22.0, help="tilt about x axis (deg)")
    ap.add_argument("--ry", type=float, default=-22.0, help="tilt about y axis (deg)")
    ap.add_argument("--rz", type=float, default=0.0, help="in-plane rotation (deg)")
    ap.add_argument("--perspective", type=float, default=0.25, help="0 = orthographic")
    ap.add_argument("--background", help="e.g. white (default: transparent)")
    ap.add_argument("--ball-size", type=float, default=1.0,
                    help="atom size multiplier, e.g. 0.7 smaller, 1.4 bigger (default 1.0)")
    ap.add_argument("--2D", dest="flat", action="store_true",
                    help="flat 2D layout: ignore 3D geometry, angles and perspective")
    ap.add_argument("--confs", type=int, default=20, help="conformers to try (lowest energy wins)")
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args(argv)

    jobs = [(s, "") for s in a.smiles]
    if a.file:
        jobs += _read_file(a.file)
    if not jobs:
        if a.interactive is None:
            ap.error("give at least one SMILES/InChI (or --file), or use --interactive "
                     "on its own to open the browser app")
        if a.interactive != _INTERACTIVE_DEFAULT:
            ap.error("--interactive PATH needs a structure; use --interactive on its own "
                     "to open the browser app")
        from .app import serve
        serve(
            defaults={
                "hydrogens": a.hydrogens, "ball_size": a.ball_size,
                "rx": a.rx, "ry": a.ry, "rz": a.rz, "perspective": a.perspective,
                "background": a.background or "", "confs": a.confs, "seed": a.seed,
                "width": a.width, "height": a.height,
            },
            port=a.port, open_browser=not a.no_browser,
        )
        return
    for k, nm in enumerate(a.name or []):
        if k < len(jobs):
            jobs[k] = (jobs[k][0], nm)

    entries = []
    mols = []
    for k, (smi, nm) in enumerate(jobs):
        nm = nm or f"molecule_{k + 1}"
        mol = molecule_from_smiles(smi, seed=a.seed, n_confs=a.confs, name=nm, flat=a.flat)
        mols.append(mol)
        svg = render_svg(
            mol, a.width, a.height, a.hydrogens, a.rx, a.ry, a.rz,
            a.perspective, a.background, ball_size=a.ball_size, flat=a.flat,
        )
        entries.append((nm, smi, svg))

    for nm, smi, svg in entries:
        if len(entries) == 1 and a.out:
            path = a.out
        else:
            os.makedirs(a.outdir, exist_ok=True)
            path = os.path.join(a.outdir, _slug(nm) + ".svg")
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(svg)
        print("wrote", os.path.abspath(path))
        if a.png and len(entries) == 1:
            try:
                import cairosvg
                cairosvg.svg2png(bytestring=svg.encode(), write_to=a.png, scale=2)
                print("wrote", os.path.abspath(a.png))
            except ImportError:
                print("PNG skipped: pip install cairosvg", file=sys.stderr)

    if a.html:
        with open(a.html, "w", encoding="utf-8") as fh:
            fh.write(render_html(entries))
        print("wrote", os.path.abspath(a.html))

    if a.interactive:
        page = render_html_3d(mols, hydrogens=a.hydrogens, ball_size=a.ball_size,
                              background=a.background, title="prettymolecule")
        with open(a.interactive, "w", encoding="utf-8") as fh:
            fh.write(page)
        print("wrote", os.path.abspath(a.interactive))


if __name__ == "__main__":
    main()
