# prettymolecule

[![tests](https://github.com/StyrbjornKall/prettymolecule/actions/workflows/tests.yml/badge.svg)](https://github.com/StyrbjornKall/prettymolecule/actions/workflows/tests.yml)

![`prettymolecule` interactive visualizer](image.png)

Turn a SMILES string into a flat, stylised ball-and-stick SVG (or HTML gallery).

## Install

```bash
pip install git+https://github.com/StyrbjornKall/prettymolecule.git
# with PNG export support:
pip install "prettymolecule[png] @ git+https://github.com/StyrbjornKall/prettymolecule.git"
```

## Command line

```bash
prettymolecule "CCC(C)N1C(=O)NC(C)=C(Br)C1=O" -o bromacil.svg          # 3D-style view
prettymolecule "CCC(C)N1C(=O)NC(C)=C(Br)C1=O" --2D -o bromacil_2d.svg  # flat 2D layout
prettymolecule --file examples/molecules.txt --outdir figures --html gallery.html
prettymolecule "<smiles>" --ball-size 0.7 --rx 30 --ry -40 --hydrogens all
prettymolecule "CCC(C)N1C(=O)NC(C)=C(Br)C1=O" --interactive   # writes prettymolecule.html here
```

Anywhere a SMILES is accepted, an InChI string (`InChI=1S/...`) works too.

### Standalone app (no Python needed)

Each [GitHub release](https://github.com/StyrbjornKall/prettymolecule/releases) includes ready-to-run executables for Windows (`.exe`), macOS (Apple silicon) and Linux. Download, run it, and the browser app opens. They are unsigned, so Windows SmartScreen / macOS Gatekeeper may ask for confirmation the first time (macOS: `chmod +x` and right-click > Open). Pass arguments to use the command line instead, e.g. `prettymolecule.exe CCO -o ethanol.svg`.

### Browser app

```bash
prettymolecule --interactive --background white
```

With no structure given, `--interactive` starts a local server (127.0.0.1 only) and opens the browser. Type a SMILES or InChI into the box and get the flat 2D view, the 3D-style view and a rotatable 3D viewer side by side. All the other settings (hydrogens, ball size, tilt, perspective, background, conformers, seed, size) are in the form, and the command-line values (`--background white`, `--hydrogens all`, ...) become its defaults. Each SVG can be downloaded. Use `--port N` for a fixed port and `--no-browser` to just print the URL. Stop it with Ctrl+C.

The interactive panel loads 3Dmol.js from the internet and needs WebGL; the 2D and 3D-style views work without either. Molecules are limited to 150 heavy atoms in the app, because the conformer search gets slow beyond that.

Output files are written to the directory you run the command from (relative paths are resolved there); the command prints the absolute path of each file it writes.

`--interactive` produces an HTML page with a rotatable 3D view (drag to rotate, scroll to zoom). It loads 3Dmol.js from the internet when opened.

Run `prettymolecule --help` for all options. `python -m prettymolecule ...` also works.

## Python

```python
from prettymolecule import molecule_from_smiles, render_svg

mol = molecule_from_smiles("CCC(C)N1C(=O)NC(C)=C(Br)C1=O", name="bromacil")
open("bromacil.svg", "w").write(render_svg(mol))
open("bromacil_2d.svg", "w").write(render_svg(mol, flat=True))
```

## License

MIT, see [LICENSE](LICENSE).
