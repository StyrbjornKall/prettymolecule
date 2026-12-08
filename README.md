# prettymolecule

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
