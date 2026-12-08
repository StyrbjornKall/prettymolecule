"""prettymolecule - SMILES to stylised ball-and-stick SVG/HTML."""
from .core import (
    Molecule,
    molecule_from_smiles,
    render_svg,
    render_html,
    render_html_3d,
    PALETTE,
    main,
)

__all__ = [
    "Molecule", "molecule_from_smiles", "render_svg", "render_html",
    "render_html_3d", "PALETTE", "main",
]
__version__ = "0.1.0"
