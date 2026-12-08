import xml.etree.ElementTree as ET

import pytest
from rdkit import Chem

import prettymolecule as pm
from prettymolecule.core import _interactive_entry, _visible_atoms

from conftest import PHENOL_INCHI, SMILES


def count(svg, tag):
    root = ET.fromstring(svg)
    return sum(1 for el in root.iter() if el.tag.endswith(tag))


def test_molecule_from_smiles(bromacil):
    assert len(bromacil.symbols) == 27          # 14 heavy + 13 H
    assert bromacil.coords.shape == (27, 3)
    assert len(bromacil.bonds) == 27
    assert sum(1 for *_, order in bromacil.bonds if order == 2) == 3   # 2 x C=O + ring C=C


def test_inchi_gives_same_molecule_as_smiles():
    a = pm.molecule_from_smiles("c1ccccc1O", n_confs=2)
    b = pm.molecule_from_smiles(PHENOL_INCHI, n_confs=2)
    assert sorted(a.symbols) == sorted(b.symbols)


@pytest.mark.parametrize("bad", ["not a smiles (((", "InChI=1S/garbage", ""])
def test_unparseable_input_raises(bad):
    with pytest.raises(ValueError):
        pm.molecule_from_smiles(bad)


def test_largest_fragment_only():
    mol = pm.molecule_from_smiles("CCO.[Na+].[Cl-]", n_confs=2)
    assert "Na" not in mol.symbols and "Cl" not in mol.symbols


def test_render_svg_is_valid_xml_and_hydrogen_policy(bromacil):
    circles = {h: count(pm.render_svg(bromacil, hydrogens=h), "circle") for h in ("none", "polar", "all")}
    assert circles == {"none": 14, "polar": 15, "all": 27}


def test_render_svg_flat_and_background():
    flat = pm.molecule_from_smiles("CCO", flat=True)
    svg = pm.render_svg(flat, flat=True, background="white")
    ET.fromstring(svg)
    assert 'fill="white"' in svg
    assert 'fill="white"' not in pm.render_svg(flat, flat=True)   # transparent by default


def test_render_svg_tilt_changes_output(bromacil):
    assert pm.render_svg(bromacil, rx=0, ry=0) != pm.render_svg(bromacil, rx=60, ry=40)


def test_render_html_escapes_names(bromacil):
    page = pm.render_html([("<b>x</b>", "C", pm.render_svg(bromacil))])
    assert "<b>x</b>" not in page and "&lt;b&gt;" in page


@pytest.mark.parametrize("policy,atoms", [("none", 14), ("polar", 15), ("all", 27)])
def test_interactive_mol_block_is_valid(bromacil, policy, atoms):
    block = _interactive_entry(bromacil, policy, 1.0)["block"]
    mol = Chem.MolFromMolBlock(block, removeHs=False)
    assert mol is not None
    assert mol.GetNumAtoms() == atoms == sum(_visible_atoms(bromacil, policy))
    # bond orders survive in the block itself (RDKit may re-perceive the ring as aromatic on parsing)
    lines = block.splitlines()
    n_atoms, n_bonds = int(lines[3][0:3]), int(lines[3][3:6])
    orders = [int(l[6:9]) for l in lines[4 + n_atoms:4 + n_atoms + n_bonds]]
    assert orders.count(2) == 3 and orders.count(1) == n_bonds - 3


def test_render_html_3d_page(bromacil):
    page = pm.render_html_3d([bromacil], background="white")
    assert "createViewer" in page and "3Dmol" in page and "V2000" in page


def test_render_html_3d_escapes_script_close():
    mol = pm.molecule_from_smiles("CCO", n_confs=2, name="x </script><script>alert(1)</script>")
    page = pm.render_html_3d(mol)
    body = page.split("<script>")[-1]
    assert "</script>" not in body.split("</script>")[0]       # name cannot end the data script early
    assert page.count("<script>") == 1
    assert "&lt;/script&gt;" in page                             # caption is HTML-escaped
