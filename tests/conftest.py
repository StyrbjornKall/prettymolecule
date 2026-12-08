import pytest

SMILES = "CCC(C)N1C(=O)NC(C)=C(Br)C1=O"   # bromacil: C9H13BrN2O2, 14 heavy atoms
PHENOL_INCHI = "InChI=1S/C6H6O/c7-6-4-2-1-3-5-6/h1-5,7H"


@pytest.fixture(scope="session")
def bromacil():
    from prettymolecule import molecule_from_smiles
    return molecule_from_smiles(SMILES, n_confs=3, name="bromacil")
