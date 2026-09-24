import numpy as np

from crosspargen.bonded_qm_models import (
    ENDPOINT_SMILES,
    _angle_degrees,
    _dihedral_degrees,
    _path_rows,
    _active_ionic_types,
)

from rdkit import Chem


def test_endpoint_model_has_expected_charge_and_size() -> None:
    mol = Chem.AddHs(Chem.MolFromSmiles(ENDPOINT_SMILES))
    assert mol.GetNumAtoms() == 30
    assert sum(atom.GetFormalCharge() for atom in mol.GetAtoms()) == 1


def test_path_rows_enumerate_angle_and_torsion_paths() -> None:
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    classes = [atom.GetSymbol() for atom in mol.GetAtoms()]
    assert _path_rows(mol, classes, 3)
    assert _path_rows(mol, classes, 4)


def test_geometry_helpers_use_degrees() -> None:
    coordinates = np.array(
        [[1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 1.0, 1.0]]
    )
    assert abs(_angle_degrees(coordinates, [0, 1, 2]) - 90.0) < 1e-10
    assert abs(abs(_dihedral_degrees(coordinates, [0, 1, 2, 3])) - 90.0) < 1e-10


def test_pyridinium_ring_gets_portable_clp_types() -> None:
    mol = Chem.AddHs(Chem.MolFromSmiles("CC(c1cc[n+](CC(O)OC)cc1)C"))
    active, ionic_class = _active_ionic_types(
        mol, [f"placeholder_{index}" for index in range(mol.GetNumAtoms())]
    )
    assert ionic_class == "XPYN"
    positive_n = next(
        atom for atom in mol.GetAtoms() if atom.GetFormalCharge() > 0
    )
    assert active[positive_n.GetIdx()] == "xpoly_clp_pyn"
    assert {
        active[atom.GetIdx()]
        for atom in mol.GetAtoms()
        if atom.GetIsAromatic() and atom.GetSymbol() == "C"
    } == {"xpoly_clp_pyca"}
