import json
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from crosspargen.membrane_builder import (
    _load_resp_crosslinker_template,
    _orient_crosslinker_about_endpoint_axis,
    _relax_crosslinker_to_endpoints,
)


def _embedded_graph(
    smiles: str,
) -> tuple[
    dict[str, np.ndarray],
    list[tuple[str, str, float | str]],
    dict[str, str],
    dict[str, int],
    list[str],
]:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=0xC0FFEE) == 0
    assert AllChem.UFFOptimizeMolecule(mol, maxIters=4000) == 0
    conformer = mol.GetConformer()
    names = [f"A{index}" for index in range(mol.GetNumAtoms())]
    template = {
        name: np.array(conformer.GetAtomPosition(index), dtype=float)
        for index, name in enumerate(names)
    }
    bonds = []
    for bond in mol.GetBonds():
        order: float | str = (
            "ar" if bond.GetIsAromatic() else float(bond.GetBondTypeAsDouble())
        )
        bonds.append(
            (names[bond.GetBeginAtomIdx()], names[bond.GetEndAtomIdx()], order)
        )
    elements = {
        name: mol.GetAtomWithIdx(index).GetSymbol()
        for index, name in enumerate(names)
    }
    charges = {
        name: mol.GetAtomWithIdx(index).GetFormalCharge()
        for index, name in enumerate(names)
    }
    return template, bonds, elements, charges, names


def _fit_at_source_endpoint_distance(
    smiles: str, endpoint_indices: tuple[int, int]
) -> tuple[dict[str, np.ndarray], dict[str, object], list[tuple[str, str, float | str]]]:
    template, bonds, elements, charges, names = _embedded_graph(smiles)
    endpoint_names = (names[endpoint_indices[0]], names[endpoint_indices[1]])
    distance = float(
        np.linalg.norm(template[endpoint_names[1]] - template[endpoint_names[0]])
    )
    fitted, audit = _relax_crosslinker_to_endpoints(
        template,
        bonds,
        elements,
        charges,
        endpoint_names,
        np.array([0.0, 0.0, 0.0]),
        np.array([distance, 0.0, 0.0]),
    )
    return fitted, audit, bonds


def test_resp_template_loader_preserves_bond_orders_and_formal_charges(
    tmp_path: Path,
) -> None:
    model_dir = tmp_path / "cu_state_resp_models"
    model_dir.mkdir()
    graph = {
        "nodes": [
            {
                "mol2_name": "N1",
                "local_atom_name": "NX1",
                "component_id": "crosslinker",
                "project_role": "retained",
                "formal_charge": 1,
                "x": 0.0,
                "y": 0.0,
                "z": 0.0,
            },
            {
                "mol2_name": "C1",
                "local_atom_name": "CX1",
                "component_id": "crosslinker",
                "project_role": "retained",
                "formal_charge": 0,
                "x": 1.3,
                "y": 0.0,
                "z": 0.0,
            },
            {
                "mol2_name": "O1",
                "local_atom_name": "OX1",
                "component_id": "crosslinker",
                "project_role": "retained",
                "formal_charge": 0,
                "x": 2.5,
                "y": 0.0,
                "z": 0.0,
            },
        ],
        "edges": [
            {"a": "N1", "b": "C1", "order": "ar"},
            {"a": "C1", "b": "O1", "order": 2.0},
        ],
    }
    (model_dir / "branch_state_001_resp_graph.json").write_text(
        json.dumps(graph), encoding="utf-8"
    )

    _template, bonds, charges, audit = _load_resp_crosslinker_template(
        tmp_path, {"NX1", "CX1", "OX1"}
    )

    assert bonds == [("NX1", "CX1", "ar"), ("CX1", "OX1", 2.0)]
    assert charges == {"NX1": 1, "CX1": 0, "OX1": 0}
    assert audit["bond_order_counts"] == {"2.0": 1, "ar": 1}


def test_endpoint_relaxation_preserves_ester_carbonyl_double_bond() -> None:
    fitted, audit, bonds = _fit_at_source_endpoint_distance("CC(=O)OCC", (0, 5))
    double_bond = next((left, right) for left, right, order in bonds if order == 2.0)
    carbonyl_length = float(
        np.linalg.norm(fitted[double_bond[1]] - fitted[double_bond[0]])
    )

    assert audit["bond_order_counts"]["2.0"] == 1
    assert carbonyl_length < 1.4
    assert audit["chemical_graph_policy"] == (
        "preserve_resp_graph_bond_orders_and_formal_charges"
    )


def test_endpoint_relaxation_preserves_aromatic_ring_planarity() -> None:
    _fitted, audit, _bonds = _fit_at_source_endpoint_distance("c1ccccc1", (0, 3))

    assert audit["bond_order_counts"]["ar"] == 6
    assert audit["aromatic_ring_count"] == 1
    assert audit["maximum_aromatic_ring_out_of_plane_A"] < 0.1


def test_endpoint_relaxation_preserves_charged_aromatic_environment() -> None:
    _fitted, audit, _bonds = _fit_at_source_endpoint_distance(
        "C[n+]1ccccc1", (0, 4)
    )

    assert audit["bond_order_counts"]["ar"] == 6
    assert audit["aromatic_ring_count"] == 1
    assert audit["maximum_aromatic_ring_out_of_plane_A"] < 0.1


def test_endpoint_relaxation_defers_repairable_long_bond_to_cleanup() -> None:
    template, bonds, elements, charges, names = _embedded_graph("CC")

    _fitted, audit = _relax_crosslinker_to_endpoints(
        template,
        bonds,
        elements,
        charges,
        (names[0], names[1]),
        np.array([0.0, 0.0, 0.0]),
        np.array([2.497, 0.0, 0.0]),
    )

    assert 2.49 < audit["maximum_internal_bond_A"] < 2.51
    assert audit["bonded_cleanup_required"] is True
    assert audit["pre_cleanup_internal_bond_hard_limit_A"] == 4.0


def test_endpoint_axis_rotation_preserves_endpoints_and_internal_distances() -> None:
    fitted = {
        "A": np.array([1.0, 1.0, 1.0]),
        "M": np.array([2.0, 1.0, -0.5]),
        "B": np.array([3.0, 1.0, 1.0]),
    }
    before = {
        (left, right): float(np.linalg.norm(fitted[right] - fitted[left]))
        for left, right in (("A", "M"), ("M", "B"), ("A", "B"))
    }

    oriented, audit = _orient_crosslinker_about_endpoint_axis(
        fitted,
        ("A", "B"),
        box_z_A=4.0,
        z_margin_A=0.5,
    )

    assert audit["z_bounds_satisfied"] is True
    assert audit["policy_version"] == (
        "crosslinker_endpoint_axis_wall_orientation_v2"
    )
    assert audit["endpoint_max_displacement_A"] < 1.0e-12
    assert np.allclose(oriented["A"], fitted["A"])
    assert np.allclose(oriented["B"], fitted["B"])
    for pair, distance in before.items():
        assert np.isclose(
            np.linalg.norm(oriented[pair[1]] - oriented[pair[0]]), distance
        )


def test_endpoint_axis_rotation_reports_unavoidable_z_overflow() -> None:
    fitted = {
        "A": np.array([0.0, 0.0, 0.2]),
        "M": np.array([1.0, 0.0, 0.2]),
        "B": np.array([2.0, 0.0, 0.2]),
    }

    _oriented, audit = _orient_crosslinker_about_endpoint_axis(
        fitted,
        ("A", "B"),
        box_z_A=3.0,
        z_margin_A=0.5,
    )

    assert audit["z_bounds_satisfied"] is False
    assert audit["z_out_of_bounds_atom_count"] >= 2
