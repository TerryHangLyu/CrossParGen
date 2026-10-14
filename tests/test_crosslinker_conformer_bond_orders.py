import json
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

import crosspargen.membrane_builder as membrane_builder
from crosspargen.membrane_builder import (
    _fit_crosslinker_with_target_fallback,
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


def test_endpoint_relaxation_can_disable_raw_bond_guard_for_isolated_probe() -> None:
    template, bonds, elements, charges, names = _embedded_graph("CC")

    _fitted, audit = _relax_crosslinker_to_endpoints(
        template,
        bonds,
        elements,
        charges,
        (names[0], names[1]),
        np.array([0.0, 0.0, 0.0]),
        np.array([2.497, 0.0, 0.0]),
        internal_bond_hard_limit_A=None,
    )

    assert audit["maximum_internal_bond_A"] > 2.49
    assert audit["pre_cleanup_internal_bond_hard_limit_A"] is None
    assert audit["pre_cleanup_internal_bond_hard_limit_enforced"] is False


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


def test_full_envelope_target_fallback_tries_next_direction(monkeypatch) -> None:
    fit_calls: list[float] = []

    def fake_relax(
        _template,
        _bonds,
        _elements,
        _charges,
        endpoint_names,
        target_a,
        target_b,
        **_kwargs,
    ):
        fit_calls.append(float(target_a[2]))
        return {
            endpoint_names[0]: np.asarray(target_a, dtype=float),
            "M": (np.asarray(target_a) + np.asarray(target_b)) / 2.0,
            endpoint_names[1]: np.asarray(target_b, dtype=float),
        }, {"fit_marker": float(target_a[2])}

    def fake_orient(fitted, _endpoint_names, **_kwargs):
        feasible = bool(fitted["A"][2] > 0.5)
        return fitted, {
            "z_bounds_satisfied": feasible,
            "z_out_of_bounds_atom_count": 0 if feasible else 1,
            "maximum_z_overflow_A": 0.0 if feasible else 0.09,
            "severe_overlap_count_below_0_8_A": 0,
            "minimum_nonendpoint_clearance_A": 2.0,
        }

    monkeypatch.setattr(
        membrane_builder, "_relax_crosslinker_to_endpoints", fake_relax
    )
    monkeypatch.setattr(
        membrane_builder, "_orient_crosslinker_about_endpoint_axis", fake_orient
    )
    candidates = [
        {
            "score": (0, 0.0, -10.0, 0),
            "candidate_order": 0,
            "target_a": np.array([0.0, 0.0, 0.0]),
            "target_b": np.array([2.0, 0.0, 0.0]),
            "clearance": 10.0,
            "audit": {"wall_out_of_bounds_endpoint_count": 0},
        },
        {
            "score": (0, 0.0, -9.0, 1),
            "candidate_order": 1,
            "target_a": np.array([0.0, 0.0, 1.0]),
            "target_b": np.array([2.0, 0.0, 1.0]),
            "clearance": 9.0,
            "audit": {"wall_out_of_bounds_endpoint_count": 0},
        },
    ]

    _fitted, audit, target_audit, clearance = (
        _fit_crosslinker_with_target_fallback(
            target_candidates=candidates,
            linker_template={},
            linker_bonds=[],
            linker_elements={},
            linker_formal_charges={},
            endpoint_names=("A", "B"),
            existing_points_A=np.empty((0, 3)),
            box_z_A=100.0,
        )
    )

    fallback = audit["full_envelope_target_fallback"]
    assert fit_calls == [0.0, 1.0]
    assert fallback["fallback_used"] is True
    assert fallback["attempts_evaluated"] == 2
    assert fallback["selected_candidate_rank"] == 1
    assert fallback["selected_z_bounds_satisfied"] is True
    assert target_audit["candidate_rank"] == 1
    assert clearance == 9.0


def test_full_envelope_target_fallback_preserves_feasible_first_choice(
    monkeypatch,
) -> None:
    fit_calls = 0

    def fake_relax(
        _template,
        _bonds,
        _elements,
        _charges,
        endpoint_names,
        target_a,
        target_b,
        **_kwargs,
    ):
        nonlocal fit_calls
        fit_calls += 1
        return {
            endpoint_names[0]: np.asarray(target_a, dtype=float),
            endpoint_names[1]: np.asarray(target_b, dtype=float),
        }, {}

    def fake_orient(fitted, _endpoint_names, **_kwargs):
        return fitted, {
            "z_bounds_satisfied": True,
            "z_out_of_bounds_atom_count": 0,
            "maximum_z_overflow_A": 0.0,
            "severe_overlap_count_below_0_8_A": 0,
            "minimum_nonendpoint_clearance_A": 3.0,
        }

    monkeypatch.setattr(
        membrane_builder, "_relax_crosslinker_to_endpoints", fake_relax
    )
    monkeypatch.setattr(
        membrane_builder, "_orient_crosslinker_about_endpoint_axis", fake_orient
    )
    candidates = [
        {
            "score": (0, 0.0, -10.0, 0),
            "candidate_order": 0,
            "target_a": np.array([0.0, 0.0, 1.0]),
            "target_b": np.array([2.0, 0.0, 1.0]),
            "clearance": 10.0,
            "audit": {"wall_out_of_bounds_endpoint_count": 0},
        },
        {
            "score": (0, 0.0, -9.0, 1),
            "candidate_order": 1,
            "target_a": np.array([0.0, 0.0, 2.0]),
            "target_b": np.array([2.0, 0.0, 2.0]),
            "clearance": 9.0,
            "audit": {"wall_out_of_bounds_endpoint_count": 0},
        },
    ]

    _fitted, audit, target_audit, clearance = (
        _fit_crosslinker_with_target_fallback(
            target_candidates=candidates,
            linker_template={},
            linker_bonds=[],
            linker_elements={},
            linker_formal_charges={},
            endpoint_names=("A", "B"),
            existing_points_A=np.empty((0, 3)),
            box_z_A=100.0,
        )
    )

    fallback = audit["full_envelope_target_fallback"]
    assert fit_calls == 1
    assert fallback["fallback_used"] is False
    assert fallback["attempts_evaluated"] == 1
    assert fallback["selected_candidate_rank"] == 0
    assert target_audit["candidate_rank"] == 0
    assert clearance == 10.0


def _single_target_candidate(distance_A: float) -> list[dict[str, object]]:
    return [
        {
            "score": (0, 0.0, -10.0, 0),
            "candidate_order": 0,
            "target_a": np.array([0.0, 0.0, 5.0]),
            "target_b": np.array([distance_A, 0.0, 5.0]),
            "clearance": 10.0,
            "audit": {"wall_out_of_bounds_endpoint_count": 0},
        }
    ]


def test_dry2d_deferred_initialization_accepts_flexible_acyclic_linker(
    monkeypatch,
) -> None:
    natural_fit_calls = 0

    def reject_natural_fit(*_args, **_kwargs):
        nonlocal natural_fit_calls
        natural_fit_calls += 1
        raise ValueError("synthetic natural embedding failure")

    monkeypatch.setattr(
        membrane_builder, "_relax_crosslinker_to_endpoints", reject_natural_fit
    )
    names = ("C1", "C2", "C3", "C4")
    template = {
        name: np.array([float(index), 0.0, 0.0])
        for index, name in enumerate(names)
    }
    bonds = [
        ("C1", "C2", 1.0),
        ("C2", "C3", 1.0),
        ("C3", "C4", 1.0),
    ]

    fitted, audit, _target, _clearance = _fit_crosslinker_with_target_fallback(
        target_candidates=_single_target_candidate(12.0),
        linker_template=template,
        linker_bonds=bonds,
        linker_elements={name: "C" for name in names},
        linker_formal_charges={name: 0 for name in names},
        endpoint_names=("C1", "C4"),
        existing_points_A=np.empty((0, 3)),
        box_z_A=100.0,
        allow_deferred_repair_initialization=True,
    )

    assert np.allclose(fitted["C1"], [0.0, 0.0, 5.0])
    assert np.allclose(fitted["C4"], [12.0, 0.0, 5.0])
    assert audit["method"] == (
        "endpoint_anchored_affine_axial_stretch_deferred_to_repair_state_machine"
    )
    assert audit["maximum_internal_bond_A"] == 4.0
    fallback = audit["full_envelope_target_fallback"]
    assert fallback["deferred_repair_initialization_used"] is True
    classification = fallback["initialization_classification"]
    assert classification["accepted"] is True
    assert classification["linker_class"] == "flexible_acyclic_single_bond"
    assert natural_fit_calls == 0
    assert fallback["attempts"][0]["failure"] == (
        "target_exceeds_flexible_linker_contour_bound"
    )


def test_dry2d_deferred_initialization_routes_cyclic_linker(monkeypatch) -> None:
    def reject_natural_fit(*_args, **_kwargs):
        raise ValueError("synthetic natural embedding failure")

    monkeypatch.setattr(
        membrane_builder, "_relax_crosslinker_to_endpoints", reject_natural_fit
    )
    template = {
        "C1": np.array([0.0, 0.0, 0.0]),
        "C2": np.array([1.0, 0.0, 0.0]),
        "C3": np.array([0.5, 0.8, 0.0]),
    }
    bonds = [
        ("C1", "C2", 1.0),
        ("C2", "C3", 1.0),
        ("C3", "C1", 1.0),
    ]

    fitted, audit, _target, _clearance = _fit_crosslinker_with_target_fallback(
        target_candidates=_single_target_candidate(12.0),
        linker_template=template,
        linker_bonds=bonds,
        linker_elements={name: "C" for name in template},
        linker_formal_charges={name: 0 for name in template},
        endpoint_names=("C1", "C2"),
        existing_points_A=np.empty((0, 3)),
        box_z_A=100.0,
        allow_deferred_repair_initialization=True,
    )

    assert np.allclose(fitted["C1"], [0.0, 0.0, 5.0])
    assert np.allclose(fitted["C2"], [12.0, 0.0, 5.0])
    assert audit["method"] == (
        "graph_distance_distributed_endpoint_displacement_"
        "deferred_to_repair_state_machine"
    )
    classification = audit["full_envelope_target_fallback"][
        "initialization_classification"
    ]
    assert classification["linker_class"] == "constrained_cyclic_or_multiple_bond"
    assert classification["heavy_graph_cycle_rank"] == 1


def test_dry2d_deferred_initialization_routes_heavy_atom_multiple_bond(
    monkeypatch,
) -> None:
    def reject_natural_fit(*_args, **_kwargs):
        raise ValueError("synthetic natural embedding failure")

    monkeypatch.setattr(
        membrane_builder, "_relax_crosslinker_to_endpoints", reject_natural_fit
    )
    names = ("C1", "C2", "C3", "C4")
    template = {
        name: np.array([float(index), 0.0, 0.0])
        for index, name in enumerate(names)
    }

    fitted, audit, _target, _clearance = _fit_crosslinker_with_target_fallback(
        target_candidates=_single_target_candidate(12.0),
        linker_template=template,
        linker_bonds=[
            ("C1", "C2", 2.0),
            ("C2", "C3", 1.0),
            ("C3", "C4", 1.0),
        ],
        linker_elements={name: "C" for name in names},
        linker_formal_charges={name: 0 for name in names},
        endpoint_names=("C1", "C4"),
        existing_points_A=np.empty((0, 3)),
        box_z_A=100.0,
        allow_deferred_repair_initialization=True,
    )

    assert np.allclose(fitted["C1"], [0.0, 0.0, 5.0])
    assert np.allclose(fitted["C4"], [12.0, 0.0, 5.0])
    classification = audit["full_envelope_target_fallback"][
        "initialization_classification"
    ]
    assert classification["linker_class"] == "constrained_cyclic_or_multiple_bond"
    assert classification["heavy_atom_bonds_single_only"] is False


def test_deferred_repair_initialization_is_opt_in_for_non_dry2d_paths(
    monkeypatch,
) -> None:
    def reject_natural_fit(*_args, **_kwargs):
        raise ValueError("synthetic natural embedding failure")

    monkeypatch.setattr(
        membrane_builder, "_relax_crosslinker_to_endpoints", reject_natural_fit
    )
    names = ("C1", "C2", "C3", "C4")
    template = {
        name: np.array([float(index), 0.0, 0.0])
        for index, name in enumerate(names)
    }

    with pytest.raises(ValueError, match="No crosslinker endpoint target"):
        _fit_crosslinker_with_target_fallback(
            target_candidates=_single_target_candidate(12.0),
            linker_template=template,
            linker_bonds=[
                ("C1", "C2", 1.0),
                ("C2", "C3", 1.0),
                ("C3", "C4", 1.0),
            ],
            linker_elements={name: "C" for name in names},
            linker_formal_charges={name: 0 for name in names},
            endpoint_names=("C1", "C4"),
            existing_points_A=np.empty((0, 3)),
            box_z_A=None,
            allow_deferred_repair_initialization=False,
        )


def test_deferred_repair_initialization_rejects_disconnected_chemical_graph(
    monkeypatch,
) -> None:
    def reject_natural_fit(*_args, **_kwargs):
        raise ValueError("synthetic natural embedding failure")

    monkeypatch.setattr(
        membrane_builder, "_relax_crosslinker_to_endpoints", reject_natural_fit
    )
    template = {
        "C1": np.array([0.0, 0.0, 0.0]),
        "C2": np.array([1.0, 0.0, 0.0]),
        "C3": np.array([4.0, 0.0, 0.0]),
    }

    with pytest.raises(ValueError, match="linker_covalent_graph_is_disconnected"):
        _fit_crosslinker_with_target_fallback(
            target_candidates=_single_target_candidate(12.0),
            linker_template=template,
            linker_bonds=[("C1", "C2", 1.0)],
            linker_elements={name: "C" for name in template},
            linker_formal_charges={name: 0 for name in template},
            endpoint_names=("C1", "C2"),
            existing_points_A=np.empty((0, 3)),
            box_z_A=100.0,
            allow_deferred_repair_initialization=True,
        )


def test_z_envelope_compression_keeps_endpoints_fixed() -> None:
    fitted = {
        "C1": np.array([0.0, 0.0, 2.0]),
        "C2": np.array([10.0, 0.0, 8.0]),
        "C3": np.array([5.0, 0.0, 20.0]),
    }

    compressed, audit = membrane_builder._compress_crosslinker_z_envelope(
        fitted,
        ("C1", "C2"),
        box_z_A=10.0,
        z_margin_A=1.0,
    )

    assert audit["applied"] is True
    assert audit["accepted"] is True
    assert np.array_equal(compressed["C1"], fitted["C1"])
    assert np.array_equal(compressed["C2"], fitted["C2"])
    assert all(1.0 <= coordinate[2] <= 9.0 for coordinate in compressed.values())
