from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from crosspargen.ligpargen_full_crosslinked import (
    _audited_prior_forcefield,
    _canonical_rtp_name_registry,
    _descriptor_map,
    _merge_consensus,
    _normal_normal_context_audit,
    _normal_normal_interaction_closure_audit,
    _normalized_parameter_record,
    _parameter_disagreements,
    _write_crosslinked_forcefield,
)
from crosspargen.copolymer_input import write_copolymer_input_package
from crosspargen.cu_state_typing import write_cu_state_typing_contexts


def _proper(parameters: tuple[float, ...], atom: str = "OX2") -> dict[str, object]:
    return {
        "storage": "exact_special_bonded_type_lookup",
        "kind": "proper",
        "owner_state": None,
        "key_atom_refs": (
            ("CU1_BRANCH", "N11"),
            ("XLINK", "CX1"),
            ("XLINK", "CX2"),
            ("XLINK", atom),
        ),
        "function": 3,
        "parameters": parameters,
    }


def test_parameter_disagreements_isolates_numerical_conflicts() -> None:
    stable = _proper((0.628, 1.883, 0.0, -2.51, 0.0, 0.0))
    boundary_affected = _proper((16.736, -16.736, 0.0, 0.0, 0.0, 0.0))

    result = _parameter_disagreements([boundary_affected], [stable])

    assert result == [(boundary_affected, stable)]


def test_parameter_disagreements_rejects_different_interaction_sets() -> None:
    left = _proper((0.628, 1.883, 0.0, -2.51, 0.0, 0.0), atom="OX2")
    right = _proper((0.628, 1.883, 0.0, -2.51, 0.0, 0.0), atom="OX3")

    assert _parameter_disagreements([left], [right]) is None


def test_descriptor_map_uses_state_canonical_name_across_contexts() -> None:
    graph = {
        "nodes": [
            {
                "mol2_name": "H_R0_CU1_HC11",
                "atom_id": "R0_CU1_HC11",
                "atom_index": 1,
                "component_id": "CU1",
                "instance_id": "R0_CU1",
                "local_atom_name": "H19",
                "project_role": "starting",
                "residue_index": 1,
                "residue_state": "TEST_CRU_START",
            },
            {
                "mol2_name": "H_R1_CU1_HC11",
                "atom_id": "R1_CU1_HC11",
                "atom_index": 2,
                "component_id": "CU1",
                "instance_id": "R1_CU1",
                "local_atom_name": "H18",
                "project_role": "normal",
                "residue_index": 2,
                "residue_state": "TEST_CRU_NORMAL",
            },
        ]
    }
    canonical = {("CU1_NORMAL", "CU1", "HC11"): "H18"}

    result = _descriptor_map(
        graph,
        model="ordinary_cru_neighborhood_typing_model",
        component_count=10,
        canonical_rtp_names=canonical,
    )

    assert result["H_R0_CU1_HC11"]["context_local_atom_name"] == "H19"
    assert result["H_R0_CU1_HC11"]["local_atom_name"] == "H18"
    assert result["H_R1_CU1_HC11"]["local_atom_name"] == "H18"


def test_branch_atoms_reuse_corresponding_normal_rtp_names(tmp_path: Path) -> None:
    root = tmp_path / "cru_neighborhood_typing"
    root.mkdir()
    normal_model = "ordinary_cru_neighborhood_typing_model"
    branch_model = "branch_context_probe_typing_model"
    normal_node = {
        "mol2_name": "C_R1_CU1_C2",
        "atom_id": "R1_CU1_C2",
        "atom_index": 1,
        "component_id": "CU1",
        "instance_id": "R1_CU1",
        "local_atom_name": "C16",
        "project_role": "normal",
        "residue_index": 2,
        "residue_state": "TEST_CRU_NORMAL",
    }
    branch_node = {
        "mol2_name": "C_A_R1_CU1_BR_C2",
        "atom_id": "A_R1_CU1_BR_C2",
        "atom_index": 2,
        "component_id": "branching_residue",
        "instance_id": "A_R1_CU1_BR",
        "local_atom_name": "C21",
        "project_role": "branch",
        "residue_index": 2,
        "residue_state": "TEST_BRANCH",
    }
    (root / f"{normal_model}_graph.json").write_text(
        json.dumps({"nodes": [normal_node], "edges": []}), encoding="utf-8"
    )
    (root / f"{branch_model}_graph.json").write_text(
        json.dumps({"nodes": [branch_node], "edges": []}), encoding="utf-8"
    )
    projection = [
        {
            "target_state": "CU1_NORMAL",
            "source_model": normal_model,
            "source_atom": normal_node["mol2_name"],
            "rtp_atom_name": "C16",
        },
        {
            "target_state": "CU1_BRANCH",
            "source_model": branch_model,
            "source_atom": branch_node["mol2_name"],
            "rtp_atom_name": "C21",
        },
    ]

    registry = _canonical_rtp_name_registry(
        tmp_path, projection, component_count=10
    )

    assert registry[("CU1_NORMAL", "CU1", "C2")] == "C16"
    assert registry[("CU1_BRANCH", "branching_residue", "C2")] == "C16"


def _descriptor(
    state: str, atom: str, position: int
) -> dict[str, object]:
    return {
        "state": state,
        "local_atom_name": atom,
        "position": ("P", position),
    }


def test_cross_residue_proper_is_owned_by_state_specific_neighbour() -> None:
    branch_rows = [
        _descriptor("CU0_NORMAL", "C013", 0),
        _descriptor("CU0_NORMAL", "CPR", 0),
        _descriptor("CU0_BRANCH", "CPL", 1),
        _descriptor("CU0_BRANCH", "N01", 1),
    ]
    end_rows = [
        _descriptor("CU0_END", "N01", 2),
        _descriptor("CU0_END", "CPL", 2),
        _descriptor("CU0_NORMAL", "CPR", 1),
        _descriptor("CU0_NORMAL", "C013", 1),
    ]

    branch = _normalized_parameter_record(
        kind="proper",
        source_atoms=("a", "b", "c", "d"),
        descriptors=branch_rows,
        function=3,
        parameters=(8.368, 0.0, -8.368, 0.0, 0.0, 0.0),
        adjacency={},
    )
    end = _normalized_parameter_record(
        kind="proper",
        source_atoms=("e", "f", "g", "h"),
        descriptors=end_rows,
        function=3,
        parameters=(6.65256, 0.0, -6.65256, 0.0, 0.0, 0.0),
        adjacency={},
    )

    assert branch["owner_state"] == "CU0_BRANCH"
    assert branch["atom_refs"] == ("-C013", "-CPR", "CPL", "N01")
    assert end["owner_state"] == "CU0_END"
    assert end["atom_refs"] == ("N01", "CPL", "-CPR", "-C013")
    registry: dict[tuple[object, ...], dict[str, object]] = {}
    _merge_consensus(registry, branch, context="normal-to-branch")
    _merge_consensus(registry, end, context="normal-to-end")
    assert len(registry) == 2


def test_crosslinked_typing_projects_a_genuine_internal_normal_context(
    tmp_path: Path,
) -> None:
    package = tmp_path / "crosslinked"
    write_copolymer_input_package(
        package,
        name="PVA_TEST",
        cru=["[*:1]CC(O)[*:2]"],
        branching_residue="[*:1]CC(O[*:3])[*:2]",
        branching_index=0,
        crosslinker="[*:1]CC[*:2]",
        cu_charge=[0],
        crosslinker_charge=0,
    )

    plan = write_cu_state_typing_contexts(package)
    projection = list(
        csv.DictReader(
            (package / "cu_state_projected_atom_types.csv").open(
                encoding="utf-8", newline=""
            )
        )
    )
    normal_rows = [
        row
        for row in projection
        if row["target_state"] == "CU0_NORMAL"
        and row["source_model"] == "ordinary_cru_neighborhood_typing_model"
    ]
    context = _normal_normal_context_audit(
        package,
        projection,
        component_count=1,
        ordered_multiblock=False,
    )

    assert plan["ordinary_parameterization_cru_copies"] == 5
    assert plan["normal_projection_residue_index"] == 3
    assert plan["ordinary_model"]["residue_instance_count"] == 5
    assert {row["source_residue_instance"] for row in normal_rows} == {"R2_CRU"}
    assert {row["source_role"] for row in normal_rows} == {
        "CRU_internal_center_normal_CU"
    }
    assert context["accepted"] is True
    assert context["projected_normal_residue_indices"] == [3]
    assert context["normal_normal_cross_residue_interface_count"] == 2
    assert context["internal_projection_failures"] == []


def test_legacy_three_cru_context_fails_normal_normal_preflight(
    tmp_path: Path,
) -> None:
    package = tmp_path / "ordinary"
    write_copolymer_input_package(
        package,
        name="PVA_TEST",
        cru=["[*:1]CC(O)[*:2]"],
        cu_charge=[0],
    )
    write_cu_state_typing_contexts(package)
    projection = list(
        csv.DictReader(
            (package / "cu_state_projected_atom_types.csv").open(
                encoding="utf-8", newline=""
            )
        )
    )

    context = _normal_normal_context_audit(
        package,
        projection,
        component_count=1,
        ordered_multiblock=False,
    )

    assert context["accepted"] is False
    assert context["normal_normal_cross_residue_interface_count"] == 0
    assert context["internal_projection_failures"]


def test_normal_normal_closure_requires_bond_angle_and_proper() -> None:
    def interaction(kind: str) -> dict[str, object]:
        atom_refs = {
            "bond": ("CPR", "+CPL"),
            "angle": ("C01", "CPR", "+CPL"),
            "proper": ("C01", "CPR", "+CPL", "+C01"),
        }[kind]
        return {
            "storage": "explicit_numerical_rtp_entry",
            "kind": kind,
            "owner_state": "CU0_NORMAL",
            "atom_refs": atom_refs,
        }

    accepted = _normal_normal_interaction_closure_audit(
        [interaction("bond"), interaction("angle"), interaction("proper")]
    )
    incomplete = _normal_normal_interaction_closure_audit(
        [interaction("bond"), interaction("angle")]
    )

    assert accepted["accepted"] is True
    assert accepted["missing_required_interaction_kinds"] == []
    assert incomplete["accepted"] is False
    assert incomplete["missing_required_interaction_kinds"] == ["proper"]


def test_prior_backend_forcefield_is_resolved_only_from_its_audit(
    tmp_path: Path,
) -> None:
    package = tmp_path / "package"
    backend = package / "boss_direct_full"
    forcefield = package / "generated_forcefield/A32_OLD_BOSS_DIRECT.ff"
    unrelated = package / "generated_forcefield/UNTRACKED.ff"
    forcefield.mkdir(parents=True)
    unrelated.mkdir()
    backend.mkdir()
    (backend / "boss_direct_full_audit.json").write_text(
        json.dumps({"forcefield_dir": str(forcefield)}),
        encoding="utf-8",
    )

    assert _audited_prior_forcefield(
        package,
        force_field_backend="boss-direct",
    ) == forcefield.resolve()

    (backend / "boss_direct_full_audit.json").write_text(
        json.dumps({"forcefield_dir": str(tmp_path / "foreign.ff")}),
        encoding="utf-8",
    )
    assert (
        _audited_prior_forcefield(
            package,
            force_field_backend="boss-direct",
        )
        is None
    )


@pytest.mark.parametrize(
    ("counterion_species", "product_charge"),
    (("BR", None), ("NA", -2)),
)
def test_crosslinked_forcefield_reads_counterion_contract_from_package(
    monkeypatch,
    tmp_path: Path,
    counterion_species: str,
    product_charge: int | None,
) -> None:
    package = tmp_path / "package"
    forcefield = package / "generated_forcefield" / "TEST.ff"
    backend = package / "ligpargen_full"
    backend.mkdir(parents=True)
    charge_constraints: dict[str, object] = {
        "counterion_species": counterion_species,
    }
    if product_charge is not None:
        charge_constraints["crosslinked_product_target_charge"] = product_charge
    (package / "normalized_chemical_input.json").write_text(
        json.dumps(
            {
                "charge_constraints": charge_constraints,
            }
        ),
        encoding="utf-8",
    )
    monkeypatch.setattr(
        "crosspargen.ligpargen_full_crosslinked._write_port_and_specbond_audits",
        lambda *_args, **_kwargs: {"accepted": True},
    )

    audit = _write_crosslinked_forcefield(
        forcefield,
        defaults={
            "nbfunc": 1,
            "combination_rule": 3,
            "generate_pairs": "yes",
            "fudge_lj": 0.5,
            "fudge_qq": 0.5,
        },
        state_rows={
            "CU0_NORMAL": [
                {
                    "atom_order": 1,
                    "rtp_atom_name": "C1",
                    "final_type": "LP_CU0_C1",
                    "mass": 12.011,
                    "charge": 0.0,
                    "sigma_nm": 0.35,
                    "epsilon_kj_mol": 0.276144,
                }
            ]
        },
        interactions=[],
        package_dir=package,
        backend_root=backend,
    )

    assert audit["counterion_forcefield"]["counterion_species"] == counterion_species
    assert (forcefield / "ions.itp").is_file()
    assert f"LP_BOSS51_{counterion_species}" in (
        forcefield / "ffnonbonded.itp"
    ).read_text(
        encoding="ascii"
    )
