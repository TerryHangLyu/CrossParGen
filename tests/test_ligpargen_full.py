from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path

import pytest

from crosspargen import cli
from crosspargen.ligpargen_full import (
    _canonical_interaction_atom_refs,
    _parse_explicit_rtp,
    apply_resp_charges_to_ligpargen_full_package,
    enforce_explicit_ligpargen_topology,
    _project_explicit_rtp_interactions,
    _quantize_residue_charges_for_gromacs,
    _write_minimal_forcefield,
    _multicu_state_metadata,
)
from crosspargen.ligpargen_junction_audit import parse_ligpargen_itp


def test_ligpargen_parser_preserves_numerical_atomtypes(tmp_path: Path) -> None:
    path = tmp_path / "probe.itp"
    path.write_text(
        """[ defaults ]
1 3 yes 0.5 0.5
[ atomtypes ]
opls_800 CT 12.011 0.0 A 3.50000e-01 2.76144e-01
[ atoms ]
1 opls_800 1 MOL C1 1 -0.125 12.011
[ bonds ]
[ angles ]
[ dihedrals ]
[ pairs ]
""",
        encoding="ascii",
    )

    parsed = parse_ligpargen_itp(path)

    assert parsed["atomtypes"] == [
        {
            "type": "opls_800",
            "class": "CT",
            "mass": 12.011,
            "charge": 0.0,
            "particle_type": "A",
            "sigma_nm": 0.35,
            "epsilon_kj_mol": 0.276144,
        }
    ]


def test_gromacs_charge_quantization_closes_residue_and_preserves_equal_atoms() -> None:
    rows = [
        {"rtp_atom_name": "C1", "charge": 0.1234566},
        {"rtp_atom_name": "H1", "charge": -0.0617281},
        {"rtp_atom_name": "H2", "charge": -0.0617281},
    ]

    audit = _quantize_residue_charges_for_gromacs(rows, 0.0)

    assert sum(round(float(row["charge"]) * 1_000_000) for row in rows) == 0
    assert rows[1]["charge"] == rows[2]["charge"]
    assert audit["final_quantized_charge"] == 0.0
    assert audit["equal_charge_groups_preserved"] is True


def test_gromacs_charge_quantization_can_use_multiple_equal_groups() -> None:
    rows = [
        {"rtp_atom_name": "A1", "charge": 0.1000004},
        {"rtp_atom_name": "A2", "charge": 0.1000004},
        {"rtp_atom_name": "B1", "charge": -0.0666654},
        {"rtp_atom_name": "B2", "charge": -0.0666654},
        {"rtp_atom_name": "B3", "charge": -0.0666654},
    ]

    audit = _quantize_residue_charges_for_gromacs(rows, 0.0)

    assert sum(round(float(row["charge"]) * 1_000_000) for row in rows) == 0
    assert rows[0]["charge"] == rows[1]["charge"]
    assert rows[2]["charge"] == rows[3]["charge"] == rows[4]["charge"]
    assert len(audit["correction"]["groups"]) == 2


def test_gromacs_charge_quantization_audits_unavoidable_microcharge_split() -> None:
    rows = [
        *(
            {"rtp_atom_name": f"A{index}", "charge": 0.2}
            for index in range(1, 4)
        ),
        *(
            {"rtp_atom_name": f"B{index}", "charge": 0.133333333333}
            for index in range(1, 4)
        ),
    ]

    audit = _quantize_residue_charges_for_gromacs(rows, 1.0)

    assert sum(round(float(row["charge"]) * 1_000_000) for row in rows) == 1_000_000
    assert audit["equal_charge_groups_preserved"] is False
    assert audit["unquantized_equal_charge_groups_preserved"] is True
    assert audit["maximum_serialized_equivalence_split_e"] == 0.000001


def test_ligpargen_improper_consensus_ignores_outer_atom_order_only() -> None:
    assert _canonical_interaction_atom_refs(
        "improper", ("TC1", "C01", "O01", "O02")
    ) == _canonical_interaction_atom_refs(
        "improper", ("O01", "C01", "O02", "TC1")
    )
    assert _canonical_interaction_atom_refs(
        "improper", ("O01", "C01", "O02", "TC1")
    ) != _canonical_interaction_atom_refs(
        "improper", ("O01", "TC1", "O02", "C01")
    )


def test_multicu_ligpargen_states_include_physical_cap_atoms() -> None:
    provenance = [
        {
            "mol2_name": "C_CAP",
            "component_id": "starting_cap",
            "residue_index": "1",
            "project_role": "physical_cap",
        },
        {
            "mol2_name": "C_CU0_START",
            "component_id": "CU0",
            "residue_index": "1",
            "project_role": "start",
        },
        {
            "mol2_name": "C_CU1_NORMAL",
            "component_id": "CU1",
            "residue_index": "2",
            "project_role": "normal",
        },
        {
            "mol2_name": "C_CU1_END",
            "component_id": "CU1",
            "residue_index": "3",
            "project_role": "end",
        },
    ]

    states, representatives, by_source = _multicu_state_metadata(provenance)

    assert states == {1: "CU0_START", 2: "CU1_NORMAL", 3: "CU1_END"}
    assert representatives == {
        "CU0_START": 1,
        "CU1_NORMAL": 2,
        "CU1_END": 3,
    }
    assert by_source["C_CAP"]["project_role"] == "physical_cap"


def _explicit_projection_fixture():
    names = ("A", "B", "C", "D", "E")
    residues = (1, 2, 2, 2, 3)
    states = ("CU0_START", "CU0_NORMAL", "CU0_NORMAL", "CU0_NORMAL", "CU0_END")
    atom_records = []
    atomtypes = []
    atoms = []
    for index, (name, residue, state) in enumerate(zip(names, residues, states)):
        source_type = f"opls_{800 + index}"
        atom_records.append(
            {
                "index": index,
                "source_atom": name,
                "state": state,
                "residue_index": residue,
                "rtp_atom_name": name,
                "atom_order": index,
                "ligpargen_type": source_type,
                "final_type": f"LP{index + 1:04d}",
                "charge": 0.0,
            }
        )
        atomtypes.append(
            {
                "type": source_type,
                "class": "CT",
                "mass": 12.011,
                "charge": 0.0,
                "particle_type": "A",
                "sigma_nm": 0.35,
                "epsilon_kj_mol": 0.276144,
            }
        )
        atoms.append({"index": index, "type": source_type})
    parsed = {
        "defaults": {
            "nbfunc": 1,
            "combination_rule": 3,
            "generate_pairs": "yes",
            "fudge_lj": 0.5,
            "fudge_qq": 0.5,
        },
        "atomtypes": atomtypes,
        "atoms": atoms,
        "bond_terms": [
            {"atoms": (0, 1), "function": 1, "parameters": (0.151, 210000.0)},
            {"atoms": (1, 2), "function": 1, "parameters": (0.152, 220000.0)},
            {"atoms": (2, 4), "function": 1, "parameters": (0.153, 230000.0)},
            {"atoms": (1, 3), "function": 1, "parameters": (0.154, 240000.0)},
        ],
        "angles": [
            {"atoms": (0, 1, 2), "function": 1, "parameters": (111.0, 410.0)}
        ],
        "propers": [
            {
                "atoms": (0, 1, 2, 4),
                "function": 3,
                "parameters": (1.0, 2.0, 3.0, 4.0, 5.0, 6.0),
            }
        ],
        "impropers": [
            {"atoms": (0, 1, 2, 3), "function": 4, "parameters": (180.0, 10.46, 2.0)}
        ],
        "pairs": [(0, 4)],
    }
    graph = {
        "nodes": [{"mol2_name": name} for name in names],
        "edges": [
            {"a": "A", "b": "B"},
            {"a": "B", "b": "C"},
            {"a": "C", "b": "E"},
            {"a": "B", "b": "D"},
        ],
    }
    return parsed, atom_records, graph


def test_full_backend_projects_numerical_terms_to_residue_contexts() -> None:
    parsed, atom_records, graph = _explicit_projection_fixture()

    projected, audit_rows = _project_explicit_rtp_interactions(
        parsed=parsed,
        atom_records=atom_records,
        graph=graph,
        lig_to_source={index: name for index, name in enumerate(("A", "B", "C", "D", "E"))},
    )

    normal = projected["CU0_NORMAL"]
    assert normal["angle"][0]["atom_refs"] == ("-A", "B", "C")
    assert normal["proper"][0]["atom_refs"] == ("-A", "B", "C", "+E")
    assert normal["improper"][0]["atom_refs"] == ("-A", "B", "C", "D")
    assert len(audit_rows) == 7
    assert all(row["parameter_source"] == "LigParGen/BOSS" for row in audit_rows)


def test_full_backend_rejects_disagreeing_normal_contexts() -> None:
    atom_records = [
        {
            "source_atom": source,
            "state": "CU0_NORMAL",
            "residue_index": residue,
            "rtp_atom_name": local,
        }
        for source, residue, local in (
            ("R2_A", 2, "A"),
            ("R2_B", 2, "B"),
            ("R3_A", 3, "A"),
            ("R3_B", 3, "B"),
        )
    ]
    graph = {
        "nodes": [{"mol2_name": row["source_atom"]} for row in atom_records],
        "edges": [
            {"a": "R2_A", "b": "R2_B"},
            {"a": "R3_A", "b": "R3_B"},
        ],
    }
    parsed = {
        "bond_terms": [
            {"atoms": (0, 1), "function": 1, "parameters": (0.15, 200000.0)},
            {"atoms": (2, 3), "function": 1, "parameters": (0.16, 200000.0)},
        ],
        "angles": [],
        "propers": [],
        "impropers": [],
    }

    try:
        _project_explicit_rtp_interactions(
            parsed=parsed,
            atom_records=atom_records,
            graph=graph,
            lig_to_source={index: row["source_atom"] for index, row in enumerate(atom_records)},
            representative_residue_by_state={"CU0_NORMAL": 3},
        )
    except ValueError as error:
        assert "contexts disagree" in str(error)
    else:
        raise AssertionError("Conflicting NORMAL-context parameters were accepted")


def test_full_backend_writes_bonded_values_in_rtp_not_ffbonded(tmp_path: Path) -> None:
    parsed, atom_records, graph = _explicit_projection_fixture()
    projected, _audit_rows = _project_explicit_rtp_interactions(
        parsed=parsed,
        atom_records=atom_records,
        graph=graph,
        lig_to_source={index: name for index, name in enumerate(("A", "B", "C", "D", "E"))},
    )
    state_rows = {}
    for row in atom_records:
        state_rows.setdefault(row["state"], []).append(row)

    audit = _write_minimal_forcefield(
        tmp_path / "LIGPARGEN_FULL.ff",
        parsed=parsed,
        atom_records=atom_records,
        projected_interactions=projected,
        state_rows=state_rows,
    )

    ff_dir = tmp_path / "LIGPARGEN_FULL.ff"
    rtp = (ff_dir / "aminoacids.rtp").read_text(encoding="ascii")
    bonded = (ff_dir / "ffbonded.itp").read_text(encoding="ascii")
    assert "     1      1       3         4             0      3    1         0" in rtp
    assert "-A     B      C      +E" in rtp
    assert "1 2 3 4 5 6" in rtp
    assert "180 10.46 2" in rtp
    assert "[ bondtypes ]" not in bonded
    assert "[ angletypes ]" not in bonded
    assert "[ dihedraltypes ]" not in bonded
    assert audit["bonded_parameter_storage"] == "explicit_numerical_rtp_entries"
    assert audit["pdb2gmx_generate_all_dihedrals"] is False
    assert audit["stock_gromacs_bonded_fallback_allowed"] is False


def test_explicit_topology_gate_removes_only_provable_proper_duplicate(
    tmp_path: Path,
) -> None:
    topology = tmp_path / "topol.top"
    topology.write_text(
        """[ bonds ]
1 2 1 0.1529 224262.4
[ angles ]
1 2 3 1 112.7 488.273
[ dihedrals ]
1 2 3 4 3
1 2 3 4 3 1.36 -0.523 0.837 -1.674 0 0
2 3 4 5 4 180 10.46 2
""",
        encoding="ascii",
    )

    audit = enforce_explicit_ligpargen_topology(
        [topology], audit_path=tmp_path / "audit.json"
    )

    text = topology.read_text(encoding="ascii")
    assert "1 2 3 4 3\n" not in text
    assert "1 2 3 4 3 1.36" in text
    assert audit["accepted"] is True
    assert audit["removed_lookup_only_duplicate_count"] == 1


def test_explicit_topology_gate_rejects_unresolved_lookup(tmp_path: Path) -> None:
    topology = tmp_path / "topol.top"
    topology.write_text("[ angles ]\n1 2 3 1\n", encoding="ascii")

    try:
        enforce_explicit_ligpargen_topology(
            [topology], audit_path=tmp_path / "audit.json"
        )
    except RuntimeError as error:
        assert "parameter provenance" in str(error)
    else:
        raise AssertionError("Strict topology gate accepted a type-based lookup")


def test_crosslinked_topology_gate_materializes_only_exact_ligpargen_rows(
    tmp_path: Path,
) -> None:
    topology = tmp_path / "topol.top"
    topology.write_text(
        """[ atoms ]
1 LP_B00_C1 1 B00 C1 1 0.0 12.011
2 LP_XLK_C1 2 XLK C1 2 0.0 12.011
[ bonds ]
1 2 1
[ pairs ]
""",
        encoding="ascii",
    )
    bonded = tmp_path / "ffbonded.itp"
    bonded.write_text(
        """[ bondtypes ]
LP_B00_C1 LP_XLK_C1 1 0.151 220000
""",
        encoding="ascii",
    )

    audit = enforce_explicit_ligpargen_topology(
        [topology], bonded_path=bonded
    )

    assert "1 2 1 0.151 220000" in topology.read_text(encoding="ascii")
    assert audit["accepted"] is True
    assert audit["materialized_exact_ligpargen_count"] == 1
    assert audit["stock_gromacs_bonded_fallback_used"] is False


def test_crosslinked_topology_gate_extends_only_unambiguous_ligpargen_class(
    tmp_path: Path,
) -> None:
    topology = tmp_path / "topol.top"
    topology.write_text(
        """[ atoms ]
1 LP_H_EQ1 1 RES H1 1 0.0 1.008
2 LP_C1 1 RES C1 1 0.0 12.011
3 LP_C2 1 RES C2 1 0.0 12.011
4 LP_C3 1 RES C3 1 0.0 12.011
[ dihedrals ]
1 2 3 4 3
""",
        encoding="ascii",
    )
    bonded = tmp_path / "ffbonded.itp"
    bonded.write_text(
        """[ dihedraltypes ]
LP_H_EQ2 LP_C1 LP_C2 LP_C3 3 0.1 0.2 0.3 0.4 0.5 0.6
""",
        encoding="ascii",
    )
    projection = tmp_path / "atom_projection.csv"
    projection.write_text(
        "final_type,class\n"
        "LP_H_EQ1,HC\nLP_H_EQ2,HC\nLP_C1,CT\nLP_C2,CT\nLP_C3,CT\n",
        encoding="ascii",
    )

    audit = enforce_explicit_ligpargen_topology(
        [topology],
        bonded_path=bonded,
        atom_projection_path=projection,
    )

    assert audit["accepted"] is True
    row = audit["files"][0]["materialized_exact_ligpargen_rows"][0]
    assert row["resolution"] == "ligpargen_bonded_class_consensus_extension"
    assert "1 2 3 4 3 0.1 0.2 0.3 0.4 0.5 0.6" in topology.read_text(
        encoding="ascii"
    )


def test_crosslinked_topology_gate_rejects_conflicting_ligpargen_class_consensus(
    tmp_path: Path,
) -> None:
    topology = tmp_path / "topol.top"
    topology.write_text(
        """[ atoms ]
1 LP_H_EQ1 1 RES H1 1 0.0 1.008
2 LP_C1 1 RES C1 1 0.0 12.011
3 LP_C2 1 RES C2 1 0.0 12.011
4 LP_C3 1 RES C3 1 0.0 12.011
[ dihedrals ]
1 2 3 4 3
""",
        encoding="ascii",
    )
    bonded = tmp_path / "ffbonded.itp"
    bonded.write_text(
        """[ dihedraltypes ]
LP_H_EQ2 LP_C1 LP_C2 LP_C3 3 0.1 0.2 0.3 0.4 0.5 0.6
LP_H_EQ3 LP_C1 LP_C2 LP_C3 3 1.1 1.2 1.3 1.4 1.5 1.6
""",
        encoding="ascii",
    )
    projection = tmp_path / "atom_projection.csv"
    projection.write_text(
        "final_type,class\n"
        "LP_H_EQ1,HC\nLP_H_EQ2,HC\nLP_H_EQ3,HC\n"
        "LP_C1,CT\nLP_C2,CT\nLP_C3,CT\n",
        encoding="ascii",
    )

    try:
        enforce_explicit_ligpargen_topology(
            [topology],
            bonded_path=bonded,
            atom_projection_path=projection,
        )
    except ValueError as error:
        assert "Conflicting LigParGen/BOSS parameters" in str(error)
    else:
        raise AssertionError("Conflicting LigParGen class parameters were accepted")


def test_explicit_rtp_audit_handles_repeated_residue_numbers_after_merge_all(
    tmp_path: Path,
) -> None:
    rtp = tmp_path / "aminoacids.rtp"
    rtp.write_text(
        """[ bondedtypes ]
1 1 3 4 1 3 1 0
[ RES ]
 [ atoms ]
A LP_A 0.0 1
B LP_B 0.0 1
 [ bonds ]
A B 0.15 200000
""",
        encoding="ascii",
    )
    topology = tmp_path / "topol.top"
    topology.write_text(
        """[ atoms ]
1 LP_A 1 RES A 1 0.0 12.011
2 LP_B 1 RES B 1 0.0 12.011
3 LP_A 1 RES A 1 0.0 12.011
4 LP_B 1 RES B 1 0.0 12.011
[ bonds ]
1 2 1 0.15 200000
3 4 1 0.15 200000
""",
        encoding="ascii",
    )

    audit = enforce_explicit_ligpargen_topology([topology], rtp_path=rtp)

    assert audit["accepted"] is True
    assert audit["rtp_topology_equivalence"][0]["expected_counts"]["bond"] == 2


def test_explicit_topology_gate_collapses_overlapping_terminal_rtp_rows(
    tmp_path: Path,
) -> None:
    rtp = tmp_path / "aminoacids.rtp"
    rtp.write_text(
        """[ bondedtypes ]
1 1 3 4 1 3 1 0
[ S00 ]
 [ atoms ]
A LP_A 0.0 1
B LP_B 0.0 1
 [ bonds ]
A B 0.140 200000
B +A 0.151 210000
 [ angles ]
A B +A 111.0 410.0
 [ dihedrals ]
A B +A +B 1 2 3 4 5 6
[ N00 ]
 [ atoms ]
A LP_A 0.0 1
B LP_B 0.0 1
 [ bonds ]
A B 0.140 200000
-B A 0.150 205000
B +A 0.150 205000
 [ angles ]
-A -B A 110.0 405.0
A B +A 110.0 405.0
 [ dihedrals ]
-A -B A B 6 5 4 3 2 1
A B +A +B 6 5 4 3 2 1
[ E00 ]
 [ atoms ]
A LP_A 0.0 1
B LP_B 0.0 1
 [ bonds ]
A B 0.140 200000
-B A 0.152 220000
 [ angles ]
-A -B A 112.0 420.0
 [ dihedrals ]
-A -B A B 7 8 9 10 11 12
""",
        encoding="ascii",
    )
    topology = tmp_path / "topol.top"
    topology.write_text(
        """[ atoms ]
1 LP_A 1 S00 A 1 0.0 12.011
2 LP_B 1 S00 B 1 0.0 12.011
3 LP_A 2 N00 A 2 0.0 12.011
4 LP_B 2 N00 B 2 0.0 12.011
5 LP_A 3 E00 A 3 0.0 12.011
6 LP_B 3 E00 B 3 0.0 12.011
[ bonds ]
1 2 1 0.140 200000
2 3 1 0.150 205000
3 4 1 0.140 200000
4 5 1 0.150 205000
5 6 1 0.140 200000
[ angles ]
1 2 3 1 110.0 405.0
3 4 5 1 110.0 405.0
[ dihedrals ]
1 2 3 4 3 1 2 3 4 5 6
1 2 3 4 3 6 5 4 3 2 1
3 4 5 6 3 6 5 4 3 2 1
3 4 5 6 3 7 8 9 10 11 12
[ pairs ]
1 4 1
2 5 1
3 6 1
""",
        encoding="ascii",
    )

    audit = enforce_explicit_ligpargen_topology([topology], rtp_path=rtp)

    assert audit["accepted"] is True
    assert audit["duplicate_rtp_declaration_count"] == 6
    assert audit["removed_topology_duplicate_count"] == 2
    assert audit["replaced_topology_parameter_count"] == 4
    normalization = audit["physical_interaction_normalization"][0]
    assert len(normalization["state_specific_precedence_selections"]) == 6
    text = topology.read_text(encoding="ascii")
    assert "2 3 1 0.151 210000" in text
    assert "1 2 3 4 3 1 2 3 4 5 6" in text
    assert "4 5 1 0.152 220000" in text
    assert text.count("1 2 3 4 3") == 1
    assert text.count("3 4 5 6 3") == 1


def _write_state_incompatible_neighbor_fixture(
    tmp_path: Path, *, branch_rtp_contains_h: bool
) -> tuple[Path, Path]:
    branch_h = "H LP_H 0.0 1\n" if branch_rtp_contains_h else ""
    rtp = tmp_path / "aminoacids.rtp"
    rtp.write_text(
        """[ bondedtypes ]
1 1 3 4 1 3 1 0
[ S00 ]
 [ atoms ]
A LP_A 0.0 1
B LP_B 0.0 1
 [ bonds ]
A B 0.140 200000
B +A 0.150 205000
 [ dihedrals ]
A B +A +H 1 2 3 4 5 6
[ B00 ]
 [ atoms ]
A LP_A 0.0 1
B LP_B 0.0 1
"""
        + branch_h
        + """ [ bonds ]
A B 0.140 200000
-B A 0.150 205000
B +A 0.150 205000
[ E00 ]
 [ atoms ]
A LP_A 0.0 1
B LP_B 0.0 1
 [ bonds ]
A B 0.140 200000
-B A 0.150 205000
""",
        encoding="ascii",
    )
    topology = tmp_path / "topol.top"
    topology.write_text(
        """[ atoms ]
1 LP_A 1 S00 A 1 0.0 12.011
2 LP_B 1 S00 B 1 0.0 12.011
3 LP_A 2 B00 A 2 0.0 12.011
4 LP_B 2 B00 B 2 0.0 12.011
5 LP_A 3 E00 A 3 0.0 12.011
6 LP_B 3 E00 B 3 0.0 12.011
[ bonds ]
1 2 1 0.140 200000
2 3 1 0.150 205000
3 4 1 0.140 200000
4 5 1 0.150 205000
5 6 1 0.140 200000
[ pairs ]
1 4 1
2 5 1
3 6 1
""",
        encoding="ascii",
    )
    return rtp, topology


def test_explicit_topology_gate_skips_cross_residue_row_incompatible_with_branch_state(
    tmp_path: Path,
) -> None:
    rtp, topology = _write_state_incompatible_neighbor_fixture(
        tmp_path, branch_rtp_contains_h=False
    )

    audit = enforce_explicit_ligpargen_topology([topology], rtp_path=rtp)

    assert audit["accepted"] is True
    assert audit["state_incompatible_cross_residue_declaration_count"] == 1
    normalization = audit["physical_interaction_normalization"][0]
    skipped = normalization["state_incompatible_cross_residue_declarations"]
    assert skipped == [
        {
            "topology": str(topology),
            "reason": "cross_residue_reference_not_in_actual_neighbor_state",
            "residue_index": 1,
            "residue": "S00",
            "kind": "proper",
            "atom_refs": ["A", "B", "+A", "+H"],
            "missing_atom_ref": "+H",
            "target_residue_index": 2,
            "target_residue": "B00",
            "target_rtp_atom_count": 2,
            "target_topology_atom_count": 2,
        }
    ]
    equivalence = audit["rtp_topology_equivalence"][0]
    assert equivalence["state_incompatible_cross_residue_declaration_count"] == 1
    assert equivalence["expected_counts"].get("proper", 0) == 0


def test_explicit_topology_gate_rejects_missing_neighbor_atom_declared_by_branch_rtp(
    tmp_path: Path,
) -> None:
    rtp, topology = _write_state_incompatible_neighbor_fixture(
        tmp_path, branch_rtp_contains_h=True
    )
    audit_path = tmp_path / "audit.json"

    with pytest.raises(RuntimeError, match="parameter provenance"):
        enforce_explicit_ligpargen_topology(
            [topology], rtp_path=rtp, audit_path=audit_path
        )

    audit = json.loads(audit_path.read_text(encoding="utf-8"))
    assert audit["accepted"] is False
    assert audit["state_incompatible_cross_residue_declaration_count"] == 0
    assert audit["failures"] == [
        {
            "topology": str(topology),
            "reason": "rtp_atom_reference_absent_from_topology",
            "residue_index": 1,
            "residue": "S00",
            "kind": "proper",
            "atom_ref": "+H",
        }
    ]


def test_explicit_topology_gate_rejects_same_priority_rtp_conflict(
    tmp_path: Path,
) -> None:
    rtp = tmp_path / "aminoacids.rtp"
    rtp.write_text(
        """[ bondedtypes ]
1 1 3 4 1 3 1 0
[ N00 ]
 [ atoms ]
A LP_A 0.0 1
B LP_B 0.0 1
 [ bonds ]
-B A 0.150 205000
B +A 0.160 205000
""",
        encoding="ascii",
    )
    topology = tmp_path / "topol.top"
    topology.write_text(
        """[ atoms ]
1 LP_A 1 S00 A 1 0.0 12.011
2 LP_B 1 S00 B 1 0.0 12.011
3 LP_A 2 N00 A 2 0.0 12.011
4 LP_B 2 N00 B 2 0.0 12.011
5 LP_A 3 N00 A 3 0.0 12.011
6 LP_B 3 N00 B 3 0.0 12.011
7 LP_A 4 E00 A 4 0.0 12.011
8 LP_B 4 E00 B 4 0.0 12.011
[ bonds ]
4 5 1 0.150 205000
""",
        encoding="ascii",
    )
    audit_path = tmp_path / "audit.json"

    try:
        enforce_explicit_ligpargen_topology(
            [topology], rtp_path=rtp, audit_path=audit_path
        )
    except RuntimeError as error:
        assert "parameter provenance" in str(error)
    else:
        raise AssertionError("Conflicting same-priority RTP rows were accepted")

    audit = json.loads(audit_path.read_text(encoding="utf-8"))
    assert audit["accepted"] is False
    assert any(
        row["reason"] == "conflicting_same_priority_explicit_rtp_interactions"
        for row in audit["failures"]
    )


def _write_explicit_rtp_equivalence_fixture(tmp_path: Path) -> tuple[Path, Path]:
    rtp = tmp_path / "aminoacids.rtp"
    rtp.write_text(
        """[ bondedtypes ]
1 1 3 4 1 3 1 0
[ RES ]
 [ atoms ]
A LP0001 0.0 1
B LP0002 0.0 1
C LP0003 0.0 1
D LP0004 0.0 1
 [ bonds ]
A B 0.150 200000
B C 0.151 210000
C D 0.152 220000
 [ angles ]
A B C 110.0 400.0
B C D 111.0 410.0
 [ dihedrals ]
A B C D 1 2 3 4 5 6
 [ impropers ]
A B C D 180 10.46 2
""",
        encoding="ascii",
    )
    topology = tmp_path / "topol.top"
    topology.write_text(
        """[ atoms ]
1 LP0001 1 RES A 1 0.0 12.011
2 LP0002 1 RES B 1 0.0 12.011
3 LP0003 1 RES C 1 0.0 12.011
4 LP0004 1 RES D 1 0.0 12.011
[ bonds ]
1 2 1 0.150 200000
2 3 1 0.151 210000
3 4 1 0.152 220000
[ angles ]
1 2 3 1 110.0 400.0
2 3 4 1 111.0 410.0
[ dihedrals ]
1 2 3 4 3 1 2 3 4 5 6
4 3 2 1 4 180 10.46 2
[ pairs ]
1 4 1
""",
        encoding="ascii",
    )
    return rtp, topology


def test_explicit_topology_gate_proves_rtp_and_one_four_equivalence(
    tmp_path: Path,
) -> None:
    rtp, topology = _write_explicit_rtp_equivalence_fixture(tmp_path)

    audit = enforce_explicit_ligpargen_topology([topology], rtp_path=rtp)

    equivalence = audit["rtp_topology_equivalence"][0]
    assert equivalence["accepted"] is True
    assert equivalence["expected_counts"] == {
        "bond": 3,
        "angle": 2,
        "proper": 1,
        "improper": 1,
    }
    assert equivalence["expected_pair_count"] == 1
    assert equivalence["actual_pair_count"] == 1


def test_explicit_topology_gate_accepts_only_audited_cross_special_improper(
    tmp_path: Path,
) -> None:
    rtp, topology = _write_explicit_rtp_equivalence_fixture(tmp_path)
    topology.write_text(
        topology.read_text(encoding="ascii").replace(
            "[ pairs ]",
            "4 2 3 1 4 180 0 2\n[ pairs ]",
        ),
        encoding="ascii",
    )
    special = {
        str(topology): [
            {
                "kind": "improper",
                "atom_ids": [4, 2, 3, 1],
                "function": 4,
                "parameters": [180.0, 0.0, 2.0],
            }
        ]
    }

    audit = enforce_explicit_ligpargen_topology(
        [topology],
        rtp_path=rtp,
        allowed_non_rtp_interactions=special,
    )

    assert audit["accepted"] is True
    assert audit["additional_allowed_non_rtp_count"] == 1
    equivalence = audit["rtp_topology_equivalence"][0]
    assert equivalence["accepted"] is True
    assert equivalence["allowed_non_rtp_count"] == 1
    assert equivalence["unused_allowed_non_rtp_count"] == 0


def test_explicit_topology_gate_rejects_missing_one_four_pair(
    tmp_path: Path,
) -> None:
    rtp, topology = _write_explicit_rtp_equivalence_fixture(tmp_path)
    topology.write_text(
        topology.read_text(encoding="ascii").replace("1 4 1\n", ""),
        encoding="ascii",
    )

    try:
        enforce_explicit_ligpargen_topology([topology], rtp_path=rtp)
    except RuntimeError as error:
        assert "RTP/topology equivalence" in str(error)
    else:
        raise AssertionError("Strict topology gate accepted a missing 1-4 pair")


def test_cli_exposes_strict_ligpargen_full_backend() -> None:
    args = cli.build_parser().parse_args(
        [
            "copolymer-input",
            "--name", "PVP",
            "--CRU", "[*]C(N1C(=O)CCC1)C[*]",
            "--CU-charge", "0",
            "--force-field-backend", "ligpargen-full",
            "--auto-resp",
            "--out-dir", "runs/pvp",
        ]
    )

    assert args.force_field_backend == "ligpargen-full"
    assert args.ligpargen_charge_model == "CM1A-LBCC"
    assert args.ligpargen_charge_source == "resp"


def test_full_backend_skips_foyer_resp_and_native_gromacs(
    monkeypatch, tmp_path: Path
) -> None:
    (tmp_path / "normalized_chemical_input.json").write_text(
        '{"polymer_mode":"ordinary_polymer","ordinary_chain_target":null}\n',
        encoding="ascii",
    )
    monkeypatch.setattr(
        cli,
        "write_cu_state_typing_contexts",
        lambda *_args, **kwargs: {"accepted": True, "run_foyer": kwargs["run_foyer"]},
    )
    monkeypatch.setattr(
        cli,
        "generate_ligpargen_full_package",
        lambda *_args, **_kwargs: {
            "success": True,
            "production_ready": True,
            "forcefield_dir": str(tmp_path / "generated_forcefield/LIGPARGEN_FULL.ff"),
        },
    )
    for name in (
        "write_cu_state_bonded_coverage",
        "run_cu_state_resp",
        "write_cu_state_gromacs_package",
    ):
        monkeypatch.setattr(
            cli,
            name,
            lambda *_args, _name=name, **_kwargs: (_ for _ in ()).throw(
                AssertionError(f"{_name} must not run in ligpargen-full mode")
            ),
        )
    args = argparse.Namespace(
        force_field_backend="ligpargen-full",
        ligpargen_charge_source="cm1a-lbcc",
        auto_dry2d=False,
        ligpargen_command=None,
        ligpargen_bossdir=None,
        ligpargen_charge_model="CM1A-LBCC",
        ligpargen_max_atoms=200,
        orca="orca",
        qm_backend="auto",
        qm_python=None,
        xtb=None,
        qm_memory_mb=64000,
        gpu_headroom_mb=512,
        resp_max_parallel=1,
        resp_nprocs=16,
        foyer_python=None,
        foyer_xml=None,
        source_forcefield=None,
        missing_parameter_policy="fail",
        ligpargen_fragment_radius=2,
        ligpargen_max_contexts=3,
    )

    audit = cli._run_copolymer_input_auto_resp(tmp_path, args)

    assert audit["success"] is True
    assert [row["stage"] for row in audit["stages"]] == [
        "chemical_input",
        "complete_neighborhood_graph_generation",
        "ligpargen_full_parameterization",
    ]


def test_full_backend_can_project_xpoly_resp_without_mixing_other_parameters(
    monkeypatch, tmp_path: Path
) -> None:
    (tmp_path / "normalized_chemical_input.json").write_text(
        '{"polymer_mode":"ordinary_polymer","ordinary_chain_target":null}\n',
        encoding="ascii",
    )
    monkeypatch.setattr(
        cli, "write_cu_state_typing_contexts", lambda *_a, **_k: {"accepted": True}
    )
    monkeypatch.setattr(
        cli,
        "generate_ligpargen_full_package",
        lambda *_a, **_k: {
            "success": True,
            "production_ready": True,
            "forcefield_dir": str(tmp_path / "generated_forcefield/LIGPARGEN_FULL.ff"),
        },
    )
    monkeypatch.setattr(
        cli,
        "run_cu_state_resp",
        lambda *_a, **_k: {
            "success": True,
            "production_ready": True,
            "charge_row_count": 53,
            "uncovered_projected_atom_count": 0,
            "backend": "gpu4pyscf",
        },
    )
    monkeypatch.setattr(
        cli,
        "apply_resp_charges_to_ligpargen_full_package",
        lambda *_a, **_k: {"success": True, "charge_row_count": 53},
    )
    args = argparse.Namespace(
        force_field_backend="ligpargen-full",
        ligpargen_charge_source="resp",
        ligpargen_charge_model="CM1A-LBCC",
        auto_dry2d=False,
        ligpargen_command=None,
        ligpargen_bossdir=None,
        ligpargen_max_atoms=200,
        orca="orca",
        qm_backend="auto",
        qm_python=None,
        xtb=None,
        qm_memory_mb=64000,
        gpu_headroom_mb=512,
        resp_max_parallel=1,
        resp_nprocs=16,
        foyer_python=None,
        foyer_xml=None,
        source_forcefield=None,
        missing_parameter_policy="fail",
        ligpargen_fragment_radius=2,
        ligpargen_max_contexts=3,
    )

    audit = cli._run_copolymer_input_auto_resp(tmp_path, args)

    assert audit["success"] is True
    assert [row["stage"] for row in audit["stages"]][-2:] == [
        "qm_resp",
        "resp_charge_projection_to_ligpargen_full",
    ]


def test_crosslinked_full_backend_runs_parameterization_before_resp(
    monkeypatch, tmp_path: Path
) -> None:
    (tmp_path / "normalized_chemical_input.json").write_text(
        '{"polymer_mode":"crosslinked_polymer"}\n', encoding="ascii"
    )
    calls: list[str] = []
    monkeypatch.setattr(
        cli,
        "write_cu_state_typing_contexts",
        lambda *_a, **_k: calls.append("graphs") or {"accepted": True},
    )
    monkeypatch.setattr(
        cli,
        "generate_ligpargen_full_package",
        lambda *_a, **_k: calls.append("parameters")
        or {
            "success": True,
            "production_ready": True,
            "forcefield_dir": str(tmp_path / "generated_forcefield/LIGPARGEN_FULL.ff"),
        },
    )
    monkeypatch.setattr(
        cli,
        "run_cu_state_resp",
        lambda *_a, **_k: calls.append("resp")
        or {
            "success": True,
            "production_ready": True,
            "charge_row_count": 91,
            "uncovered_projected_atom_count": 0,
            "backend": "gpu4pyscf",
        },
    )
    monkeypatch.setattr(
        cli,
        "apply_resp_charges_to_ligpargen_full_package",
        lambda *_a, **_k: calls.append("project")
        or {"success": True, "charge_row_count": 91},
    )
    args = argparse.Namespace(
        force_field_backend="ligpargen-full",
        ligpargen_charge_source="resp",
        ligpargen_charge_model="CM1A-LBCC",
        auto_dry2d=True,
        ligpargen_command=None,
        ligpargen_bossdir=None,
        ligpargen_max_atoms=200,
        orca="orca",
        qm_backend="auto",
        qm_python=None,
        xtb=None,
        qm_memory_mb=64000,
        gpu_headroom_mb=512,
        resp_max_parallel=1,
        resp_nprocs=16,
        foyer_python=None,
        foyer_xml=None,
        source_forcefield=None,
        missing_parameter_policy="fail",
        ligpargen_fragment_radius=2,
        ligpargen_max_contexts=3,
    )

    audit = cli._run_copolymer_input_auto_resp(tmp_path, args)

    assert audit["success"] is True
    assert calls == ["graphs", "parameters", "resp", "project"]


def test_full_backend_blocks_before_resp_when_parameterization_is_unaccepted(
    monkeypatch, tmp_path: Path
) -> None:
    (tmp_path / "normalized_chemical_input.json").write_text(
        '{"polymer_mode":"crosslinked_polymer"}\n', encoding="ascii"
    )
    monkeypatch.setattr(
        cli, "write_cu_state_typing_contexts", lambda *_a, **_k: {"accepted": True}
    )
    monkeypatch.setattr(
        cli,
        "generate_ligpargen_full_package",
        lambda *_a, **_k: {
            "success": False,
            "production_ready": False,
            "forcefield_dir": None,
        },
    )
    monkeypatch.setattr(
        cli,
        "run_cu_state_resp",
        lambda *_a, **_k: (_ for _ in ()).throw(
            AssertionError("RESP must not run after failed parameter coverage")
        ),
    )
    args = argparse.Namespace(
        force_field_backend="ligpargen-full",
        ligpargen_charge_source="resp",
        ligpargen_charge_model="CM1A-LBCC",
        auto_dry2d=False,
        ligpargen_command=None,
        ligpargen_bossdir=None,
        ligpargen_max_atoms=200,
        orca="orca",
        qm_backend="auto",
        qm_python=None,
        xtb=None,
        qm_memory_mb=64000,
        gpu_headroom_mb=512,
        resp_max_parallel=1,
        resp_nprocs=16,
        foyer_python=None,
        foyer_xml=None,
        source_forcefield=None,
        missing_parameter_policy="fail",
        ligpargen_fragment_radius=2,
        ligpargen_max_contexts=3,
    )

    audit = cli._run_copolymer_input_auto_resp(tmp_path, args)

    assert audit["success"] is False
    assert audit["blocked_at"] == "ligpargen_full_parameterization"


def test_full_backend_blocks_when_resp_projection_is_unaccepted(
    monkeypatch, tmp_path: Path
) -> None:
    (tmp_path / "normalized_chemical_input.json").write_text(
        '{"polymer_mode":"crosslinked_polymer"}\n', encoding="ascii"
    )
    monkeypatch.setattr(
        cli, "write_cu_state_typing_contexts", lambda *_a, **_k: {"accepted": True}
    )
    monkeypatch.setattr(
        cli,
        "generate_ligpargen_full_package",
        lambda *_a, **_k: {
            "success": True,
            "production_ready": True,
            "forcefield_dir": str(tmp_path / "generated_forcefield/LIGPARGEN_FULL.ff"),
        },
    )
    monkeypatch.setattr(
        cli,
        "run_cu_state_resp",
        lambda *_a, **_k: {
            "success": True,
            "production_ready": True,
            "charge_row_count": 91,
            "uncovered_projected_atom_count": 0,
            "backend": "gpu4pyscf",
        },
    )
    monkeypatch.setattr(
        cli,
        "apply_resp_charges_to_ligpargen_full_package",
        lambda *_a, **_k: {"success": False, "charge_row_count": 90},
    )
    args = argparse.Namespace(
        force_field_backend="ligpargen-full",
        ligpargen_charge_source="resp",
        ligpargen_charge_model="CM1A-LBCC",
        auto_dry2d=False,
        ligpargen_command=None,
        ligpargen_bossdir=None,
        ligpargen_max_atoms=200,
        orca="orca",
        qm_backend="auto",
        qm_python=None,
        xtb=None,
        qm_memory_mb=64000,
        gpu_headroom_mb=512,
        resp_max_parallel=1,
        resp_nprocs=16,
        foyer_python=None,
        foyer_xml=None,
        source_forcefield=None,
        missing_parameter_policy="fail",
        ligpargen_fragment_radius=2,
        ligpargen_max_contexts=3,
    )

    audit = cli._run_copolymer_input_auto_resp(tmp_path, args)

    assert audit["success"] is False
    assert audit["blocked_at"] == "resp_charge_projection_to_ligpargen_full"


def test_crosslinked_resp_projection_closes_product_and_physical_caps(
    tmp_path: Path,
) -> None:
    (tmp_path / "ligpargen_full").mkdir()
    ff_dir = tmp_path / "generated_forcefield/LIGPARGEN_FULL.ff"
    ff_dir.mkdir(parents=True)
    (tmp_path / "cu_state_resp_fit_audit.json").write_text(
        json.dumps(
            {
                "production_ready": True,
                "phase": "cu_state_qm_resp",
                "execute": True,
            }
        ),
        encoding="utf-8",
    )
    (tmp_path / "normalized_chemical_input.json").write_text(
        json.dumps(
            {
                "ordered_CU": [
                    {"index": 0, "net_charge": 0},
                    {"index": 1, "net_charge": 0},
                ],
                "physical_caps": {
                    "starting": {"formal_charge": 1},
                    "ending": {"formal_charge": -1},
                },
                "charge_constraints": {
                    "crosslinked_product_target_charge": 2
                },
            }
        ),
        encoding="utf-8",
    )
    (tmp_path / "ligpargen_full/ligpargen_full_audit.json").write_text(
        json.dumps(
            {
                "forcefield_dir": "/stale/package/LIGPARGEN_FULL.ff",
                "source_isolation_gate": {
                    "accepted": True,
                    "consumed_parameter_sources": ["LigParGen/BOSS"],
                },
            }
        ),
        encoding="utf-8",
    )
    (tmp_path / "cu_state_residue_charge_table.csv").write_text(
        "target_state,rtp_atom_name,rtp_charge_3dp,charge_source\n"
        "CU0_START,A,1.0,resp_l2_projected\n"
        "CU1_END,A,-1.0,resp_l2_projected\n"
        "CU0_BRANCH,A,0.4,resp_l2_projected\n"
        "CU1_BRANCH,A,0.4,resp_l2_projected\n"
        "XLINK,A,1.2,resp_l2_projected\n",
        encoding="utf-8",
    )
    (ff_dir / "aminoacids.rtp").write_text(
        """[ S00 ]
 [ atoms ]
 A LP_S00_A 0.0 1
[ E01 ]
 [ atoms ]
 A LP_E01_A 0.0 1
[ B00 ]
 [ atoms ]
 A LP_B00_A 0.0 1
[ B01 ]
 [ atoms ]
 A LP_B01_A 0.0 1
[ XLK ]
 [ atoms ]
 A LP_XLK_A 0.0 1
""",
        encoding="ascii",
    )

    audit = apply_resp_charges_to_ligpargen_full_package(tmp_path)

    closures = {
        row["state"]: row["final_quantized_charge"]
        for row in audit["gromacs_serialization_charge_closure"]
    }
    assert closures["CU0_START"] == 1.0
    assert closures["CU1_END"] == -1.0
    assert 2 * closures["CU0_BRANCH"] + closures["XLINK"] == 2.0
    assert 2 * closures["CU1_BRANCH"] + closures["XLINK"] == 2.0
    assert audit["forcefield_dir"] == str(ff_dir)


def test_crosslinked_resp_projection_uses_unrounded_component_targets(
    tmp_path: Path,
) -> None:
    (tmp_path / "ligpargen_full").mkdir()
    ff_dir = tmp_path / "generated_forcefield/LIGPARGEN_FULL.ff"
    ff_dir.mkdir(parents=True)
    (tmp_path / "cu_state_resp_fit_audit.json").write_text(
        json.dumps(
            {
                "production_ready": True,
                "phase": "cu_state_qm_resp",
                "execute": True,
            }
        ),
        encoding="utf-8",
    )
    (tmp_path / "normalized_chemical_input.json").write_text(
        json.dumps(
            {
                "ordered_CU": [
                    {"index": 0, "net_charge": 0},
                    {"index": 1, "net_charge": 0},
                ],
                "physical_caps": {
                    "starting": {"formal_charge": 0},
                    "ending": {"formal_charge": 0},
                },
                "charge_constraints": {
                    "crosslinked_product_target_charge": 2
                },
            }
        ),
        encoding="utf-8",
    )
    (tmp_path / "ligpargen_full/ligpargen_full_audit.json").write_text(
        json.dumps(
            {
                "source_isolation_gate": {
                    "accepted": True,
                    "consumed_parameter_sources": ["LigParGen/BOSS"],
                },
            }
        ),
        encoding="utf-8",
    )
    (tmp_path / "resp_charge_constraints.json").write_text(
        json.dumps(
            {
                "constraints": [
                    {
                        "model_id": "branch_state_005_resp",
                        "retained_atom_ids": [
                            "A_BRANCH_C1",
                            "B_BRANCH_C1",
                            "XL_C1",
                        ],
                        "target_charge": 2,
                    }
                ]
            }
        ),
        encoding="utf-8",
    )
    (tmp_path / "cu_state_constrained_resp_charges.json").write_text(
        json.dumps(
            {
                "branch_state_005_resp": {
                    "A_BRANCH_C1": 0.5955957032361865,
                    "B_BRANCH_C1": 0.7694942796397664,
                    "XL_C1": 0.6349100171240471,
                }
            }
        ),
        encoding="utf-8",
    )
    (tmp_path / "cu_state_residue_charge_table.csv").write_text(
        "model_id,target_state,rtp_atom_name,rtp_charge_3dp,charge_source\n"
        "branch_state_005_resp,CU0_BRANCH,A_OLD,0.685,resp_l2_projected\n"
        "branch_state_005_resp,CU1_BRANCH,A_OLD,0.685,resp_l2_projected\n"
        "branch_state_005_resp,XLINK,A,0.638,resp_l2_projected\n",
        encoding="utf-8",
    )
    (tmp_path / "ligpargen_full/crosslinked_atom_projection.csv").write_text(
        "state,context_local_atom_name,rtp_atom_name\n"
        "CU0_BRANCH,A_OLD,A\n"
        "CU1_BRANCH,A_OLD,A\n"
        "XLINK,A,A\n",
        encoding="utf-8",
    )
    (ff_dir / "aminoacids.rtp").write_text(
        """[ B00 ]
 [ atoms ]
 A LP_B00_A 0.0 1
[ B01 ]
 [ atoms ]
 A LP_B01_A 0.0 1
[ XLK ]
 [ atoms ]
 A LP_XLK_A 0.0 1
""",
        encoding="ascii",
    )

    audit = apply_resp_charges_to_ligpargen_full_package(tmp_path)

    closures = {
        row["state"]: row["final_quantized_charge"]
        for row in audit["gromacs_serialization_charge_closure"]
    }
    assert closures["CU0_BRANCH"] == 0.682545
    assert closures["CU1_BRANCH"] == 0.682545
    assert closures["XLINK"] == 0.63491
    assert 2 * closures["CU0_BRANCH"] + closures["XLINK"] == 2.0
    targets = audit["crosslinked_resp_component_targets"]
    assert targets["component_target_source"] == (
        "constrained_unrounded_crosslinked_resp"
    )
    assert targets["rounded_table_product_charges"]["CU0_BRANCH"] == 2.008
    assert targets["serialized_product_charge"] == 2.0
    assert audit["canonical_atom_name_projection"]["renamed_charge_row_count"] == 2


def test_full_backend_rejects_compatibility_charges_as_resp(tmp_path: Path) -> None:
    (tmp_path / "cu_state_resp_fit_audit.json").write_text(
        '{"success":true,"production_ready":true,"backend":"ligpargen-full",'
        '"qm_resp_performed":false}\n',
        encoding="ascii",
    )

    try:
        apply_resp_charges_to_ligpargen_full_package(tmp_path)
    except ValueError as error:
        assert "not executed CU/state RESP" in str(error)
    else:
        raise AssertionError("LigParGen compatibility charges were accepted as RESP")


def test_real_multiblock_reference_preserves_complete_ligpargen_contract() -> None:
    reference_dir = Path(
        os.environ.get(
            "CROSSPARGEN_LIGPARGEN_REFERENCE_DIR",
            Path(__file__).parent / "data" / "ligpargen_full_multiblock_reference",
        )
    )
    required = [
        reference_dir / "reference_manifest.json",
        reference_dir / "aminoacids.rtp",
        reference_dir / "ffnonbonded.itp",
    ]
    if not all(path.is_file() for path in required):
        pytest.skip(
            "LigParGen/BOSS-generated reference output is not redistributed; set "
            "CROSSPARGEN_LIGPARGEN_REFERENCE_DIR to an authorized local fixture directory"
        )
    manifest = json.loads(
        (reference_dir / "reference_manifest.json").read_text(encoding="ascii")
    )
    expected = manifest["expected"]
    rtp_path = reference_dir / "aminoacids.rtp"
    nonbonded_path = reference_dir / "ffnonbonded.itp"

    for path in (rtp_path, nonbonded_path):
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        assert digest == manifest["sha256"][path.name]

    functions, residues = _parse_explicit_rtp(rtp_path)
    assert functions == {"bond": 1, "angle": 1, "proper": 3, "improper": 4}
    assert len(residues) == expected["state_count"]
    assert sum(len(row["bond"]) for row in residues.values()) == expected["bond_count"]
    assert sum(len(row["angle"]) for row in residues.values()) == expected["angle_count"]
    assert sum(len(row["proper"]) for row in residues.values()) == expected["proper_count"]
    assert sum(len(row["improper"]) for row in residues.values()) == expected["improper_count"]

    section = ""
    residue = ""
    atom_count = 0
    residue_charges: dict[str, float] = {}
    cross_residue = {"bonds": 0, "angles": 0, "dihedrals": 0, "impropers": 0}
    atom_width = {"bonds": 2, "angles": 3, "dihedrals": 4, "impropers": 4}
    for raw in rtp_path.read_text(encoding="ascii").splitlines():
        stripped = raw.split(";", 1)[0].strip()
        if not stripped:
            continue
        if stripped.startswith("[") and stripped.endswith("]"):
            label = stripped.strip("[] ").strip()
            if label.lower() in {"bondedtypes", "atoms", *atom_width}:
                section = label.lower()
            else:
                residue = label
                section = ""
                residue_charges.setdefault(residue, 0.0)
            continue
        fields = stripped.split()
        if section == "atoms" and residue:
            atom_count += 1
            residue_charges[residue] += float(fields[2])
        elif section in atom_width:
            refs = fields[: atom_width[section]]
            if any(ref.startswith(("-", "+")) for ref in refs):
                cross_residue[section] += 1

    assert atom_count == expected["atom_count"]
    assert max(abs(value) for value in residue_charges.values()) <= expected[
        "maximum_absolute_residue_charge"
    ]
    assert cross_residue == {
        "bonds": expected["cross_residue_bond_count"],
        "angles": expected["cross_residue_angle_count"],
        "dihedrals": expected["cross_residue_proper_count"],
        "impropers": expected["cross_residue_improper_count"],
    }

    in_atomtypes = False
    atom_type_count = 0
    for raw in nonbonded_path.read_text(encoding="ascii").splitlines():
        stripped = raw.split(";", 1)[0].strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            in_atomtypes = stripped.strip("[] ").strip().lower() == "atomtypes"
        elif in_atomtypes and stripped:
            atom_type_count += 1
            assert stripped.split()[0].startswith("LP_")
    assert atom_type_count == expected["atom_type_count"]
    assert manifest["overlap_consensus"] == {
        "accepted": True,
        "fragment_count": 38,
        "maximum_fragment_atom_count": 200,
        "minimum_consistent_fragment_count": 2,
    }
