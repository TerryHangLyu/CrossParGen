from __future__ import annotations

from rdkit import Chem

from crosspargen.ligpargen_provisional import (
    _target_class_compatibility,
    build_local_model,
)


def test_local_model_completes_aromatic_ring() -> None:
    nodes = [
        {
            "mol2_name": name,
            "atom_index": index,
            "element": element,
            "formal_charge": charge,
        }
        for index, (name, element, charge) in enumerate(
            [
                ("N1", "N", 1), ("C2", "C", 0), ("C3", "C", 0),
                ("C4", "C", 0), ("C5", "C", 0), ("C6", "C", 0),
                ("S1", "C", 0), ("S2", "C", 0), ("S3", "C", 0),
            ]
        )
    ]
    edges = [
        {"a": "N1", "b": "C2", "order": "ar"},
        {"a": "C2", "b": "C3", "order": "ar"},
        {"a": "C3", "b": "C4", "order": "ar"},
        {"a": "C4", "b": "C5", "order": "ar"},
        {"a": "C5", "b": "C6", "order": "ar"},
        {"a": "C6", "b": "N1", "order": "ar"},
        {"a": "N1", "b": "S1", "order": 1.0},
        {"a": "S1", "b": "S2", "order": 1.0},
        {"a": "S2", "b": "S3", "order": 1.0},
    ]

    molecule, mapping, audit = build_local_model(
        {"nodes": nodes, "edges": edges}, ("N1", "S1", "S2", "S3"), radius=1
    )

    assert {"N1", "C2", "C3", "C4", "C5", "C6"}.issubset(mapping)
    assert audit["cap_atom_count"] == 0
    assert Chem.GetFormalCharge(molecule) == 1


def test_target_class_compatibility_accepts_exact_classes() -> None:
    result = _target_class_compatibility(
        ("CA", "XPYN", "CT", "CT"),
        ("CA", "XPYN", "CT", "CT"),
    )

    assert result["accepted"] is True
    assert result["reason"] == "exact_target_bonded_class_match"


def test_target_class_compatibility_accepts_audited_carbonyl_class_aliases() -> None:
    result = _target_class_compatibility(
        ("CT", "OS", "C_2", "O_2"),
        ("CT", "OS", "C", "O"),
    )

    assert result["accepted"] is True
    assert result["reason"] == "audited_cross_software_class_equivalence"
    assert result["atoms"][2]["equivalence_rule"] == (
        "gromacs_oplsaa_C_2_to_boss_opls_carbonyl_C"
    )
    assert result["atoms"][3]["equivalence_rule"] == (
        "gromacs_oplsaa_O_2_to_boss_opls_carbonyl_O"
    )


def test_target_class_compatibility_rejects_charged_analogue_mismatch() -> None:
    result = _target_class_compatibility(
        ("CA", "XPYN", "CT", "CT"),
        ("CM", "NS", "CT", "CT"),
    )

    assert result["accepted"] is False
    assert result["reason"] == "ligpargen_target_bonded_class_mismatch"
    assert [row["exact_match"] for row in result["atoms"]] == [
        False,
        False,
        True,
        True,
    ]
    assert [row["audited_equivalent"] for row in result["atoms"]] == [
        False,
        False,
        True,
        True,
    ]
