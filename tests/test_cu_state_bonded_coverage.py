from __future__ import annotations

import json
from pathlib import Path

import pytest

from crosspargen.cu_state_bonded_coverage import (
    ParameterRow,
    _apply_accepted_effective_models,
    _clp_provenance,
    load_gromacs_bonded_parameters,
    materialize_required_wildcard_class_extensions,
    require_cu_state_bonded_coverage,
    resolve_parameter,
    _typed_nodes,
)


def _row(classes, parameters, *, line=1):
    return ParameterRow(
        kind="proper",
        classes=tuple(classes),
        function=3,
        parameters=tuple(parameters),
        source="fixture.ff/ffbonded.itp",
        line_number=line,
        provenance_class="native_gromacs_parameter",
        provenance_detail="fixture",
    )


def test_resolver_prefers_exact_over_wildcard() -> None:
    wildcard = _row(("X", "CT", "CT", "X"), (1.0,) * 6, line=1)
    exact = _row(("XPYN", "CT", "CT", "HC"), (2.0,) * 6, line=2)

    selected, matches, ambiguous = resolve_parameter(
        "proper", ("HC", "CT", "CT", "XPYN"), [wildcard, exact]
    )

    assert selected == exact
    assert len(matches) == 2
    assert ambiguous is False


def test_context_alias_is_a_typed_native_opls_atom(tmp_path: Path) -> None:
    types = tmp_path / "types.csv"
    types.write_text(
        "name,type\nC1,xpoly_opls_465_carbamate\n", encoding="ascii"
    )
    typed, missing = _typed_nodes(
        {
            "nodes": [
                {
                    "mol2_name": "C1",
                    "element": "C",
                    "formal_charge": 0,
                    "residue_state": "CU0_NORMAL",
                }
            ],
            "edges": [],
        },
        types,
    )

    assert missing == []
    assert typed["C1"]["atom_type"] == "opls_465"
    assert typed["C1"]["atom_type_assignment_origin"] == (
        "xpoly_context_alias_to_native_gromacs_type"
    )


def test_resolver_rejects_conflicting_equal_specificity_rows() -> None:
    first = _row(("XPYN", "CT", "CT", "HC"), (1.0,) * 6, line=1)
    second = _row(("HC", "CT", "CT", "XPYN"), (2.0,) * 6, line=2)

    selected, _matches, ambiguous = resolve_parameter(
        "proper", ("XPYN", "CT", "CT", "HC"), [first, second]
    )

    assert selected == second
    assert ambiguous is True


def test_from_wildcard_family_extends_to_new_bonded_class(tmp_path: Path) -> None:
    ffbonded = tmp_path / "ffbonded.itp"
    ffbonded.write_text(
        """[ dihedraltypes ]
Cl CT CT OS 3 2.87441 0.58158 2.09200 -5.54799 0 0 ; (From wildcard) ethers
CM CT CT OS 3 2.87441 0.58158 2.09200 -5.54799 0 0 ; (From wildcard) ethers
CO CT CT OS 3 2.87441 0.58158 2.09200 -5.54799 0 0 ; (From wildcard) ethers
""",
        encoding="utf-8",
    )

    rows, audit = load_gromacs_bonded_parameters(ffbonded)
    selected, _matches, ambiguous = resolve_parameter(
        "proper", ("XPYN", "CT", "CT", "OS"), rows
    )

    assert audit["accepted_family_count"] == 1
    assert selected is not None
    assert selected.classes == ("X", "CT", "CT", "OS")
    assert selected.parameters == (2.87441, 0.58158, 2.092, -5.54799, 0.0, 0.0)
    assert selected.provenance_class == "native_gromacs_parameter"
    assert selected.provenance_subclass == "wildcard_class_extension"
    assert ambiguous is False


def test_conflicting_from_wildcard_families_are_not_resolved(tmp_path: Path) -> None:
    ffbonded = tmp_path / "ffbonded.itp"
    rows = []
    for atom_class in ("Cl", "CM", "CO"):
        rows.append(
            f"{atom_class} CT CT OS 3 1 2 3 4 0 0 ; (From wildcard) first"
        )
    for atom_class in ("CA", "CB", "CS"):
        rows.append(
            f"{atom_class} CT CT OS 3 9 8 7 6 0 0 ; (From wildcard) second"
        )
    ffbonded.write_text(
        "[ dihedraltypes ]\n" + "\n".join(rows) + "\n", encoding="utf-8"
    )

    parameters, audit = load_gromacs_bonded_parameters(ffbonded)
    selected, _matches, ambiguous = resolve_parameter(
        "proper", ("XPYN", "CT", "CT", "OS"), parameters
    )

    assert audit["conflicting_family_count"] == 1
    assert selected is None
    assert ambiguous is False


def test_materialize_used_wildcard_extension_as_explicit_native_row(
    tmp_path: Path,
) -> None:
    ff_dir = tmp_path / "test.ff"
    generated_root = tmp_path / "generated"
    ff_dir.mkdir()
    generated_root.mkdir()
    (ff_dir / "ffbonded.itp").write_text("[ dihedraltypes ]\n", encoding="utf-8")
    coverage = {
        "accepted": True,
        "requirements": [
            {
                "kind": "proper",
                "bonded_classes": "XPYN CT CT OS",
                "status": "resolved",
                "matched_pattern": "X CT CT OS",
                "function": 3,
                "parameters": "2.87441 0.58158 2.092 -5.54799 0 0",
                "parameter_source": "fixture.ff/ffbonded.itp",
                "parameter_source_lines": "10 11 12",
                "parameter_provenance": "native_gromacs_parameter",
                "parameter_provenance_subclass": "wildcard_class_extension",
                "occurrence_count": 16,
            }
        ],
    }

    audit = materialize_required_wildcard_class_extensions(
        coverage, ff_dir, generated_root
    )
    written = (ff_dir / "ffbonded.itp").read_text(encoding="utf-8")

    assert audit["accepted"] is True
    assert audit["applied_row_count"] == 1
    assert "XPYN   CT     CT     OS" in written
    assert "native_gromacs_parameter / wildcard_class_extension" in written
    reparsed, _inference = load_gromacs_bonded_parameters(
        ff_dir / "ffbonded.itp"
    )
    selected, _matches, ambiguous = resolve_parameter(
        "proper", ("XPYN", "CT", "CT", "OS"), reparsed
    )
    assert selected is not None
    assert selected.provenance_subclass == "wildcard_class_extension"
    assert ambiguous is False


@pytest.mark.parametrize(
    "classes",
    [
        ("XPYN", "CT", "CT", "CT"),
        ("XPYN", "CT", "CT", "HC"),
    ],
)
def test_xpyn_alkyl_torsions_have_documented_analogue_provenance(classes) -> None:
    provenance, detail = _clp_provenance(classes)

    assert provenance == "documented_analogue_transfer"
    assert "N-butylpyridinium" in detail


def test_resp_gate_blocks_absent_coverage_and_audits_override(tmp_path: Path) -> None:
    with pytest.raises(RuntimeError, match="bonded-parameter coverage"):
        require_cu_state_bonded_coverage(tmp_path)

    blocked = json.loads(
        (tmp_path / "cu_state_resp_bonded_coverage_gate_audit.json").read_text()
    )
    assert blocked["gate_passed"] is False

    override = require_cu_state_bonded_coverage(tmp_path, allow_unaccepted=True)
    assert override["gate_passed"] is True
    assert override["coverage_accepted"] is False
    assert override["override_requested"] is True


def test_resp_gate_accepts_reviewed_coverage(tmp_path: Path) -> None:
    (tmp_path / "cu_state_bonded_coverage.json").write_text(
        json.dumps({"accepted": True}), encoding="utf-8"
    )

    gate = require_cu_state_bonded_coverage(tmp_path)

    assert gate["gate_passed"] is True
    assert gate["override_requested"] is False


def test_effective_model_resolves_only_listed_classes_with_accepted_sources(
    tmp_path: Path,
) -> None:
    angle_audit = tmp_path / "angle.json"
    fit_audit = tmp_path / "fit.json"
    angle_audit.write_text(json.dumps({"accepted": True}), encoding="utf-8")
    fit_audit.write_text(json.dumps({"accepted": True}), encoding="utf-8")
    spec_dir = tmp_path / "generated_forcefield"
    spec_dir.mkdir()
    (spec_dir / "effective_central_bond_parameters.json").write_text(
        json.dumps(
            {
                "accepted": True,
                "source_angle_audit": str(angle_audit),
                "source_fit_audit": str(fit_audit),
                "angle_overrides": [{"classes": ["CO", "CT", "XPYN"]}],
                "proper_models": [
                    {
                        "name": "xpyn_ct",
                        "covered_canonical_classes": [
                            ["CA", "XPYN", "CT", "CO"]
                        ],
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    records = [
        {"kind": "angle", "bonded_classes": "XPYN CT CO", "status": "missing_parameter"},
        {"kind": "proper", "bonded_classes": "CA XPYN CT CO", "status": "missing_parameter"},
        {"kind": "proper", "bonded_classes": "X CT CT X", "status": "missing_parameter"},
    ]

    audit = _apply_accepted_effective_models(tmp_path, records)

    assert audit["applied"] is True
    assert audit["resolved_occurrence_count"] == 2
    assert [row["status"] for row in records] == [
        "resolved",
        "resolved",
        "missing_parameter",
    ]
