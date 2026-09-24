from pathlib import Path

from crosspargen.bonded_parameter_resolution import (
    build_resolution_plan,
    canonical_types,
)


def test_canonical_types_merges_reverse_order() -> None:
    assert canonical_types(("HC", "CT", "CO", "HC")) == canonical_types(
        ("HC", "CO", "CT", "HC")
    )


def test_resolution_plan_keeps_foyer_only_match_as_candidate(tmp_path: Path) -> None:
    missing = tmp_path / "missing.json"
    missing.write_text(
        """{
  "canonical_missing_parameters": [{
    "interaction": "Ryckaert-Bell.",
    "canonical_bonded_type_tuple": "HC CO CT HC",
    "central_bond_or_angle_center": "CO CT",
    "context": "crosslinker_internal",
    "occurrence_count": 4
  }]
}
""",
        encoding="utf-8",
    )
    ffbonded = tmp_path / "ffbonded.itp"
    ffbonded.write_text("[ dihedraltypes ]\nX CT CT X 3 0 0 0 0 0 0\n", encoding="utf-8")
    foyer = tmp_path / "oplsaa.xml"
    foyer.write_text(
        """<ForceField><RBTorsionForce>
<Proper class1="HC" class2="CT" class3="CO" class4="HC"
 c0="0.6276" c1="1.8828" c2="0" c3="-2.5104" c4="0" c5="0"/>
</RBTorsionForce></ForceField>
""",
        encoding="utf-8",
    )
    plan = build_resolution_plan(missing, ffbonded, foyer)
    assert plan["accepted"] is False
    assert plan["status_counts"] == {
        "exact_foyer_xml_candidate_provenance_review_required": 1
    }
    assert len(plan["requirements"][0]["foyer_xml_exact_matches"]) == 1
