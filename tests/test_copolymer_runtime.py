from __future__ import annotations

import json
from pathlib import Path

from crosspargen.copolymer_cleanup import _restore_box_floor
from crosspargen.copolymer_input import (
    _embedding_seed_from_equivalence_key,
    _resp_equivalence_key,
    infer_branch_port_roles,
    normalize_branching_residue,
    normalize_ports,
)
from crosspargen.copolymer_topology import _check_special_bonds
from crosspargen.dry2d_integrated import (
    _audit_grompp_missing_bonded_parameters,
    _canonical_bonded_type_tuple,
    _count_missing_parameter_messages,
)
from crosspargen.forcefield_suitability import (
    classify_forcefield_suitability,
    update_forcefield_suitability_runtime,
    write_forcefield_suitability_reports,
)


def _write_gro(path: Path, z_values: list[float], box_z: float) -> None:
    rows = ["test", f"{len(z_values):5d}"]
    for atom_id, z_value in enumerate(z_values, start=1):
        rows.append(
            f"{atom_id:5d}{'TST':>5s}{f'A{atom_id}':>5s}{atom_id:5d}"
            f"{0.1 * atom_id:8.3f}{0.1:8.3f}{z_value:8.3f}"
        )
    rows.append(f"{3.0:10.5f}{3.0:10.5f}{box_z:10.5f}")
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")


def test_branch_port_roles_are_inferred_from_backbone_ports() -> None:
    pe = normalize_ports("[*]CC[*]", expected_ports=2, component_id="CU0")
    default_branch = normalize_branching_residue("[*]C[*]C[*]")
    roles = infer_branch_port_roles(pe, default_branch)
    assert (roles.previous, roles.next, roles.crosslinker) == (1, 3, 2)

    phema = normalize_ports(
        "[*:1]CC(C)(C(=O)OCCO)[*:2]",
        expected_ports=2,
        component_id="CU0",
    )
    phema_branch = normalize_branching_residue(
        "[*:1]CC(C)(C(=O)[*:3])[*:2]"
    )
    phema_roles = infer_branch_port_roles(phema, phema_branch)
    assert (phema_roles.previous, phema_roles.next, phema_roles.crosslinker) == (
        1,
        2,
        3,
    )


def test_resp_equivalence_includes_crosslinker_and_drives_embedding_seed() -> None:
    branch = normalize_branching_residue("[*]C[*]C[*]")
    phenylene = normalize_ports(
        "[*]c1ccc([*])cc1", expected_ports=2, component_id="crosslinker"
    )
    glycol = normalize_ports(
        "[*]OCCO[*]", expected_ports=2, component_id="crosslinker"
    )
    common = dict(
        component=branch,
        left_cap="C[*]",
        right_cap="C[*]",
        charge=0,
        state_type="branch_crosslink_product",
    )

    phenylene_key = _resp_equivalence_key(
        **common, related_components=(phenylene,)
    )
    same_key = _resp_equivalence_key(**common, related_components=(phenylene,))
    glycol_key = _resp_equivalence_key(**common, related_components=(glycol,))

    assert phenylene_key == same_key
    assert phenylene_key != glycol_key
    assert _embedding_seed_from_equivalence_key(phenylene_key) == (
        _embedding_seed_from_equivalence_key(same_key)
    )


def test_special_bond_check_uses_current_call_contract(tmp_path: Path) -> None:
    topology = tmp_path / "topol.top"
    topology.write_text(
        """[ atoms ]
1 opls_467 2 CRB O02 1 0.0 15.999
2 opls_490 3 XLK CX1 2 0.0 12.011
[ bonds ]
1 2 1
""",
        encoding="utf-8",
    )
    rows, summary = _check_special_bonds(
        topology,
        [
            {
                "polymer_residue_number": 2,
                "polymer_atom_name": "O02",
                "linker_residue_number": 3,
                "linker_atom_name": "CX1",
            }
        ],
        expected_count=1,
    )
    assert rows[0]["passed"] == "true"
    assert summary["passed"] is True


def test_box_restore_preserves_bonded_images(tmp_path: Path) -> None:
    _write_gro(tmp_path / "soft.gro", [0.01, 1.53], 1.54)
    _write_gro(tmp_path / "floor.gro", [0.01, 1.53], 3.20)
    (tmp_path / "topol.top").write_text(
        """[ atoms ]
1 opls_135 1 TST A1 1 0.0 12.011
2 opls_135 1 TST A2 2 0.0 12.011
[ bonds ]
1 2 1
""",
        encoding="utf-8",
    )
    output, audit = _restore_box_floor(tmp_path, "soft.gro", "floor.gro", "restored")
    assert output == "restored_box_restored.gro"
    assert audit["output_box_nm"][2] == 3.20
    assert audit["bonded_image_shifted_atom_count"] == 1
    assert audit["maximum_bond_distance_after_restore_nm"] < 0.11


def test_box_restore_repairs_z_images_even_when_box_is_not_smaller(tmp_path: Path) -> None:
    _write_gro(tmp_path / "soft.gro", [0.01, 3.19], 3.20)
    _write_gro(tmp_path / "floor.gro", [0.01, 3.19], 2.00)
    (tmp_path / "topol.top").write_text(
        """[ atoms ]
1 opls_135 1 TST A1 1 0.0 12.011
2 opls_135 1 TST A2 2 0.0 12.011
[ bonds ]
1 2 1
""",
        encoding="utf-8",
    )

    output, audit = _restore_box_floor(tmp_path, "soft.gro", "floor.gro", "restored")

    assert output == "restored_box_restored.gro"
    assert audit["box_floor_changed"] is False
    assert audit["bonded_image_changed"] is True
    assert audit["bonded_image_shifted_atom_count"] == 1
    assert audit["maximum_bond_distance_after_restore_nm"] < 0.11


def test_forcefield_suitability_states_are_not_conflated() -> None:
    provisional = [{"applied": "true", "validation_level": "provisional"}]
    validated = [{"applied": "true", "validation_level": "validated"}]
    residual = [{"status": "unresolved"}]
    assert classify_forcefield_suitability([], []) == "native"
    assert (
        classify_forcefield_suitability(validated, []) == "extended_validated"
    )
    assert (
        classify_forcefield_suitability(provisional, [])
        == "extended_provisional"
    )
    assert classify_forcefield_suitability(validated, residual) == "unresolved"


def test_grompp_missing_parameter_audit_resolves_active_bonded_tuple(
    tmp_path: Path,
) -> None:
    ffnonbonded = tmp_path / "ffnonbonded.itp"
    ffnonbonded.write_text(
        """[ atomtypes ]
xpoly_clp_na XINA 7 14.007 0.0 A 0.325 0.71128
opls_908 CT 6 12.011 0.0 A 0.350 0.276144
opls_193 CO 6 12.011 0.0 A 0.350 0.276144
""",
        encoding="utf-8",
    )
    topology = tmp_path / "topol.top"
    topology.write_text(
        """[ atoms ]
1 xpoly_clp_na 1 B01 N12 1 0.0 14.007
2 opls_908 2 XLK CX1 2 0.0 12.011
3 opls_193 2 XLK CX2 3 0.0 12.011
[ angles ]
1 2 3 1
""",
        encoding="utf-8",
    )
    log = tmp_path / "grompp.log"
    log.write_text(
        "ERROR 1 [file topol.top, line 6]:\n  No default Angle types\n",
        encoding="utf-8",
    )
    audit = _audit_grompp_missing_bonded_parameters(
        topology,
        log,
        ffnonbonded,
        tmp_path / "audit.json",
        tmp_path / "rows.csv",
    )
    assert audit["missing_occurrence_count"] == 1
    assert audit["missing_unique_type_tuple_count"] == 1
    assert audit["unique_missing_parameters"][0] == {
        "interaction": "Angle",
        "bonded_type_tuple": "XINA CT CO",
        "context": "special_bond_interface",
        "occurrence_count": 1,
    }


def test_missing_parameter_counter_does_not_double_count_plural_type() -> None:
    text = """No default Angle types
No default Ryckaert-Bell. types
Atomtype missing_type not found
"""
    assert _count_missing_parameter_messages(text) == 3


def test_bonded_tuple_canonicalization_merges_reversed_dihedrals() -> None:
    forward = _canonical_bonded_type_tuple(
        "Ryckaert-Bell.", ["HC", "CT", "CT", "NA"]
    )
    reverse = _canonical_bonded_type_tuple(
        "Ryckaert-Bell.", ["NA", "CT", "CT", "HC"]
    )
    assert forward == reverse == ("HC CT CT NA", "CT CT")


def test_provisional_improper_overlay_remains_visible_after_grompp(
    tmp_path: Path,
) -> None:
    foyer_xml = tmp_path / "oplsaa.xml"
    foyer_xml.write_text(
        "<ForceField><RBTorsionForce/></ForceField>\n", encoding="utf-8"
    )
    (tmp_path / "ordinary_foyer_typing_audit.json").write_text(
        json.dumps(
            {
                "success": True,
                "foyer_version": "test",
                "forcefield_xml": str(foyer_xml),
            }
        ),
        encoding="utf-8",
    )
    header = (
        "residue_state,residue_instance_id,component_instance_id,component_id,"
        "rtp_atom_name,element,source_atom,atom_type,typing_status\n"
    )
    row = "STATE,I0,I0,CU0,C01,C,C_I0,opls_465,foyer_assigned\n"
    (tmp_path / "ordinary_residue_atom_types.csv").write_text(
        header + row, encoding="utf-8"
    )
    (tmp_path / "crosslinked_residue_atom_types.csv").write_text(
        header + row, encoding="utf-8"
    )

    suitability = write_forcefield_suitability_reports(
        tmp_path,
        parameter_rows=[],
        improper_rows=[
            {
                "chemical_class": "ester_carbonyl_planarity",
                "parameter_macro": "improper_O_C_X_Y",
            }
        ],
    )
    assert suitability["status"] == "extended_provisional"
    assert suitability["post_overlay_unresolved_count"] == 0
    assert suitability["production_ready"] is False
    assert "improper_O_C_X_Y" in (
        tmp_path / "base_bonded_parameter_gaps.csv"
    ).read_text(encoding="utf-8")

    minimal_log = tmp_path / "minimal.log"
    target_log = tmp_path / "target.log"
    minimal_log.write_text("grompp complete\n", encoding="utf-8")
    target_log.write_text("grompp complete\n", encoding="utf-8")
    updated = update_forcefield_suitability_runtime(
        tmp_path,
        minimal_runtime={"passed": True, "log": str(minimal_log)},
        target_runtime={"passed": True, "log": str(target_log)},
        active_parameter_summary={"accepted": True, "unique_interaction_count": 1},
    )
    assert updated["status"] == "extended_provisional"
    assert updated["runnable"] is True
    assert updated["production_ready"] is False

    target_log.write_text(
        "Fatal error:\nNo default Angle types for interaction C_2-X-OS\n",
        encoding="utf-8",
    )
    unresolved = update_forcefield_suitability_runtime(
        tmp_path,
        minimal_runtime={"passed": True, "log": str(minimal_log)},
        target_runtime={"passed": False, "log": str(target_log)},
        active_parameter_summary={"accepted": False},
    )
    assert unresolved["status"] == "unresolved"
    assert unresolved["runnable"] is False
    assert "No default Angle types" in (
        tmp_path / "post_overlay_parameter_gaps.csv"
    ).read_text(encoding="utf-8")

    target_log.write_text("grompp complete\n", encoding="utf-8")
    ambiguous = update_forcefield_suitability_runtime(
        tmp_path,
        minimal_runtime={"passed": True, "log": str(minimal_log)},
        target_runtime={"passed": True, "log": str(target_log)},
        active_parameter_summary={
            "accepted": False,
            "ambiguous_parameter_match_count": 2,
            "missing_type_tuple_count": 0,
        },
    )
    assert ambiguous["status"] == "unresolved"
    assert ambiguous["runnable"] is False
    assert "active parameter matches are ambiguous" in (
        tmp_path / "post_overlay_parameter_gaps.csv"
    ).read_text(encoding="utf-8")
