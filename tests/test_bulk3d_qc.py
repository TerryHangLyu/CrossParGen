from __future__ import annotations

import json
from pathlib import Path

from crosspargen.bulk3d_qc import run_bulk3d_uniformity_qc
from crosspargen.bulk3d_pair_rules import bulk3d_pair_contract
from crosspargen.dry2d_integrated import (
    _parse_gromacs_energy_xvg,
    audit_existing_bulk3d_run,
)


def _gro_line(resid: int, resname: str, atom: str, number: int, xyz: tuple[float, float, float]) -> str:
    return f"{resid:5d}{resname:<5}{atom:>5}{number:5d}{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"


def test_bulk3d_qc_accepts_uniform_periodic_distribution(tmp_path: Path) -> None:
    body: list[str] = []
    atom_number = 1
    residue = 1
    for ix in range(2):
        for iy in range(2):
            for iz in range(2):
                center = (1.0 + 2.0 * ix, 1.0 + 2.0 * iy, 1.0 + 2.0 * iz)
                body.append(_gro_line(residue, "XLK", "C1", atom_number, center))
                atom_number += 1
                residue += 1
                for offset in (-0.1, 0.1):
                    body.append(
                        _gro_line(
                            residue,
                            "POL",
                            "C1",
                            atom_number,
                            (center[0] + offset, center[1], center[2]),
                        )
                    )
                    atom_number += 1
                    residue += 1
    gro = tmp_path / "bulk.gro"
    gro.write_text(
        "bulk\n" + str(len(body)) + "\n" + "\n".join(body) + "\n   4.00000   4.00000   4.00000\n",
        encoding="utf-8",
    )
    selector = tmp_path / "selector.json"
    selector.write_text(
        json.dumps(
            {
                "accepted": True,
                "selected_link_count": 8,
                "chain_endpoint_span": 0,
                "chain_pair_coverage": 6,
                "chain_pair_coverage_target": 6,
                "min_partner_degree": 3,
                "min_partner_degree_target": 3,
                "chain_pair_max": 2,
                "chain_pair_max_target": 2,
                "branch_index_balance_passed": True,
                "sequence_spacing_passed": True,
                "sequence_bin_balance_passed": True,
                "maximum_unlinked_sequence_run_passed": True,
            }
        ),
        encoding="utf-8",
    )
    audit = run_bulk3d_uniformity_qc(gro, selector_audit_path=selector)
    assert audit["accepted"]
    assert audit["crosslink_center_cv"] == 0.0
    assert audit["polymer_atom_cv"] == 0.0

    payload = json.loads(selector.read_text(encoding="utf-8"))
    payload["config"] = {
        "crosslinks": 8, "max_pair_count": 2,
        "min_pair_coverage": 6, "min_partner_degree": 3,
        "strict_pair_cap": None,
    }
    payload["pair_rule_contract"] = bulk3d_pair_contract(
        chains=4, crosslinks=8, default_pair_cap=2,
        default_pair_coverage=6, default_partner_degree=3,
    )
    selector.write_text(json.dumps(payload), encoding="utf-8")
    assert run_bulk3d_uniformity_qc(gro, selector_audit_path=selector)["accepted"]
    payload["chain_pair_max_target"] = 3
    selector.write_text(json.dumps(payload), encoding="utf-8")
    rejected = run_bulk3d_uniformity_qc(gro, selector_audit_path=selector)
    assert not rejected["accepted"]
    assert rejected["pair_rule_contract_matches_current"] is False


def test_parse_gromacs_energy_xvg_records_final_state_and_statistics(
    tmp_path: Path,
) -> None:
    xvg = tmp_path / "energy.xvg"
    xvg.write_text(
        "@ s0 legend \"Potential\"\n"
        "@ s1 legend \"Density\"\n"
        "10999.0 -100.0 1100.0\n"
        "11000.0 -120.0 1120.0\n",
        encoding="utf-8",
    )

    audit = _parse_gromacs_energy_xvg(xvg)

    assert audit["frame_count"] == 2
    assert audit["time_end_ps"] == 11000.0
    assert audit["records"]["Potential"]["last"] == -120.0
    assert audit["records"]["Potential"]["mean"] == -110.0
    assert audit["records"]["Density"]["unit"] == "kg/m^3"


def test_existing_bulk3d_audit_refuses_incomplete_stage_evidence(
    tmp_path: Path,
) -> None:
    audit = audit_existing_bulk3d_run(
        tmp_path,
        gmx_executable="gmx-do-not-run",
    )

    assert not audit["accepted"]
    assert not audit["dynamics_reexecuted"]
    assert "target_is_20_chains" in audit["failed_checks"]
    assert not (tmp_path / "bulk3d_completion_audit.json").exists()
