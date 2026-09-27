from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

import crosspargen.dry2d_integrated as dry2d
import crosspargen.membrane_geometry_qc as membrane_qc
import crosspargen.pe_aromatic_cleanup as cleanup
from crosspargen.dry2d_resume import (
    assess_formal_annealing_dynamics,
    topology_semantic_sha256,
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_gro(path: Path, title: str) -> None:
    atoms = [
        (1, "POL", "C1", 0.10, 0.10, 0.40),
        (2, "POL", "C2", 0.90, 0.10, 0.50),
        (3, "POL", "C3", 0.10, 0.90, 0.60),
        (4, "POL", "C4", 0.90, 0.90, 0.70),
        (5, "XLK", "X1", 0.50, 0.50, 0.55),
        (5, "XLK", "X2", 0.52, 0.50, 0.57),
    ]
    lines = [title, str(len(atoms))]
    for atom_id, (resid, resname, atomname, x, y, z) in enumerate(atoms, start=1):
        lines.append(
            f"{resid:5d}{resname:<5}{atomname:>5}{atom_id:5d}"
            f"{x:8.3f}{y:8.3f}{z:8.3f}"
        )
    lines.append("1.00000 1.00000 1.00000")
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def _completed_dynamics_fixture(tmp_path: Path) -> Path:
    package = tmp_path / "package"
    source = package / "clean"
    workdir = package / "formal_annealing"
    source.mkdir(parents=True)
    workdir.mkdir(parents=True)
    source_gro = source / "clean.gro"
    source_top = source / "topol.top"
    _write_gro(source_gro, "accepted cleanup input")
    source_top.write_text("[ system ]\nfixture\n", encoding="ascii")
    (package / "final_qc.json").write_text(
        json.dumps(
            {
                "accepted": True,
                "final_structure": str(source_gro),
                "final_topology": str(source_top),
            }
        ),
        encoding="utf-8",
    )
    for name in (
        "formal_pre_em.gro",
        "formal_annealing.gro",
        "formal_post_em.gro",
    ):
        _write_gro(workdir / name, name)
    (workdir / "formal_annealing.tpr").write_text("tpr", encoding="ascii")
    (workdir / "formal_annealing.cpt").write_text("checkpoint", encoding="ascii")
    (workdir / "topol.top").write_text("[ system ]\nfixture\n", encoding="ascii")
    (workdir / "formal_annealing_segmented_audit.json").write_text(
        json.dumps(
            {
                "segments": [
                    {
                        "segment": 1,
                        "command": ["gmx", "mdrun", "-deffnm", "formal_annealing"],
                        "returncode": 0,
                        "advanced": True,
                        "after_time_ps": 11000.0,
                    }
                ]
            }
        ),
        encoding="utf-8",
    )
    audit = {
        "accepted": False,
        "executed": True,
        "workdir": str(workdir),
        "input_structure": str(source_gro),
        "input_topology": str(source_top),
        "input_sha256": {
            "structure": _sha256(source_gro),
            "topology": _sha256(source_top),
            "topology_semantic": topology_semantic_sha256(source_top),
        },
        "pre_em": {"success": True, "maximum_force": 120.0},
        "annealing": {
            "success": True,
            "target_reached": True,
            "target_time_ps": 11000.0,
            "last_checkpoint_time_ps": 11000.0,
            "mdrun_returncode": 0,
        },
        "post_em": {"success": True, "maximum_force": 200.0},
        "dry_qc_returncode": 1,
    }
    (package / "formal_annealing_audit.json").write_text(
        json.dumps(audit), encoding="utf-8"
    )
    (package / "post_annealing_dry_qc.json").write_text(
        json.dumps(
            {
                "accepted": False,
                "dry_qc_returncode": 1,
                "reason": "legacy_external_uniformity_tool_missing",
            }
        ),
        encoding="utf-8",
    )
    return package


def test_completed_formal_dynamics_are_valid_despite_uniformity_tool_failure(
    tmp_path: Path,
) -> None:
    package = _completed_dynamics_fixture(tmp_path)
    assessment = assess_formal_annealing_dynamics(package)

    assert assessment["accepted"] is True
    assert assessment["action"] == "reuse_dynamics_and_rerun_post_qc"
    assert assessment["completed_mdrun_segment_count"] == 1
    assert assessment["overall_formal_acceptance_before_resume"] is False


def test_formal_resume_runs_only_post_qc_and_never_calls_mdrun(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    package = _completed_dynamics_fixture(tmp_path)

    def forbidden(*args: object, **kwargs: object) -> dict[str, object]:
        raise AssertionError("completed formal dynamics must not be run again")

    monkeypatch.setattr(dry2d, "_run_gmx_grompp_mdrun", forbidden)
    monkeypatch.setattr(dry2d, "_run_formal_annealing_segmented", forbidden)
    monkeypatch.setattr(dry2d, "_single_forcefield_dir", forbidden)
    monkeypatch.setattr(
        cleanup,
        "_qc",
        lambda *args, **kwargs: {
            "accepted_geometry": True,
            "bond": {"missing_param_count": 0, "fail_count": 0},
            "detect": {"piercing_count": 0},
            "angle": {"missing_params": 0, "fail_count": 0},
            "planarity": {"failure_count": 0},
        },
    )
    monkeypatch.setattr(
        membrane_qc,
        "run_membrane_visual_geometry_qc",
        lambda *args, **kwargs: {
            "accepted_membrane_geometry": True,
            "out_of_box_atom_count": 0,
            "z_crossing_bond_count": 0,
            "periodic_out_of_primary_cell_atom_count": 0,
            "nonperiodic_out_of_box_atom_count": 0,
            "ring_planarity_fail_count": 0,
            "visual_cross_box_bond_count": 0,
        },
    )
    monkeypatch.setattr(
        membrane_qc,
        "write_xy_unwrapped_gro_for_visualization",
        lambda *args, **kwargs: {"accepted": True},
    )

    audit, post_qc = dry2d.run_formal_post_crosslink_annealing(
        package,
        system="TEST",
        execute=True,
        request_gpu=False,
    )

    assert audit["accepted"] is True
    assert post_qc["accepted"] is True
    assert audit["formal_dynamics_reused"] is True
    assert audit["formal_dynamics_mdrun_invocations_current_run"] == 0
    assert Path(audit["dry_qc_scores"]).is_file()
    assert audit["uniformity_qc"]["accepted"] is True
    dynamics = json.loads(
        (package / "formal_annealing_dynamics_audit.json").read_text(
            encoding="utf-8"
        )
    )
    assert dynamics["status"] == "migrated_valid"
    assert dynamics["mdrun_invocations_current_run"] == 0
