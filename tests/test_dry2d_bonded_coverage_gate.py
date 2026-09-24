from __future__ import annotations

import json
from pathlib import Path

import crosspargen.dry2d_integrated as dry2d


def test_dry2d_bonded_coverage_gate_accepts_complete_audit(
    tmp_path: Path, monkeypatch
) -> None:
    package = tmp_path / "package"
    package.mkdir()
    monkeypatch.setattr(
        dry2d,
        "write_cu_state_bonded_coverage",
        lambda _path: {
            "accepted": True,
            "unresolved_unique_requirement_count": 0,
            "unresolved_requirements": [],
        },
    )

    gate = dry2d.run_dry2d_bonded_coverage_gate(package)

    assert gate["accepted"] is True
    assert gate["blocked_before_uncrosslinked_build_and_relaxation"] is False
    written = json.loads(
        (package / "dry2d_bonded_coverage_gate_audit.json").read_text()
    )
    assert written["accepted"] is True


def test_dry2d_bonded_coverage_gate_blocks_unresolved_classes(
    tmp_path: Path, monkeypatch
) -> None:
    package = tmp_path / "package"
    package.mkdir()
    monkeypatch.setattr(
        dry2d,
        "write_cu_state_bonded_coverage",
        lambda _path: {
            "accepted": False,
            "unresolved_unique_requirement_count": 2,
            "unresolved_requirements": [
                {"kind": "angle", "bonded_classes": "CO CT XPYN"},
                {"kind": "proper", "bonded_classes": "OS CO CT XPYN"},
            ],
        },
    )

    gate = dry2d.run_dry2d_bonded_coverage_gate(package)

    assert gate["accepted"] is False
    assert gate["blocked_before_uncrosslinked_build_and_relaxation"] is True
    assert gate["unresolved_unique_requirement_count"] == 2


def test_ligpargen_preflight_uses_current_package_forcefield_not_stale_path(
    tmp_path: Path,
) -> None:
    package = tmp_path / "copied_package"
    (package / "ligpargen_full").mkdir(parents=True)
    (package / "normalized_chemical_input.json").write_text(
        json.dumps({"force_field_backend": "ligpargen-full"}), encoding="utf-8"
    )
    (package / "ligpargen_full/ligpargen_full_audit.json").write_text(
        json.dumps(
            {
                "success": True,
                "production_ready": True,
                "forcefield_dir": "/stale/original/package/LIGPARGEN_FULL.ff",
                "stock_gromacs_parameters_used": False,
                "source_isolation_gate": {"accepted": True},
            }
        ),
        encoding="utf-8",
    )
    ff_dir = package / "generated_forcefield/LIGPARGEN_FULL.ff"
    ff_dir.mkdir(parents=True)
    for name in (
        "forcefield.itp",
        "ffnonbonded.itp",
        "ffbonded.itp",
        "aminoacids.rtp",
        "specbond.dat",
    ):
        (ff_dir / name).write_text("", encoding="ascii")

    gate = dry2d.run_dry2d_bonded_coverage_gate(package)

    assert gate["accepted"] is True
    assert gate["forcefield_dir"] == str(ff_dir)
    assert gate["forcefield_directory_count"] == 1
