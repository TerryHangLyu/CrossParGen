from __future__ import annotations

from pathlib import Path

import pytest

import crosspargen.dry2d_integrated as dry2d
from crosspargen.dry2d_integrated import (
    add_chloride_counterions,
    add_chloride_counterions_with_retries,
    audit_existing_chloride_counterions,
)


def _gro_line(atom_id: int, resid: int, resname: str, atomname: str) -> str:
    return (
        f"{resid:5d}{resname:<5s}{atomname:>5s}{atom_id:5d}"
        f"{0.3 * atom_id:8.3f}{0.3:8.3f}{0.3:8.3f}"
    )


def _write_case(tmp_path: Path) -> tuple[Path, dict[str, object], Path]:
    package = tmp_path / "package"
    ff_dir = package / "generated_forcefield" / "probe.ff"
    ff_dir.mkdir(parents=True)
    (ff_dir / "ions.itp").write_text("; test ions\n", encoding="utf-8")

    raw_dir = tmp_path / "raw"
    probe_dir = raw_dir / "topology_probe"
    probe_dir.mkdir(parents=True)
    gro_text = (
        "charged network\n2\n"
        + _gro_line(1, 1, "POL", "C1")
        + "\n"
        + _gro_line(2, 1, "POL", "C2")
        + "\n  3.0 3.0 3.0\n"
    )
    source_gro = probe_dir / "conf.gro"
    source_gro.write_text(gro_text, encoding="utf-8")
    (raw_dir / "conf.gro").write_text(gro_text, encoding="utf-8")
    source_top = probe_dir / "topol.top"
    source_top.write_text(
        "[ atoms ]\n"
        "1 opls 1 POL C1 1 1.000 12.0\n"
        "2 opls 1 POL C2 1 1.000 12.0\n\n"
        "[ bonds ]\n1 2 1\n\n"
        "[ system ]\nprobe\n\n"
        "[ molecules ]\nPOL 1\n",
        encoding="utf-8",
    )
    topology: dict[str, object] = {
        "success": True,
        "coordinates": str(source_gro),
        "topology": str(source_top),
        "total_charge_e": 2.0,
    }
    return package, topology, raw_dir


def test_counterions_are_inserted_before_cleanup_and_reused_idempotently(
    tmp_path: Path,
) -> None:
    package, topology, raw_dir = _write_case(tmp_path)
    first = add_chloride_counterions(
        package,
        topology,
        system="probe",
        count=2,
        min_distance_nm=0.1,
        pbc_dimensions="xy",
    )
    assert first["passed"]
    assert not first.get("reused_existing_counterions", False)

    installed = audit_existing_chloride_counterions(
        package,
        topology,
        system="probe",
        count=2,
        gro_path=raw_dir / "conf.gro",
        top_path=raw_dir / "topol.top",
        phase="unit_test_installed_counterions",
    )
    assert installed["passed"]
    assert installed["gro_counterion_count"] == 2
    assert installed["topology_counterion_count"] == 2
    assert installed["effective_total_charge_e"] == "0.0"
    assert installed["expected_neutral_charge_e"] == "0.0"
    assert installed["counterion_count"] == 2

    resumed = add_chloride_counterions(
        package,
        topology,
        system="probe",
        count=2,
        source_gro_override=raw_dir / "conf.gro",
        min_distance_nm=0.1,
        pbc_dimensions="xy",
    )
    assert resumed["passed"]
    assert resumed["reused_existing_counterions"]
    assert resumed["minimum_requested_distance_nm"] == 0.1
    assert installed["gro_counterion_count"] == 2


def test_counterion_xyz_placement_uses_periodic_spatial_index(
    tmp_path: Path,
) -> None:
    package, topology, _raw_dir = _write_case(tmp_path)

    result = add_chloride_counterions(
        package,
        topology,
        system="probe_xyz",
        count=2,
        min_distance_nm=0.1,
        pbc_dimensions="xyz",
    )

    assert result["passed"]
    assert result["placement_distance_index"] == "scipy_ckdtree_periodic_xyz"


def test_partial_existing_counterions_are_rejected_instead_of_duplicated(
    tmp_path: Path,
) -> None:
    package, topology, raw_dir = _write_case(tmp_path)
    add_chloride_counterions(
        package,
        topology,
        system="probe",
        count=2,
        min_distance_nm=0.1,
        pbc_dimensions="xy",
    )
    top = raw_dir / "topol.top"
    top.write_text(top.read_text(encoding="utf-8") + "CL 1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Refusing non-idempotent chloride insertion"):
        add_chloride_counterions(
            package,
            topology,
            system="probe",
            count=2,
            source_gro_override=raw_dir / "conf.gro",
            min_distance_nm=0.1,
            pbc_dimensions="xy",
        )


def test_counterion_retry_policy_uses_the_validated_second_clearance(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    calls: list[tuple[float, int]] = []

    def fake_add(*_args: object, **kwargs: object) -> dict[str, object]:
        clearance = float(kwargs["min_distance_nm"])
        seed = int(kwargs["seed"])
        calls.append((clearance, seed))
        if clearance == 0.35:
            raise RuntimeError("Could only place 236 of 240 chloride ions")
        return {"passed": True, "placement_trials": 20312}

    monkeypatch.setattr(dry2d, "add_chloride_counterions", fake_add)
    result = add_chloride_counterions_with_retries(
        tmp_path,
        {"success": True},
        system="181_ADIPATE_B3LYP",
        count=240,
        pbc_dimensions="xy",
    )

    assert result["passed"]
    assert [clearance for clearance, _seed in calls] == [0.35, 0.30]
    assert calls[1][1] - calls[0][1] == 1000
