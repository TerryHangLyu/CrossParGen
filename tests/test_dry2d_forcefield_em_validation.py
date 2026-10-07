from pathlib import Path

import pytest

from crosspargen import dry2d_forcefield_em_validation as validation


def _complete_qc(*, accepted: bool = True) -> dict:
    return {
        "accepted_geometry": accepted,
        "bond": {"missing_param_count": 0, "fail_count": 0},
        "angle": {"missing_params": 0, "fail_count": 0},
        "detect": {"piercing_count": 0},
    }


def _prepare(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> tuple[Path, Path]:
    gro = tmp_path / "source.gro"
    top = tmp_path / "source.top"
    gro.write_text("test\n1\n    1XLK     C1    1   0.1   0.1   0.5\n1 1 1\n")
    top.write_text("[ system ]\ntest\n")
    monkeypatch.setattr(
        validation,
        "stage_topology_workspace",
        lambda source_gro, source_topology, workdir, **kwargs: (
            (workdir / "conf.gro").write_bytes(source_gro.read_bytes()),
            (workdir / "topol.top").write_bytes(source_topology.read_bytes()),
            {"accepted": True},
        )[-1],
    )
    monkeypatch.setattr(
        validation,
        "provision_gromacs_wall_contract",
        lambda *args, **kwargs: {"accepted": True},
    )
    monkeypatch.setattr(validation, "_qc", lambda *args, **kwargs: _complete_qc())
    monkeypatch.setattr(
        validation, "audit_gro_wall_clearance", lambda *args, **kwargs: {"accepted": True}
    )
    monkeypatch.setattr(
        validation, "audit_network_connectivity", lambda *args, **kwargs: {"accepted": True}
    )
    return gro, top


def test_forcefield_em_validation_uses_production_2d_steep_without_repair_or_npt(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    gro, top = _prepare(monkeypatch, tmp_path)
    calls: list[str] = []

    def fake_steep(
        workdir: Path,
        source: str,
        prefix: str,
        *args: object,
        mdp_text: str | None = None,
    ):
        calls.append("steep")
        assert mdp_text is not None
        assert "pbc                     = xy" in mdp_text
        assert "nwall                   = 2" in mdp_text
        assert "wall-atomtype           = W W" in mdp_text
        output = workdir / f"{prefix}.gro"
        output.write_bytes((workdir / source).read_bytes())
        return output.name, {"steep_ok": True, "maximum_force": 42.0}

    monkeypatch.setattr(validation, "_run_steep", fake_steep)
    audit = validation.run_forcefield_em_validation(
        source_gro=gro,
        source_topology=top,
        output_dir=tmp_path / "out",
        expected_counterion_count=0,
    )

    assert calls == ["steep"]
    assert audit["accepted"] is True
    assert audit["gromacs_em_executed"] is True
    assert audit["soft_npt_executed"] is False
    assert audit["geometry_repair_executed"] is False
    assert audit["boundary_contract"] == "pbc_xy_with_two_gromacs_walls"


def test_forcefield_em_validation_blocks_wall_violation_before_gromacs(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    gro, top = _prepare(monkeypatch, tmp_path)
    monkeypatch.setattr(
        validation,
        "audit_gro_wall_clearance",
        lambda *args, **kwargs: {"accepted": False},
    )
    monkeypatch.setattr(
        validation,
        "_run_steep",
        lambda *args, **kwargs: pytest.fail("GROMACS must not run for dirty input"),
    )
    audit = validation.run_forcefield_em_validation(
        source_gro=gro,
        source_topology=top,
        output_dir=tmp_path / "out",
        expected_counterion_count=0,
    )

    assert audit["accepted"] is False
    assert audit["blocked_before_gromacs"] is True
    assert audit["gromacs_em_executed"] is False


def test_forcefield_em_validation_blocks_missing_bonded_parameters(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    gro, top = _prepare(monkeypatch, tmp_path)
    missing = _complete_qc(accepted=False)
    missing["bond"]["missing_param_count"] = 1
    monkeypatch.setattr(validation, "_qc", lambda *args, **kwargs: missing)
    monkeypatch.setattr(
        validation,
        "_run_steep",
        lambda *args, **kwargs: pytest.fail("GROMACS must not run with missing parameters"),
    )

    audit = validation.run_forcefield_em_validation(
        source_gro=gro,
        source_topology=top,
        output_dir=tmp_path / "out",
        expected_counterion_count=0,
    )

    assert audit["accepted"] is False
    assert audit["blocked_before_gromacs"] is True
    assert audit["initial_bonded_parameters_complete"] is False


def test_forcefield_em_validation_allows_bounded_residual_bond_failures(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    gro, top = _prepare(monkeypatch, tmp_path)
    bounded_qc = {
        "accepted_geometry": False,
        "bond": {
            "missing_param_count": 0,
            "fail_count": 3,
            "minimum_bond_distance_a": 0.96,
            "maximum_bond_distance_a": 1.81,
            "max_abs_delta_a": 0.31,
        },
        "detect": {"piercing_count": 0},
        "angle": {"missing_params": 0, "fail_count": 0},
        "planarity": {"failure_count": 0},
    }
    clean_qc = _complete_qc()
    qc_calls = 0

    def fake_qc(*args: object, **kwargs: object):
        nonlocal qc_calls
        qc_calls += 1
        return bounded_qc if qc_calls == 1 else clean_qc

    monkeypatch.setattr(validation, "_qc", fake_qc)

    def fake_steep(workdir: Path, source: str, prefix: str, *args: object, **kwargs: object):
        output = workdir / f"{prefix}.gro"
        output.write_bytes((workdir / source).read_bytes())
        return output.name, {"steep_ok": True, "maximum_force": 100.0}

    monkeypatch.setattr(validation, "_run_steep", fake_steep)
    audit = validation.run_forcefield_em_validation(
        source_gro=gro,
        source_topology=top,
        output_dir=tmp_path / "out",
        expected_counterion_count=0,
    )

    assert audit["gromacs_em_executed"] is True
    assert audit["initial_geometry_qc"]["bond"]["fail_count"] == 3
    assert audit["accepted"] is True
