from pathlib import Path

import pytest

from crosspargen import dry2d_forcefield_em_validation as validation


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
    monkeypatch.setattr(validation, "_qc", lambda *args, **kwargs: {"accepted_geometry": True})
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


def test_forcefield_em_validation_blocks_dirty_input_before_gromacs(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    gro, top = _prepare(monkeypatch, tmp_path)
    monkeypatch.setattr(validation, "_qc", lambda *args, **kwargs: {"accepted_geometry": False})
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
