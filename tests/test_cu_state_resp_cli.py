from __future__ import annotations

import json
from argparse import Namespace
from pathlib import Path

from crosspargen import cli, cu_state_resp


def test_orca_no_frequency_policy_only_removes_freq_keyword() -> None:
    original = (
        "# frequency policy probe\n"
        "! B3LYP 6-31G(d,p) Opt Freq TightSCF\n"
        "%geom\n  MaxIter 300\nend\n"
    )
    updated = cu_state_resp._orca_input_without_frequency(original)
    assert " Opt " in updated
    assert "Freq" not in updated.splitlines()[1]
    assert "# frequency policy probe" in updated


def test_cu_state_resp_cli_passes_equivalent_reuse_source(
    tmp_path: Path, monkeypatch
) -> None:
    package_dir = tmp_path / "target"
    source_dir = tmp_path / "source"
    captured = {}

    def fake_run(package, **kwargs):
        captured["package"] = package
        captured.update(kwargs)
        return {
            "success": True,
            "production_ready": True,
            "charge_row_count": 1,
            "uncovered_projected_atom_count": 0,
        }

    def fake_package(package):
        captured["packaged"] = package
        return {
            "success": True,
            "forcefield_dir": str(package / "generated_forcefield/probe.ff"),
        }

    monkeypatch.setattr(cli, "run_cu_state_resp", fake_run)
    monkeypatch.setattr(cli, "write_cu_state_gromacs_package", fake_package)
    args = Namespace(
        package_dir=str(package_dir),
        equivalence_only=False,
        execute=False,
        orca="orca",
        max_parallel=1,
        model=None,
        nprocs_override=None,
        allow_optimization_resp_only=None,
        reuse_equivalent_from=str(source_dir),
    )

    assert cli.cmd_copolymer_cu_state_resp(args) == 0
    assert captured["package"] == package_dir
    assert captured["reuse_equivalent_from"] == source_dir.resolve()
    assert captured["packaged"] == package_dir


def test_cu_state_resp_cli_routes_ligpargen_full_to_charge_projection(
    tmp_path: Path, monkeypatch
) -> None:
    package_dir = tmp_path / "target"
    package_dir.mkdir()
    (package_dir / "normalized_chemical_input.json").write_text(
        json.dumps({"force_field_backend": "ligpargen-full"}),
        encoding="utf-8",
    )
    captured = {}

    monkeypatch.setattr(
        cli,
        "run_cu_state_resp",
        lambda *_args, **_kwargs: {
            "success": True,
            "production_ready": True,
            "charge_row_count": 3,
            "uncovered_projected_atom_count": 0,
        },
    )

    def fake_projection(package):
        captured["projected"] = package
        return {
            "success": True,
            "forcefield_dir": str(package / "generated_forcefield/LIGPARGEN_FULL.ff"),
        }

    monkeypatch.setattr(
        cli, "apply_resp_charges_to_ligpargen_full_package", fake_projection
    )
    monkeypatch.setattr(
        cli,
        "write_cu_state_gromacs_package",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(
            AssertionError("generic GROMACS package writer must not run")
        ),
    )
    args = Namespace(
        package_dir=str(package_dir),
        equivalence_only=False,
        execute=True,
        orca="orca",
        max_parallel=1,
        model=None,
        nprocs_override=8,
        allow_optimization_resp_only=None,
        reuse_equivalent_from=None,
    )

    assert cli.cmd_copolymer_cu_state_resp(args) == 0
    assert captured["projected"] == package_dir
