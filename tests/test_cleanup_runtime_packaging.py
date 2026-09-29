from __future__ import annotations

import importlib
import json
from pathlib import Path
import subprocess
import sys

import pytest

from crosspargen.cleanup_runtime import (
    CLEANUP_RUNTIME_DIR,
    PACKAGE_ROOT,
    REQUIRED_CLEANUP_RUNTIME_FILES,
    validate_cleanup_runtime,
)


def test_cleanup_runtime_is_bundled_inside_crosspargen_checkout() -> None:
    audit = validate_cleanup_runtime()

    assert audit["accepted"] is True
    assert audit["missing"] == []
    assert CLEANUP_RUNTIME_DIR == PACKAGE_ROOT / "pe_cc_smoke"
    assert len(REQUIRED_CLEANUP_RUNTIME_FILES) >= 15


def test_cleanup_runtime_import_chain_has_no_workspace_parent_dependency() -> None:
    runtime = str(CLEANUP_RUNTIME_DIR)
    module = importlib.import_module("crosspargen.make_dry_cleanup")
    reference = importlib.import_module("run_pushring_intermol_soft_loop")

    assert str(module.PE_SMOKE) == runtime
    assert Path(reference.__file__).resolve().is_relative_to(CLEANUP_RUNTIME_DIR)


def test_qc_resolves_system_named_forcefield_from_topology(tmp_path: Path) -> None:
    forcefield = tmp_path / "PYRIDINE_091_LIGPARGEN_FULL.ff"
    forcefield.mkdir()
    (forcefield / "forcefield.itp").write_text(
        '#include "ffnonbonded.itp"\n#include "ffbonded.itp"\n',
        encoding="ascii",
    )
    (forcefield / "ffnonbonded.itp").write_text(
        "[ atomtypes ]\nC C 6 12.011 0.0 A 0.35 0.27\n",
        encoding="ascii",
    )
    (forcefield / "ffbonded.itp").write_text(
        "[ bondtypes ]\nC C 1 0.150 1000.0\n",
        encoding="ascii",
    )
    (tmp_path / "topol.top").write_text(
        '#include "PYRIDINE_091_LIGPARGEN_FULL.ff/forcefield.itp"\n'
        "[ atoms ]\n"
        "1 C 1 RES C1 1 0.0 12.011\n"
        "2 C 1 RES C2 1 0.0 12.011\n"
        "[ bonds ]\n"
        "1 2 1\n",
        encoding="ascii",
    )
    atom_lines = [
        f"{1:5d}{'RES':<5}{'C1':>5}{1:5d}{0.000:8.3f}{0.000:8.3f}{0.000:8.3f}",
        f"{1:5d}{'RES':<5}{'C2':>5}{2:5d}{0.150:8.3f}{0.000:8.3f}{0.000:8.3f}",
    ]
    (tmp_path / "conf.gro").write_text(
        "test\n    2\n" + "\n".join(atom_lines) + "\n   2.0   2.0   2.0\n",
        encoding="ascii",
    )

    for script, summary_name in (
        ("bond_length_param_qc.py", "bond.json"),
        ("angle_param_qc.py", "angle.json"),
    ):
        command = [
            sys.executable,
            str(CLEANUP_RUNTIME_DIR / script),
            "--workdir",
            str(tmp_path),
            "--gro",
            "conf.gro",
            "--top",
            "topol.top",
            "--summary",
            summary_name,
        ]
        completed = subprocess.run(
            command,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            check=False,
        )
        assert completed.returncode == 0, completed.stdout
        summary = json.loads((tmp_path / summary_name).read_text(encoding="utf-8"))
        assert summary["ffnonbonded"] == str(forcefield / "ffnonbonded.itp")
        assert summary["ffbonded"] == str(forcefield / "ffbonded.itp")
        assert not (tmp_path / "10Q5.ff").exists()


def test_forcefield_resolver_rejects_partial_explicit_override(tmp_path: Path) -> None:
    resolver = importlib.import_module("bond_length_param_qc")
    topology = tmp_path / "topol.top"
    topology.write_text("[ system ]\ntest\n", encoding="ascii")

    with pytest.raises(ValueError, match="must be provided together"):
        resolver.resolve_forcefield_parameter_paths(
            tmp_path,
            topology,
            "CUSTOM.ff/ffnonbonded.itp",
            None,
        )
