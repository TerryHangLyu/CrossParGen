from __future__ import annotations

import os
from pathlib import Path
import re
import subprocess


REPO_ROOT = Path(__file__).resolve().parents[1]
DEFERRED_RUNNER = (
    REPO_ROOT / "scripts" / "benchmarks" / "run_a03_after_chain_scaled_membranes.sh"
)
DRY2D_RUNNER = (
    REPO_ROOT / "scripts" / "benchmarks" / "run_a03_p4vp_dibromobutane_dry2d.sh"
)
CASES = (
    "6.0nm_C6_XL72",
    "9.0nm_C9_XL108",
    "12.0nm_C12_XL144",
    "15.0nm_C15_XL180",
    "18.0nm_C18_XL216",
    "21.0nm_C21_XL252",
    "24.0nm_C24_XL288",
)


def _stub_runner(path: Path, label: str) -> None:
    path.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        f"printf '{label}\\n' >> \"$TRACE_PATH\"\n",
        encoding="utf-8",
    )


def _environment(tmp_path: Path, membrane_root: Path) -> tuple[dict[str, str], Path]:
    forcefield = tmp_path / "forcefield.sh"
    dry2d = tmp_path / "dry2d.sh"
    trace = tmp_path / "trace.txt"
    _stub_runner(forcefield, "forcefield")
    _stub_runner(dry2d, "dry2d")
    env = os.environ.copy()
    env.update(
        {
            "A03_MEMBRANE_ROOT": str(membrane_root),
            "A03_WORK_ROOT": str(tmp_path / "a03"),
            "A03_RUNNER": str(forcefield),
            "A03_DRY2D_RUNNER": str(dry2d),
            "A03_WAIT_SECONDS": "1",
            "TRACE_PATH": str(trace),
        }
    )
    return env, trace


def test_deferred_a03_runs_forcefield_then_dry2d_after_membranes(tmp_path: Path) -> None:
    membrane_root = tmp_path / "membranes"
    for case_name in CASES:
        case_dir = membrane_root / case_name
        case_dir.mkdir(parents=True)
        (case_dir / "completed.txt").write_text("completed\n", encoding="utf-8")
    (membrane_root / "batch_status.txt").write_text(
        "state=completed\n", encoding="utf-8"
    )
    env, trace = _environment(tmp_path, membrane_root)

    completed = subprocess.run(
        ["bash", str(DEFERRED_RUNNER)],
        check=False,
        capture_output=True,
        text=True,
        env=env,
        timeout=10,
    )

    assert completed.returncode == 0, completed.stderr
    assert trace.read_text(encoding="utf-8").splitlines() == ["forcefield", "dry2d"]
    status = (tmp_path / "a03" / "a03_after_membrane.status").read_text(
        encoding="utf-8"
    )
    assert "state=completed" in status


def test_deferred_a03_fails_closed_on_incomplete_failed_membrane(
    tmp_path: Path,
) -> None:
    membrane_root = tmp_path / "membranes"
    for case_name in CASES:
        case_dir = membrane_root / case_name
        case_dir.mkdir(parents=True)
        marker = "failed.txt" if case_name == CASES[-1] else "completed.txt"
        (case_dir / marker).write_text("result\n", encoding="utf-8")
    (membrane_root / "batch_status.txt").write_text(
        "state=running\n", encoding="utf-8"
    )
    env, trace = _environment(tmp_path, membrane_root)

    completed = subprocess.run(
        ["bash", str(DEFERRED_RUNNER)],
        check=False,
        capture_output=True,
        text=True,
        env=env,
        timeout=10,
    )

    assert completed.returncode == 7
    assert "membrane case failed before completion" in completed.stderr
    assert not trace.exists()


def test_a03_dry2d_contract_is_full_10_nm_production_workflow() -> None:
    text = DRY2D_RUNNER.read_text(encoding="utf-8")
    for expected in (
        "package-validate",
        "dry2d-build",
        "--chains 10",
        "--cus-per-chain 150",
        "--crosslinks 120",
        "--box-height-nm 10.0",
        "--lammps-cpu-ranks 8",
        "--lammps-acceleration cpu",
        "--execute-topology",
        "--execute-cleanup",
        "--execute-formal-annealing",
        "--anneal-until-energy-saturated",
    ):
        assert expected in text
    chains = int(re.search(r"--chains\s+(\d+)", text).group(1))
    cus_per_chain = int(re.search(r"--cus-per-chain\s+(\d+)", text).group(1))
    crosslinks = int(re.search(r"--crosslinks\s+(\d+)", text).group(1))
    assert chains == 10
    assert cus_per_chain == 150
    assert crosslinks // chains == 12
    assert crosslinks % chains == 0
