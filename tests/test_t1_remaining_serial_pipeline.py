from __future__ import annotations

import os
from pathlib import Path
import subprocess


REPO_ROOT = Path(__file__).resolve().parents[1]
BENCHMARK_DIR = REPO_ROOT / "scripts" / "benchmarks"
A10_FORCEFIELD = BENCHMARK_DIR / "run_a10_pva_hdi_forcefield.sh"
A10_DRY2D = BENCHMARK_DIR / "run_a10_pva_hdi_dry2d.sh"
A10_PIPELINE = BENCHMARK_DIR / "run_a10_pva_hdi_forcefield_and_dry2d.sh"
A10_SUBMIT = BENCHMARK_DIR / "submit_a10_pva_hdi_nohup.sh"
A32_FORCEFIELD = BENCHMARK_DIR / "run_a32_pbi_pdbx_m_state_forcefield.sh"
A32_DRY2D = BENCHMARK_DIR / "run_a32_pbi_pdbx_m_state_dry2d.sh"
A32_PIPELINE = (
    BENCHMARK_DIR / "run_a32_pbi_pdbx_m_state_forcefield_and_dry2d.sh"
)
A32_SUBMIT = BENCHMARK_DIR / "submit_a32_pbi_pdbx_m_state_nohup.sh"
SERIAL_PIPELINE = BENCHMARK_DIR / "run_t1_remaining_forcefield_and_dry2d_serial.sh"
SERIAL_SUBMIT = BENCHMARK_DIR / "submit_t1_remaining_forcefield_and_dry2d_nohup.sh"


def _fake_runner(path: Path, case_id: str, *, exit_code: int = 0) -> None:
    path.write_text(
        "#!/usr/bin/env bash\n"
        f'printf "%s\\n" "{case_id}" >> "$TRACE_PATH"\n'
        f"exit {exit_code}\n",
        encoding="utf-8",
    )


def test_a10_and_a32_dry2d_runners_use_complete_production_stages() -> None:
    for script, label in (
        (A10_DRY2D, "A10_PURE_PVA_HDI_C10_CU150_XL120_H10NM"),
        (A32_DRY2D, "A32_M_PBI_PDBX_C10_CU150_XL120_H10NM"),
    ):
        text = script.read_text(encoding="utf-8")
        for expected in (
            "package-validate",
            "dry2d-build",
            f"--system-label {label}",
            "--chains 10",
            "--cus-per-chain 150",
            "--crosslinks 120",
            "--box-height-nm 10.0",
            "--gromacs-ntomp 8",
            "--lammps-cpu-ranks 8",
            "--execute-topology",
            "--execute-cleanup",
            "--execute-formal-annealing",
            "--anneal-until-energy-saturated",
        ):
            assert expected in text


def test_a10_and_a32_forcefield_runners_reuse_validated_archives() -> None:
    for script in (A10_FORCEFIELD, A32_FORCEFIELD):
        text = script.read_text(encoding="utf-8")
        assert 'if [[ -f "${PACKAGE_ARCHIVE}" ]]' in text
        assert "package-validate" in text
        assert "reused validated package=" in text


def test_t1_remaining_serial_pipeline_runs_one_case_at_a_time(tmp_path: Path) -> None:
    trace = tmp_path / "trace.txt"
    runners: dict[str, Path] = {}
    for case_id in ("A10", "A32", "A31", "A44_F3"):
        runner = tmp_path / f"{case_id}.sh"
        _fake_runner(runner, case_id)
        runners[case_id] = runner

    env = os.environ.copy()
    env.update(
        {
            "TRACE_PATH": str(trace),
            "T1_SERIAL_WORK_ROOT": str(tmp_path / "work"),
            "T1_A10_RUNNER": str(runners["A10"]),
            "T1_A32_RUNNER": str(runners["A32"]),
            "T1_A31_RUNNER": str(runners["A31"]),
            "T1_A44_RUNNER": str(runners["A44_F3"]),
        }
    )
    completed = subprocess.run(
        ["bash", str(SERIAL_PIPELINE)],
        check=False,
        capture_output=True,
        text=True,
        env=env,
    )

    assert completed.returncode == 0, completed.stderr
    assert trace.read_text(encoding="utf-8").splitlines() == [
        "A10",
        "A32",
        "A31",
        "A44_F3",
    ]
    status = (tmp_path / "work" / "t1_remaining_serial.status").read_text(
        encoding="utf-8"
    )
    assert "state=completed" in status
    summary = (tmp_path / "work" / "t1_remaining_serial.tsv").read_text(
        encoding="utf-8"
    )
    assert summary.count("\tcompleted\t") == 4


def test_t1_remaining_serial_pipeline_stops_at_first_failure(tmp_path: Path) -> None:
    trace = tmp_path / "trace.txt"
    runners: dict[str, Path] = {}
    for case_id, exit_code in (
        ("A10", 0),
        ("A32", 17),
        ("A31", 0),
        ("A44_F3", 0),
    ):
        runner = tmp_path / f"{case_id}.sh"
        _fake_runner(runner, case_id, exit_code=exit_code)
        runners[case_id] = runner

    env = os.environ.copy()
    env.update(
        {
            "TRACE_PATH": str(trace),
            "T1_SERIAL_WORK_ROOT": str(tmp_path / "work"),
            "T1_A10_RUNNER": str(runners["A10"]),
            "T1_A32_RUNNER": str(runners["A32"]),
            "T1_A31_RUNNER": str(runners["A31"]),
            "T1_A44_RUNNER": str(runners["A44_F3"]),
        }
    )
    completed = subprocess.run(
        ["bash", str(SERIAL_PIPELINE)],
        check=False,
        capture_output=True,
        text=True,
        env=env,
    )

    assert completed.returncode == 17
    assert trace.read_text(encoding="utf-8").splitlines() == ["A10", "A32"]
    status = (tmp_path / "work" / "t1_remaining_serial.status").read_text(
        encoding="utf-8"
    )
    assert "state=failed_or_interrupted" in status
    assert "current_case=A32" in status
    assert "code 17" in status


def test_new_t1_shell_scripts_parse() -> None:
    scripts = (
        A10_FORCEFIELD,
        A10_DRY2D,
        A10_PIPELINE,
        A10_SUBMIT,
        A32_FORCEFIELD,
        A32_DRY2D,
        A32_PIPELINE,
        A32_SUBMIT,
        SERIAL_PIPELINE,
        SERIAL_SUBMIT,
    )
    for script in scripts:
        completed = subprocess.run(
            ["bash", "-n", str(script)],
            check=False,
            capture_output=True,
            text=True,
        )
        assert completed.returncode == 0, f"{script}: {completed.stderr}"


def test_individual_a10_and_a32_pipelines_run_forcefield_before_dry2d(
    tmp_path: Path,
) -> None:
    for prefix, pipeline, work_env, forcefield_env, dry2d_env in (
        (
            "a10",
            A10_PIPELINE,
            "A10_WORK_ROOT",
            "A10_FORCEFIELD_RUNNER",
            "A10_DRY2D_RUNNER",
        ),
        (
            "a32",
            A32_PIPELINE,
            "A32_WORK_ROOT",
            "A32_FORCEFIELD_RUNNER",
            "A32_DRY2D_RUNNER",
        ),
    ):
        case_root = tmp_path / prefix
        case_root.mkdir()
        trace = case_root / "trace.txt"
        forcefield = case_root / "forcefield.sh"
        dry2d = case_root / "dry2d.sh"
        _fake_runner(forcefield, "forcefield")
        _fake_runner(dry2d, "dry2d")
        env = os.environ.copy()
        env.update(
            {
                "TRACE_PATH": str(trace),
                work_env: str(case_root / "work"),
                forcefield_env: str(forcefield),
                dry2d_env: str(dry2d),
            }
        )
        completed = subprocess.run(
            ["bash", str(pipeline)],
            check=False,
            capture_output=True,
            text=True,
            env=env,
        )
        assert completed.returncode == 0, completed.stderr
        assert trace.read_text(encoding="utf-8").splitlines() == [
            "forcefield",
            "dry2d",
        ]
