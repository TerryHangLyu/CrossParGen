from __future__ import annotations

from pathlib import Path
import subprocess

import pytest


REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT_DIR = REPO_ROOT / "scripts" / "benchmarks"


@pytest.mark.parametrize(
    ("worker", "submitter", "status_name"),
    [
        (
            "run_a03_p4vp_dibromobutane_forcefield.sh",
            "submit_a03_p4vp_dibromobutane_nohup.sh",
            "a03_forcefield",
        ),
        (
            "run_a10_pva_hdi_forcefield.sh",
            "submit_a10_pva_hdi_nohup.sh",
            "a10_forcefield",
        ),
        (
            "run_a32_pbi_pdbx_m_state_forcefield.sh",
            "submit_a32_pbi_pdbx_m_state_nohup.sh",
            "a32_m_state_forcefield",
        ),
    ],
)
def test_forcefield_workers_are_locked_validated_and_auditable(
    worker: str,
    submitter: str,
    status_name: str,
) -> None:
    worker_text = (SCRIPT_DIR / worker).read_text(encoding="utf-8")
    submitter_text = (SCRIPT_DIR / submitter).read_text(encoding="utf-8")

    assert 'source "${RUNTIME_HELPER}"' in worker_text
    assert f'benchmark_prepare_worker "${{WORK_ROOT}}" "{status_name}"' in worker_text
    assert "package-validate --chemistry-package" in worker_text
    assert "benchmark_complete_worker" in worker_text

    assert "flock -n 9" in submitter_text
    assert "kill -0" in submitter_text
    assert '>>"${LOG_PATH}" 2>&1 &' in submitter_text


def test_shared_worker_runtime_uses_atomic_status_and_exclusive_lock() -> None:
    text = (SCRIPT_DIR / "forcefield_worker_runtime.sh").read_text(encoding="utf-8")
    assert 'exec 9>"${work_root}/.${worker_name}.lock"' in text
    assert "flock -n 9" in text
    assert 'mv -f "${temporary}" "${BENCHMARK_STATUS_PATH}"' in text
    assert '"failed_or_interrupted"' in text
    assert '"completed"' in text


def test_shared_worker_runtime_records_completion_and_rejects_overlap(
    tmp_path: Path,
) -> None:
    helper = SCRIPT_DIR / "forcefield_worker_runtime.sh"
    completed = subprocess.run(
        [
            "bash",
            "-c",
            (
                f"source {helper!s}; "
                f"benchmark_prepare_worker {tmp_path!s} probe; "
                "benchmark_complete_worker done"
            ),
        ],
        text=True,
        capture_output=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    status = (tmp_path / "probe.status").read_text(encoding="utf-8")
    assert "state=completed" in status
    assert "message=done" in status

    holder = subprocess.Popen(
        [
            "bash",
            "-c",
            (
                f"source {helper!s}; "
                f"benchmark_prepare_worker {tmp_path!s} overlap; "
                "printf ready > "
                f"{tmp_path / 'ready'}; exec sleep 10"
            ),
        ],
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    try:
        for _ in range(100):
            if (tmp_path / "ready").exists():
                break
            import time

            time.sleep(0.01)
        else:
            raise AssertionError("lock holder did not start")

        rejected = subprocess.run(
            [
                "bash",
                "-c",
                (
                    f"source {helper!s}; "
                    f"benchmark_prepare_worker {tmp_path!s} overlap"
                ),
            ],
            text=True,
            capture_output=True,
            check=False,
        )
        assert rejected.returncode == 3
        assert "already active" in rejected.stderr
    finally:
        holder.terminate()
        holder.wait(timeout=5)
