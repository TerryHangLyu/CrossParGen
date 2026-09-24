from __future__ import annotations

import pytest

from pathlib import Path

from crosspargen.cu_state_resp import _orca_parallel_preflight


def _write_input(path: Path, nprocs: int | None) -> None:
    pal = f"%pal nprocs {nprocs} end\n" if nprocs is not None else ""
    path.write_text(f"! HF def2-SVP\n{pal}* xyz 0 1\nH 0 0 0\n*\n")


def test_serial_orca_does_not_require_mpirun(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _write_input(tmp_path / "serial.inp", None)
    monkeypatch.setattr("crosspargen.cu_state_resp.shutil.which", lambda _: None)

    audit = _orca_parallel_preflight(tmp_path, ("serial",), 1)

    assert audit["accepted"] is True
    assert audit["parallel_requested"] is False


def test_parallel_orca_fails_early_without_mpirun(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    _write_input(tmp_path / "parallel.inp", 8)
    monkeypatch.setattr("crosspargen.cu_state_resp.shutil.which", lambda _: None)

    with pytest.raises(RuntimeError, match="module load OpenMPI"):
        _orca_parallel_preflight(tmp_path, ("parallel",), None)


def test_parallel_orca_records_mpirun(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _write_input(tmp_path / "parallel.inp", 8)
    monkeypatch.setattr(
        "crosspargen.cu_state_resp.shutil.which",
        lambda _: "/opt/openmpi/bin/mpirun",
    )

    audit = _orca_parallel_preflight(tmp_path, ("parallel",), None)

    assert audit["accepted"] is True
    assert audit["mpirun"] == "/opt/openmpi/bin/mpirun"
    assert audit["input_nprocs"] == {"parallel": 8}
