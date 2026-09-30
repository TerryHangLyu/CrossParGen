from __future__ import annotations

from pathlib import Path

import pytest

from crosspargen.audit import package_audit_path, resolve_package_audit_path


def test_stale_slurm_package_path_rebases_to_current_run_package(
    tmp_path: Path,
) -> None:
    package = tmp_path / "current-job" / "run" / "package"
    artifact = package / "crosslinked_full_2d_raw" / "conf.gro"
    artifact.parent.mkdir(parents=True)
    artifact.write_text("probe\n0\n1 1 10\n", encoding="ascii")

    stale = Path(
        "/scratch/terry/CrossParGen-2011329/work/run/package/"
        "crosslinked_full_2d_raw/conf.gro"
    )

    assert resolve_package_audit_path(package, stale) == artifact.resolve()
    assert package_audit_path(package, artifact) == (
        "crosslinked_full_2d_raw/conf.gro"
    )


def test_package_audit_path_rejects_unrelated_absolute_and_traversal(
    tmp_path: Path,
) -> None:
    package = tmp_path / "run" / "package"
    package.mkdir(parents=True)

    with pytest.raises(ValueError, match="cannot be rebased safely"):
        resolve_package_audit_path(package, "/scratch/unrelated/output.gro")
    with pytest.raises(ValueError, match="escapes package root"):
        resolve_package_audit_path(package, "../outside.gro")
    with pytest.raises(ValueError, match="outside the package root"):
        package_audit_path(package, tmp_path / "outside.gro")
