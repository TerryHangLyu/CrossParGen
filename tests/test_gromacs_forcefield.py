from __future__ import annotations

from pathlib import Path

import pytest

from crosspargen.gromacs_forcefield import (
    REQUIRED_OPLSAA_FILES,
    resolve_oplsaa_forcefield_path,
)


def _write_forcefield(path: Path) -> None:
    path.mkdir(parents=True)
    for name in REQUIRED_OPLSAA_FILES:
        (path / name).write_text(f"; {name}\n", encoding="utf-8")


def test_explicit_oplsaa_forcefield_is_authoritative(tmp_path: Path) -> None:
    source = tmp_path / "custom.ff"
    _write_forcefield(source)
    selected, audit = resolve_oplsaa_forcefield_path(source)
    assert selected == source.resolve()
    assert audit["selected"]["origin"] == "explicit_cli_or_api"
    assert audit["policy"] == "explicit_source_forcefield"


def test_explicit_incomplete_forcefield_fails_without_fallback(
    tmp_path: Path,
) -> None:
    source = tmp_path / "incomplete.ff"
    source.mkdir()
    with pytest.raises(FileNotFoundError, match="is incomplete"):
        resolve_oplsaa_forcefield_path(source)


def test_environment_oplsaa_forcefield_precedes_other_discovery(
    tmp_path: Path,
) -> None:
    source = tmp_path / "environment.ff"
    _write_forcefield(source)
    selected, audit = resolve_oplsaa_forcefield_path(
        environment={"CROSSPARGEN_OPLSAA_FF": str(source), "PATH": ""},
        allow_legacy_fallback=False,
    )
    assert selected == source.resolve()
    assert audit["selected"]["origin"] == "environment:CROSSPARGEN_OPLSAA_FF"
