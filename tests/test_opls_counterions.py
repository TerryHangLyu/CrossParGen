from __future__ import annotations

import hashlib
from pathlib import Path

import pytest

from crosspargen.opls_counterions import (
    ensure_boss51_chloride_forcefield,
    ensure_boss51_counterion_forcefield,
)


def test_boss51_chloride_forcefield_is_self_contained_and_idempotent(
    tmp_path: Path,
) -> None:
    ff = tmp_path / "academic.ff"
    ff.mkdir()
    (ff / "ffnonbonded.itp").write_text(
        "[ atomtypes ]\nLP_C LP_C 12.011 0.0 A 0.35 0.276144\n",
        encoding="ascii",
    )
    (ff / "atomtypes.atp").write_text("LP_C 12.011\n", encoding="ascii")

    first = ensure_boss51_chloride_forcefield(ff)
    second = ensure_boss51_chloride_forcefield(ff)

    assert first["accepted"] is True
    assert first["atomtype_added"] is True
    assert first["ions_itp_added"] is True
    assert second["atomtype_added"] is False
    assert second["ions_itp_added"] is False
    nonbonded = (ff / "ffnonbonded.itp").read_text(encoding="ascii")
    assert nonbonded.count("LP_BOSS51_CL") == 2
    assert "4.02000000e-01" in nonbonded
    assert "2.97064000e+00" in nonbonded
    ions = (ff / "ions.itp").read_text(encoding="ascii")
    assert "1 LP_BOSS51_CL 1 CL CL 1 -1.00000000 35.45300" in ions


def test_complete_read_only_chloride_forcefield_is_reused_without_rewrite(
    tmp_path: Path,
) -> None:
    ff = tmp_path / "immutable.ff"
    ff.mkdir()
    (ff / "ffnonbonded.itp").write_text(
        "[ atomtypes ]\nLP_C LP_C 12.011 0.0 A 0.35 0.276144\n",
        encoding="ascii",
    )
    (ff / "atomtypes.atp").write_text("LP_C 12.011\n", encoding="ascii")
    ensure_boss51_chloride_forcefield(ff)

    tracked = tuple(
        ff / name for name in ("ffnonbonded.itp", "atomtypes.atp", "ions.itp")
    )
    before = {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in tracked
    }
    for path in tracked:
        path.chmod(0o444)

    reused = ensure_boss51_chloride_forcefield(ff)

    after = {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in tracked
    }
    assert reused["accepted"] is True
    assert reused["atomtype_added"] is False
    assert reused["ions_itp_added"] is False
    assert after == before


def test_boss51_bromide_forcefield_uses_active_record_402(tmp_path: Path) -> None:
    ff = tmp_path / "academic.ff"
    ff.mkdir()
    (ff / "ffnonbonded.itp").write_text(
        "[ atomtypes ]\nLP_C LP_C 12.011 0.0 A 0.35 0.276144\n",
        encoding="ascii",
    )
    (ff / "atomtypes.atp").write_text("LP_C 12.011\n", encoding="ascii")

    first = ensure_boss51_counterion_forcefield(ff, species="br")
    second = ensure_boss51_counterion_forcefield(ff, species="BR")

    assert first["counterion_species"] == "BR"
    assert first["source_record"] == "402 35 Br -1.0 4.28 0.71 Br-"
    assert first["mass"] == 79.904
    assert first["sigma_nm"] == 0.428
    assert first["epsilon_kj_mol"] == 2.97064
    assert second["atomtype_added"] is False
    assert second["ions_itp_added"] is False
    nonbonded = (ff / "ffnonbonded.itp").read_text(encoding="ascii")
    assert nonbonded.count("LP_BOSS51_BR") == 2
    assert "4.28000000e-01" in nonbonded
    assert "2.97064000e+00" in nonbonded
    ions = (ff / "ions.itp").read_text(encoding="ascii")
    assert "BR 1" in ions
    assert "1 LP_BOSS51_BR 1 BR BR 1 -1.00000000 79.90400" in ions


def test_boss51_sodium_forcefield_uses_active_record_407(tmp_path: Path) -> None:
    ff = tmp_path / "academic.ff"
    ff.mkdir()
    (ff / "ffnonbonded.itp").write_text(
        "[ atomtypes ]\nLP_C LP_C 12.011 0.0 A 0.35 0.276144\n",
        encoding="ascii",
    )
    (ff / "atomtypes.atp").write_text("LP_C 12.011\n", encoding="ascii")

    first = ensure_boss51_counterion_forcefield(ff, species="na")
    second = ensure_boss51_counterion_forcefield(ff, species="NA")

    assert first["counterion_species"] == "NA"
    assert first["source_record"] == "407 11 Na 1.0 4.07 0.0005 Na+"
    assert first["mass"] == 22.98977
    assert first["charge"] == 1.0
    assert first["sigma_nm"] == 0.407
    assert first["epsilon_kj_mol"] == 0.002092
    assert second["atomtype_added"] is False
    assert second["ions_itp_added"] is False
    nonbonded = (ff / "ffnonbonded.itp").read_text(encoding="ascii")
    assert nonbonded.count("LP_BOSS51_NA") == 2
    assert "4.07000000e-01" in nonbonded
    assert "2.09200000e-03" in nonbonded
    ions = (ff / "ions.itp").read_text(encoding="ascii")
    assert "NA 1" in ions
    assert "1 LP_BOSS51_NA 1 NA NA 1 1.00000000 22.98977" in ions


def test_unknown_boss51_counterion_fails_closed(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="Unsupported BOSS 5.1 counterion"):
        ensure_boss51_counterion_forcefield(tmp_path, species="IODIDE")
