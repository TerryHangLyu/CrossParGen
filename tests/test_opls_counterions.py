from __future__ import annotations

from pathlib import Path

from crosspargen.opls_counterions import ensure_boss51_chloride_forcefield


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
