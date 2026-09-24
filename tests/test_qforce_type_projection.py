from pathlib import Path

from crosspargen.qforce_type_projection import (
    project_foyer_types_for_qforce,
    project_ordered_types_for_qforce,
)


def test_qforce_type_projection_requires_exact_gromacs_rows(tmp_path: Path) -> None:
    foyer = tmp_path / "foyer.csv"
    foyer.write_text(
        "idx,name,type,atomic_number\n0,C1,T1,6\n1,H1,T2,1\n",
        encoding="utf-8",
    )
    ff = tmp_path / "ffnonbonded.itp"
    ff.write_text("[ atomtypes ]\nT1 CT 6 12.0 0 A 0.3 0.2\n", encoding="utf-8")
    audit = project_foyer_types_for_qforce(foyer, ff, tmp_path / "out.csv")
    assert audit["accepted"] is False
    assert audit["missing_gromacs_atom_types"] == ["T2"]

    ff.write_text(
        "[ atomtypes ]\nT1 CT 6 12.0 0 A 0.3 0.2\nT2 HC 1 1.0 0 A 0.2 0.1\n",
        encoding="utf-8",
    )
    accepted = project_foyer_types_for_qforce(foyer, ff, tmp_path / "out.csv")
    assert accepted["accepted"] is True
    assert accepted["atom_count"] == 2


def test_ordered_type_projection_preserves_xyz_order(tmp_path: Path) -> None:
    ordered = tmp_path / "ext_lj"
    ordered.write_text("opls_135\nopls_140\n", encoding="utf-8")
    xyz = tmp_path / "model.xyz"
    xyz.write_text("2\nmodel\nC 0 0 0\nH 0 0 1\n", encoding="utf-8")
    ff = tmp_path / "ffnonbonded.itp"
    ff.write_text(
        "[ atomtypes ]\nopls_135 CT 6 12.011 0 A 0.3 0.2\n"
        "opls_140 HC 1 1.008 0 A 0.2 0.1\n",
        encoding="utf-8",
    )
    out = tmp_path / "typed.csv"
    audit = project_ordered_types_for_qforce(ordered, xyz, ff, out)
    assert audit["accepted"] is True
    assert "0,C1,6,opls_135,CT,True" in out.read_text(encoding="utf-8")
