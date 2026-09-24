from __future__ import annotations

from pathlib import Path

import pytest

from crosspargen.forcefield_mapping import (
    build_foyer_gromacs_type_mapping,
    require_unique_gromacs_atomtype_rows,
)


def _write_foyer_xml(path: Path, *, include_zero_lj: bool = False) -> None:
    zero_type = (
        '<Type name="opls_900" class="HZ" element="H" mass="1.008" '
        'def="[H]" desc="zero-LJ hydrogen"/>'
        if include_zero_lj
        else ""
    )
    zero_nonbonded = (
        '<Atom type="opls_900" charge="0.1" sigma="1.0" epsilon="0.0"/>'
        if include_zero_lj
        else ""
    )
    path.write_text(
        f"""<ForceField>
  <AtomTypes>
    <Type name="opls_245" class="CT" element="C" mass="12.011" def="[C;X4](C)(H)(H)[N]" desc="amide-adjacent CH2"/>
    <Type name="opls_271" class="C" element="C" mass="12.011" def="[C;X3]([O;X1])([O;X1])" desc="carboxylate carbon"/>
    <Type name="opls_272" class="O_3" element="O" mass="15.9994" def="[O;X1]" desc="carboxylate oxygen"/>
    {zero_type}
  </AtomTypes>
  <NonbondedForce>
    <Atom type="opls_245" charge="-0.05" sigma="0.35" epsilon="0.276144"/>
    <Atom type="opls_271" charge="0.7" sigma="0.375" epsilon="0.43932"/>
    <Atom type="opls_272" charge="-0.8" sigma="0.296" epsilon="0.87864"/>
    {zero_nonbonded}
  </NonbondedForce>
</ForceField>
""",
        encoding="utf-8",
    )


def _active(*atom_types: str) -> list[dict[str, str]]:
    elements = {"opls_245": "C", "opls_271": "C", "opls_272": "O", "opls_900": "H"}
    return [
        {
            "residue": "TST",
            "atom_name": f"A{index}",
            "element": elements[atom_type],
            "atom_type": atom_type,
        }
        for index, atom_type in enumerate(atom_types, start=1)
    ]


def test_known_foyer_types_project_to_gromacs_bonded_classes(
    tmp_path: Path,
) -> None:
    foyer_xml = tmp_path / "oplsaa.xml"
    ffnonbonded = tmp_path / "ffnonbonded.itp"
    _write_foyer_xml(foyer_xml)
    ffnonbonded.write_text(
        """opls_245 CT_3 6 12.01100 -0.050 A 0.350 0.276144
opls_271 C_3  6 12.01100  0.700 A 0.375 0.439320
opls_272 O2   8 15.99940 -0.800 A 0.296 0.878640
""",
        encoding="utf-8",
    )
    audit = build_foyer_gromacs_type_mapping(
        active_atoms=_active("opls_245", "opls_271", "opls_272"),
        foyer_xml=foyer_xml,
        gromacs_ffnonbonded=ffnonbonded,
        foyer_version="test",
    )
    mappings = {
        row["atom_type"]: (
            row["foyer_class"],
            row["gromacs_bonded_class"],
        )
        for row in audit["rows"]
    }
    assert audit["accepted"] is True
    assert audit["class_projection_difference_count"] == 3
    assert mappings == {
        "opls_245": ("CT", "CT_3"),
        "opls_271": ("C", "C_3"),
        "opls_272": ("O_3", "O2"),
    }


def test_conflicting_duplicate_gromacs_rows_are_unresolved(
    tmp_path: Path,
) -> None:
    foyer_xml = tmp_path / "oplsaa.xml"
    ffnonbonded = tmp_path / "ffnonbonded.itp"
    _write_foyer_xml(foyer_xml)
    ffnonbonded.write_text(
        """opls_271 C_3 6 12.011 0.700 A 0.375 0.43932
opls_271 C   6 12.011 0.700 A 0.375 0.43932
""",
        encoding="utf-8",
    )
    audit = build_foyer_gromacs_type_mapping(
        active_atoms=_active("opls_271"),
        foyer_xml=foyer_xml,
        gromacs_ffnonbonded=ffnonbonded,
    )
    assert audit["accepted"] is False
    assert "gromacs_exact_row_conflicting_duplicates" in audit["rows"][0]["problems"]
    with pytest.raises(ValueError, match="conflicting GROMACS rows"):
        require_unique_gromacs_atomtype_rows(ffnonbonded, ["opls_271"])


def test_missing_exact_gromacs_name_is_unresolved(tmp_path: Path) -> None:
    foyer_xml = tmp_path / "oplsaa.xml"
    ffnonbonded = tmp_path / "ffnonbonded.itp"
    _write_foyer_xml(foyer_xml)
    ffnonbonded.write_text("", encoding="utf-8")
    audit = build_foyer_gromacs_type_mapping(
        active_atoms=_active("opls_272"),
        foyer_xml=foyer_xml,
        gromacs_ffnonbonded=ffnonbonded,
    )
    assert audit["accepted"] is False
    assert "gromacs_exact_row_missing" in audit["rows"][0]["problems"]


def test_zero_epsilon_sigma_difference_is_audited_but_force_inert(
    tmp_path: Path,
) -> None:
    foyer_xml = tmp_path / "oplsaa.xml"
    ffnonbonded = tmp_path / "ffnonbonded.itp"
    _write_foyer_xml(foyer_xml, include_zero_lj=True)
    ffnonbonded.write_text(
        "opls_900 HZ 1 1.008 0.1 A 0.0 0.0\n", encoding="utf-8"
    )
    audit = build_foyer_gromacs_type_mapping(
        active_atoms=_active("opls_900"),
        foyer_xml=foyer_xml,
        gromacs_ffnonbonded=ffnonbonded,
    )
    assert audit["accepted"] is True
    assert audit["zero_lj_sigma_difference_count"] == 1
    assert audit["rows"][0]["zero_lj_sigma_difference"] is True
