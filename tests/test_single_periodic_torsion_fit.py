from __future__ import annotations

from pathlib import Path

from crosspargen.single_periodic_torsion_fit import (
    _read_model_charges,
    _read_ordered_mol2,
)


def test_model_charges_follow_provenance_order(tmp_path: Path) -> None:
    charges = tmp_path / "charges.json"
    charges.write_text('{"model": {"B": -0.25, "A": 0.25}}', encoding="utf-8")
    provenance = tmp_path / "atoms.csv"
    provenance.write_text("atom_id\nA\nB\n", encoding="utf-8")
    values, audit = _read_model_charges(charges, "model", provenance)
    assert values == [0.25, -0.25]
    assert audit["net_charge"] == 0.0


def test_non_kekulizing_mol2_fallback_preserves_atom_order(tmp_path: Path) -> None:
    mol2 = tmp_path / "aromatic.mol2"
    mol2.write_text(
        """@<TRIPOS>MOLECULE
ring
5 5 1 0 0
SMALL
USER_CHARGES

@<TRIPOS>ATOM
1 N1 0 0 0 N.ar 1 R 0
2 C2 1 0 0 C.ar 1 R 0
3 N3 1 1 0 N.ar 1 R 0
4 C4 0 1 0 C.ar 1 R 0
5 C5 -1 0 0 C.ar 1 R 0
@<TRIPOS>BOND
1 1 2 ar
2 2 3 ar
3 3 4 ar
4 4 5 ar
5 5 1 ar
@<TRIPOS>SUBSTRUCTURE
1 R 1 RESIDUE 0 **** **** 0 ROOT
""",
        encoding="utf-8",
    )
    molecule, policy = _read_ordered_mol2(mol2)
    assert molecule.GetNumAtoms() == 5
    assert policy == "audited_mol2_graph_without_kekulization"
    assert molecule.GetAtomWithIdx(0).GetSymbol() == "N"
