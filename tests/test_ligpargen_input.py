from pathlib import Path

from rdkit import Chem

from crosspargen.ligpargen_input import write_charged_mol_from_smiles_and_xyz


def test_mol_preserves_formal_charge_and_xyz(tmp_path: Path) -> None:
    xyz = tmp_path / "probe.xyz"
    xyz.write_text(
        """5
probe
N 0.0 0.0 0.0
H 1.0 0.0 0.0
H 1.0 1.0 0.0
H 1.0 0.0 1.0
H 2.0 0.0 0.0
""",
        encoding="utf-8",
    )
    output = tmp_path / "probe.mol"
    write_charged_mol_from_smiles_and_xyz(smiles="[NH4+]", xyz=xyz, output=output)
    molecule = Chem.MolFromMolFile(str(output), removeHs=False)
    assert molecule is not None
    assert Chem.GetFormalCharge(molecule) == 1
    assert molecule.GetNumAtoms() == 5
