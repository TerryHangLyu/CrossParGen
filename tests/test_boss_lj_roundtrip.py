import json
import os

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from crosspargen.boss_backend import BossBackend, BossBackendError, _audit_classical_lj_roundtrip


@pytest.fixture
def lj_roundtrip(tmp_path):
    typed = [
        {"boss_zmat_id": 3, "boss_output_id": 1, "boss_local_type": 9500,
         "atomic_number": 8, "class": "OH", "sigma_angstrom": 3.12, "epsilon_kcal_mol": 0.175},
        {"boss_zmat_id": 4, "boss_output_id": 2, "boss_local_type": 9501,
         "atomic_number": 1, "class": "HO", "sigma_angstrom": 0.0, "epsilon_kcal_mol": 0.0},
    ]
    zmat = (
        "test\n1 X -1 0 0 0 0 0 0 0\n2 X -1 0 0 0 0 0 0 0\n"
        "3 O 9500 9500 0 0 0 0 0 0\n4 H 9501 9501 3 1 0 0 0 0\n"
        "Additional Bonds follow\nHarmonic Constraints follow\n"
        " Final Non-Bonded Parameters for CrossParGen RESP-ready atoms:\n\n"
        "9500 8 OH 0 3.120000 0.175000\n9501 1 HO 0 0.000000 0.000000\n"
    )
    input_path, out_path, sum_path = (tmp_path / name for name in ("optzmat", "out", "sum"))
    input_path.write_text(zmat)
    sum_path.write_text(zmat)
    out_path.write_text(
        "OPLS Force Field Parameters\n"
        "OH 3 0 3.1200 0.1750 0 All Solutes\nHO 4 0 0.0000 0.0000 0 All Solutes\n"
        "Net Charge\n"
    )
    return typed, {0: 1, 1: 0}, input_path, out_path, sum_path, tmp_path / "audit.json"


def test_classical_lj_roundtrip_preserves_noncarbonyl_and_zero_lj_hydrogen(lj_roundtrip):
    report = _audit_classical_lj_roundtrip(*lj_roundtrip)
    assert report["accepted"] is True
    assert report["atom_count"] == 2
    assert set(report["file_sha256"]) == {"optzmat", "out", "sum"}


@pytest.mark.parametrize(("file_index", "old", "new", "stage"), [
    (2, "3.120000 0.175000", "3.200000 0.175000", "optzmat:LJ"),
    (3, "3.1200 0.1750", "3.2000 0.1750", "out:LJ"),
    (4, "3.120000 0.175000", "3.200000 0.175000", "sum:LJ"),
    (4, "9500 9500", "9500 800", "sum:atom_types"),
    (4, "9500 8 OH", "800 8 OH", "sum:LJ"),
])
def test_lj_roundtrip_blocks_positive_to_positive_overwrites(lj_roundtrip, file_index, old, new, stage):
    path = lj_roundtrip[file_index]
    path.write_text(path.read_text().replace(old, new))
    with pytest.raises(BossBackendError, match=stage):
        _audit_classical_lj_roundtrip(*lj_roundtrip)
    report = json.loads(lj_roundtrip[-1].read_text())
    assert report["accepted"] is False
    assert report["failures"][0]["source_atom_index"] == 1
    assert report["failures"][0]["expected"] != report["failures"][0]["observed"]


@pytest.mark.parametrize("replacement, message", [
    ("Net Charge\nOPLS Force Field Parameters\n", "multiple OPLS LJ tables"),
    ("OH 3 0 3.1200 0.1750 0 All Solutes\nNet Charge\n", "Duplicate BOSS out LJ row"),
])
def test_lj_roundtrip_rejects_ambiguous_out(lj_roundtrip, replacement, message):
    out_path = lj_roundtrip[3]
    out_path.write_text(out_path.read_text().replace("Net Charge\n", replacement))
    with pytest.raises(BossBackendError, match=message):
        _audit_classical_lj_roundtrip(*lj_roundtrip)


def test_lj_roundtrip_rejects_qm_summary_even_with_matching_mm_out(lj_roundtrip):
    sum_path = lj_roundtrip[4]
    sum_path.write_text(sum_path.read_text().replace(
        "Final Non-Bonded Parameters for CrossParGen RESP-ready atoms:",
        "Final Non-Bonded Parameters for QM (AM1 CM1Ax1.14) Atoms:",
    ))
    with pytest.raises(BossBackendError, match="QM/CM1A output"):
        _audit_classical_lj_roundtrip(*lj_roundtrip)


@pytest.mark.skipif(os.environ.get("CROSSPARGEN_RUN_BOSS_CARBONYL_INTEGRATION") != "1",
                    reason="requires a user-authorized BOSS installation and native execution")
@pytest.mark.parametrize("smiles", ["CCO", "CCCC", "Fc1ccccc1"])
def test_native_classical_lj_checks_all_atoms_outside_carbonyls(tmp_path, smiles):
    molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(molecule, randomSeed=42) == 0
    charges = [-0.125, 0.125] + [0.0] * (molecule.GetNumAtoms() - 2)
    result = BossBackend().parameterize(
        molecule, tmp_path, resp_charges=charges, target_charge=0,
        resp_provenance="synthetic charge-vector preservation control",
    )
    audit = result["manifest"]["classical_lj_roundtrip"]
    assert audit["accepted"] and audit["atom_count"] == molecule.GetNumAtoms()
    assert [atom["charge"] for atom in result["atoms"]] == charges
