import os

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from crosspargen.boss_backend import (
    BossBackend,
    BossBackendError,
    _require_mm_template,
    parse_boss_parameters,
    parse_typeqlj,
    resolve_typeqlj_nonbonded,
)


# Minimal test records, not copies of the licensed parameter database.
REFERENCE_ROWS = (
    "235 6 C 0.200 3.75 0.105 C=O in amide\n"
    "247 6 C 0.200 3.75 0.105 urea\n"
    "280 6 C 0.200 3.75 0.105 ketone\n"
)
TEST_CARBONYL = Chem.MolFromSmarts("[C]=[O]")


def _case(tmp_path, smiles, *, sigma=3.55, epsilon=0.07, records=REFERENCE_ROWS):
    molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
    mapping = dict(enumerate(reversed(range(molecule.GetNumAtoms()))))
    par = tmp_path / "oplsaa.par"
    par.write_text(records, encoding="ascii")
    raw = tmp_path / "typeqlj.out"
    raw.write_text("Atom Type Q Sigma Epsilon\n" + "".join(
        f"{i+1} {molecule.GetAtomWithIdx(source).GetSymbol()} 0 {sigma} {epsilon}\n"
        for i, source in mapping.items()
    ), encoding="ascii")
    return molecule, mapping, raw, par


@pytest.mark.parametrize("smiles,type_id", [
    ("CC(N)=O", 235), ("CC(=O)NC", 235), ("CC(=O)N(C)C", 235),
    ("NC(N)=O", 247), ("CC(=O)C", 280), ("CCC(=O)C", 280),
])
def test_resolved_lj_is_bound_to_graph_and_boss_number_not_label(tmp_path, smiles, type_id):
    molecule, mapping, raw, par = _case(tmp_path, smiles)
    source_index, _ = molecule.GetSubstructMatch(TEST_CARBONYL)
    resolved = tmp_path / "resolved.out"
    audit = resolve_typeqlj_nonbonded(molecule, mapping, raw, resolved, tmp_path / "audit.json", par)
    (entry,) = audit["carbonyl_lj"]
    assert entry["source_atom_index"] == source_index
    assert entry["parameter_source"]["boss_opls_type"] == type_id
    assert entry["parameter_source"]["source_file_sha256"] == audit["oplsaa_par_sha256"]
    assert entry["corrected"] is True
    assert entry["before"] == ("C", 3.55, 0.07)
    raw_rows, new_rows = parse_typeqlj(raw), parse_typeqlj(resolved)
    for i, row in enumerate(new_rows):
        if i == entry["boss_output_id"] - 1:
            assert (row["sigma_angstrom"], row["epsilon_kcal_mol"], row["temporary_charge"]) == (3.75, 0.105, 0.0)
        else:
            assert row == raw_rows[i]
    repeat = resolve_typeqlj_nonbonded(molecule, mapping, resolved, tmp_path / "again", tmp_path / "audit2", par)
    assert repeat["carbonyl_lj"][0]["corrected"] is False
    assert repeat["resolved_typeqlj_sha256"] == audit["resolved_typeqlj_sha256"]


@pytest.mark.parametrize("smiles", ["CCOC(N)=O", "CC(=O)OC", "CC=O", "CNC(=O)NC", "CC(=O)NC(=O)C"])
def test_does_not_promote_other_carbonyls(tmp_path, smiles):
    molecule, mapping, raw, par = _case(tmp_path, smiles, records="")
    out = tmp_path / "resolved"
    result = resolve_typeqlj_nonbonded(molecule, mapping, raw, out, tmp_path / "audit", par)
    assert result["carbonyl_lj"] == []
    assert parse_typeqlj(out) == parse_typeqlj(raw)


@pytest.mark.parametrize("sigma,records", [
    (3.65, REFERENCE_ROWS), (3.55, REFERENCE_ROWS.replace("3.75", "3.72", 1)),
    (3.55, ""), (3.55, REFERENCE_ROWS + REFERENCE_ROWS),
])
def test_conflicting_or_unverified_parameter_stops_before_writing(tmp_path, sigma, records):
    molecule, mapping, raw, par = _case(tmp_path, "CC(N)=O", sigma=sigma, records=records)
    out = tmp_path / "resolved"
    with pytest.raises(BossBackendError, match="carbonyl_typing_conflict"):
        resolve_typeqlj_nonbonded(molecule, mapping, raw, out, tmp_path / "audit", par)
    assert not out.exists()


def test_template_requires_blank_qm_method_and_charge_model():
    header = "QM method, charge calc & scale, solute charges:\n"
    _require_mm_template(header + "         0.00  0  0  0\n")
    for template in ("", "AM1SCM1A 1.14  0  0  0\n", "    CM1A 1.14  0  0  0\n"):
        with pytest.raises(BossBackendError, match="blank QMNAME/CMNAME"):
            _require_mm_template(header + template)


@pytest.mark.parametrize(
    "out_marker,sum_marker",
    [("QM/MM Calculation-AM1SCM1A\n", ""), ("", "Final Non-Bonded Parameters for QM (AM1 CM1Ax1.14) Atoms:\n")],
)
def test_native_parser_rejects_qm_even_if_early_lj_table_agrees(tmp_path, out_marker, sum_marker):
    zmat = tmp_path / "zmat"
    zmat.write_text("fixture\n1 C 9500 9500 0 0 0 0 0 0\nAdditional Bonds follow\nHarmonic Constraints follow\n")
    typeqlj = tmp_path / "typ.out"
    typeqlj.write_text("Atom Type Charge Sigma Epsilon\n1 C 0 3.75 0.105\n")
    out, total = tmp_path / "out", tmp_path / "sum"
    out.write_text(out_marker + "OPLS Force Field Parameters\nC 1 0 3.75 0.105 0 All Solutes\nNet Charge\n")
    total.write_text(sum_marker + "fixture\n")
    with pytest.raises(BossBackendError, match="QM/CM1A output"):
        parse_boss_parameters(Chem.MolFromSmiles("[C]"), zmat_path=zmat, typeqlj_path=typeqlj,
                              sum_path=total, out_path=out, boss_to_source={0: 0})


@pytest.mark.skipif(os.environ.get("CROSSPARGEN_RUN_BOSS_CARBONYL_INTEGRATION") != "1",
                    reason="requires a user-authorized BOSS installation and native execution")
@pytest.mark.parametrize("smiles,type_id", [("CC(N)=O", 235), ("NC(N)=O", 247), ("CC(=O)C", 280)])
def test_classical_boss_preserves_resolved_lj_and_separate_charges(tmp_path, smiles, type_id):
    molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(molecule, randomSeed=42) == 0
    charges = [-0.125, 0.125] + [0.0] * (molecule.GetNumAtoms() - 2)
    parsed = BossBackend().parameterize(
        molecule, tmp_path, resp_charges=charges, target_charge=0,
        resp_provenance="synthetic charge-vector preservation control, not a physical fit",
    )
    assert [atom["charge"] for atom in parsed["atoms"]] == charges
    (entry,) = parsed["carbonyl_lj_provenance"]
    assert entry["parameter_source"]["boss_opls_type"] == type_id
    assert entry["gromacs_sigma_nm"] == pytest.approx(0.375)
    assert entry["gromacs_epsilon_kj_mol"] == pytest.approx(0.43932)
    assert parsed["manifest"]["carbonyl_lj_provenance"] == [entry]
    assert parsed["manifest"]["charge_protocol"]["boss_qm_charge_generation_requested"] is False
