from __future__ import annotations

import ast
import os
from pathlib import Path

import pytest
from rdkit import Chem

from crosspargen.boss_backend import (
    OPLS_DEFAULTS,
    BossBackendError,
    BossToolchain,
    _attach_bonded_source,
    _boss_input_ordered_molecule,
    _write_boss_molfile,
    _opls_improper_to_periodic,
    _opls_to_rb,
    _audit_boss_potential_problems,
    _required_boss_impropers,
    map_boss_atoms_to_molecule,
    parse_boss_parameters,
)


ROOT = Path(__file__).resolve().parents[1]
REFERENCE = Path(
    os.environ.get(
        "CROSSPARGEN_BOSS_REFERENCE_DIR",
        ROOT / "experiments" / "direct_boss" / "runs" / "reproduction_final_v2",
    )
)


def _reference_case(name: str) -> Path:
    case = REFERENCE / name
    required = [
        case / f"{name}.mol",
        case / "direct_boss" / "zmat_order.pdb",
        case / "direct_boss" / "ZMAT",
        case / "direct_boss" / "typeqlj.out",
        case / "direct_boss" / "sum",
        case / "direct_boss" / "out",
    ]
    if not all(path.is_file() for path in required):
        pytest.skip(
            "BOSS-generated reference output is not redistributed; set "
            "CROSSPARGEN_BOSS_REFERENCE_DIR to an authorized local fixture directory"
        )
    return case


def _parse_reference(name: str) -> tuple[Chem.Mol, dict]:
    case = _reference_case(name)
    molecule = Chem.MolFromMolFile(str(case / f"{name}.mol"), removeHs=False)
    assert molecule is not None
    direct = case / "direct_boss"
    boss_to_source, mapping = map_boss_atoms_to_molecule(
        molecule, direct / "zmat_order.pdb"
    )
    assert mapping["best_pair_distance_rmsd_angstrom"] < 1.0e-3
    parsed = parse_boss_parameters(
        molecule,
        zmat_path=direct / "ZMAT",
        typeqlj_path=direct / "typeqlj.out",
        sum_path=direct / "sum",
        out_path=direct / "out",
        boss_to_source=boss_to_source,
    )
    return molecule, parsed


def test_direct_boss_runtime_module_has_no_ligpargen_dependency() -> None:
    source = (ROOT / "crosspargen" / "boss_backend.py").read_text(encoding="utf-8")
    tree = ast.parse(source)
    imports = {
        alias.name
        for node in ast.walk(tree)
        if isinstance(node, (ast.Import, ast.ImportFrom))
        for alias in node.names
    }
    assert not any("ligpargen" in name.lower() for name in imports)


def test_boss_input_ordering_is_graph_preserving_and_hydrogen_grouped() -> None:
    molecule = Chem.AddHs(Chem.MolFromSmiles("CCCC(CC)CC"))
    reordered, audit = _boss_input_ordered_molecule(molecule)

    assert sorted(audit["boss_input_to_xpoly_atom_id"]) == list(
        range(molecule.GetNumAtoms())
    )
    assert Chem.MolToSmiles(Chem.RemoveHs(reordered)) == Chem.MolToSmiles(
        Chem.RemoveHs(molecule)
    )
    hydrogen_started = False
    for atom in reordered.GetAtoms():
        if atom.GetAtomicNum() != 1:
            assert not hydrogen_started
            continue
        hydrogen_started = True
        heavy_neighbors = [
            neighbor.GetIdx()
            for neighbor in atom.GetNeighbors()
            if neighbor.GetAtomicNum() != 1
        ]
        assert len(heavy_neighbors) == 1
        assert heavy_neighbors[0] < atom.GetIdx()


def test_boss_molfile_has_legacy_autozmat_compatible_bond_order(
    tmp_path: Path,
) -> None:
    molecule = Chem.AddHs(Chem.MolFromSmiles("CCCC(CC)CC"))
    reordered = Chem.RenumberAtoms(
        molecule, list(reversed(range(molecule.GetNumAtoms())))
    )
    path = tmp_path / "boss_input.mol"

    audit = _write_boss_molfile(reordered, path)

    lines = path.read_text(encoding="ascii").splitlines()
    atom_count = int(lines[3][0:3])
    bond_count = int(lines[3][3:6])
    bond_rows = [
        (int(row[0:3]), int(row[3:6]), row[6:])
        for row in lines[4 + atom_count : 4 + atom_count + bond_count]
    ]
    assert all(row[0] < row[1] for row in bond_rows)
    assert bond_rows == sorted(bond_rows)
    assert audit["policy"] == (
        "ascending_endpoints_then_lexicographic_bond_records"
    )
    assert audit["records_reordered"] is True


def test_boss_molfile_parses_three_digit_v2000_counts(tmp_path: Path) -> None:
    molecule = Chem.AddHs(Chem.MolFromSmiles("C" * 80))
    path = tmp_path / "c80.mol"

    audit = _write_boss_molfile(molecule, path)

    assert molecule.GetNumAtoms() == 242
    assert audit["atom_count"] == 242
    assert audit["bond_count"] == 241
    counts = path.read_text(encoding="ascii").splitlines()[3]
    assert int(counts[0:3]) == 242
    assert int(counts[3:6]) == 241


def test_toolchain_requires_explicit_root_or_bossdir(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("BOSSdir", raising=False)
    with pytest.raises(BossBackendError, match="BOSSdir is unset"):
        BossToolchain.discover()


def test_opls_defaults_and_fourier_to_rb_conversion() -> None:
    assert OPLS_DEFAULTS == {
        "nbfunc": 1,
        "combination_rule": 3,
        "generate_pairs": "yes",
        "fudge_lj": 0.5,
        "fudge_qq": 0.5,
    }
    # Synthetic coefficients exercise the conversion without redistributing a
    # force-field database record.
    assert _opls_to_rb((1.0, 2.0, 3.0, 4.0)) == pytest.approx(
        (16.736, 16.736, 58.576, -25.104, -66.944, 0.0), abs=1.0e-12
    )
    assert _opls_improper_to_periodic((0.0, 2.0, 0.0, 0.0)) == pytest.approx(
        (180.0, 4.184, 2.0), abs=1.0e-12
    )
    with pytest.raises(BossBackendError, match="pure-V2"):
        _opls_improper_to_periodic((0.1, 2.0, 0.0, 0.0))


def test_source_trace_accepts_print_rounding_but_rejects_wrong_duplicate_type() -> None:
    records = [
        {
            "boss_interaction_type": 10,
            "opls_fourier_kcal_mol": [0.0, 1.2344, 0.0, 0.0],
            "classes": ["CT", "CT", "OS", "CT"],
            "source_file": "oplsaa.par",
            "source_line": 1,
        }
    ]
    provenance = _attach_bonded_source(
        kind="proper",
        classes=("CT", "CT", "OS", "CT"),
        values=(0.0, 1.234, 0.0, 0.0),
        interaction_type=10,
        sb_records=None,
        torsion_records=records,
    )
    assert provenance["status"] == "matched"
    with pytest.raises(BossBackendError, match="Could not trace"):
        _attach_bonded_source(
            kind="proper",
            classes=("CT", "CT", "CA", "CA"),
            values=(-1.25, 0.0, 0.0, 0.0),
            interaction_type=133,
            sb_records=None,
            torsion_records=[
                {
                    "boss_interaction_type": 133,
                    "opls_fourier_kcal_mol": [0.0, 2.5, 0.0, 0.0],
                    "classes": ["CT", "CT", "CA", "CA"],
                }
            ],
        )


def test_direct_boss_rejects_nonfinite_or_excessive_cutoff(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("BOSSdir", raising=False)
    from crosspargen.boss_backend import BossBackend

    for cutoff in (0.0, -1.0, 25.1, float("inf"), float("nan")):
        with pytest.raises(ValueError, match="finite BOSS nonbonded cutoff"):
            BossBackend(nonbonded_cutoff_angstrom=cutoff)


def test_class_driven_improper_topology_matches_boss_families() -> None:
    molecule = Chem.AddHs(Chem.MolFromSmiles("CNC(C)=O.c1ccccc1"))
    classes = {}
    for atom in molecule.GetAtoms():
        if atom.GetIsAromatic() and atom.GetSymbol() == "C":
            classes[atom.GetIdx()] = "CA"
        elif atom.GetSymbol() == "N":
            classes[atom.GetIdx()] = "N"
        elif atom.GetSymbol() == "C" and any(
            neighbor.GetSymbol() == "O"
            and molecule.GetBondBetweenAtoms(atom.GetIdx(), neighbor.GetIdx()).GetBondTypeAsDouble() >= 1.5
            for neighbor in atom.GetNeighbors()
        ):
            classes[atom.GetIdx()] = "C"
        elif atom.GetSymbol() == "O":
            classes[atom.GetIdx()] = "O"
        else:
            classes[atom.GetIdx()] = "CT" if atom.GetSymbol() == "C" else "HC"
    rows = _required_boss_impropers(molecule, classes)
    assert [row["boss_interaction_type"] for row in rows].count(160) == 1
    assert [row["boss_interaction_type"] for row in rows].count(161) == 1
    assert [row["boss_interaction_type"] for row in rows].count(162) == 6


def test_pyridinium_ns_uses_reference_zero_term_not_type_161() -> None:
    molecule = Chem.AddHs(Chem.MolFromSmiles("CCCC[n+]1ccccc1"))
    classes = {}
    for atom in molecule.GetAtoms():
        if atom.GetSymbol() == "N":
            classes[atom.GetIdx()] = "NS"
        elif atom.GetSymbol() == "C" and atom.GetIsAromatic():
            classes[atom.GetIdx()] = "CM"
        else:
            classes[atom.GetIdx()] = "CT" if atom.GetSymbol() == "C" else "HC"

    rows = _required_boss_impropers(molecule, classes)

    nitrogen = next(atom for atom in molecule.GetAtoms() if atom.GetSymbol() == "N")
    assert not any(row["center"] == nitrogen.GetIdx() for row in rows)
    assert [row["boss_interaction_type"] for row in rows].count(162) == 5
    assert not any(row["boss_interaction_type"] == 161 for row in rows)


def test_saturated_three_coordinate_nitrogen_is_not_forced_planar() -> None:
    molecule = Chem.AddHs(Chem.MolFromSmiles("CN(C)C"))
    classes = {
        atom.GetIdx(): (
            "NT"
            if atom.GetSymbol() == "N"
            else "CT"
            if atom.GetSymbol() == "C"
            else "HC"
        )
        for atom in molecule.GetAtoms()
    }

    assert _required_boss_impropers(molecule, classes) == []


def test_boss_potential_problem_gate_accepts_only_improper_accounting_pattern() -> None:
    lines = [
        "For Bond Between Atoms 1 2: Expected 4 Torsion Terms, Found 5",
        "Dihedral Angle 8: Atoms 1 2 3 Are Not All Covalently Bonded",
        "2 Potential Problems Found.",
    ]
    assert _audit_boss_potential_problems(lines, 1)["accepted"] is True
    with pytest.raises(BossBackendError, match="does not exactly match"):
        _audit_boss_potential_problems(lines + ["3 Potential Problems Found."], 1)


def test_n_decane_reference_has_complete_direct_boss_coverage() -> None:
    molecule, parsed = _parse_reference("n_decane_control")
    assert molecule.GetNumAtoms() == 32
    assert parsed["coverage"]["accepted"] is True
    assert parsed["coverage"]["expected"] == {
        "bonds": 31,
        "angles": 60,
        "propers": 81,
        "impropers": 0,
        "pairs": 81,
    }
    assert parsed["production_ready"] is False
    assert parsed["charge_gate"]["source"] == "boss_zero_placeholder_not_production"
    assert {row["class"] for row in parsed["atomtypes"]} == {"CT", "HC"}
    assert [row["sigma_nm"] for row in parsed["atomtypes"] if row["class"] == "CT"]
    assert all(
        row["sigma_nm"] == pytest.approx(0.35)
        for row in parsed["atomtypes"]
        if row["class"] == "CT"
    )


def test_c80h162_gt200_reference_has_complete_direct_boss_coverage() -> None:
    molecule, parsed = _parse_reference("n_octacontane_gt200")
    assert molecule.GetNumAtoms() == 242
    assert molecule.GetNumBonds() == 241
    assert parsed["coverage"]["accepted"] is True
    assert parsed["coverage"]["expected"] == {
        "bonds": 241,
        "angles": 480,
        "propers": 711,
        "impropers": 0,
        "pairs": 711,
    }
    assert not any(parsed["coverage"]["missing"].values())


def test_resp_replacement_requires_provenance_and_charge_closure() -> None:
    case = _reference_case("n_decane_control")
    molecule = Chem.MolFromMolFile(
        str(case / "n_decane_control.mol"), removeHs=False
    )
    assert molecule is not None
    direct = case / "direct_boss"
    mapping, _ = map_boss_atoms_to_molecule(molecule, direct / "zmat_order.pdb")
    kwargs = {
        "zmat_path": direct / "ZMAT",
        "typeqlj_path": direct / "typeqlj.out",
        "sum_path": direct / "sum",
        "out_path": direct / "out",
        "boss_to_source": mapping,
    }
    charges = [0.0] * molecule.GetNumAtoms()
    with pytest.raises(BossBackendError, match="explicit charge provenance"):
        parse_boss_parameters(molecule, resp_charges=charges, **kwargs)
    with pytest.raises(BossBackendError, match="does not match target"):
        parse_boss_parameters(
            molecule,
            resp_charges=[0.01] + charges[1:],
            resp_provenance="test RESP artifact sha256=abc",
            target_charge=0,
            **kwargs,
        )
    parsed = parse_boss_parameters(
        molecule,
        resp_charges=charges,
        resp_provenance="test RESP artifact sha256=abc",
        target_charge=0,
        **kwargs,
    )
    assert parsed["production_ready"] is True
    assert parsed["charge_gate"]["placeholder_zero_charge_count"] == 0
