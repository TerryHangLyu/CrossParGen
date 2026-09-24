from __future__ import annotations

from pathlib import Path

import numpy as np

from crosspargen.gromacs_qm_torsion_fit import (
    _add_rb_coefficients,
    _circular_delta_degrees,
    _grompp_warning_gate,
    _is_hoco_14_pair,
    _molecule_and_equivalence,
    _parse_em_convergence,
    _profile_metrics,
    _propers,
    _read_typed_atoms,
    _read_single_gro_coordinates,
    _write_gro_frames,
    _write_restrained_topology,
    canonical_types,
    canonical_central_bond,
    parse_bonded_rows,
    resolve_bonded,
    write_endpoint_topology,
)


def test_typed_atom_reader_normalizes_element_only_table(tmp_path: Path) -> None:
    source = tmp_path / "typed.csv"
    source.write_text(
        "atom_index_zero_based,element,active_type,gromacs_bonded_class\n"
        "0,C,opls_135,CT\n"
        "1,N,xpoly_clp_pyn,XPYN\n",
        encoding="utf-8",
    )
    rows = _read_typed_atoms(source)
    assert rows[0]["atom_name"] == "C1"
    assert rows[0]["atomic_number"] == "6"
    assert rows[1]["atom_name"] == "N2"
    assert rows[1]["atomic_number"] == "7"


def test_endpoint_smiles_order_and_equivalence() -> None:
    elements = [
        "C", "C", "C", "N", "C", "N", "C", "C", "O", "O", "C", "C", "C",
        *(["H"] * 17),
    ]
    molecule, groups = _molecule_and_equivalence(
        "CC(C)n1c[n+](CC(O)OC)cc1", elements
    )
    assert molecule.GetNumAtoms() == 30
    assert any(len(group) == 3 for group in groups)


def test_bonded_resolution_prefers_specific_last_row(tmp_path: Path) -> None:
    source = tmp_path / "ffbonded.itp"
    source.write_text(
        """[ bondtypes ]
X CT 1 0.15 100.0
CO CT 1 0.16 200.0
CO CT 1 0.17 300.0
[ angletypes ]
X CT X 1 109.5 250.0
""",
        encoding="utf-8",
    )
    rows = parse_bonded_rows(source)
    selected, matches = resolve_bonded(("CT", "CO"), rows["bondtypes"])
    assert selected is not None
    assert selected.parameters == (0.17, 300.0)
    assert len(matches) == 3


def test_profile_metrics_remove_additive_offset() -> None:
    qm = np.asarray([0.0, 1.0, 4.0])
    mm = np.asarray([8.0, 9.0, 12.0])
    metrics = _profile_metrics(qm, mm)
    assert metrics["r_squared"] == 1.0
    assert metrics["rmse_kj_mol"] == 0.0
    assert canonical_types(("A", "B", "C")) == ("A", "B", "C")


def test_restrained_topology_is_inserted_before_system(tmp_path: Path) -> None:
    source = tmp_path / "base.top"
    output = tmp_path / "nested" / "restrained.top"
    output.parent.mkdir()
    source.write_text(
        '#include "ff/forcefield.itp"\n[ moleculetype ]\nX 3\n[ system ]\ntest\n',
        encoding="utf-8",
    )
    _write_restrained_topology(
        source=source, output=output, quartet_zero_based=(0, 1, 2, 3),
        target_degrees=-60.0, force_constant=5000.0,
    )
    text = output.read_text(encoding="utf-8")
    assert text.index("[ dihedral_restraints ]") < text.index("[ system ]")
    assert "1     2     3     4 1 -60.0000000000 0.0 5000" in text
    assert '#include "../ff/forcefield.itp"' in text


def test_gro_roundtrip_and_periodic_angle_delta(tmp_path: Path) -> None:
    gro = tmp_path / "one.gro"
    coordinates = np.asarray([
        [0.0, 0.0, 0.0], [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0], [2.0, 1.0, 1.0],
    ])
    _write_gro_frames(gro, [(["C"] * 4, coordinates)], ["C1", "C2", "C3", "C4"])
    names, observed = _read_single_gro_coordinates(gro)
    assert names == ["C1", "C2", "C3", "C4"]
    assert np.allclose(
        observed - np.mean(observed, axis=0),
        coordinates - np.mean(coordinates, axis=0),
        atol=0.011,
    )
    assert _circular_delta_degrees(-179.0, 179.0) == 2.0


def test_em_convergence_log_is_a_hard_gate(tmp_path: Path) -> None:
    log = tmp_path / "em.log"
    log.write_text(
        "Steepest Descents converged to Fmax < 5 in 100 steps\n"
        "Maximum force     =  4.9000000e+00 on atom 2\n",
        encoding="utf-8",
    )
    audit = _parse_em_convergence(log, expected_emtol=5.0)
    assert audit["accepted"]
    log.write_text("Maximum force = 5.1 on atom 2\n", encoding="utf-8")
    assert not _parse_em_convergence(log, expected_emtol=5.0)["accepted"]


def test_only_the_known_bfgs_efficiency_warning_can_be_allowed() -> None:
    command = {
        "stdout_tail": "",
        "stderr_tail": (
            "WARNING 1 [file em.mdp]:\n"
            "  For efficient BFGS minimization, use switch/shift/pme instead of cut-off.\n"
        ),
    }
    assert _grompp_warning_gate(command, allow_bfgs_cutoff=True)["accepted"]
    assert not _grompp_warning_gate(command, allow_bfgs_cutoff=False)["accepted"]
    command["stderr_tail"] += "WARNING 2 [file topol.top]:\n  unrelated\n"
    assert not _grompp_warning_gate(command, allow_bfgs_cutoff=True)["accepted"]


def test_rb_correction_is_added_with_damping() -> None:
    key = ("A", "B", "C", "D")
    updated = _add_rb_coefficients(
        {key: (1.0, 2.0, 3.0, 4.0, 5.0, 0.0)},
        {key: (2.0, -2.0, 4.0, -4.0, 6.0, 0.0)},
        damping=0.5,
    )
    assert updated[key] == (2.0, 1.0, 5.0, 2.0, 8.0, 0.0)


def test_hoco_pair_filter_matches_the_production_local_graph_rule() -> None:
    from rdkit import Chem

    molecule = Chem.AddHs(Chem.MolFromSmiles("COC(O)C"))
    classes = ["CT"] * molecule.GetNumAtoms()
    classes[1] = "OS"
    classes[2] = "CO"
    classes[3] = "OH"
    hydroxyl_h = next(
        neighbor.GetIdx()
        for neighbor in molecule.GetAtomWithIdx(3).GetNeighbors()
        if neighbor.GetSymbol() == "H"
    )
    classes[hydroxyl_h] = "HO"
    assert _is_hoco_14_pair(molecule, classes, hydroxyl_h, 1)
    assert not _is_hoco_14_pair(molecule, classes, hydroxyl_h, 0)


def test_central_bond_group_ignores_outer_atom_classes() -> None:
    assert canonical_central_bond(("XICR", "XINA", "CT", "CO")) == ("CT", "XINA")
    assert canonical_central_bond(("HC", "CT", "XINA", "XICW")) == ("CT", "XINA")


def test_occurrence_override_and_standard_hoco_pair_can_be_retained(tmp_path: Path) -> None:
    from rdkit import Chem

    molecule = Chem.AddHs(Chem.MolFromSmiles("COC(O)C"))
    elements = [atom.GetSymbol() for atom in molecule.GetAtoms()]
    classes = ["CT", "OS", "CO", "OH", "CT", *("HC" for _ in elements[5:])]
    hydroxyl_h = next(
        atom.GetIdx() for atom in molecule.GetAtoms()
        if atom.GetSymbol() == "H" and atom.GetNeighbors()[0].GetIdx() == 3
    )
    classes[hydroxyl_h] = "HO"
    typed = [
        {
            "gromacs_bonded_class": classes[index], "active_type": f"T{index}",
            "atom_name": f"A{index}", "atomic_number": str(atom.GetAtomicNum()),
        }
        for index, atom in enumerate(molecule.GetAtoms())
    ]
    forcefield = tmp_path / "forcefield.itp"
    forcefield.write_text("[ atomtypes ]\n", encoding="utf-8")
    ffbonded = tmp_path / "ffbonded.itp"
    ffbonded.write_text(
        "[ bondtypes ]\nX X 1 0.1 100\n"
        "[ angletypes ]\nX X X 1 109.5 100\n"
        "[ dihedraltypes ]\nX X X X 3 0 0 0 0 0 0\n",
        encoding="utf-8",
    )
    target = next(quartet for quartet in _propers(molecule) if set(quartet[1:3]) == {2, 3})
    key = min(target, tuple(reversed(target)))
    audit = write_endpoint_topology(
        output=tmp_path / "probe.top", forcefield_itp=forcefield,
        ffbonded=ffbonded, molecule=molecule, typed_rows=typed,
        charges=[0.0] * len(typed), target_classes=[], zero_classes=[],
        fitted_coefficients=None, angle_override_class=("ZZ", "ZZ", "ZZ"),
        angle_override_theta_deg=109.5, angle_override_k_kj_mol_rad2=100.0,
        proper_occurrence_overrides={key: (1.0, 2.0, 3.0, 4.0, 0.0, 0.0)},
        filter_hoco_14_pairs=False,
    )
    assert audit["accepted"]
    assert any(row["status"] == "audited_occurrence_override" for row in audit["records"]["propers"])
    assert any(
        row["status"] == "included" and set(row["classes"]) == {"HO", "OS"}
        for row in audit["records"]["pairs"]
    )


def test_effective_periodic_override_covers_other_center_occurrences(tmp_path: Path) -> None:
    from rdkit import Chem

    molecule = Chem.AddHs(Chem.MolFromSmiles("CC(O)C"))
    classes = ["CT", "CO", "OH", "CT", *("HC" for _ in range(8))]
    hydroxyl_h = next(
        atom.GetIdx() for atom in molecule.GetAtoms()
        if atom.GetSymbol() == "H" and atom.GetNeighbors()[0].GetIdx() == 2
    )
    classes[hydroxyl_h] = "HO"
    typed = [
        {
            "gromacs_bonded_class": classes[index], "active_type": f"T{index}",
            "atom_name": f"A{index}", "atomic_number": str(atom.GetAtomicNum()),
        }
        for index, atom in enumerate(molecule.GetAtoms())
    ]
    forcefield = tmp_path / "forcefield.itp"
    forcefield.write_text("[ atomtypes ]\n", encoding="utf-8")
    ffbonded = tmp_path / "ffbonded.itp"
    ffbonded.write_text(
        "[ bondtypes ]\nX X 1 0.1 100\n"
        "[ angletypes ]\nX X X 1 109.5 100\n"
        "[ dihedraltypes ]\nX X X X 3 0 0 0 0 0 0\n",
        encoding="utf-8",
    )
    reference = next(
        quartet for quartet in _propers(molecule)
        if quartet[1:3] == (1, 2) and quartet[3] == hydroxyl_h
    )
    key = min(reference, tuple(reversed(reference)))
    output = tmp_path / "effective.top"
    audit = write_endpoint_topology(
        output=output, forcefield_itp=forcefield, ffbonded=ffbonded,
        molecule=molecule, typed_rows=typed, charges=[0.0] * len(typed),
        target_classes=[tuple(classes[index] for index in reference)],
        zero_classes=[("HC", "CO", "OH", "HO")],
        fitted_coefficients=None, angle_override_class=("ZZ", "ZZ", "ZZ"),
        angle_override_theta_deg=109.5, angle_override_k_kj_mol_rad2=100.0,
        periodic_occurrence_overrides={
            key: ((25.0, 4.0, 1), (80.0, 2.0, 2))
        },
        omit_zero_target_propers=True,
    )
    assert audit["accepted"]
    text = output.read_text(encoding="utf-8")
    assert " 9 25 4 1" in text
    assert " 9 80 2 2" in text
    assert any(
        row["status"] == "covered_by_effective_central_bond_model_no_direct_term"
        for row in audit["records"]["propers"]
    )
