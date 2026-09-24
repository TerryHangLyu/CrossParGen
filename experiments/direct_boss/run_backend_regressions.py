#!/usr/bin/env python3
"""Reproducible chemical-domain regressions for CrossParGen's direct BOSS backend."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Geometry import Point3D

from crosspargen.boss_backend import BossBackend


CASES = {
    "n_decane": "CCCCCCCCCC",
    "gt200_n_octacontane": "C" * 80,
    "aromatic_ethylbenzene": "CCc1ccccc1",
    "ether_alcohol_2_methoxyethanol": "COCCO",
    "carbonate_dimethyl_carbonate": "COC(=O)OC",
    "amide_n_methylacetamide": "CNC(C)=O",
    "urea_tetramethylurea": "CN(C)C(=O)N(C)C",
    "urethane_methyl_n_methylcarbamate": "COC(=O)NC",
    "pvp_h_capped_trimer": "C(N1C(=O)CCC1)CC(N1C(=O)CCC1)CC(C)N1C(=O)CCC1",
    "charged_n_butylpyridinium": "CCCC[n+]1ccccc1",
    "improper_benzene": "c1ccccc1",
}

EXPECTED = {
    "n_decane": {"coverage_accepted": True},
    "gt200_n_octacontane": {"coverage_accepted": True},
    "aromatic_ethylbenzene": {
        "coverage_accepted": False,
        "error_contains": "Could not trace BOSS proper parameter",
    },
    "ether_alcohol_2_methoxyethanol": {"coverage_accepted": True},
    "carbonate_dimethyl_carbonate": {
        "coverage_accepted": False,
        "error_contains": "blocking missing/estimate/error findings",
    },
    "amide_n_methylacetamide": {"coverage_accepted": True},
    "urea_tetramethylurea": {"coverage_accepted": True},
    "urethane_methyl_n_methylcarbamate": {"coverage_accepted": True},
    "pvp_h_capped_trimer": {"coverage_accepted": True},
    "charged_n_butylpyridinium": {
        "coverage_accepted": False,
        "error_contains": "blocking missing/estimate/error findings",
    },
    "improper_benzene": {"coverage_accepted": True},
}


def molecule_from_smiles(smiles: str) -> Chem.Mol:
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(f"RDKit rejected SMILES: {smiles}")
    if smiles == "C" * 80:
        conformer = Chem.Conformer(molecule.GetNumAtoms())
        for index in range(molecule.GetNumAtoms()):
            conformer.SetAtomPosition(
                index, Point3D(1.27 * index, 0.45 * (index % 2), 0.0)
            )
        molecule.AddConformer(conformer)
        return Chem.AddHs(molecule, addCoords=True)
    molecule = Chem.AddHs(molecule)
    status = AllChem.EmbedMolecule(molecule, randomSeed=20260916)
    if status != 0:
        raise RuntimeError(f"RDKit embedding failed for {smiles}")
    if AllChem.UFFHasAllMoleculeParams(molecule):
        AllChem.UFFOptimizeMolecule(molecule, maxIters=1000)
    return molecule


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--bossdir", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cutoff-angstrom", type=float, default=12.0)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    backend = BossBackend(
        args.bossdir, nonbonded_cutoff_angstrom=args.cutoff_angstrom
    )
    rows = []
    for name, smiles in CASES.items():
        case_dir = args.out / name
        try:
            molecule = molecule_from_smiles(smiles)
            Chem.MolToMolFile(molecule, str(case_dir.with_suffix(".input.mol")))
            result = backend.parameterize(
                molecule,
                case_dir,
                target_charge=Chem.GetFormalCharge(molecule),
            )
            rows.append(
                {
                    "name": name,
                    "smiles": smiles,
                    "atom_count": molecule.GetNumAtoms(),
                    "formal_charge": Chem.GetFormalCharge(molecule),
                    "execution_success": True,
                    "coverage_accepted": result["coverage"]["accepted"],
                    "production_ready": result["production_ready"],
                    "counts": result["coverage"]["observed"],
                    "manifest": str(case_dir / "parameterization_manifest.json"),
                }
            )
        except Exception as exc:  # Preserve every failed domain as evidence.
            rows.append(
                {
                    "name": name,
                    "smiles": smiles,
                    "execution_success": False,
                    "coverage_accepted": False,
                    "production_ready": False,
                    "error": f"{type(exc).__name__}: {exc}",
                }
            )
        expected = EXPECTED[name]
        row = rows[-1]
        row["expected_coverage_accepted"] = expected["coverage_accepted"]
        row["behavior_matches_expectation"] = (
            row["coverage_accepted"] == expected["coverage_accepted"]
            and (
                "error_contains" not in expected
                or expected["error_contains"] in row.get("error", "")
            )
        )
        print(json.dumps(row, sort_keys=True), flush=True)
    summary = {
        "backend": "boss-direct",
        "bossdir": str(Path(args.bossdir).resolve()),
        "nonbonded_cutoff_angstrom": args.cutoff_angstrom,
        "runtime_ligpargen_dependency": False,
        "case_count": len(rows),
        "execution_success_count": sum(row["execution_success"] for row in rows),
        "coverage_success_count": sum(row["coverage_accepted"] for row in rows),
        "all_coverage_accepted": all(row["coverage_accepted"] for row in rows),
        "behavior_matches_expectation": all(
            row["behavior_matches_expectation"] for row in rows
        ),
        "unexpected_case_count": sum(
            not row["behavior_matches_expectation"] for row in rows
        ),
        "cases": rows,
    }
    (args.out / "regression_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return 0 if summary["behavior_matches_expectation"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
