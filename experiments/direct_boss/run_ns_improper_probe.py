#!/usr/bin/env python3
"""Validate BOSS improper handling for pyridinium NS and nitrogen controls."""

from __future__ import annotations

import json
import os
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem

from crosspargen.boss_backend import BossBackend


CASES = {
    "n_butylpyridinium": "CCCC[n+]1ccccc1",
    "trimethylamine": "CN(C)C",
    "tetramethylammonium": "C[N+](C)(C)C",
    "n_methylacetamide": "CNC(C)=O",
}

EXPECTED = {
    "n_butylpyridinium": {
        "success": False,
        "error_contains": "blocking missing/estimate/error findings",
        "error_excludes": "No audited BOSS improper",
    },
    "trimethylamine": {"success": True},
    "tetramethylammonium": {"success": True},
    "n_methylacetamide": {"success": True},
}


def make_molecule(smiles: str) -> Chem.Mol:
    molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if AllChem.EmbedMolecule(molecule, randomSeed=20260916) != 0:
        raise RuntimeError(f"RDKit embedding failed for {smiles}")
    if AllChem.UFFHasAllMoleculeParams(molecule):
        AllChem.UFFOptimizeMolecule(molecule, maxIters=1000)
    return molecule


def read_inactive_impropers(case_dir: Path) -> list[dict[str, object]]:
    path = case_dir / "improper_topology_audit.json"
    if not path.exists():
        return []
    return json.loads(path.read_text(encoding="utf-8")).get(
        "inactive_impropers", []
    )


def main() -> int:
    root = Path(__file__).resolve().parent / "ns_improper_validation_20260916"
    root.mkdir(parents=True, exist_ok=True)
    boss_root = os.environ.get("BOSSdir")
    if not boss_root:
        raise RuntimeError("Set BOSSdir to the local BOSS 5.1 installation")
    backend = BossBackend(boss_root)
    summary = []
    for name, smiles in CASES.items():
        molecule = make_molecule(smiles)
        case_dir = root / f"direct_{name}"
        try:
            result = backend.parameterize(
                molecule,
                case_dir,
                target_charge=Chem.GetFormalCharge(molecule),
            )
            ns_atoms = [
                atom.GetIdx()
                for atom in molecule.GetAtoms()
                if atom.GetSymbol() == "N"
            ]
            summary.append(
                {
                    "name": name,
                    "smiles": smiles,
                    "success": True,
                    "coverage": result["coverage"],
                    "nitrogen_atoms": ns_atoms,
                    "inactive_impropers": read_inactive_impropers(case_dir),
                    "nitrogen_propers": [
                        {
                            "atoms": list(row["atoms"]),
                            "boss_interaction_type": row["boss_interaction_type"],
                            "opls_fourier_kcal_mol": list(
                                row["opls_fourier_kcal_mol"]
                            ),
                        }
                        for row in result["propers"]
                        if any(atom in row["atoms"] for atom in ns_atoms)
                    ],
                    "impropers": result["impropers"],
                }
            )
        except Exception as exc:
            summary.append(
                {
                    "name": name,
                    "smiles": smiles,
                    "success": False,
                    "error": f"{type(exc).__name__}: {exc}",
                    "inactive_impropers": read_inactive_impropers(case_dir),
                }
            )
    expectations_met = True
    for row in summary:
        expected = EXPECTED[row["name"]]
        matches = row["success"] == expected["success"]
        error = row.get("error", "")
        if "error_contains" in expected:
            matches = matches and expected["error_contains"] in error
        if "error_excludes" in expected:
            matches = matches and expected["error_excludes"] not in error
        row["expected"] = expected
        row["expectation_met"] = matches
        expectations_met = expectations_met and matches
    output = {
        "policy": "NS improper validation probe",
        "improper_policy_validated": expectations_met,
        "cases": summary,
    }
    (root / "ns_improper_probe_summary.json").write_text(
        json.dumps(output, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(output, indent=2, sort_keys=True))
    return 0 if expectations_met else 2


if __name__ == "__main__":
    raise SystemExit(main())
