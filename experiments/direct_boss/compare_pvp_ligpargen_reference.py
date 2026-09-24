#!/usr/bin/env python3
"""Compare direct-BOSS PVP parameters with the frozen LigParGen+BOSS51 reference."""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path
from typing import Any, Iterable


REFERENCE_FILENAMES = {
    "atoms": "PVP_trimer_BOSS51_atomtypes.csv",
    "bonds": "PVP_trimer_BOSS51_bonds.csv",
    "angles": "PVP_trimer_BOSS51_angles.csv",
    "propers": "PVP_trimer_BOSS51_propers.csv",
    "impropers": "PVP_trimer_BOSS51_impropers.csv",
}


def _rounded(value: float) -> float:
    return round(float(value), 6)


def _canonical_chain(classes: Iterable[str]) -> tuple[str, ...]:
    forward = tuple(classes)
    reverse = tuple(reversed(forward))
    return min(forward, reverse)


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _reference_counters(reference_dir: Path) -> dict[str, Counter[tuple[Any, ...]]]:
    rows = {
        key: _read_csv(reference_dir / filename)
        for key, filename in REFERENCE_FILENAMES.items()
    }
    return {
        "atoms": Counter(
            (
                row["element"],
                row["boss_atom_class"],
                _rounded(float(row["sigma_angstrom"])),
                _rounded(float(row["epsilon_kcal_mol"])),
            )
            for row in rows["atoms"]
        ),
        "bonds": Counter(
            (
                _canonical_chain(row["atom_types_classes"].split("-")),
                _rounded(float(row["r0_angstrom"])),
                _rounded(float(row["k_kcal_mol_a2"])),
            )
            for row in rows["bonds"]
        ),
        "angles": Counter(
            (
                _canonical_chain(row["atom_types_classes"].split("-")),
                _rounded(float(row["theta0_deg"])),
                _rounded(float(row["k_kcal_mol_rad2"])),
            )
            for row in rows["angles"]
        ),
        "propers": Counter(
            (
                _canonical_chain(row["atom_types_classes"].split("-")),
                int(row["boss_interaction_type"]),
                *(
                    _rounded(float(row[f"v{i}_kcal_mol"]))
                    for i in range(1, 5)
                ),
            )
            for row in rows["propers"]
        ),
        "impropers": Counter(
            (
                row["atom_types_classes"].split("-")[1],
                tuple(sorted(
                    row["atom_types_classes"].split("-")[0:1]
                    + row["atom_types_classes"].split("-")[2:]
                )),
                int(row["boss_interaction_type"]),
                *(
                    _rounded(float(row[f"v{i}_kcal_mol"]))
                    for i in range(1, 5)
                ),
            )
            for row in rows["impropers"]
        ),
    }


def _direct_counters(parameters_path: Path) -> dict[str, Counter[tuple[Any, ...]]]:
    data = json.loads(parameters_path.read_text(encoding="utf-8"))
    atoms = data["atoms"]
    type_by_name = {row["type"]: row for row in data["atomtypes"]}

    def classes(indices: Iterable[int]) -> list[str]:
        return [atoms[index]["class"] for index in indices]

    return {
        "atoms": Counter(
            (
                atom["element"],
                atom["class"],
                _rounded(type_by_name[atom["type"]]["sigma_nm"] * 10.0),
                _rounded(type_by_name[atom["type"]]["epsilon_kj_mol"] / 4.184),
            )
            for atom in atoms
        ),
        "bonds": Counter(
            (
                _canonical_chain(classes(row["atoms"])),
                _rounded(row["boss_values"][0]),
                _rounded(row["boss_values"][1]),
            )
            for row in data["bond_terms"]
        ),
        "angles": Counter(
            (
                _canonical_chain(classes(row["atoms"])),
                _rounded(row["boss_values"][0]),
                _rounded(row["boss_values"][1]),
            )
            for row in data["angles"]
        ),
        "propers": Counter(
            (
                _canonical_chain(classes(row["atoms"])),
                int(row["boss_interaction_type"]),
                *(_rounded(value) for value in row["opls_fourier_kcal_mol"]),
            )
            for row in data["propers"]
        ),
        "impropers": Counter(
            (
                atoms[row["center"]]["class"],
                tuple(sorted(
                    atoms[index]["class"]
                    for index in row["atoms"]
                    if index != row["center"]
                )),
                int(row["boss_interaction_type"]),
                *(_rounded(value) for value in row["opls_fourier_kcal_mol"]),
            )
            for row in data["impropers"]
        ),
    }


def compare(reference_dir: Path, parameters_path: Path) -> dict[str, Any]:
    reference = _reference_counters(reference_dir)
    direct = _direct_counters(parameters_path)
    sections: dict[str, Any] = {}
    for name in REFERENCE_FILENAMES:
        missing = reference[name] - direct[name]
        extra = direct[name] - reference[name]
        sections[name] = {
            "accepted": not missing and not extra,
            "reference_count": sum(reference[name].values()),
            "direct_count": sum(direct[name].values()),
            "missing_from_direct": [repr(item) for item in missing.elements()],
            "extra_in_direct": [repr(item) for item in extra.elements()],
        }
    return {
        "accepted": all(row["accepted"] for row in sections.values()),
        "comparison_basis": (
            "Parameter multisets by BOSS atom class and numeric value; molecule-local "
            "type IDs, atom names, and reversible interaction ordering are ignored."
        ),
        "reference_dir": str(reference_dir.resolve()),
        "direct_parameters": str(parameters_path.resolve()),
        "sections": sections,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference-dir", type=Path, required=True)
    parser.add_argument("--direct-parameters", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    audit = compare(args.reference_dir, args.direct_parameters)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"accepted": audit["accepted"], "audit": str(args.out)}))
    return 0 if audit["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
