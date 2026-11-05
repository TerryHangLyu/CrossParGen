"""Remove pdb2gmx-generated torsions through linear nitrile centers."""

from __future__ import annotations

import hashlib
import os
import re
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Any

from .audit import write_json


POLICY_VERSION = "boss_direct_linear_nitrile_torsion_v1"
_SECTION = re.compile(r"^\s*\[\s*([A-Za-z_]+)\s*\]")


def _is_mass(value: float | None, target: float) -> bool:
    return value is not None and abs(value - target) < 0.6


def _analyze_molecule(lines: list[str], start: int, end: int) -> tuple[set[int], list[dict[str, Any]]]:
    atoms: dict[int, tuple[str, float]] = {}
    bonds: dict[int, set[int]] = defaultdict(set)
    angles: list[tuple[int, int, int, float]] = []
    dihedrals: list[tuple[int, tuple[int, int, int, int]]] = []
    section = ""
    for line_number in range(start, end):
        line = lines[line_number]
        section_match = _SECTION.match(line)
        if section_match:
            section = section_match.group(1).lower()
            continue
        fields = line.split(";", 1)[0].split()
        if not fields or fields[0].startswith("#"):
            continue
        try:
            if section == "atoms" and len(fields) >= 8:
                atoms[int(fields[0])] = (fields[4], float(fields[7]))
            elif section == "bonds" and len(fields) >= 2:
                left, right = int(fields[0]), int(fields[1])
                bonds[left].add(right)
                bonds[right].add(left)
            elif section == "angles" and len(fields) >= 5:
                angles.append(
                    (int(fields[0]), int(fields[1]), int(fields[2]), float(fields[4]))
                )
            elif section == "dihedrals" and len(fields) == 5 and int(fields[4]) == 3:
                dihedrals.append(
                    (line_number, tuple(int(value) for value in fields[:4]))
                )
        except ValueError:
            continue

    nitrile_edges: set[tuple[int, int]] = set()
    for left, center, right, equilibrium_angle in angles:
        if abs(equilibrium_angle - 180.0) > 1.0e-3:
            continue
        for carbon, nitrogen in ((left, right), (right, left)):
            if (
                _is_mass(atoms.get(center, ("", None))[1], 12.011)
                and _is_mass(atoms.get(carbon, ("", None))[1], 12.011)
                and _is_mass(atoms.get(nitrogen, ("", None))[1], 14.007)
                and bonds[center] == {carbon, nitrogen}
                and bonds[nitrogen] == {center}
            ):
                nitrile_edges.add((center, nitrogen))

    removed: set[int] = set()
    records: list[dict[str, Any]] = []
    for line_number, (a, b, c, d) in dihedrals:
        if not (b in bonds[a] and c in bonds[b] and d in bonds[c]):
            continue
        if (b, a) not in nitrile_edges and (c, d) not in nitrile_edges:
            continue
        if any(index not in atoms for index in (a, b, c, d)):
            continue
        removed.add(line_number)
        records.append(
            {
                "line": line_number + 1,
                "atoms": [a, b, c, d],
                "atom_names": [atoms[index][0] for index in (a, b, c, d)],
                "reason": "parameterless_proper_through_linear_C_C_N_nitrile",
            }
        )
    return removed, records


def suppress_boss_linear_nitrile_dihedrals(
    topology_paths: list[Path], audit_path: Path
) -> dict[str, Any]:
    """Filter only graph-verified, parameterless nitrile propers from BOSS tops.

    BOSS omits zero torsions through sp nitrile centers, but pdb2gmx can
    regenerate those undefined torsions without coefficients. All other
    interactions, including 1-4 pairs, are kept byte-for-byte.
    """

    files: list[dict[str, Any]] = []
    for path in topology_paths:
        path = Path(path)
        if not path.is_file():
            raise FileNotFoundError(f"BOSS topology is missing: {path}")
        original = path.read_bytes()
        lines = original.decode("utf-8").splitlines(keepends=True)
        starts = [
            index
            for index, line in enumerate(lines)
            if (match := _SECTION.match(line)) and match.group(1).lower() == "moleculetype"
        ]
        removed: set[int] = set()
        records: list[dict[str, Any]] = []
        for offset, start in enumerate(starts):
            end = starts[offset + 1] if offset + 1 < len(starts) else len(lines)
            molecule_removed, molecule_records = _analyze_molecule(lines, start, end)
            removed.update(molecule_removed)
            records.extend(molecule_records)
        if removed:
            updated = "".join(
                line for index, line in enumerate(lines) if index not in removed
            ).encode("utf-8")
            with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as handle:
                temporary = Path(handle.name)
                handle.write(updated)
            try:
                os.chmod(temporary, path.stat().st_mode)
                os.replace(temporary, path)
            finally:
                temporary.unlink(missing_ok=True)
        else:
            updated = original
        files.append(
            {
                "path": str(path.resolve()),
                "sha256_before": hashlib.sha256(original).hexdigest(),
                "sha256_after": hashlib.sha256(updated).hexdigest(),
                "removed_count": len(removed),
                "removed": records,
            }
        )
    audit = {
        "policy_version": POLICY_VERSION,
        "accepted": True,
        "removed_count": sum(row["removed_count"] for row in files),
        "files": files,
    }
    write_json(audit_path, audit)
    return audit
