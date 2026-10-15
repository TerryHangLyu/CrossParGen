"""Direct BOSS 5.1 current-academic-OPLS parameterization backend.

The production path in this module uses only programs and databases shipped in
a user-provided BOSS installation.  It deliberately does not import or execute
LigParGen.  Charges emitted by ``typeQLJ`` are placeholders; CrossParGen RESP charges
must be attached with explicit provenance before a result is production ready.
"""

from __future__ import annotations

import csv
import hashlib
import importlib.metadata
import json
import math
import os
import re
import shutil
import subprocess
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Iterable, Sequence

import networkx as nx
import numpy as np
from rdkit import Chem


OPLS_DEFAULTS = {
    "nbfunc": 1,
    "combination_rule": 3,
    "generate_pairs": "yes",
    "fudge_lj": 0.5,
    "fudge_qq": 0.5,
}

_ATOM_LINE = re.compile(
    r"^\s*(\d+)\s+(\S+)\s+(-?\d+)\s+(-?\d+)\s+(\d+)\s+"
    r"([-+0-9.Ee]+)\s+(\d+)\s+([-+0-9.Ee]+)\s+(\d+)\s+([-+0-9.Ee]+)"
)
_TYPEQLJ_ROW = re.compile(
    r"^\s*(\d+)\s+(\S+)\s+([-+0-9.Ee]+)\s+([-+0-9.Ee]+)\s+"
    r"([-+0-9.Ee]+)\s*$"
)
_BOSS_NONBONDED_ROW = re.compile(
    r"^\s*(?:(\S+)\s+)?(\d+)\s+([-+0-9.Ee]+)\s+([-+0-9.Ee]+)\s+"
    r"([-+0-9.Ee]+)\s+([-+0-9.Ee]+)\s+All Solutes\s*$"
)
_BLOCKING_OUTPUT = re.compile(
    r"No Synonym Found|Using Estimate|Missing\b|NBAT Array Overflow|"
    r"\b(?:unknown|unassigned|failed|fatal|error)\b",
    re.IGNORECASE,
)
_SEARCH_OUTPUT = re.compile(
    r"\b(?:CHECK|warning|missing|unknown|unassigned|failed|default|generic|"
    r"fallback|synonym|not found|too many|maximum|limit|overflow|estimate|"
    r"potential problems|covalently bonded|torsion terms)\b",
    re.IGNORECASE,
)
_EXACT_MATCH_OUTPUT = re.compile(r"There are\s+(\d+)\s+exact matches", re.IGNORECASE)
_MISSING_BOND_SYNONYM = re.compile(
    r"Missing Bond Stretch Parameters\s*-\s*Seeking Synonym for:\s*([^*]+?)\s*\*",
    re.IGNORECASE,
)
_MISSING_ANGLE_SYNONYM = re.compile(
    r"Missing Angle Bend Parameters\s*-\s*Type:\s*(\S+)\s+Seeking Synonym",
    re.IGNORECASE,
)
_USING_SYNONYM = re.compile(r"Using Synonym:\s*(\S+)", re.IGNORECASE)
_TORSION_USING_SYNONYM = re.compile(
    r"^\s*For\s+(.+?)\s+Using\s+(.+?)\s+Type:\s*(\d+)\s*$",
    re.IGNORECASE,
)
_BOSS_IMPROPER_RECORD = re.compile(
    r"^\s*(\d+)\s+([-+0-9.]+)\s+([-+0-9.]+)\s+([-+0-9.]+)\s+"
    r"([-+0-9.]+)\s+(.+?)\s+improper torsion\b",
    re.IGNORECASE,
)
_BOSS_TORSION_RECORD = re.compile(
    r"^\s*(\d+)\s+([-+0-9.]+)\s+([-+0-9.]+)\s+([-+0-9.]+)\s+"
    r"([-+0-9.]+)\s+(.{11})(?:\s+(.*))?$"
)


class BossBackendError(RuntimeError):
    """Raised when BOSS cannot produce a strictly accepted parameter set."""


@dataclass(frozen=True)
class BossToolchain:
    root: Path
    boss: Path
    autozmat: Path
    typeqlj: Path
    oplsaa_par: Path
    oplsaa_sb: Path
    oplmpar: Path
    readme: Path
    version: str

    @classmethod
    def discover(cls, root: str | Path | None = None) -> "BossToolchain":
        raw_root = str(root) if root is not None else os.environ.get("BOSSdir")
        if not raw_root:
            raise BossBackendError(
                "BOSSdir is unset. Set BOSSdir to a legal local BOSS 5.1 installation."
            )
        candidate = Path(raw_root).expanduser()
        candidate = candidate.resolve()
        paths = {
            "boss": candidate / "BOSS",
            "autozmat": candidate / "autozmat",
            "typeqlj": candidate / "miscexec/typeQLJ",
            "oplsaa_par": candidate / "oplsaa.par",
            "oplsaa_sb": candidate / "oplsaa.sb",
            "oplmpar": candidate / "scripts/OPLMpar",
            "readme": candidate / "00README.txt",
        }
        missing = [name for name, path in paths.items() if not path.is_file()]
        non_executable = [
            name
            for name in ("boss", "autozmat", "typeqlj")
            if paths[name].is_file() and not os.access(paths[name], os.X_OK)
        ]
        if missing or non_executable:
            details = []
            if missing:
                details.append("missing=" + ",".join(missing))
            if non_executable:
                details.append("not_executable=" + ",".join(non_executable))
            raise BossBackendError(
                f"Incomplete BOSS toolchain at {candidate}: {'; '.join(details)}"
            )
        readme_text = paths["readme"].read_text(encoding="utf-8", errors="replace")
        version_match = re.search(r"Version\s+(5\.1)\b", readme_text, re.IGNORECASE)
        version = version_match.group(1) if version_match else "not-established"
        if version != "5.1":
            raise BossBackendError(
                f"BOSS 5.1 is required; local README reports {version!r}."
            )
        return cls(root=candidate, version=version, **paths)

    def capability_report(self) -> dict[str, Any]:
        components = {
            "BOSS executable": self.boss,
            "autozmat": self.autozmat,
            "typeQLJ": self.typeqlj,
            "oplsaa.par": self.oplsaa_par,
            "oplsaa.sb": self.oplsaa_sb,
            "OPLMpar": self.oplmpar,
        }
        return {
            "accepted": True,
            "backend": "boss-direct",
            "toolchain": "BOSS 5.1 installation toolchain",
            "root": str(self.root),
            "version": self.version,
            "components": {
                name: {
                    "path": str(path),
                    "exists": path.is_file(),
                    "executable": os.access(path, os.X_OK)
                    if name in {"BOSS executable", "autozmat", "typeQLJ"}
                    else None,
                    "sha256": _sha256(path),
                }
                for name, path in components.items()
            },
        }


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _xpoly_provenance() -> dict[str, Any]:
    try:
        version = importlib.metadata.version("crosspargen")
    except importlib.metadata.PackageNotFoundError:
        version = "source-tree-not-installed"
    source = Path(__file__).resolve()
    return {
        "version": version,
        "boss_backend_source": str(source),
        "boss_backend_source_sha256": _sha256(source),
    }


def _resp_provenance_record(value: str | None) -> dict[str, Any]:
    record: dict[str, Any] = {"declared_source": value}
    if value:
        try:
            candidate = Path(value).expanduser()
            if candidate.is_file():
                candidate = candidate.resolve()
                record.update({"artifact": str(candidate), "sha256": _sha256(candidate)})
        except OSError:
            # A descriptive provenance string is valid even when it is not a path.
            pass
    return record


def _boss_input_ordered_molecule(
    molecule: Chem.Mol,
) -> tuple[Chem.Mol, dict[str, Any]]:
    """Use canonical heavy-atom traversal and heavy-grouped H atoms for autozmat."""

    heavy_source_ids = [
        atom.GetIdx() for atom in molecule.GetAtoms() if atom.GetAtomicNum() != 1
    ]
    heavy = Chem.RemoveHs(molecule)
    canonical_smiles = Chem.MolToSmiles(heavy, canonical=True)
    canonical = Chem.MolFromSmiles(canonical_smiles)
    if canonical is None:
        raise BossBackendError("Could not reconstruct canonical BOSS input ordering")
    heavy_match = heavy.GetSubstructMatch(canonical, useChirality=True)
    if len(heavy_match) != len(heavy_source_ids):
        raise BossBackendError(
            "Canonical BOSS input ordering does not cover every heavy atom"
        )
    ordered_heavy_source_ids = [heavy_source_ids[index] for index in heavy_match]
    ordered_hydrogen_source_ids: list[int] = []
    for source_id in ordered_heavy_source_ids:
        ordered_hydrogen_source_ids.extend(
            sorted(
                neighbor.GetIdx()
                for neighbor in molecule.GetAtomWithIdx(source_id).GetNeighbors()
                if neighbor.GetAtomicNum() == 1
            )
        )
    order = ordered_heavy_source_ids + ordered_hydrogen_source_ids
    if len(order) != molecule.GetNumAtoms() or len(set(order)) != len(order):
        raise BossBackendError("Canonical BOSS input atom ordering is incomplete")
    return Chem.RenumberAtoms(molecule, order), {
        "method": "canonical_smiles_heavy_first_then_parent_grouped_hydrogens",
        "canonical_heavy_smiles": canonical_smiles,
        "boss_input_to_xpoly_atom_id": order,
        "reordered": order != list(range(molecule.GetNumAtoms())),
    }


def _write_boss_molfile(molecule: Chem.Mol, path: Path) -> dict[str, Any]:
    """Write V2000 with monotonically ordered bond records for legacy autozmat."""

    block = Chem.MolToMolBlock(molecule, kekulize=True, forceV3000=False)
    lines = block.splitlines()
    if len(lines) < 5 or "V2000" not in lines[3]:
        raise BossBackendError("BOSS autozmat input must be an MDL V2000 molfile")
    # V2000 uses adjacent fixed-width fields.  Whitespace splitting breaks as
    # soon as both atom and bond counts have three digits (for example
    # ``242241`` for C80H162).
    atom_count = int(lines[3][0:3])
    bond_count = int(lines[3][3:6])
    bond_start = 4 + atom_count
    bond_end = bond_start + bond_count
    if bond_end > len(lines):
        raise BossBackendError("RDKit emitted a truncated V2000 bond table")
    original: list[tuple[int, int, str]] = []
    normalized: list[tuple[int, int, str]] = []
    for raw in lines[bond_start:bond_end]:
        if len(raw) < 9:
            raise BossBackendError(f"Malformed V2000 bond record: {raw!r}")
        left = int(raw[0:3])
        right = int(raw[3:6])
        suffix = raw[6:]
        original.append((left, right, suffix))
        left, right = sorted((left, right))
        normalized.append((left, right, suffix))
    normalized.sort(key=lambda row: (row[0], row[1], row[2]))
    lines[bond_start:bond_end] = [
        f"{left:3d}{right:3d}{suffix}"
        for left, right, suffix in normalized
    ]
    path.write_text("\n".join(lines) + "\n", encoding="ascii")
    return {
        "format": "MDL_V2000",
        "atom_count": atom_count,
        "bond_count": bond_count,
        "policy": "ascending_endpoints_then_lexicographic_bond_records",
        "records_reordered": original != normalized,
    }


def _write_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def _audit_boss_potential_problems(
    out_lines: Sequence[str], improper_count: int
) -> dict[str, Any]:
    excess = []
    not_bonded = []
    reported_count: int | None = None
    for line_number, line in enumerate(out_lines, 1):
        match = re.search(
            r"For Bond Between Atoms\s+(\d+)\s+(\d+):\s+Expected\s+(\d+)\s+"
            r"Torsion Terms, Found\s+(\d+)",
            line,
            re.IGNORECASE,
        )
        if match:
            excess.append(
                {
                    "line": line_number,
                    "atoms": [int(match.group(1)), int(match.group(2))],
                    "expected": int(match.group(3)),
                    "found": int(match.group(4)),
                }
            )
        if re.search(r"Dihedral Angle\s+\d+:.*Not All Covalently Bonded", line, re.I):
            not_bonded.append({"line": line_number, "text": line.strip()})
        match = re.search(r"(\d+)\s+Potential Problems Found", line, re.I)
        if match:
            reported_count = int(match.group(1))
    expected_notice_count = len(excess) + len(not_bonded)
    accepted = (
        all(row["found"] > row["expected"] for row in excess)
        and len(not_bonded) == improper_count
        and reported_count == expected_notice_count
    )
    if not accepted:
        raise BossBackendError(
            "BOSS potential-problem block does not exactly match the audited "
            f"improper-accounting pattern: impropers={improper_count}, "
            f"excess={len(excess)}, nonbonded_quartets={len(not_bonded)}, "
            f"reported={reported_count}"
        )
    return {
        "accepted": True,
        "classification": "benign_boss_improper_accounting_notice",
        "improper_count": improper_count,
        "expected_notice_count": expected_notice_count,
        "reported_notice_count": reported_count,
        "excess_torsion_notices": excess,
        "nonsequential_graph_star_notices": not_bonded,
    }


def _section(lines: Sequence[str], start: str, end: str) -> list[str]:
    try:
        first = next(index for index, line in enumerate(lines) if start in line)
        last = next(
            index
            for index, line in enumerate(lines[first + 1 :], first + 1)
            if end in line
        )
    except StopIteration as exc:
        raise BossBackendError(f"BOSS output section missing: {start!r} -> {end!r}") from exc
    return list(lines[first + 1 : last])


def _canonical(values: Iterable[int]) -> tuple[int, ...]:
    result = tuple(int(value) for value in values)
    return min(result, tuple(reversed(result)))


def parse_boss_zmat(path: Path) -> dict[str, Any]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    atoms: dict[int, dict[str, Any]] = {}
    for line in lines[1:]:
        match = _ATOM_LINE.match(line)
        if not match:
            break
        index = int(match.group(1))
        atoms[index] = {
            "symbol": match.group(2),
            "atomic_number_or_type": int(match.group(3)),
            "parent": int(match.group(5)),
            "angle_parent": int(match.group(7)),
            "dihedral_parent": int(match.group(9)),
        }
    real = tuple(
        index
        for index, atom in sorted(atoms.items())
        if str(atom["symbol"]).upper() not in {"X", "DUM"}
    )
    real_set = set(real)
    bonds: set[tuple[int, int]] = set()
    for index in real:
        parent = int(atoms[index]["parent"])
        if parent in real_set:
            bonds.add(tuple(sorted((index, parent))))
    for line in _section(lines, "Additional Bonds follow", "Harmonic Constraints follow"):
        fields = line.split()
        if len(fields) >= 2 and fields[0].isdigit() and fields[1].isdigit():
            pair = tuple(sorted((int(fields[0]), int(fields[1]))))
            if set(pair) <= real_set:
                bonds.add(pair)
    adjacency = {index: set() for index in real}
    for left, right in bonds:
        adjacency[left].add(right)
        adjacency[right].add(left)
    angles = {
        _canonical((left, center, right))
        for center, neighbors in adjacency.items()
        for offset, left in enumerate(sorted(neighbors))
        for right in sorted(neighbors)[offset + 1 :]
    }
    propers = {
        _canonical((outer_left, left, right, outer_right))
        for left, right in bonds
        for outer_left in adjacency[left] - {right}
        for outer_right in adjacency[right] - {left}
    }
    return {
        "lines": lines,
        "atoms": atoms,
        "real_atom_ids": real,
        "bonds": bonds,
        "angles": angles,
        "propers": propers,
        "adjacency": adjacency,
    }


def parse_typeqlj(path: Path) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    in_table = False
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.strip().startswith("Atom") and "Type" in line and "Sigma" in line:
            in_table = True
            continue
        if not in_table:
            continue
        match = _TYPEQLJ_ROW.match(line)
        if match:
            rows.append(
                {
                    "boss_output_id": int(match.group(1)),
                    "class": match.group(2),
                    "temporary_charge": float(match.group(3)),
                    "sigma_angstrom": float(match.group(4)),
                    "epsilon_kcal_mol": float(match.group(5)),
                }
            )
        elif rows and line.strip():
            break
    if not rows:
        raise BossBackendError(f"No atom-class/LJ table found in {path}")
    if [row["boss_output_id"] for row in rows] != list(range(1, len(rows) + 1)):
        raise BossBackendError("typeQLJ atom IDs are not contiguous from one")
    if any(abs(float(row["temporary_charge"])) > 1.0e-12 for row in rows):
        raise BossBackendError("typeQLJ no-QM run returned nonzero charges")
    return rows


def filter_zmat_variable_torsions(path: Path, audit_path: Path) -> dict[str, Any]:
    parsed = parse_boss_zmat(path)
    lines = parsed["lines"]
    atoms = parsed["atoms"]
    bonds = parsed["bonds"]
    variable_header = next(i for i, line in enumerate(lines) if "Variable Dihedrals follow" in line)
    additional_header = next(i for i, line in enumerate(lines) if "Additional Dihedrals follow" in line)
    requested: list[int] = []
    for line in lines[variable_header + 1 : additional_header]:
        stripped = line.strip()
        range_match = re.fullmatch(r"(\d+)\s*-\s*(\d+)", stripped)
        if range_match:
            requested.extend(range(int(range_match.group(1)), int(range_match.group(2)) + 1))
        elif stripped.isdigit():
            requested.append(int(stripped))
    kept: list[int] = []
    removed: list[dict[str, Any]] = []
    real = set(parsed["real_atom_ids"])
    for index in requested:
        atom = atoms[index]
        quartet = (
            index,
            int(atom["parent"]),
            int(atom["angle_parent"]),
            int(atom["dihedral_parent"]),
        )
        valid = set(quartet) <= real and all(
            tuple(sorted(pair)) in bonds
            for pair in zip(quartet, quartet[1:])
        )
        if valid:
            kept.append(index)
        else:
            removed.append({"boss_zmat_id": index, "coordinate_quartet": quartet})
    lines[variable_header + 1 : additional_header] = [
        f"{index:04d}-{index:04d}" for index in kept
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    audit = {
        "requested_variable_torsions": len(requested),
        "kept_graph_propers": len(kept),
        "removed_coordinate_only_torsions": removed,
    }
    _write_json(audit_path, audit)
    return audit


def build_typed_zmat(
    raw_path: Path,
    typeqlj_path: Path,
    output_path: Path,
    audit_path: Path,
) -> dict[str, Any]:
    parsed = parse_boss_zmat(raw_path)
    lines = parsed["lines"]
    typed = parse_typeqlj(typeqlj_path)
    real_ids = parsed["real_atom_ids"]
    if len(real_ids) != len(typed):
        raise BossBackendError(
            f"ZMAT/typeQLJ atom-count mismatch: {len(real_ids)} != {len(typed)}"
        )
    line_by_atom: dict[int, int] = {}
    for position, line in enumerate(lines[1:], start=1):
        match = _ATOM_LINE.match(line)
        if not match:
            break
        line_by_atom[int(match.group(1))] = position
    signature_to_type: dict[tuple[Any, ...], int] = {}
    custom_rows: list[str] = []
    audit_rows: list[dict[str, Any]] = []
    for zmat_id, row in zip(real_ids, typed):
        position = line_by_atom[zmat_id]
        fields = lines[position].split()
        atomic_number = int(fields[2])
        signature = (
            atomic_number,
            str(row["class"]),
            round(float(row["sigma_angstrom"]), 8),
            round(float(row["epsilon_kcal_mol"]), 8),
        )
        if signature not in signature_to_type:
            local_type = 9500 + len(signature_to_type)
            if local_type > 9999:
                raise BossBackendError("More than 500 distinct BOSS LJ/class signatures")
            signature_to_type[signature] = local_type
            custom_rows.append(
                f"{local_type:4d} {atomic_number:2d} {row['class']:<2s} "
                f"{0.0:10.6f} {float(row['sigma_angstrom']):9.6f} "
                f"{float(row['epsilon_kcal_mol']):9.6f}"
            )
        local_type = signature_to_type[signature]
        fields[2] = str(local_type)
        fields[3] = str(local_type)
        lines[position] = (
            f"{int(fields[0]):4d} {fields[1]:<2s}{int(fields[2]):6d}{int(fields[3]):5d}"
            f"{int(fields[4]):5d}{float(fields[5]):12.6f}"
            f"{int(fields[6]):4d}{float(fields[7]):12.5f}"
            f"{int(fields[8]):4d}{float(fields[9]):12.5f}"
        )
        audit_rows.append(
            {
                **row,
                "boss_zmat_id": zmat_id,
                "boss_local_type": local_type,
                "atomic_number": atomic_number,
            }
        )
    while lines and not lines[-1].strip():
        lines.pop()
    lines.extend(
        [
            "",
            " Final Non-Bonded Parameters for CrossParGen RESP-ready atoms:",
            "",
            *custom_rows,
            "",
        ]
    )
    output_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    audit = {
        "atom_count": len(audit_rows),
        "distinct_local_type_count": len(signature_to_type),
        "local_type_policy": "reuse_by_atomic_number_class_sigma_epsilon",
        "charge_source": "typeQLJ no-QM zero placeholder",
        "atoms": audit_rows,
    }
    _write_json(audit_path, audit)
    return audit


def _required_boss_impropers(
    molecule: Chem.Mol, atom_classes: dict[int, str]
) -> list[dict[str, Any]]:
    """Enumerate only out-of-plane terms represented as BOSS impropers.

    This reproduces LigParGen's topology rule (one candidate for every atom
    with exactly three bonded neighbours) while making the BOSS class-to-rule
    choice explicit and auditable.  Aromatic rings retain both their type-165
    proper Fourier terms and their type-162 graph-star out-of-plane terms.
    """

    rows: list[dict[str, Any]] = []
    for atom in molecule.GetAtoms():
        center = atom.GetIdx()
        neighbors = sorted(neighbor.GetIdx() for neighbor in atom.GetNeighbors())
        if len(neighbors) != 3:
            continue
        atom_class = atom_classes.get(center)
        if atom.GetSymbol() == "N" and atom_class == "NS" and atom.GetIsAromatic():
            # LigParGen/BOSS 5.1 assigns the graph-star term at an aromatic
            # pyridinium NS center to type 0 with V1..V4 all zero.  Planarity
            # is carried by the explicit type-171 proper torsions around NS-CW.
            continue
        if (
            atom.GetSymbol() == "N"
            and atom.GetHybridization() == Chem.HybridizationType.SP3
        ):
            # A three-coordinate saturated amine is pyramidal, not planar.
            continue
        if atom.GetSymbol() == "C" and atom.GetIsAromatic():
            outer = neighbors
            family, interaction_type, basis = (
                "Z-CA-X-Y",
                162,
                f"aromatic carbon graph center (BOSS class {atom_class})",
            )
        elif atom_class == "C":
            oxygen = [
                neighbor
                for neighbor in neighbors
                if atom_classes.get(neighbor) == "O"
            ]
            if len(oxygen) != 1:
                raise BossBackendError(
                    f"Three-coordinate BOSS class C atom {center} lacks one class-O neighbour"
                )
            outer = [oxygen[0], *sorted(set(neighbors) - set(oxygen))]
            family, interaction_type, basis = (
                "O-C-X-Y", 160, "BOSS class C trigonal center with class O neighbour"
            )
        elif atom.GetSymbol() == "N" and atom_class in {"N", "NA"}:
            outer = neighbors
            family, interaction_type, basis = (
                "Z-N-X-Y",
                161,
                f"BOSS class {atom_class} three-coordinate planar nitrogen center",
            )
        else:
            raise BossBackendError(
                f"No audited BOSS improper family for three-coordinate class "
                f"{atom_class!r} at source atom {center}"
            )
        rows.append(
            {
                "family": family,
                "boss_interaction_type": interaction_type,
                "center": center,
                "atoms": (outer[0], center, outer[1], outer[2]),
                "chemical_basis": basis,
                "boss_center_class": atom_class,
            }
        )
    return sorted(rows, key=lambda row: (row["center"], row["boss_interaction_type"]))


def _inactive_boss_impropers(
    molecule: Chem.Mol, atom_classes: dict[int, str]
) -> list[dict[str, Any]]:
    """Record intentionally omitted three-coordinate graph-star terms."""

    rows: list[dict[str, Any]] = []
    for atom in molecule.GetAtoms():
        center = atom.GetIdx()
        neighbors = sorted(neighbor.GetIdx() for neighbor in atom.GetNeighbors())
        if len(neighbors) != 3 or atom.GetSymbol() != "N":
            continue
        atom_class = atom_classes.get(center)
        if atom_class == "NS" and atom.GetIsAromatic():
            rows.append(
                {
                    "center": center,
                    "atoms": [neighbors[0], center, neighbors[1], neighbors[2]],
                    "boss_center_class": atom_class,
                    "boss_interaction_type": 0,
                    "opls_fourier_kcal_mol": [0.0, 0.0, 0.0, 0.0],
                    "classification": "inactive_zero_energy_improper",
                    "chemical_basis": (
                        "LigParGen/BOSS 5.1 N-alkylpyridinium reference assigns "
                        "type 0; type-171 NS-CW propers retain aromatic planarity"
                    ),
                }
            )
        elif atom.GetHybridization() == Chem.HybridizationType.SP3:
            rows.append(
                {
                    "center": center,
                    "atoms": [neighbors[0], center, neighbors[1], neighbors[2]],
                    "boss_center_class": atom_class,
                    "boss_interaction_type": None,
                    "classification": "nonplanar_sp3_center",
                    "chemical_basis": "three-coordinate saturated amine is pyramidal",
                }
            )
    return rows


def _boss_improper_source_records(oplsaa_par: Path) -> dict[int, dict[str, Any]]:
    expected_patterns = {160: "O-C-X-Y", 161: "Z-N-X-Y", 162: "Z-CA-X-Y"}
    records: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for line_number, raw in enumerate(
        oplsaa_par.read_text(encoding="ascii", errors="replace").splitlines(), 1
    ):
        match = _BOSS_IMPROPER_RECORD.match(raw)
        if not match:
            continue
        interaction_type = int(match.group(1))
        if interaction_type not in expected_patterns:
            continue
        pattern = re.sub(r"\s+", "", match.group(6))
        records[interaction_type].append(
            {
                "boss_interaction_type": interaction_type,
                "opls_fourier_kcal_mol": tuple(float(match.group(i)) for i in range(2, 6)),
                "pattern": pattern,
                "source_file": str(oplsaa_par.resolve()),
                "source_file_sha256": _sha256(oplsaa_par),
                "source_line": line_number,
                "source_record": raw.rstrip(),
            }
        )
    selected: dict[int, dict[str, Any]] = {}
    for interaction_type, expected_pattern in expected_patterns.items():
        matches = [row for row in records[interaction_type] if row["pattern"] == expected_pattern]
        if len(matches) != 1:
            raise BossBackendError(
                f"Expected one BOSS improper record {interaction_type} {expected_pattern}; "
                f"found {len(matches)}"
            )
        selected[interaction_type] = matches[0]
    return selected


def _parse_boss_sb_records(oplsaa_sb: Path) -> dict[str, list[dict[str, Any]]]:
    records: dict[str, list[dict[str, Any]]] = {"bond": [], "angle": []}
    source_hash = _sha256(oplsaa_sb)
    for line_number, raw in enumerate(
        oplsaa_sb.read_text(encoding="ascii", errors="replace").splitlines(), 1
    ):
        if not raw.strip() or raw.lstrip().startswith(("*", "#")):
            continue
        angle_key = raw[:8].replace(" ", "")
        angle_rest = raw[8:].split()
        if angle_key.count("-") == 2 and len(angle_rest) >= 2:
            try:
                k, equilibrium = float(angle_rest[0]), float(angle_rest[1])
            except ValueError:
                pass
            else:
                records["angle"].append(
                    {
                        "classes": angle_key.split("-"),
                        "boss_values": [equilibrium, k],
                        "source_file": str(oplsaa_sb.resolve()),
                        "source_file_sha256": source_hash,
                        "source_line": line_number,
                        "source_record": raw.rstrip(),
                    }
                )
                continue
        bond_key = raw[:5].replace(" ", "")
        bond_rest = raw[5:].split()
        if bond_key.count("-") == 1 and len(bond_rest) >= 2:
            try:
                k, equilibrium = float(bond_rest[0]), float(bond_rest[1])
            except ValueError:
                continue
            records["bond"].append(
                {
                    "classes": bond_key.split("-"),
                    "boss_values": [equilibrium, k],
                    "source_file": str(oplsaa_sb.resolve()),
                    "source_file_sha256": source_hash,
                    "source_line": line_number,
                    "source_record": raw.rstrip(),
                }
            )
    return records


def _canonical_class_tuple(classes: Sequence[str]) -> tuple[str, ...]:
    values = tuple(classes)
    reverse = tuple(reversed(values))
    return min(values, reverse)


def _audit_boss_parameter_synonyms(
    out_lines: Sequence[str],
    sb_records: dict[str, list[dict[str, Any]]],
) -> dict[str, Any]:
    """Validate BOSS's explicit ``Seeking/Using Synonym`` resolutions.

    BOSS labels a missing exact class combination before reporting the explicit
    database class combination selected as its synonym.  This is distinct from
    ``Using Estimate``: a synonym is accepted only when the selected class is
    present in the supplied ``oplsaa.sb`` and every occurrence resolves
    consistently.  The numerical value is checked again while parsing the
    emitted bond or angle table.
    """

    resolutions: list[dict[str, Any]] = []
    lookup: dict[
        str, dict[tuple[str, ...], tuple[tuple[str, ...], ...]]
    ] = {
        "bond": {},
        "angle": {},
    }
    resolved_missing_lines: set[int] = set()
    failures: list[dict[str, Any]] = []

    for index, line in enumerate(out_lines):
        match = _MISSING_BOND_SYNONYM.search(line)
        kind = "bond"
        if match is None:
            match = _MISSING_ANGLE_SYNONYM.search(line)
            kind = "angle"
        if match is None:
            continue

        actual = tuple(value.strip() for value in match.group(1).split("-"))
        row: dict[str, Any] = {
            "kind": kind,
            "actual_classes": list(actual),
            "missing_line": index + 1,
            "missing_text": line.strip(),
            "accepted": False,
        }
        next_index = next(
            (
                candidate
                for candidate in range(index + 1, min(index + 4, len(out_lines)))
                if out_lines[candidate].strip()
            ),
            None,
        )
        synonym_match = (
            _USING_SYNONYM.search(out_lines[next_index])
            if next_index is not None
            else None
        )
        if synonym_match is None:
            row["failure"] = "missing_explicit_using_synonym_record"
            failures.append(row)
            resolutions.append(row)
            continue

        selected = tuple(
            value.strip() for value in synonym_match.group(1).split("-")
        )
        row.update(
            {
                "synonym_classes": list(selected),
                "using_line": next_index + 1,
                "using_text": out_lines[next_index].strip(),
            }
        )
        source_candidates = [
            record
            for record in sb_records[kind]
            if _canonical_class_tuple(record["classes"])
            == _canonical_class_tuple(selected)
        ]
        row["source_candidate_count"] = len(source_candidates)
        row["source_candidates"] = source_candidates
        if not source_candidates:
            row["failure"] = "synonym_class_absent_from_oplsaa_sb"
            failures.append(row)
            resolutions.append(row)
            continue

        key = _canonical_class_tuple(actual)
        selected_key = _canonical_class_tuple(selected)
        previous = lookup[kind].get(key, ())
        if previous and selected_key not in previous:
            previous_values = {
                tuple(record["boss_values"])
                for record in sb_records[kind]
                if _canonical_class_tuple(record["classes"]) in previous
            }
            selected_values = {
                tuple(record["boss_values"]) for record in source_candidates
            }
            if previous_values != selected_values:
                row["failure"] = (
                    "inconsistent_synonym_values_for_same_actual_classes"
                )
                row["previous_synonym_classes"] = [
                    list(classes) for classes in previous
                ]
                row["previous_boss_values"] = [
                    list(values) for values in sorted(previous_values)
                ]
                failures.append(row)
                resolutions.append(row)
                continue

        lookup[kind][key] = tuple(sorted({*previous, selected_key}))
        row["accepted"] = True
        resolved_missing_lines.add(index + 1)
        resolutions.append(row)

    return {
        "policy": "boss51_explicit_sb_synonym_v1",
        "accepted": not failures,
        "resolution_count": len(resolutions),
        "accepted_resolution_count": sum(
            bool(row["accepted"]) for row in resolutions
        ),
        "failures": failures,
        "resolutions": resolutions,
        "lookup": lookup,
        "resolved_missing_lines": resolved_missing_lines,
    }


def _parse_boss_torsion_records(oplsaa_par: Path) -> list[dict[str, Any]]:
    records = []
    source_hash = _sha256(oplsaa_par)
    for line_number, raw in enumerate(
        oplsaa_par.read_text(encoding="ascii", errors="replace").splitlines(), 1
    ):
        match = _BOSS_TORSION_RECORD.match(raw)
        if not match:
            continue
        classes = [value.strip() for value in match.group(6).split("-")]
        if len(classes) != 4:
            continue
        records.append(
            {
                "boss_interaction_type": int(match.group(1)),
                "opls_fourier_kcal_mol": [float(match.group(i)) for i in range(2, 6)],
                "classes": classes,
                "comment": (match.group(7) or "").strip(),
                "source_file": str(oplsaa_par.resolve()),
                "source_file_sha256": source_hash,
                "source_line": line_number,
                "source_record": raw.rstrip(),
            }
        )
    return records


def _audit_boss_torsion_synonyms(
    out_lines: Sequence[str],
    torsion_records: list[dict[str, Any]],
) -> dict[str, Any]:
    """Trace BOSS ``For ... Using ... Type`` torsion selections to oplsaa.par."""

    resolutions: list[dict[str, Any]] = []
    failures: list[dict[str, Any]] = []
    lookup: dict[
        tuple[str, ...], tuple[tuple[int, tuple[str, ...]], ...]
    ] = {}
    for line_number, line in enumerate(out_lines, 1):
        match = _TORSION_USING_SYNONYM.match(line)
        if match is None:
            continue
        actual = tuple(value.strip() for value in match.group(1).split("-"))
        selected = tuple(value.strip() for value in match.group(2).split("-"))
        interaction_type = int(match.group(3))
        row: dict[str, Any] = {
            "actual_classes": list(actual),
            "synonym_classes": list(selected),
            "boss_interaction_type": interaction_type,
            "output_line": line_number,
            "output_text": line.strip(),
            "accepted": False,
        }
        source_candidates = [
            record
            for record in torsion_records
            if record["boss_interaction_type"] == interaction_type
            and _canonical_class_tuple(record["classes"])
            == _canonical_class_tuple(selected)
        ]
        row["source_candidate_count"] = len(source_candidates)
        row["source_candidates"] = source_candidates
        if not source_candidates:
            row["failure"] = "torsion_synonym_absent_from_oplsaa_par"
            failures.append(row)
            resolutions.append(row)
            continue

        key = _canonical_class_tuple(actual)
        selected_key = (interaction_type, _canonical_class_tuple(selected))
        previous = lookup.get(key, ())
        if previous and selected_key not in previous:
            previous_values = {
                tuple(record["opls_fourier_kcal_mol"])
                for record in torsion_records
                if (
                    record["boss_interaction_type"],
                    _canonical_class_tuple(record["classes"]),
                )
                in previous
            }
            selected_values = {
                tuple(record["opls_fourier_kcal_mol"])
                for record in source_candidates
            }
            if previous_values != selected_values:
                row["failure"] = (
                    "inconsistent_torsion_synonym_values_for_same_actual_classes"
                )
                row["previous_selections"] = [
                    {
                        "boss_interaction_type": value[0],
                        "synonym_classes": list(value[1]),
                    }
                    for value in previous
                ]
                failures.append(row)
                resolutions.append(row)
                continue
        lookup[key] = tuple(sorted({*previous, selected_key}))
        row["accepted"] = True
        resolutions.append(row)

    return {
        "policy": "boss51_explicit_torsion_synonym_v1",
        "accepted": not failures,
        "resolution_count": len(resolutions),
        "accepted_resolution_count": sum(
            bool(row["accepted"]) for row in resolutions
        ),
        "failures": failures,
        "resolutions": resolutions,
        "lookup": lookup,
    }


def _classes_match(pattern: Sequence[str], actual: Sequence[str]) -> bool:
    def one(expected: str, observed: str) -> bool:
        if expected in {"X", "Y", "Z", "??"}:
            return True
        if expected.endswith("?"):
            return observed.startswith(expected[:-1])
        return expected == observed

    return all(one(expected, observed) for expected, observed in zip(pattern, actual))


def _attach_bonded_source(
    *,
    kind: str,
    classes: Sequence[str],
    values: Sequence[float],
    interaction_type: int | None,
    sb_records: dict[str, list[dict[str, Any]]] | None,
    torsion_records: list[dict[str, Any]] | None,
    synonym_map: dict[
        str, dict[tuple[str, ...], tuple[tuple[str, ...], ...]]
    ] | None = None,
    torsion_synonym_map: dict[
        tuple[str, ...], tuple[tuple[int, tuple[str, ...]], ...]
    ] | None = None,
    improper: bool = False,
) -> dict[str, Any]:
    # BOSS prints most force-field tables to three decimals even when the
    # database carries four; half a printed unit is the strict comparison bound.
    tolerance = 5.01e-4
    actual = tuple(classes)
    reverse = tuple(reversed(actual))
    if kind in {"bond", "angle"}:
        if sb_records is None:
            return {"status": "source_database_not_supplied"}
        candidates = [
            row
            for row in sb_records[kind]
            if tuple(row["classes"]) in {actual, reverse}
            and all(abs(float(a) - float(b)) <= tolerance for a, b in zip(row["boss_values"], values))
        ]
        specificity = "exact_class_and_value"
        synonym_resolution = None
        if not candidates and synonym_map is not None:
            selected = synonym_map.get(kind, {}).get(
                _canonical_class_tuple(actual)
            )
            if selected is not None:
                candidates = [
                    row
                    for row in sb_records[kind]
                    if _canonical_class_tuple(row["classes"]) in selected
                    and all(
                        abs(float(a) - float(b)) <= tolerance
                        for a, b in zip(row["boss_values"], values)
                    )
                ]
                specificity = "boss_resolved_synonym_class_and_value"
                synonym_resolution = {
                    "actual_classes": list(actual),
                    "synonym_classes": [list(classes) for classes in selected],
                }
    else:
        if torsion_records is None or interaction_type is None:
            return {"status": "source_database_not_supplied"}
        candidates = [
            row
            for row in torsion_records
            if row["boss_interaction_type"] == interaction_type
            and all(
                abs(float(a) - float(b)) <= tolerance
                for a, b in zip(row["opls_fourier_kcal_mol"], values)
            )
            and (
                improper
                or _classes_match(row["classes"], actual)
                or _classes_match(row["classes"], reverse)
            )
        ]
        exact = [row for row in candidates if tuple(row["classes"]) in {actual, reverse}]
        if exact:
            candidates = exact
            specificity = "exact_class_type_and_value"
        else:
            specificity = "wildcard_class_exact_type_and_value"
        torsion_synonym_resolution = None
        if not candidates and not improper and torsion_synonym_map is not None:
            selected = torsion_synonym_map.get(_canonical_class_tuple(actual))
            if selected is not None:
                candidates = [
                    row
                    for row in torsion_records
                    if (
                        row["boss_interaction_type"],
                        _canonical_class_tuple(row["classes"]),
                    )
                    in selected
                    and row["boss_interaction_type"] == interaction_type
                    and all(
                        abs(float(a) - float(b)) <= tolerance
                        for a, b in zip(
                            row["opls_fourier_kcal_mol"], values
                        )
                    )
                ]
                specificity = "boss_resolved_torsion_synonym_type_and_value"
                torsion_synonym_resolution = [
                    {
                        "boss_interaction_type": value[0],
                        "synonym_classes": list(value[1]),
                    }
                    for value in selected
                ]
    if not candidates:
        raise BossBackendError(
            f"Could not trace BOSS {kind} parameter to the supplied database: "
            f"classes={actual}, values={tuple(values)}, type={interaction_type}"
        )
    result = {
        "status": "matched",
        "specificity": specificity,
        "candidate_count": len(candidates),
        "numerically_ambiguous": len(
            {
                tuple(row.get("boss_values", row.get("opls_fourier_kcal_mol", [])))
                for row in candidates
            }
        )
        > 1,
        "selected": candidates[0],
        "all_matching_records": candidates,
    }
    if kind in {"bond", "angle"} and synonym_resolution is not None:
        result["boss_synonym_resolution"] = synonym_resolution
    if kind == "proper" and torsion_synonym_resolution is not None:
        result["boss_torsion_synonym_resolution"] = torsion_synonym_resolution
    return result


def inject_boss_improper_topology(
    zmat_path: Path,
    molecule: Chem.Mol,
    boss_to_source: dict[int, int],
    atom_classes: dict[int, str],
    oplsaa_par: Path,
    audit_path: Path,
) -> dict[str, Any]:
    """Add graph-star improper topology while retaining BOSS ``AUTO`` propers."""

    parsed = parse_boss_zmat(zmat_path)
    source_to_boss = {source: boss for boss, source in boss_to_source.items()}
    boss_to_zmat = {
        boss: zmat_id for boss, zmat_id in enumerate(parsed["real_atom_ids"])
    }
    records = _boss_improper_source_records(oplsaa_par)
    rows = _required_boss_impropers(molecule, atom_classes)
    inactive_rows = _inactive_boss_impropers(molecule, atom_classes)
    lines = parsed["lines"]
    additional_header = next(
        i for i, line in enumerate(lines) if "Additional Dihedrals follow" in line
    )
    domain_header = next(
        i for i, line in enumerate(lines[additional_header + 1 :], additional_header + 1)
        if "Domain Definitions follow" in line
    )
    existing = lines[additional_header + 1 : domain_header]
    if [line.strip() for line in existing if line.strip()] != ["AUTO"]:
        raise BossBackendError(
            "Direct BOSS improper injection requires the unexpanded AUTO dihedral section"
        )
    emitted: list[str] = []
    audit_rows: list[dict[str, Any]] = []
    for row in rows:
        try:
            zmat_atoms = tuple(
                boss_to_zmat[source_to_boss[source]] for source in row["atoms"]
            )
        except KeyError as exc:
            raise BossBackendError("Improper atom mapping is incomplete") from exc
        interaction_type = int(row["boss_interaction_type"])
        emitted.append(
            "".join(f"{atom_id:4d}" for atom_id in zmat_atoms)
            + f"{interaction_type:4d}{interaction_type:4d}"
        )
        audit_rows.append(
            {
                **row,
                "atoms": list(row["atoms"]),
                "boss_zmat_atoms": list(zmat_atoms),
                "parameter_record": records[interaction_type],
            }
        )
    lines[additional_header + 1 : domain_header] = ["AUTO", *emitted]
    zmat_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    audit = {
        "policy": "boss51_graph_star_v3_na_planarity",
        "aromatic_planarity_policy": (
            "retain BOSS ring proper torsions; add type-162 graph-star terms to "
            "aromatic carbon centers independent of their specialized BOSS class; "
            "add the BOSS type-161 Z-N-X-Y graph-star term to planar N and NA "
            "centers; omit the reference type-0 NS graph-star term"
        ),
        "improper_count": len(audit_rows),
        "impropers": audit_rows,
        "inactive_improper_count": len(inactive_rows),
        "inactive_impropers": inactive_rows,
    }
    _write_json(audit_path, audit)
    return audit


def _read_pdb_graph(path: Path) -> tuple[list[str], list[tuple[int, int]], np.ndarray]:
    elements: list[str] = []
    coordinates: list[tuple[float, float, float]] = []
    bonds: set[tuple[int, int]] = set()
    for line in path.read_text(encoding="ascii", errors="replace").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            element = line[76:78].strip()
            if not element:
                element = re.sub(r"[^A-Za-z]", "", line[12:16]).title()[:2]
            elements.append(element)
            coordinates.append(
                (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            )
        elif line.startswith("CONECT"):
            fields = line.split()
            if len(fields) >= 3 and fields[1].isdigit():
                left = int(fields[1]) - 1
                for value in fields[2:]:
                    if value.isdigit() and int(value) > 0:
                        right = int(value) - 1
                        if left != right:
                            bonds.add(tuple(sorted((left, right))))
    return elements, sorted(bonds), np.asarray(coordinates, dtype=float)


def _heavy_graph(elements: Sequence[str], bonds: Sequence[tuple[int, int]]) -> nx.Graph:
    adjacency = {index: set() for index in range(len(elements))}
    for left, right in bonds:
        adjacency[left].add(right)
        adjacency[right].add(left)
    graph = nx.Graph()
    for index, element in enumerate(elements):
        if element == "H":
            continue
        graph.add_node(
            index,
            element=element,
            heavy_degree=sum(elements[item] != "H" for item in adjacency[index]),
            hydrogen_count=sum(elements[item] == "H" for item in adjacency[index]),
        )
    for left, right in bonds:
        if elements[left] != "H" and elements[right] != "H":
            graph.add_edge(left, right)
    return graph


def map_boss_atoms_to_molecule(
    molecule: Chem.Mol,
    zmat_order_pdb: Path,
    *,
    max_heavy_isomorphisms: int = 4096,
) -> tuple[dict[int, int], dict[str, Any]]:
    """Map zero-based BOSS real-atom order to the original RDKit atom order."""
    source_elements = [atom.GetSymbol() for atom in molecule.GetAtoms()]
    source_bonds = [
        (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()) for bond in molecule.GetBonds()
    ]
    boss_elements, boss_bonds, boss_coordinates = _read_pdb_graph(zmat_order_pdb)
    if len(source_elements) != len(boss_elements):
        raise BossBackendError("Source/BOSS atom-count mismatch during atom mapping")
    matcher = nx.algorithms.isomorphism.GraphMatcher(
        _heavy_graph(source_elements, source_bonds),
        _heavy_graph(boss_elements, boss_bonds),
        node_match=lambda left, right: left == right,
    )
    source_coordinates = np.asarray(molecule.GetConformer().GetPositions(), dtype=float)
    best: dict[int, int] | None = None
    best_score = float("inf")
    candidate_count = 0
    truncated = False
    for source_to_boss in matcher.isomorphisms_iter():
        candidate_count += 1
        source_ids = sorted(source_to_boss)
        boss_ids = [source_to_boss[index] for index in source_ids]
        source_distances = np.linalg.norm(
            source_coordinates[source_ids, None, :] - source_coordinates[None, source_ids, :],
            axis=2,
        )
        boss_distances = np.linalg.norm(
            boss_coordinates[boss_ids, None, :] - boss_coordinates[None, boss_ids, :],
            axis=2,
        )
        score = float(np.sqrt(np.mean((source_distances - boss_distances) ** 2)))
        candidate = {boss: source for source, boss in source_to_boss.items()}
        if score < best_score - 1.0e-10 or (
            abs(score - best_score) <= 1.0e-10
            and tuple(sorted(candidate.items())) < tuple(sorted((best or {}).items()))
        ):
            best, best_score = candidate, score
        if candidate_count >= max_heavy_isomorphisms:
            truncated = True
            break
    if best is None:
        raise BossBackendError("BOSS and source heavy-atom graphs are not isomorphic")
    source_adjacency = {index: set() for index in range(len(source_elements))}
    boss_adjacency = {index: set() for index in range(len(boss_elements))}
    for left, right in source_bonds:
        source_adjacency[left].add(right)
        source_adjacency[right].add(left)
    for left, right in boss_bonds:
        boss_adjacency[left].add(right)
        boss_adjacency[right].add(left)
    for boss_heavy, source_heavy in list(best.items()):
        source_h = sorted(
            index for index in source_adjacency[source_heavy] if source_elements[index] == "H"
        )
        boss_h = sorted(
            index for index in boss_adjacency[boss_heavy] if boss_elements[index] == "H"
        )
        if len(source_h) != len(boss_h):
            raise BossBackendError("Hydrogen counts differ after heavy-atom mapping")
        best.update(zip(boss_h, source_h))
    if len(best) != molecule.GetNumAtoms():
        raise BossBackendError("BOSS/source atom mapping does not cover every atom")
    mapped_bonds = {
        tuple(sorted((best[left], best[right]))) for left, right in boss_bonds
    }
    if mapped_bonds != {tuple(sorted(pair)) for pair in source_bonds}:
        raise BossBackendError("BOSS/source atom mapping does not preserve all bonds")
    audit = {
        "method": "heavy_graph_isomorphism_then_attached_hydrogen_mapping",
        "heavy_graph_candidate_count": candidate_count,
        "candidate_search_truncated": truncated,
        "best_pair_distance_rmsd_angstrom": best_score,
        "ambiguity_policy": "deterministic choice; graph-equivalent atoms may permute",
    }
    return best, audit


def _parse_boss_torsions(
    zmat: dict[str, Any], sum_path: Path, out_lines: Sequence[str]
) -> list[dict[str, Any]]:
    sum_lines = sum_path.read_text(encoding="utf-8", errors="replace").splitlines()
    variable = []
    for line in _section(sum_lines, "Variable Dihedrals follow", "Additional Dihedrals follow"):
        fields = line.split()
        if len(fields) >= 3 and all(value.lstrip("-").isdigit() for value in fields[:3]):
            atom_id = int(fields[0])
            atom = zmat["atoms"][atom_id]
            variable.append(
                {
                    "atoms": (
                        atom_id,
                        int(atom["parent"]),
                        int(atom["angle_parent"]),
                        int(atom["dihedral_parent"]),
                    ),
                    "boss_interaction_type": int(fields[1]),
                }
            )
    additional = []
    for line in _section(sum_lines, "Additional Dihedrals follow", "Domain Definitions follow"):
        fields = line.split()
        if len(fields) >= 6 and all(value.lstrip("-").isdigit() for value in fields[:6]):
            additional.append(
                {
                    "atoms": tuple(int(value) for value in fields[:4]),
                    "boss_interaction_type": int(fields[4]),
                }
            )
    coefficients = []
    for line in _section(out_lines, "Dihedral", "Bond Stretching Parameters"):
        if "All Solutes" not in line:
            continue
        fields = line.replace("All Solutes", "").split()
        if len(fields) >= 8 and all(value.lstrip("-").isdigit() for value in fields[:4]):
            coefficients.append(
                {
                    "sequence": int(fields[0]),
                    "boss_atom": int(fields[1]),
                    "boss_interaction_type": int(fields[2]),
                    "boss_interaction_type_f": int(fields[3]),
                    "opls_fourier_kcal_mol": tuple(float(value) for value in fields[4:8]),
                }
            )
    topology_rows = variable + additional
    if len(topology_rows) != len(coefficients):
        raise BossBackendError(
            f"BOSS torsion topology/parameter mismatch: {len(topology_rows)} != {len(coefficients)}"
        )
    result = []
    for topology, values in zip(topology_rows, coefficients):
        if topology["boss_interaction_type"] != values["boss_interaction_type"]:
            raise BossBackendError("BOSS sum/out torsion type mismatch")
        result.append({**topology, **values})
    return result


def _opls_to_rb(values: Sequence[float]) -> tuple[float, ...]:
    v1, v2, v3, v4 = (float(value) for value in values)
    kcal_to_kj = 4.184
    return tuple(
        value * kcal_to_kj
        for value in (
            v2 + 0.5 * (v1 + v3),
            -0.5 * v1 + 1.5 * v3,
            -v2 + 4.0 * v4,
            -2.0 * v3,
            -4.0 * v4,
            0.0,
        )
    )


def _opls_improper_to_periodic(values: Sequence[float]) -> tuple[float, float, float]:
    """Convert the BOSS OPLS improper V2 term to GROMACS function type 4."""

    v1, v2, v3, v4 = (float(value) for value in values)
    if any(abs(value) > 1.0e-12 for value in (v1, v3, v4)):
        raise BossBackendError(
            "Direct BOSS improper conversion only supports the audited pure-V2 form"
        )
    return (180.0, 0.5 * v2 * 4.184, 2.0)


def _enumerate_source_graph(
    molecule: Chem.Mol, atom_classes: dict[int, str]
) -> dict[str, set[tuple[int, ...]]]:
    adjacency = {
        atom.GetIdx(): {neighbor.GetIdx() for neighbor in atom.GetNeighbors()}
        for atom in molecule.GetAtoms()
    }
    bonds = {
        tuple(sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())))
        for bond in molecule.GetBonds()
    }
    angles = {
        _canonical((left, center, right))
        for center, neighbors in adjacency.items()
        for offset, left in enumerate(sorted(neighbors))
        for right in sorted(neighbors)[offset + 1 :]
    }
    propers = {
        _canonical((outer_left, left, right, outer_right))
        for left, right in bonds
        for outer_left in adjacency[left] - {right}
        for outer_right in adjacency[right] - {left}
    }
    impropers = {
        tuple(row["atoms"])
        for row in _required_boss_impropers(molecule, atom_classes)
    }
    graph = nx.Graph()
    graph.add_nodes_from(adjacency)
    graph.add_edges_from(bonds)
    distances = dict(nx.all_pairs_shortest_path_length(graph, cutoff=3))
    pairs = {
        tuple(sorted((left, right)))
        for left in adjacency
        for right in adjacency
        if left < right and distances.get(left, {}).get(right) == 3
    }
    return {
        "bonds": bonds,
        "angles": angles,
        "propers": propers,
        "impropers": impropers,
        "pairs": pairs,
    }


def parse_boss_parameters(
    molecule: Chem.Mol,
    *,
    zmat_path: Path,
    typeqlj_path: Path,
    sum_path: Path,
    out_path: Path,
    boss_to_source: dict[int, int],
    resp_charges: Sequence[float] | None = None,
    resp_provenance: str | None = None,
    target_charge: int | None = None,
    oplsaa_par_path: Path | None = None,
    oplsaa_sb_path: Path | None = None,
    boss_synonym_map: dict[
        str, dict[tuple[str, ...], tuple[tuple[str, ...], ...]]
    ] | None = None,
    boss_torsion_synonym_map: dict[
        tuple[str, ...], tuple[tuple[int, tuple[str, ...]], ...]
    ] | None = None,
) -> dict[str, Any]:
    zmat = parse_boss_zmat(zmat_path)
    real_ids = zmat["real_atom_ids"]
    zmat_to_boss = {zmat_id: index for index, zmat_id in enumerate(real_ids)}
    typed = parse_typeqlj(typeqlj_path)
    if len(typed) != molecule.GetNumAtoms():
        raise BossBackendError("typeQLJ did not type every real atom")
    out_lines = out_path.read_text(encoding="utf-8", errors="replace").splitlines()
    boss_nb: dict[int, tuple[str, float, float]] = {}
    for line in _section(out_lines, "OPLS Force Field Parameters", "Net Charge"):
        match = _BOSS_NONBONDED_ROW.match(line)
        if match and int(match.group(2)) in zmat_to_boss:
            boss_nb[zmat_to_boss[int(match.group(2))]] = (
                match.group(1) or "",
                float(match.group(4)),
                float(match.group(5)),
            )
    if set(boss_nb) != set(range(molecule.GetNumAtoms())):
        raise BossBackendError("BOSS output lacks nonbonded rows for one or more atoms")
    if resp_charges is not None and len(resp_charges) != molecule.GetNumAtoms():
        raise BossBackendError("RESP charge count does not match molecule atom count")
    if resp_charges is not None and not resp_provenance:
        raise BossBackendError("RESP charges require explicit charge provenance")
    charges = list(resp_charges) if resp_charges is not None else [0.0] * molecule.GetNumAtoms()
    if target_charge is not None and resp_charges is not None:
        if abs(sum(charges) - target_charge) > 1.0e-5:
            raise BossBackendError(
                f"RESP total charge {sum(charges):.8f} does not match target {target_charge}"
            )
    periodic = Chem.GetPeriodicTable()
    atoms = []
    atomtypes = []
    for boss_index, row in enumerate(typed):
        source = boss_to_source[boss_index]
        atom = molecule.GetAtomWithIdx(source)
        boss_class, sigma, epsilon = boss_nb[boss_index]
        if boss_class != row["class"] or abs(sigma - row["sigma_angstrom"]) > 1e-6 or abs(epsilon - row["epsilon_kcal_mol"]) > 1e-6:
            raise BossBackendError("typeQLJ and BOSS disagree on class/LJ assignment")
        type_name = f"BD{source + 1:05d}"
        atomtypes.append(
            {
                "type": type_name,
                "class": boss_class,
                "mass": float(periodic.GetAtomicWeight(atom.GetAtomicNum())),
                "charge": 0.0,
                "particle_type": "A",
                "sigma_nm": sigma / 10.0,
                "epsilon_kj_mol": epsilon * 4.184,
                "parameter_source": "BOSS 5.1 typeQLJ; QM charges disabled",
            }
        )
        atoms.append(
            {
                "index": source,
                "type": type_name,
                "class": boss_class,
                "name": f"{atom.GetSymbol()}{source + 1}",
                "element": atom.GetSymbol(),
                "charge": charges[source],
                "charge_source": resp_provenance or "boss_zero_placeholder_not_production",
                "boss_output_id": boss_index + 1,
                "boss_zmat_id": real_ids[boss_index],
            }
        )

    def source_ids(zmat_ids: Iterable[int]) -> tuple[int, ...]:
        return tuple(boss_to_source[zmat_to_boss[int(value)]] for value in zmat_ids)

    source_classes = {
        boss_to_source[boss_index]: str(row["class"])
        for boss_index, row in enumerate(typed)
    }
    sb_records = _parse_boss_sb_records(oplsaa_sb_path) if oplsaa_sb_path else None
    torsion_records = (
        _parse_boss_torsion_records(oplsaa_par_path) if oplsaa_par_path else None
    )
    expected = _enumerate_source_graph(molecule, source_classes)
    bonds = {}
    for line in _section(out_lines, "Bond Stretching Parameters", "Angle Bending Parameters"):
        fields = line.split()
        if len(fields) >= 4 and fields[0].isdigit() and fields[1].isdigit():
            source = tuple(sorted(source_ids((int(fields[0]), int(fields[1])))))
            if source in expected["bonds"]:
                boss_values = (float(fields[2]), float(fields[3]))
                bonds[source] = {
                    "atoms": source,
                    "function": 1,
                    "parameters": (boss_values[0] / 10.0, boss_values[1] * 836.8),
                    "boss_values": boss_values,
                    "parameter_source": "BOSS 5.1 oplsaa.sb",
                    "parameter_provenance": _attach_bonded_source(
                        kind="bond",
                        classes=[source_classes[index] for index in source],
                        values=boss_values,
                        interaction_type=None,
                        sb_records=sb_records,
                        torsion_records=torsion_records,
                        synonym_map=boss_synonym_map,
                    ),
                }
    angles = {}
    for line in _section(out_lines, "Angle Bending Parameters", "Dipole Moment"):
        fields = line.split()
        if len(fields) >= 5 and all(value.isdigit() for value in fields[:3]):
            zmat_ids = tuple(map(int, fields[:3]))
            if not set(zmat_ids) <= set(real_ids):
                continue
            source = _canonical(source_ids(zmat_ids))
            if source in expected["angles"]:
                boss_values = (float(fields[3]), float(fields[4]))
                angles[source] = {
                    "atoms": source,
                    "function": 1,
                    "parameters": (boss_values[0], boss_values[1] * 8.368),
                    "boss_values": boss_values,
                    "parameter_source": "BOSS 5.1 oplsaa.sb",
                    "parameter_provenance": _attach_bonded_source(
                        kind="angle",
                        classes=[source_classes[index] for index in source],
                        values=boss_values,
                        interaction_type=None,
                        sb_records=sb_records,
                        torsion_records=torsion_records,
                        synonym_map=boss_synonym_map,
                    ),
                }
    propers: dict[tuple[int, ...], dict[str, Any]] = {}
    impropers_by_center: dict[int, dict[str, Any]] = {}
    invalid_torsions = []
    for row in _parse_boss_torsions(zmat, sum_path, out_lines):
        source = source_ids(row["atoms"])
        canonical = _canonical(source)
        record = {
            "atoms": source,
            "boss_interaction_type": row["boss_interaction_type"],
            "opls_fourier_kcal_mol": row["opls_fourier_kcal_mol"],
            "parameter_source": "BOSS 5.1 oplsaa.par",
        }
        if canonical in expected["propers"]:
            record.update(
                {
                    "function": 3,
                    "parameters": _opls_to_rb(row["opls_fourier_kcal_mol"]),
                    "parameter_provenance": _attach_bonded_source(
                        kind="proper",
                        classes=[source_classes[index] for index in source],
                        values=row["opls_fourier_kcal_mol"],
                        interaction_type=row["boss_interaction_type"],
                        sb_records=sb_records,
                        torsion_records=torsion_records,
                        torsion_synonym_map=boss_torsion_synonym_map,
                    ),
                }
            )
            propers[canonical] = record
            continue
        center_candidates = [
            atom_id
            for atom_id in source
            if all(
                molecule.GetBondBetweenAtoms(atom_id, other) is not None
                for other in source
                if other != atom_id
            )
        ]
        if len(center_candidates) == 1:
            center = center_candidates[0]
            outers = [value for value in source if value != center]
            record.update(
                {
                    "atoms": (outers[0], center, outers[1], outers[2]),
                    "center": center,
                    "function": 4,
                    "parameters": _opls_improper_to_periodic(
                        row["opls_fourier_kcal_mol"]
                    ),
                    "classification": "graph_defined_improper",
                    "parameter_provenance": _attach_bonded_source(
                        kind="improper",
                        classes=[source_classes[index] for index in source],
                        values=row["opls_fourier_kcal_mol"],
                        interaction_type=row["boss_interaction_type"],
                        sb_records=sb_records,
                        torsion_records=torsion_records,
                        torsion_synonym_map=boss_torsion_synonym_map,
                        improper=True,
                    ),
                }
            )
            impropers_by_center[center] = record
        else:
            invalid_torsions.append(record)
    if invalid_torsions:
        raise BossBackendError(
            f"BOSS emitted {len(invalid_torsions)} torsions that are neither graph propers nor graph-defined impropers"
        )
    expected_improper_centers = {row[1] for row in expected["impropers"]}
    missing = {
        "bonds": sorted(expected["bonds"] - set(bonds)),
        "angles": sorted(expected["angles"] - set(angles)),
        "propers": sorted(expected["propers"] - set(propers)),
        "improper_centers": sorted(expected_improper_centers - set(impropers_by_center)),
    }
    if any(missing.values()):
        raise BossBackendError(f"Direct BOSS parameter coverage incomplete: {missing}")
    pairs = sorted(expected["pairs"])
    production_ready = resp_charges is not None and bool(resp_provenance)
    return {
        "defaults": dict(OPLS_DEFAULTS),
        "atomtypes": sorted(atomtypes, key=lambda row: row["type"]),
        "atoms": sorted(atoms, key=lambda row: row["index"]),
        "bonds": sorted(bonds),
        "bond_terms": [bonds[key] for key in sorted(bonds)],
        "angles": [angles[key] for key in sorted(angles)],
        "propers": [propers[key] for key in sorted(propers)],
        "impropers": [impropers_by_center[key] for key in sorted(impropers_by_center)],
        "pairs": pairs,
        "coverage": {
            "expected": {key: len(value) for key, value in expected.items()},
            "observed": {
                "bonds": len(bonds),
                "angles": len(angles),
                "propers": len(propers),
                "impropers": len(impropers_by_center),
                "pairs": len(pairs),
            },
            "missing": missing,
            "accepted": not any(missing.values()),
        },
        "charge_gate": {
            "production_ready": production_ready,
            "source": resp_provenance or "boss_zero_placeholder_not_production",
            "placeholder_zero_charge_count": 0 if resp_charges is not None else len(atoms),
            "total_charge": sum(charges),
            "target_charge": target_charge,
        },
        "production_ready": production_ready,
    }


class BossBackend:
    """Orchestrate the direct BOSS 5.1 parameterization toolchain."""

    def __init__(
        self,
        bossdir: str | Path | None = None,
        *,
        nonbonded_cutoff_angstrom: float = 12.0,
        runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
    ) -> None:
        if (
            not math.isfinite(nonbonded_cutoff_angstrom)
            or nonbonded_cutoff_angstrom <= 0
            or nonbonded_cutoff_angstrom > 25
        ):
            raise ValueError("Use a finite BOSS nonbonded cutoff in (0, 25] angstrom")
        self.toolchain = BossToolchain.discover(bossdir)
        self.cutoff = float(nonbonded_cutoff_angstrom)
        self.runner = runner

    def _run(
        self,
        command: Sequence[str],
        *,
        cwd: Path,
        name: str,
        stdin: str | None = None,
        env: dict[str, str] | None = None,
    ) -> subprocess.CompletedProcess[str]:
        (cwd / f"{name}.command.json").write_text(
            json.dumps(list(command), indent=2) + "\n", encoding="utf-8"
        )
        if stdin is not None:
            (cwd / f"{name}.stdin").write_text(stdin, encoding="utf-8")
        completed = self.runner(
            list(command),
            cwd=cwd,
            env=env,
            input=stdin,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            check=False,
        )
        (cwd / f"{name}.stdout").write_text(completed.stdout or "", encoding="utf-8")
        (cwd / f"{name}.stderr").write_text(completed.stderr or "", encoding="utf-8")
        (cwd / f"{name}.returncode").write_text(f"{completed.returncode}\n", encoding="ascii")
        if completed.returncode:
            raise BossBackendError(
                f"{name} exited with code {completed.returncode}; see {cwd / (name + '.stderr')}"
            )
        return completed

    def parameterize(
        self,
        molecule: Chem.Mol,
        work_dir: Path,
        *,
        resp_charges: Sequence[float] | None = None,
        resp_provenance: str | None = None,
        target_charge: int | None = None,
    ) -> dict[str, Any]:
        work_dir = work_dir.resolve()
        work_dir.mkdir(parents=True, exist_ok=True)
        if molecule.GetNumConformers() != 1:
            raise BossBackendError("Direct BOSS requires exactly one input conformer")
        if any(atom.GetAtomicNum() == 0 for atom in molecule.GetAtoms()):
            raise BossBackendError("Direct BOSS input may not contain dummy atoms")
        if len(Chem.GetMolFrags(molecule)) != 1:
            raise BossBackendError("Direct BOSS currently requires one connected molecule")
        input_mol = work_dir / "input.mol"
        boss_input_molecule, input_ordering_audit = _boss_input_ordered_molecule(
            molecule
        )
        input_ordering_audit["molfile_bond_records"] = _write_boss_molfile(
            boss_input_molecule, input_mol
        )
        _write_json(work_dir / "input_atom_ordering.json", input_ordering_audit)
        capability = self.toolchain.capability_report()
        _write_json(work_dir / "boss_capability.json", capability)
        self._run(
            [
                str(self.toolchain.autozmat), "-i", "mdl", "-o", "boss",
                "-z", "default", "-p", str(self.toolchain.oplsaa_par),
                # autozmat is a legacy executable with short fixed-width path
                # buffers.  The process already runs in work_dir, so avoid a
                # long absolute input path that can otherwise segfault.
                "-f", "ZMAT.untyped", "-e", "autozmat.internal.stderr", input_mol.name,
            ],
            cwd=work_dir,
            name="autozmat",
        )
        filter_zmat_variable_torsions(
            work_dir / "ZMAT.untyped", work_dir / "variable_torsion_filter_audit.json"
        )
        self._run(
            [
                str(self.toolchain.autozmat), "-i", "boss", "-o", "pdb", "-x",
                "-f", "zmat_order.pdb", "-e", "zmat_to_pdb.internal.stderr",
                "ZMAT.untyped",
            ],
            cwd=work_dir,
            name="zmat_to_pdb",
        )
        boss_to_source, mapping_audit = map_boss_atoms_to_molecule(
            molecule, work_dir / "zmat_order.pdb"
        )
        self._run(
            [str(self.toolchain.typeqlj)],
            cwd=work_dir,
            name="typeqlj",
            stdin="zmat_order.pdb\nN\n",
        )
        typ_out = work_dir / "typ.out"
        if not typ_out.is_file():
            raise BossBackendError("typeQLJ returned success but did not create typ.out")
        shutil.copy2(typ_out, work_dir / "typeqlj.out")
        typed_rows = parse_typeqlj(work_dir / "typeqlj.out")
        source_classes = {
            boss_to_source[boss_index]: str(row["class"])
            for boss_index, row in enumerate(typed_rows)
        }
        improper_topology_audit = inject_boss_improper_topology(
            work_dir / "ZMAT.untyped",
            molecule,
            boss_to_source,
            source_classes,
            self.toolchain.oplsaa_par,
            work_dir / "improper_topology_audit.json",
        )
        typed_audit = build_typed_zmat(
            work_dir / "ZMAT.untyped",
            work_dir / "typeqlj.out",
            work_dir / "ZMAT",
            work_dir / "typed_zmat_audit.json",
        )
        shutil.copy2(work_dir / "ZMAT", work_dir / "optzmat")
        parameter_text = self.toolchain.oplmpar.read_text(encoding="ascii", errors="replace")
        parameter_text, replacements = re.subn(
            r"^(\s*0\.0000\s+0\.0000)\s+100\.0000\s*$",
            rf"\1  {self.cutoff:.4f}",
            parameter_text,
            flags=re.MULTILINE,
        )
        if replacements != 1:
            raise BossBackendError("Could not set finite nonbonded cutoff in OPLMpar")
        (work_dir / "boss_classical_fullm.par").write_text(parameter_text, encoding="ascii")
        with (work_dir / "boss_parameter_stream.par").open("wb") as output:
            output.write((work_dir / "boss_classical_fullm.par").read_bytes())
            output.write(self.toolchain.oplsaa_par.read_bytes())
        environment = dict(os.environ)
        environment.update(
            {
                "INFILE": "optin",
                "UPFILE": "optup",
                "SAVE": "svopt",
                "AVERAGE": "optav",
                "ZMATRIX": "optzmat",
                "SLVZMAT": "slvzmat",
                "PARAMETER": "boss_parameter_stream.par",
                "BANGPAR": str(self.toolchain.oplsaa_sb),
                "WATERBOX": str(self.toolchain.root / "watbox"),
                "ORG1BOX": str(self.toolchain.root / "org1box"),
                "ORG2BOX": str(self.toolchain.root / "org2box"),
                "SUMMARY": "sum",
                "OUTPUT": "out",
                "PLTFILE": "plt.pdb",
            }
        )
        self._run(
            [str(self.toolchain.boss), "711", "000000", "0.000", "0.000", "0.000"],
            cwd=work_dir,
            name="boss",
            env=environment,
        )
        for required in ("out", "sum"):
            if not (work_dir / required).is_file():
                raise BossBackendError(f"BOSS did not create required output {required}")
        out_lines = (work_dir / "out").read_text(
            encoding="utf-8", errors="replace"
        ).splitlines()
        synonym_audit = _audit_boss_parameter_synonyms(
            out_lines, _parse_boss_sb_records(self.toolchain.oplsaa_sb)
        )
        synonym_lookup = synonym_audit.pop("lookup")
        resolved_missing_lines = synonym_audit.pop("resolved_missing_lines")
        _write_json(
            work_dir / "boss_synonym_resolution_audit.json", synonym_audit
        )
        torsion_synonym_audit = _audit_boss_torsion_synonyms(
            out_lines, _parse_boss_torsion_records(self.toolchain.oplsaa_par)
        )
        torsion_synonym_lookup = torsion_synonym_audit.pop("lookup")
        _write_json(
            work_dir / "boss_torsion_synonym_audit.json",
            torsion_synonym_audit,
        )

        findings = []
        blocking = []
        for name in (
            "autozmat.stdout", "autozmat.stderr", "typeqlj.stdout",
            "typeqlj.stderr", "boss.stdout", "boss.stderr", "out", "sum",
        ):
            path = work_dir / name
            if not path.is_file():
                continue
            for line_number, line in enumerate(
                path.read_text(encoding="utf-8", errors="replace").splitlines(), 1
            ):
                exact_match = _EXACT_MATCH_OUTPUT.search(line)
                if _SEARCH_OUTPUT.search(line) or exact_match:
                    resolved_synonym = (
                        name == "out" and line_number in resolved_missing_lines
                    )
                    row = {
                        "file": name,
                        "line": line_number,
                        "text": line.strip(),
                        "blocking": bool(_BLOCKING_OUTPUT.search(line))
                        and not resolved_synonym,
                        "category": (
                            "multiple_exact_parameter_matches"
                            if exact_match
                            else "resolved_boss_parameter_synonym"
                            if resolved_synonym
                            else "searched_diagnostic"
                        ),
                        "exact_match_candidate_count": (
                            int(exact_match.group(1)) if exact_match else None
                        ),
                    }
                    findings.append(row)
                    if row["blocking"]:
                        blocking.append(row)
        if not torsion_synonym_audit["accepted"]:
            row = {
                "file": "boss_torsion_synonym_audit.json",
                "line": None,
                "text": (
                    f"{len(torsion_synonym_audit['failures'])} BOSS torsion "
                    "synonym selections lack consistent oplsaa.par provenance"
                ),
                "blocking": True,
                "category": "unresolved_boss_torsion_synonym",
                "exact_match_candidate_count": None,
            }
            findings.append(row)
            blocking.append(row)
        if blocking:
            _write_json(work_dir / "boss_output_findings.json", findings)
            raise BossBackendError(
                f"BOSS output contains {len(blocking)} blocking missing/estimate/error findings"
            )
        _write_json(work_dir / "boss_output_findings.json", findings)
        parsed = parse_boss_parameters(
            molecule,
            zmat_path=work_dir / "ZMAT",
            typeqlj_path=work_dir / "typeqlj.out",
            sum_path=work_dir / "sum",
            out_path=work_dir / "out",
            boss_to_source=boss_to_source,
            resp_charges=resp_charges,
            resp_provenance=resp_provenance,
            target_charge=target_charge,
            oplsaa_par_path=self.toolchain.oplsaa_par,
            oplsaa_sb_path=self.toolchain.oplsaa_sb,
            boss_synonym_map=synonym_lookup,
            boss_torsion_synonym_map=torsion_synonym_lookup,
        )
        potential_problem_audit = _audit_boss_potential_problems(
            out_lines, len(parsed["impropers"])
        )
        _write_json(
            work_dir / "boss_potential_problem_audit.json", potential_problem_audit
        )
        mapping_rows = []
        zmat = parse_boss_zmat(work_dir / "ZMAT")
        for boss_id, zmat_id in enumerate(zmat["real_atom_ids"], 1):
            source_id = boss_to_source[boss_id - 1]
            mapping_rows.append(
                {
                    "xpoly_atom_id": source_id,
                    "boss_zmat_id": zmat_id,
                    "boss_output_id": boss_id,
                    "gromacs_atom_id": source_id + 1,
                    "element": molecule.GetAtomWithIdx(source_id).GetSymbol(),
                }
            )
        with (work_dir / "atom_mapping.csv").open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(mapping_rows[0]))
            writer.writeheader()
            writer.writerows(mapping_rows)
        manifest = {
            "created_at": datetime.now(timezone.utc).isoformat(),
            "backend": "boss-direct",
            "runtime_ligpargen_dependency": False,
            "CrossParGen": _xpoly_provenance(),
            "toolchain": capability,
            "charge_protocol": {
                "typeqlj_prompt_answer": "N",
                "boss_qm_charge_generation_requested": False,
                "cm1a_requested": False,
                "cm1a_lbcc_requested": False,
                "boss_charges_are_placeholders": True,
                "resp": _resp_provenance_record(resp_provenance),
            },
            "nonbonded_cutoff_angstrom": self.cutoff,
            "molecule": {
                "atom_count": molecule.GetNumAtoms(),
                "bond_count": molecule.GetNumBonds(),
                "formal_charge": Chem.GetFormalCharge(molecule),
                "input_sha256": _sha256(input_mol),
            },
            "input_atom_ordering": input_ordering_audit,
            "type_assignment": typed_audit,
            "atom_mapping": mapping_audit,
            "improper_topology": improper_topology_audit,
            "potential_problem_gate": potential_problem_audit,
            "output_findings": findings,
            "multiple_exact_match_record_count": sum(
                row["category"] == "multiple_exact_parameter_matches"
                for row in findings
            ),
            "multiple_exact_match_candidate_total": sum(
                int(row["exact_match_candidate_count"] or 0)
                for row in findings
            ),
            "parameter_coverage": parsed["coverage"],
            "charge_gate": parsed["charge_gate"],
            "production_ready": parsed["production_ready"],
        }
        _write_json(work_dir / "parameterization_manifest.json", manifest)
        _write_json(work_dir / "structured_opls_parameters.json", parsed)
        return {**parsed, "manifest": manifest, "work_dir": str(work_dir)}


__all__ = [
    "BossBackend",
    "BossBackendError",
    "BossToolchain",
    "OPLS_DEFAULTS",
    "build_typed_zmat",
    "filter_zmat_variable_torsions",
    "map_boss_atoms_to_molecule",
    "parse_boss_parameters",
    "parse_boss_zmat",
    "parse_typeqlj",
]
