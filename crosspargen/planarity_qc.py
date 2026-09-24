from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Any

import numpy as np

from .audit import utc_timestamp, write_json


PLANARITY_MACROS = {
    "improper_Z_CA_X_Y": "aromatic",
    "improper_O_C_X_Y": "carbonyl",
}


def _read_gro(path: Path) -> tuple[np.ndarray, np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    atom_count = int(lines[1].strip())
    coordinates = np.zeros((atom_count, 3), dtype=float)
    for index, line in enumerate(lines[2 : 2 + atom_count]):
        coordinates[index] = [
            float(line[20:28]),
            float(line[28:36]),
            float(line[36:44]),
        ]
    values = [float(value) for value in lines[2 + atom_count].split()]
    if len(values) == 3:
        box = np.diag(values)
    elif len(values) == 9:
        box = np.array(
            [
                [values[0], values[5], values[7]],
                [values[3], values[1], values[8]],
                [values[4], values[6], values[2]],
            ],
            dtype=float,
        )
    else:
        raise ValueError(f"Unsupported GRO box with {len(values)} values")
    return coordinates, box


def _read_topology_impropers(
    path: Path,
) -> tuple[dict[int, dict[str, Any]], list[tuple[int, int, int, int, str]]]:
    atoms: dict[int, dict[str, Any]] = {}
    bonds: set[frozenset[int]] = set()
    raw_impropers: list[tuple[int, int, int, int, str]] = []
    section = ""
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line:
            continue
        if line.startswith("[") and line.endswith("]"):
            section = line.strip("[]").strip().lower()
            continue
        parts = line.split()
        if section == "atoms" and len(parts) >= 5:
            try:
                atom_id = int(parts[0])
                residue_id = int(parts[2])
            except ValueError:
                continue
            atoms[atom_id] = {
                "residue_id": residue_id,
                "residue_name": parts[3],
                "atom_name": parts[4],
            }
        elif section == "bonds" and len(parts) >= 2:
            try:
                bonds.add(frozenset((int(parts[0]), int(parts[1]))))
            except ValueError:
                continue
        elif section == "dihedrals" and len(parts) >= 6:
            macro = next((token for token in parts[4:] if token in PLANARITY_MACROS), None)
            if macro is None:
                continue
            try:
                atom_ids = tuple(int(value) for value in parts[:4])
            except ValueError:
                continue
            raw_impropers.append((*atom_ids, macro))

    impropers: list[tuple[int, int, int, int, str]] = []
    for *atom_ids, macro in raw_impropers:
        centers = [
            candidate
            for candidate in atom_ids
            if all(
                frozenset((candidate, other)) in bonds
                for other in atom_ids
                if other != candidate
            )
        ]
        if len(centers) != 1:
            raise ValueError(
                "Expected one graph-defined improper center for "
                f"{atom_ids}, found {centers}"
            )
        center = centers[0]
        outer = [atom_id for atom_id in atom_ids if atom_id != center]
        impropers.append((outer[0], outer[1], center, outer[2], macro))
    return atoms, impropers


def _mic(vector: np.ndarray, box: np.ndarray, inverse_box: np.ndarray) -> np.ndarray:
    fractional = vector @ inverse_box
    fractional -= np.round(fractional)
    return fractional @ box


def run_planarity_qc(
    workdir: Path,
    *,
    gro: str,
    top: str = "topol.top",
    prefix: str,
    warning_threshold_a: float = 0.10,
    failure_threshold_a: float = 0.25,
) -> dict[str, Any]:
    coordinates, box = _read_gro(workdir / gro)
    inverse_box = np.linalg.inv(box)
    atoms, impropers = _read_topology_impropers(workdir / top)
    rows: list[dict[str, Any]] = []
    for a, b, center, out, macro in impropers:
        if max(a, b, center, out) > len(coordinates):
            raise ValueError("Improper atom index exceeds coordinate atom count")
        origin = coordinates[center - 1]
        va = _mic(coordinates[a - 1] - origin, box, inverse_box)
        vb = _mic(coordinates[b - 1] - origin, box, inverse_box)
        vo = _mic(coordinates[out - 1] - origin, box, inverse_box)
        normal = np.cross(va, vb)
        normal_norm = float(np.linalg.norm(normal))
        if normal_norm < 1.0e-10:
            distance_a = math.inf
        else:
            distance_a = abs(float(np.dot(vo, normal / normal_norm))) * 10.0
        status = (
            "fail"
            if distance_a > failure_threshold_a
            else "warn"
            if distance_a > warning_threshold_a
            else "pass"
        )
        center_atom = atoms.get(center, {})
        rows.append(
            {
                "atom_a": a,
                "atom_b": b,
                "center_atom": center,
                "out_of_plane_atom": out,
                "residue_id": center_atom.get("residue_id", ""),
                "residue_name": center_atom.get("residue_name", ""),
                "center_atom_name": center_atom.get("atom_name", ""),
                "improper_macro": macro,
                "chemical_class": PLANARITY_MACROS[macro],
                "out_of_plane_distance_A": distance_a,
                "status": status,
            }
        )

    csv_path = workdir / f"{prefix}_planarity_qc.csv"
    fields = list(rows[0]) if rows else [
        "atom_a",
        "atom_b",
        "center_atom",
        "out_of_plane_atom",
        "residue_id",
        "residue_name",
        "center_atom_name",
        "improper_macro",
        "chemical_class",
        "out_of_plane_distance_A",
        "status",
    ]
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    fail_count = sum(row["status"] == "fail" for row in rows)
    warning_count = sum(row["status"] == "warn" for row in rows)
    audit = {
        "created_at": utc_timestamp(),
        "gro": str(workdir / gro),
        "topology": str(workdir / top),
        "improper_count": len(rows),
        "aromatic_count": sum(row["chemical_class"] == "aromatic" for row in rows),
        "carbonyl_count": sum(row["chemical_class"] == "carbonyl" for row in rows),
        "warning_threshold_A": warning_threshold_a,
        "failure_threshold_A": failure_threshold_a,
        "warning_count": warning_count,
        "failure_count": fail_count,
        "maximum_out_of_plane_distance_A": (
            max(float(row["out_of_plane_distance_A"]) for row in rows)
            if rows
            else None
        ),
        "csv": str(csv_path),
        "accepted": bool(rows) and fail_count == 0,
    }
    write_json(workdir / f"{prefix}_planarity_qc.json", audit)
    return audit
