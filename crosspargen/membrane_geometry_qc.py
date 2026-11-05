from __future__ import annotations

import csv
import json
import math
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np

from .audit import utc_timestamp


def _clean(line: str) -> str:
    return line.split(";", 1)[0].strip()


def _read_gro(path: Path) -> tuple[dict[int, dict[str, Any]], np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    atom_count = int(lines[1].strip())
    atoms: dict[int, dict[str, Any]] = {}
    for raw in lines[2 : 2 + atom_count]:
        atom_id = int(raw[15:20])
        atoms[atom_id] = {
            "atom_id": atom_id,
            "residue_id": int(raw[0:5]),
            "residue_name": raw[5:10].strip(),
            "atom_name": raw[10:15].strip(),
            "xyz_nm": np.array(
                [float(raw[20:28]), float(raw[28:36]), float(raw[36:44])],
                dtype=float,
            ),
        }
    box_values = [float(value) for value in lines[2 + atom_count].split()]
    if len(box_values) != 3:
        raise ValueError("membrane visual QC currently expects an orthorhombic GRO box")
    return atoms, np.array(box_values, dtype=float)


def _read_gro_raw(path: Path) -> tuple[list[str], int, np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    atom_count = int(lines[1].strip())
    box_values = [float(value) for value in lines[2 + atom_count].split()]
    if len(box_values) != 3:
        raise ValueError("membrane visual unwrap currently expects an orthorhombic GRO box")
    return lines, atom_count, np.array(box_values, dtype=float)


def _read_top(path: Path) -> tuple[dict[int, dict[str, Any]], list[tuple[int, int]], dict[int, set[int]]]:
    atoms: dict[int, dict[str, Any]] = {}
    bonds: list[tuple[int, int]] = []
    graph: dict[int, set[int]] = defaultdict(set)
    section = ""
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = _clean(raw)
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
                "atom_type": parts[1],
                "residue_id": residue_id,
                "residue_name": parts[3],
                "atom_name": parts[4],
            }
        elif section == "bonds" and len(parts) >= 2:
            try:
                ai = int(parts[0])
                aj = int(parts[1])
            except ValueError:
                continue
            bonds.append((ai, aj))
            graph[ai].add(aj)
            graph[aj].add(ai)
    return atoms, bonds, graph


def _mic_delta(delta: np.ndarray, box: np.ndarray, *, dimensions: str) -> np.ndarray:
    out = np.array(delta, dtype=float)
    if "x" in dimensions and box[0] > 0:
        out[0] -= box[0] * round(out[0] / box[0])
    if "y" in dimensions and box[1] > 0:
        out[1] -= box[1] * round(out[1] / box[1])
    if "z" in dimensions and box[2] > 0:
        out[2] -= box[2] * round(out[2] / box[2])
    return out


def _distance(delta: np.ndarray) -> float:
    return float(np.linalg.norm(delta))


def _element(atom_name: str, atom_type: str = "") -> str:
    token = atom_name.strip()
    if not token:
        token = atom_type.strip()
    letters = "".join(ch for ch in token if ch.isalpha())
    return letters[:1].upper() if letters else ""


def _find_complete_aromatic_like_rings(
    top_atoms: dict[int, dict[str, Any]],
    graph: dict[int, set[int]],
    ring_sizes: tuple[int, ...] = (5, 6),
) -> list[tuple[int, ...]]:
    candidates = {
        atom_id
        for atom_id, atom in top_atoms.items()
        if _element(atom.get("atom_name", ""), atom.get("atom_type", "")) in {"C", "N"}
        and len(graph.get(atom_id, set())) >= 2
        # Explicit tetra-coordinate carbon cannot be an aromatic sp2 center.
        # This only filters planarity candidates; piercing checks use all rings.
        and not (
            _element(atom.get("atom_name", ""), atom.get("atom_type", "")) == "C"
            and len(graph.get(atom_id, set())) >= 4
        )
    }
    rings: set[tuple[int, ...]] = set()
    for ring_size in ring_sizes:
        for start in sorted(candidates):
            stack: list[tuple[int, list[int]]] = [(start, [start])]
            while stack:
                current, path = stack.pop()
                if len(path) == ring_size:
                    if start in graph[current]:
                        ring = tuple(sorted(path))
                        induced_edges = sum(
                            atom_j in graph[atom_i]
                            for index, atom_i in enumerate(ring)
                            for atom_j in ring[index + 1 :]
                        )
                        if induced_edges == ring_size:
                            rings.add(ring)
                    continue
                for nxt in graph[current]:
                    if nxt < start or nxt not in candidates or nxt in path:
                        continue
                    stack.append((nxt, [*path, nxt]))
    return sorted(rings)


def _ring_planarity_rows(
    gro_atoms: dict[int, dict[str, Any]],
    top_atoms: dict[int, dict[str, Any]],
    graph: dict[int, set[int]],
    box: np.ndarray,
    *,
    dimensions: str,
    warning_threshold_a: float,
    failure_threshold_a: float,
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for ring in _find_complete_aromatic_like_rings(top_atoms, graph):
        if any(atom_id not in gro_atoms for atom_id in ring):
            continue
        origin = gro_atoms[ring[0]]["xyz_nm"]
        points = [origin]
        for atom_id in ring[1:]:
            points.append(origin + _mic_delta(gro_atoms[atom_id]["xyz_nm"] - origin, box, dimensions=dimensions))
        coords = np.vstack(points)
        centroid = coords.mean(axis=0)
        _, _, vh = np.linalg.svd(coords - centroid)
        normal = vh[-1]
        distances_a = np.abs((coords - centroid) @ normal) * 10.0
        max_distance_a = float(distances_a.max())
        ring_residues = sorted({top_atoms[atom_id]["residue_id"] for atom_id in ring})
        rows.append(
            {
                "ring_atoms": " ".join(str(atom_id) for atom_id in ring),
                "residue_ids": " ".join(str(value) for value in ring_residues),
                "residue_names": " ".join(sorted({top_atoms[atom_id]["residue_name"] for atom_id in ring})),
                "max_out_of_plane_A": max_distance_a,
                "status": (
                    "fail"
                    if max_distance_a > failure_threshold_a
                    else "warn"
                    if max_distance_a > warning_threshold_a
                    else "pass"
                ),
            }
        )
    return rows


def write_xy_unwrapped_gro_for_visualization(
    workdir: Path,
    *,
    gro: str,
    top: str = "topol.top",
    output: str | None = None,
) -> dict[str, Any]:
    """Write an xy-unwrapped copy for visual inspection only.

    The production membrane remains xy-periodic.  This helper removes misleading
    long visual bonds across x/y box boundaries by rebuilding bonded components
    with minimum-image x/y bond vectors while preserving non-periodic z.
    """

    gro_path = workdir / gro
    lines, atom_count, box = _read_gro_raw(gro_path)
    gro_atoms, _ = _read_gro(gro_path)
    _, _, graph = _read_top(workdir / top)
    unwrapped: dict[int, np.ndarray] = {}
    component_count = 0
    for start in sorted(gro_atoms):
        if start in unwrapped:
            continue
        component_count += 1
        unwrapped[start] = np.array(gro_atoms[start]["xyz_nm"], dtype=float)
        queue = [start]
        while queue:
            current = queue.pop(0)
            for neighbor in sorted(graph.get(current, set())):
                if neighbor not in gro_atoms or neighbor in unwrapped:
                    continue
                raw_delta = gro_atoms[neighbor]["xyz_nm"] - gro_atoms[current]["xyz_nm"]
                delta = _mic_delta(raw_delta, box, dimensions="xy")
                unwrapped[neighbor] = unwrapped[current] + delta
                queue.append(neighbor)

    for atom_id, atom in gro_atoms.items():
        if atom_id not in unwrapped:
            unwrapped[atom_id] = np.array(atom["xyz_nm"], dtype=float)

    output_name = output or f"{Path(gro).stem}_xy_unwrapped_for_visual.gro"
    output_path = workdir / output_name
    body: list[str] = []
    for raw in lines[2 : 2 + atom_count]:
        atom_id = int(raw[15:20])
        xyz = unwrapped[atom_id]
        body.append(f"{raw[:20]}{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{raw[44:]}")
    output_path.write_text(
        "\n".join([lines[0] + " xy-unwrapped-for-visualization", lines[1], *body, lines[2 + atom_count]]) + "\n",
        encoding="utf-8",
    )
    xs = [float(value[0]) for value in unwrapped.values()]
    ys = [float(value[1]) for value in unwrapped.values()]
    zs = [float(value[2]) for value in unwrapped.values()]
    audit = {
        "created_at": utc_timestamp(),
        "source_gro": str(gro_path),
        "top": str(workdir / top),
        "output_gro": str(output_path),
        "purpose": "visualization_only_xy_unwrapped_copy",
        "component_count": component_count,
        "atom_count": atom_count,
        "original_box_nm": [float(value) for value in box],
        "coordinate_span_nm": {
            "x_min": min(xs),
            "x_max": max(xs),
            "y_min": min(ys),
            "y_max": max(ys),
            "z_min": min(zs),
            "z_max": max(zs),
        },
    }
    (workdir / f"{Path(output_name).stem}_audit.json").write_text(
        json.dumps(audit, indent=2) + "\n",
        encoding="utf-8",
    )
    return audit


def run_membrane_visual_geometry_qc(
    workdir: Path,
    *,
    gro: str,
    top: str = "topol.top",
    prefix: str = "membrane_visual_geometry_qc",
    pbc_dimensions: str = "xy",
    direct_warn_a: float = 8.0,
    z_bond_warn_a: float = 4.0,
    out_of_box_tol_nm: float = 5.1e-4,
    ring_planarity_warning_a: float = 0.10,
    ring_planarity_failure_a: float = 0.25,
) -> dict[str, Any]:
    if ring_planarity_warning_a < 0.0:
        raise ValueError("ring_planarity_warning_a must be non-negative")
    if ring_planarity_failure_a <= ring_planarity_warning_a:
        raise ValueError(
            "ring_planarity_failure_a must exceed ring_planarity_warning_a"
        )
    gro_atoms, box = _read_gro(workdir / gro)
    top_atoms, bonds, graph = _read_top(workdir / top)
    bond_rows: list[dict[str, Any]] = []
    for ai, aj in bonds:
        if ai not in gro_atoms or aj not in gro_atoms:
            continue
        direct_delta = gro_atoms[ai]["xyz_nm"] - gro_atoms[aj]["xyz_nm"]
        xy_mic_delta = _mic_delta(direct_delta, box, dimensions=pbc_dimensions)
        direct_a = _distance(direct_delta) * 10.0
        xy_mic_a = _distance(xy_mic_delta) * 10.0
        dz_direct_a = abs(float(direct_delta[2])) * 10.0
        crosses_z_direct = dz_direct_a > z_bond_warn_a
        visual_cross_box = direct_a > direct_warn_a and xy_mic_a < direct_a - 1.0
        if crosses_z_direct or visual_cross_box:
            ti = top_atoms.get(ai, {})
            tj = top_atoms.get(aj, {})
            bond_rows.append(
                {
                    "atom_i": ai,
                    "atom_j": aj,
                    "residue_i": ti.get("residue_name", ""),
                    "residue_id_i": ti.get("residue_id", ""),
                    "name_i": ti.get("atom_name", ""),
                    "residue_j": tj.get("residue_name", ""),
                    "residue_id_j": tj.get("residue_id", ""),
                    "name_j": tj.get("atom_name", ""),
                    "direct_distance_A": direct_a,
                    "xy_mic_distance_A": xy_mic_a,
                    "direct_dz_A": dz_direct_a,
                    "visual_cross_box": visual_cross_box,
                    "crosses_z_direct": crosses_z_direct,
                }
            )
    bond_rows.sort(key=lambda row: (float(row["direct_dz_A"]), float(row["direct_distance_A"])), reverse=True)

    out_rows: list[dict[str, Any]] = []
    for atom_id, atom in gro_atoms.items():
        xyz = atom["xyz_nm"]
        outside_axes = [
            axis
            for axis, value, length in zip("xyz", xyz, box)
            if value < -out_of_box_tol_nm or value > length + out_of_box_tol_nm
        ]
        if outside_axes:
            periodic_outside_axes = [axis for axis in outside_axes if axis in pbc_dimensions]
            nonperiodic_outside_axes = [
                axis for axis in outside_axes if axis not in pbc_dimensions
            ]
            top_atom = top_atoms.get(atom_id, {})
            out_rows.append(
                {
                    "atom_id": atom_id,
                    "residue_id": top_atom.get("residue_id", atom.get("residue_id", "")),
                    "residue_name": top_atom.get("residue_name", atom.get("residue_name", "")),
                    "atom_name": top_atom.get("atom_name", atom.get("atom_name", "")),
                    "x_nm": float(xyz[0]),
                    "y_nm": float(xyz[1]),
                    "z_nm": float(xyz[2]),
                    "outside_axes": "".join(outside_axes),
                    "periodic_outside_axes": "".join(periodic_outside_axes),
                    "nonperiodic_outside_axes": "".join(nonperiodic_outside_axes),
                }
            )

    ring_rows = _ring_planarity_rows(
        gro_atoms,
        top_atoms,
        graph,
        box,
        dimensions=pbc_dimensions,
        warning_threshold_a=ring_planarity_warning_a,
        failure_threshold_a=ring_planarity_failure_a,
    )
    paths = {
        "bond_csv": workdir / f"{prefix}_direct_bond_qc.csv",
        "out_of_box_csv": workdir / f"{prefix}_out_of_box_atoms.csv",
        "ring_planarity_csv": workdir / f"{prefix}_ring_planarity_qc.csv",
        "summary_json": workdir / f"{prefix}.json",
    }
    for key, rows in [
        ("bond_csv", bond_rows),
        ("out_of_box_csv", out_rows),
        ("ring_planarity_csv", ring_rows),
    ]:
        with paths[key].open("w", encoding="utf-8", newline="") as handle:
            if rows:
                writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
            else:
                handle.write("\n")

    periodic_out_rows = [row for row in out_rows if row["periodic_outside_axes"]]
    nonperiodic_out_rows = [
        row for row in out_rows if row["nonperiodic_outside_axes"]
    ]
    z_is_periodic = "z" in pbc_dimensions
    hard_z_crossing_count = (
        0
        if z_is_periodic
        else sum(bool(row["crosses_z_direct"]) for row in bond_rows)
    )
    ring_planarity_applicable = bool(ring_rows)
    ring_planarity_passed = all(
        row["status"] != "fail" for row in ring_rows
    )
    if not ring_planarity_applicable:
        ring_planarity_status = "not_applicable_no_supported_rings"
    elif ring_planarity_passed:
        ring_planarity_status = "passed"
    else:
        ring_planarity_status = "failed"
    summary = {
        "created_at": utc_timestamp(),
        "gro": str(workdir / gro),
        "top": str(workdir / top),
        "pbc_dimensions": pbc_dimensions,
        "out_of_box_tolerance_nm": out_of_box_tol_nm,
        "box_nm": [float(value) for value in box],
        "bond_count_checked": len(bonds),
        "direct_bond_warning_count": len(bond_rows),
        "z_crossing_bond_count": sum(bool(row["crosses_z_direct"]) for row in bond_rows),
        "hard_nonperiodic_z_crossing_bond_count": hard_z_crossing_count,
        "visual_cross_box_bond_count": sum(bool(row["visual_cross_box"]) for row in bond_rows),
        "out_of_box_atom_count": len(out_rows),
        "periodic_out_of_primary_cell_atom_count": len(periodic_out_rows),
        "nonperiodic_out_of_box_atom_count": len(nonperiodic_out_rows),
        "ring_count": len(ring_rows),
        "ring_planarity_warning_threshold_A": ring_planarity_warning_a,
        "ring_planarity_failure_threshold_A": ring_planarity_failure_a,
        "ring_planarity_warn_count": sum(row["status"] == "warn" for row in ring_rows),
        "ring_planarity_fail_count": sum(row["status"] == "fail" for row in ring_rows),
        "ring_planarity_applicable": ring_planarity_applicable,
        "ring_planarity_passed": ring_planarity_passed,
        "ring_planarity_status": ring_planarity_status,
        "max_direct_bond_distance_A": max((float(row["direct_distance_A"]) for row in bond_rows), default=0.0),
        "max_direct_z_bond_delta_A": max((float(row["direct_dz_A"]) for row in bond_rows), default=0.0),
        "max_ring_out_of_plane_A": max((float(row["max_out_of_plane_A"]) for row in ring_rows), default=None),
        "csv": {key: str(value) for key, value in paths.items() if key.endswith("_csv")},
        "accepted_membrane_geometry": (
            hard_z_crossing_count == 0
            and not nonperiodic_out_rows
            and ring_planarity_passed
        ),
        "accepted_visual_geometry": (
            not bond_rows
            and not out_rows
            and ring_planarity_passed
        ),
        "interpretation": (
            f"Cross-box bonds along {pbc_dimensions} are periodic and coordinates "
            "outside periodic primary-cell axes are audited separately from hard "
            "nonperiodic-axis/ring-planarity failures"
        ),
    }
    paths["summary_json"].write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary
