#!/usr/bin/env python3
"""Audit direct-BOSS parameter coverage and a LigParGen control numerically."""

from __future__ import annotations

import argparse
import collections
import json
import re
from pathlib import Path


ATOM_LINE = re.compile(
    r"^\s*(\d+)\s+(\S+)\s+(-?\d+)\s+(-?\d+)\s+(\d+)\s+"
    r"([-+0-9.Ee]+)\s+(\d+)\s+([-+0-9.Ee]+)\s+(\d+)\s+([-+0-9.Ee]+)"
)
NONBONDED_ROW = re.compile(
    r"^\s*(?:(\S+)\s+)?(\d+)\s+([-+0-9.Ee]+)\s+([-+0-9.Ee]+)\s+"
    r"([-+0-9.Ee]+)\s+([-+0-9.Ee]+)\s+All Solutes\s*$"
)


def canonical(values: tuple[int, ...]) -> tuple[int, ...]:
    reverse = tuple(reversed(values))
    return min(values, reverse)


def section(lines: list[str], start: str, end: str) -> list[str]:
    first = next(i for i, line in enumerate(lines) if start in line)
    last = next(i for i, line in enumerate(lines[first + 1 :], first + 1) if end in line)
    return lines[first + 1 : last]


def parse_zmat(path: Path) -> dict[str, object]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    atoms: dict[int, dict[str, object]] = {}
    for line in lines[1:]:
        match = ATOM_LINE.match(line)
        if not match:
            break
        index = int(match.group(1))
        atoms[index] = {
            "symbol": match.group(2),
            "parent": int(match.group(5)),
            "angle_parent": int(match.group(7)),
            "dihedral_parent": int(match.group(9)),
        }

    real = {index for index, atom in atoms.items() if str(atom["symbol"]).upper() not in {"X", "DUM"}}
    bonds: set[tuple[int, int]] = set()
    for index in real:
        parent = int(atoms[index]["parent"])
        if parent in real:
            bonds.add(tuple(sorted((index, parent))))

    add_bonds = section(lines, "Additional Bonds follow", "Harmonic Constraints follow")
    for line in add_bonds:
        fields = line.split()
        if len(fields) >= 2 and fields[0].isdigit() and fields[1].isdigit():
            pair = tuple(sorted((int(fields[0]), int(fields[1]))))
            if set(pair) <= real:
                bonds.add(pair)

    neighbors: dict[int, set[int]] = {index: set() for index in real}
    for left, right in bonds:
        neighbors[left].add(right)
        neighbors[right].add(left)

    angles: set[tuple[int, int, int]] = set()
    for center, adjacent in neighbors.items():
        ordered = sorted(adjacent)
        for offset, left in enumerate(ordered):
            for right in ordered[offset + 1 :]:
                angles.add((left, center, right))

    propers: set[tuple[int, int, int, int]] = set()
    for middle_left, middle_right in bonds:
        for outer_left in neighbors[middle_left] - {middle_right}:
            for outer_right in neighbors[middle_right] - {middle_left}:
                propers.add(canonical((outer_left, middle_left, middle_right, outer_right)))

    return {
        "lines": lines,
        "atoms": atoms,
        "real": real,
        "bonds": bonds,
        "angles": angles,
        "propers": propers,
    }


def parse_nonbonded(lines: list[str], real: set[int]) -> dict[int, tuple[str, float, float]]:
    rows: dict[int, tuple[str, float, float]] = {}
    for line in section(lines, "OPLS Force Field Parameters", "Net Charge"):
        match = NONBONDED_ROW.match(line)
        if not match:
            continue
        index = int(match.group(2))
        if index in real:
            rows[index] = (match.group(1) or "", float(match.group(4)), float(match.group(5)))
    return rows


def parse_bonds(lines: list[str], expected: set[tuple[int, int]]) -> dict[tuple[int, int], tuple[float, float]]:
    rows: dict[tuple[int, int], tuple[float, float]] = {}
    for line in section(lines, "Bond Stretching Parameters", "Angle Bending Parameters"):
        fields = line.split()
        if len(fields) < 4 or not fields[0].isdigit() or not fields[1].isdigit():
            continue
        pair = tuple(sorted((int(fields[0]), int(fields[1]))))
        if pair in expected:
            rows[pair] = (float(fields[2]), float(fields[3]))
    return rows


def parse_angles(lines: list[str], expected: set[tuple[int, int, int]]) -> dict[tuple[int, int, int], tuple[float, float]]:
    rows: dict[tuple[int, int, int], tuple[float, float]] = {}
    for line in section(lines, "Angle Bending Parameters", "Dipole Moment"):
        fields = line.split()
        if len(fields) < 5 or not all(value.isdigit() for value in fields[:3]):
            continue
        triplet = (int(fields[0]), int(fields[1]), int(fields[2]))
        key = canonical(triplet)
        if key in {canonical(value) for value in expected}:
            rows[key] = (float(fields[3]), float(fields[4]))
    return rows


def parse_dihedrals_from_sum(zmat: dict[str, object], path: Path) -> dict[tuple[int, int, int, int], tuple[int, int]]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    atoms = zmat["atoms"]
    real = zmat["real"]
    rows: dict[tuple[int, int, int, int], tuple[int, int]] = {}
    for line in section(lines, "Variable Dihedrals follow", "Additional Dihedrals follow"):
        fields = line.split()
        if len(fields) < 3 or not all(value.lstrip("-").isdigit() for value in fields[:3]):
            continue
        atom = int(fields[0])
        if atom not in atoms:
            continue
        entry = atoms[atom]
        quartet = (atom, int(entry["parent"]), int(entry["angle_parent"]), int(entry["dihedral_parent"]))
        if set(quartet) <= real:
            rows[canonical(quartet)] = (int(fields[1]), int(fields[2]))
    for line in section(lines, "Additional Dihedrals follow", "Domain Definitions follow"):
        fields = line.split()
        if len(fields) >= 6 and all(value.lstrip("-").isdigit() for value in fields[:6]):
            quartet = tuple(int(value) for value in fields[:4])
            if set(quartet) <= real:
                rows[canonical(quartet)] = (int(fields[4]), int(fields[5]))
    return rows


def torsion_signatures(lines: list[str]) -> collections.Counter[tuple[object, ...]]:
    signatures: collections.Counter[tuple[object, ...]] = collections.Counter()
    for line in section(lines, "Dihedral", "Bond Stretching Parameters"):
        if "All Solutes" not in line:
            continue
        fields = line.replace("All Solutes", "").split()
        if len(fields) < 12 or not all(value.lstrip("-").isdigit() for value in fields[:4]):
            continue
        # Delta is a BOSS conformational-search step size, not an OPLS force-field
        # parameter. LigParGen and direct ZMAT construction can choose different
        # Delta values while using identical torsion types and Fourier terms.
        signatures[(int(fields[2]), int(fields[3]), *(round(float(value), 6) for value in fields[4:8]))] += 1
    return signatures


def numeric_signatures(values: dict[object, tuple[float, ...]], ndigits: int = 6) -> collections.Counter[tuple[float, ...]]:
    return collections.Counter(tuple(round(item, ndigits) for item in value) for value in values.values())


def parse_itp(path: Path) -> dict[str, object]:
    sections: dict[str, list[list[str]]] = collections.defaultdict(list)
    current = ""
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw.split(";", 1)[0].strip()
        match = re.fullmatch(r"\[\s*([^]]+?)\s*\]", line)
        if match:
            current = match.group(1).strip().lower()
            continue
        if line:
            sections[current].append(line.split())

    atomtypes = collections.Counter(
        (fields[1], round(float(fields[5]), 6), round(float(fields[6]), 6))
        for fields in sections["atomtypes"]
        if len(fields) >= 7
    )
    bonds = collections.Counter(
        (round(float(fields[3]), 6), round(float(fields[4]), 3))
        for fields in sections["bonds"]
        if len(fields) >= 5
    )
    angles = collections.Counter(
        (round(float(fields[4]), 6), round(float(fields[5]), 3))
        for fields in sections["angles"]
        if len(fields) >= 6
    )
    rb = collections.Counter(
        tuple(round(float(value), 3) for value in fields[5:11])
        for fields in sections["dihedrals"]
        if len(fields) >= 11 and fields[4] == "3"
    )
    defaults = sections["defaults"][0] if sections["defaults"] else []
    return {"atomtypes": atomtypes, "bonds": bonds, "angles": angles, "rb": rb, "defaults": defaults}


def boss_to_gromacs(
    lig_nb: dict[int, tuple[str, float, float]],
    lig_bonds: dict[int, tuple[float, float]],
    lig_angles: dict[int, tuple[float, float]],
    lig_torsions: collections.Counter[tuple[object, ...]],
) -> dict[str, collections.Counter[tuple[object, ...]]]:
    atomtypes = collections.Counter(
        (atom_class, round(sigma / 10.0, 6), round(epsilon * 4.184, 6))
        for atom_class, sigma, epsilon in lig_nb.values()
    )
    bonds = collections.Counter(
        (round(r0 / 10.0, 6), round(force * 2.0 * 4.184 * 100.0, 3))
        for r0, force in lig_bonds.values()
    )
    angles = collections.Counter(
        (round(theta, 6), round(force * 2.0 * 4.184, 3))
        for theta, force in lig_angles.values()
    )
    rb: collections.Counter[tuple[object, ...]] = collections.Counter()
    for signature, count in lig_torsions.items():
        _, _, v1, v2, v3, v4 = signature
        coefficients = (
            v2 + 0.5 * (v1 + v3),
            0.5 * (-v1 + 3.0 * v3),
            -v2 + 4.0 * v4,
            -2.0 * v3,
            -4.0 * v4,
            0.0,
        )
        rb[tuple(round(value * 4.184, 3) for value in coefficients)] += count
    return {"atomtypes": atomtypes, "bonds": bonds, "angles": angles, "rb": rb}


def audit_run(path: Path) -> dict[str, object]:
    zmat = parse_zmat(path / "ZMAT")
    out_lines = (path / "out").read_text(encoding="utf-8", errors="replace").splitlines()
    real = zmat["real"]
    expected_bonds = zmat["bonds"]
    expected_angles = {canonical(value) for value in zmat["angles"]}
    expected_propers = zmat["propers"]
    nonbonded = parse_nonbonded(out_lines, real)
    bonds = parse_bonds(out_lines, expected_bonds)
    angles = parse_angles(out_lines, zmat["angles"])
    propers = parse_dihedrals_from_sum(zmat, path / "sum")

    warning_terms = re.compile(
        r"\b(?:warning|missing|unknown|unassigned|failed|default|generic|fallback|"
        r"not found|too many|maximum|limit|estimated?|check)\b",
        re.IGNORECASE,
    )
    strict_findings: list[dict[str, object]] = []
    for name in ("out", "boss.stdout", "boss.stderr", "typeqlj.stdout", "typeqlj.stderr"):
        for number, line in enumerate((path / name).read_text(encoding="utf-8", errors="replace").splitlines(), 1):
            if warning_terms.search(line) and "Checking for potential problems" not in line:
                strict_findings.append({"file": name, "line": number, "text": line.strip()})

    exact_match_ambiguities = [
        {"line": number, "text": line.strip()}
        for number, line in enumerate(out_lines, 1)
        if "exact matches" in line.lower()
    ]
    missing = {
        "nonbonded_atoms": sorted(real - set(nonbonded)),
        "bonds": [list(value) for value in sorted(expected_bonds - set(bonds))],
        "angles": [list(value) for value in sorted(expected_angles - set(angles))],
        "propers": [list(value) for value in sorted(expected_propers - set(propers))],
    }
    invalid_propers = [list(value) for value in sorted(set(propers) - expected_propers)]
    zero_parameter_rows = {
        "nonbonded": [index for index, (_, sigma, epsilon) in nonbonded.items() if sigma == 0.0 or epsilon == 0.0],
        "bonds": [list(key) for key, value in bonds.items() if value[0] == 0.0 or value[1] == 0.0],
        "angles": [list(key) for key, value in angles.items() if value[0] == 0.0 or value[1] == 0.0],
        "proper_type": [list(key) for key, value in propers.items() if 0 in value],
    }
    complete = (
        not any(missing.values())
        and not invalid_propers
        and not any(zero_parameter_rows.values())
        and not strict_findings
        and (path / "boss.returncode").read_text().strip() == "0"
    )
    return {
        "run_dir": str(path.resolve()),
        "counts": {
            "real_atoms": len(real),
            "expected_bonds": len(expected_bonds),
            "observed_bonds": len(bonds),
            "expected_angles": len(expected_angles),
            "observed_angles": len(angles),
            "expected_propers": len(expected_propers),
            "observed_propers": len(propers),
            "expected_chemical_impropers": 0,
            "observed_nonproper_dihedrals": len(set(propers) - expected_propers),
        },
        "atom_classes": dict(sorted(collections.Counter(value[0] for value in nonbonded.values()).items())),
        "missing": missing,
        "invalid_propers": invalid_propers,
        "zero_parameter_rows": zero_parameter_rows,
        "strict_findings": strict_findings,
        "duplicate_exact_match_messages": exact_match_ambiguities,
        "complete": complete,
        "_comparison": {
            "nonbonded": collections.Counter((value[0], round(value[1], 6), round(value[2], 6)) for value in nonbonded.values()),
            "bonds": numeric_signatures(bonds),
            "angles": numeric_signatures(angles),
            "torsions": torsion_signatures(out_lines),
        },
    }


def json_counter(counter: collections.Counter[tuple[object, ...]]) -> dict[str, int]:
    return {"|".join(str(value) for value in key): count for key, count in sorted(counter.items(), key=lambda item: str(item[0]))}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--target-run", type=Path, required=True)
    parser.add_argument("--control-run", type=Path, required=True)
    parser.add_argument("--ligpargen-control-out", type=Path, required=True)
    parser.add_argument("--ligpargen-control-itp", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    target = audit_run(args.target_run)
    control = audit_run(args.control_run)
    lig_lines = args.ligpargen_control_out.read_text(encoding="utf-8", errors="replace").splitlines()
    lig_real = set(range(4, 36))
    lig_nb = parse_nonbonded(lig_lines, lig_real)
    # Parse all positive-valued rows for signature comparison; atom ordering differs.
    lig_bond_section = section(lig_lines, "Bond Stretching Parameters", "Angle Bending Parameters")
    lig_bond_values: dict[int, tuple[float, float]] = {}
    for number, line in enumerate(lig_bond_section):
        fields = line.split()
        if len(fields) >= 4 and fields[0].isdigit() and fields[1].isdigit():
            values = (float(fields[2]), float(fields[3]))
            if values[0] > 0.0 and values[1] > 0.0 and {int(fields[0]), int(fields[1])} <= lig_real:
                lig_bond_values[number] = values
    lig_angle_values: dict[int, tuple[float, float]] = {}
    for number, line in enumerate(section(lig_lines, "Angle Bending Parameters", "Dipole Moment")):
        fields = line.split()
        if len(fields) >= 5 and all(value.isdigit() for value in fields[:3]):
            values = (float(fields[3]), float(fields[4]))
            if values[0] > 0.0 and values[1] > 0.0 and set(map(int, fields[:3])) <= lig_real:
                lig_angle_values[number] = values

    direct_cmp = control.pop("_comparison")
    target.pop("_comparison")
    lig_cmp = {
        "nonbonded": collections.Counter((value[0], round(value[1], 6), round(value[2], 6)) for value in lig_nb.values()),
        "bonds": numeric_signatures(lig_bond_values),
        "angles": numeric_signatures(lig_angle_values),
        "torsions": torsion_signatures(lig_lines),
    }
    comparisons = {
        key: {
            "equal": direct_cmp[key] == lig_cmp[key],
            "direct": json_counter(direct_cmp[key]),
            "ligpargen_boss": json_counter(lig_cmp[key]),
        }
        for key in direct_cmp
    }
    expected_gromacs = boss_to_gromacs(
        lig_nb, lig_bond_values, lig_angle_values, lig_cmp["torsions"]
    )
    observed_gromacs = parse_itp(args.ligpargen_control_itp)
    gromacs_comparisons = {
        key: {
            "equal": expected_gromacs[key] == observed_gromacs[key],
            "boss_converted": json_counter(expected_gromacs[key]),
            "ligpargen_itp": json_counter(observed_gromacs[key]),
        }
        for key in ("atomtypes", "bonds", "angles", "rb")
    }
    expected_defaults = ["1", "3", "yes", "0.5", "0.5"]
    defaults_equal = observed_gromacs["defaults"] == expected_defaults
    result = {
        "success": (
            target["complete"]
            and control["complete"]
            and all(item["equal"] for item in comparisons.values())
            and all(item["equal"] for item in gromacs_comparisons.values())
            and defaults_equal
        ),
        "target_gt200": target,
        "direct_control": control,
        "ligpargen_control": {
            "out": str(args.ligpargen_control_out.resolve()),
            "atom_count": len(lig_nb),
        },
        "control_numeric_comparison": comparisons,
        "gromacs_conversion": {
            "itp": str(args.ligpargen_control_itp.resolve()),
            "comparisons": gromacs_comparisons,
            "defaults": observed_gromacs["defaults"],
            "expected_defaults": expected_defaults,
            "defaults_equal": defaults_equal,
        },
    }
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "success": result["success"],
        "target_counts": target["counts"],
        "target_complete": target["complete"],
        "control_complete": control["complete"],
        "comparisons": {key: value["equal"] for key, value in comparisons.items()},
        "gromacs_conversion": {
            **{key: value["equal"] for key, value in gromacs_comparisons.items()},
            "defaults": defaults_equal,
        },
    }, indent=2))
    raise SystemExit(0 if result["success"] else 1)


if __name__ == "__main__":
    main()
