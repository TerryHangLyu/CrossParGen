#!/usr/bin/env python3
"""Generate and collect RESP charges for the PE C-C smoke-test residues.

The first production-complete PE workflow needs residue charges derived from
methyl-capped quantum models, not temporary alkane debug charges. This script
keeps the residue-to-cap atom mapping explicit and uses ORCA's noninteractive
RESP implementation as the first automated backend.
"""
from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_WORKDIR = ROOT / "pe_cc_smoke" / "resp_work"
REFERENCE_GJF = ROOT / "1R.gjf"
RESIDUES = ("PEH", "PE", "PEU", "PEX", "PED", "PET")
LOCAL_ORCA = Path("/home/terry/Desktop/Software/ORCA_611_geoa/orca")


@dataclass(frozen=True)
class QAtom:
    name: str
    element: str
    x: float
    y: float
    z: float
    role: str


EQUIVALENCE_GROUPS: dict[str, list[list[str]]] = {
    "PEH": [["H11", "H12", "H13"], ["H21", "H22"]],
    "PE": [["H11", "H12"], ["H21", "H22"]],
    "PEU": [["H11", "H12"], ["H21", "H22"]],
    "PEX": [["H21", "H22"]],
    "PED": [["H11", "H12"], ["H21", "H22"]],
    "PET": [["H11", "H12"], ["H21", "H22", "H23"]],
}


def cap_hydrogens(carbon: tuple[float, float, float], label: str, axis: int) -> list[QAtom]:
    x, y, z = carbon
    # Hydrogens only need a reasonable non-overlapping starting geometry; ORCA
    # optimization relaxes these capped alkane fragments before RESP fitting.
    if axis < 0:
        offsets = [(-0.70, 0.86, 0.00), (-0.70, -0.43, 0.75), (-0.70, -0.43, -0.75)]
    elif axis > 0:
        offsets = [(0.70, 0.86, 0.00), (0.70, -0.43, 0.75), (0.70, -0.43, -0.75)]
    else:
        offsets = [(0.86, 0.70, 0.00), (-0.43, 0.70, 0.75), (-0.43, 0.70, -0.75)]
    return [
        QAtom(f"{label}H{i}", "H", x + dx, y + dy, z + dz, "cap")
        for i, (dx, dy, dz) in enumerate(offsets, 1)
    ]


def residue_h(atom: str, carbon: tuple[float, float, float], offset: tuple[float, float, float]) -> QAtom:
    x, y, z = carbon
    dx, dy, dz = offset
    return QAtom(atom, "H", x + dx, y + dy, z + dz, "residue")


def model_atoms(residue: str) -> list[QAtom]:
    atoms: list[QAtom] = []
    if residue == "PEH":
        c1 = (0.0, 0.0, 0.0)
        c2 = (1.54, 0.0, 0.0)
        rc = (3.08, 0.0, 0.0)
        atoms += [QAtom("C1", "C", *c1, "residue"), QAtom("C2", "C", *c2, "residue"), QAtom("RC", "C", *rc, "cap")]
        atoms += [
            residue_h("H11", c1, (-0.70, 0.86, 0.00)),
            residue_h("H12", c1, (-0.70, -0.43, 0.75)),
            residue_h("H13", c1, (-0.70, -0.43, -0.75)),
            residue_h("H21", c2, (0.00, 0.98, 0.45)),
            residue_h("H22", c2, (0.00, -0.98, -0.45)),
        ]
        atoms += cap_hydrogens(rc, "RC", 1)
        return atoms

    if residue in {"PE", "PEU", "PED"}:
        lc = (0.0, 0.0, 0.0)
        c1 = (1.54, 0.0, 0.0)
        c2 = (3.08, 0.0, 0.0)
        rc = (4.62, 0.0, 0.0)
        atoms += [
            QAtom("LC", "C", *lc, "cap"),
            QAtom("C1", "C", *c1, "residue"),
            QAtom("C2", "C", *c2, "residue"),
            QAtom("RC", "C", *rc, "cap"),
        ]
        atoms += cap_hydrogens(lc, "LC", -1)
        atoms += [
            residue_h("H11", c1, (0.00, 0.98, 0.45)),
            residue_h("H12", c1, (0.00, -0.98, -0.45)),
            residue_h("H21", c2, (0.00, 0.98, -0.45)),
            residue_h("H22", c2, (0.00, -0.98, 0.45)),
        ]
        atoms += cap_hydrogens(rc, "RC", 1)
        return atoms

    if residue == "PEX":
        lc = (0.0, 0.0, 0.0)
        c1 = (1.54, 0.0, 0.0)
        c2 = (3.08, 0.0, 0.0)
        rc = (4.62, 0.0, 0.0)
        xc = (1.54, 1.54, 0.0)
        atoms += [
            QAtom("LC", "C", *lc, "cap"),
            QAtom("C1", "C", *c1, "residue"),
            QAtom("C2", "C", *c2, "residue"),
            QAtom("RC", "C", *rc, "cap"),
            QAtom("XC", "C", *xc, "cap"),
        ]
        atoms += cap_hydrogens(lc, "LC", -1)
        atoms += [
            residue_h("H12", c1, (0.00, -0.98, 0.45)),
            residue_h("H21", c2, (0.00, 0.98, -0.45)),
            residue_h("H22", c2, (0.00, -0.98, 0.45)),
        ]
        atoms += cap_hydrogens(rc, "RC", 1)
        atoms += cap_hydrogens(xc, "XC", 0)
        return atoms

    if residue == "PET":
        lc = (0.0, 0.0, 0.0)
        c1 = (1.54, 0.0, 0.0)
        c2 = (3.08, 0.0, 0.0)
        atoms += [QAtom("LC", "C", *lc, "cap"), QAtom("C1", "C", *c1, "residue"), QAtom("C2", "C", *c2, "residue")]
        atoms += cap_hydrogens(lc, "LC", -1)
        atoms += [
            residue_h("H11", c1, (0.00, 0.98, 0.45)),
            residue_h("H12", c1, (0.00, -0.98, -0.45)),
            residue_h("H21", c2, (0.70, 0.86, 0.00)),
            residue_h("H22", c2, (0.70, -0.43, 0.75)),
            residue_h("H23", c2, (0.70, -0.43, -0.75)),
        ]
        return atoms

    raise ValueError(f"Unknown residue: {residue}")


def parse_xyz_coordinates(path: Path, atoms: list[QAtom]) -> list[QAtom]:
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) < len(atoms) + 2:
        raise ValueError(f"XYZ file is too short for {len(atoms)} atoms: {path}")
    updated = []
    for atom, line in zip(atoms, lines[2 : 2 + len(atoms)]):
        parts = line.split()
        if len(parts) < 4:
            raise ValueError(f"Bad XYZ coordinate line in {path}: {line}")
        element = parts[0]
        if element != atom.element:
            raise ValueError(f"Element mismatch in {path} for {atom.name}: {element} != {atom.element}")
        updated.append(QAtom(atom.name, atom.element, float(parts[1]), float(parts[2]), float(parts[3]), atom.role))
    return updated


def atoms_for_input(residue: str, residue_dir: Path, use_current_xyz: bool) -> list[QAtom]:
    atoms = model_atoms(residue)
    xyz = residue_dir / f"{residue}.xyz"
    if use_current_xyz and xyz.exists():
        return parse_xyz_coordinates(xyz, atoms)
    return atoms


def residue_atom_names(residue: str) -> list[str]:
    return [atom.name for atom in model_atoms(residue) if atom.role == "residue"]


def reference_route() -> str:
    for line in REFERENCE_GJF.read_text(encoding="utf-8").splitlines():
        if line.strip().startswith("#"):
            return line.strip()
    return "#p opt freq b3lyp/6-311g(d,p) scrf=(smd,solvent=water)"


def orca_input_text(residue: str, atoms: list[QAtom], nprocs: int, maxcore: int) -> str:
    lines = [
        "! B3LYP 6-311G(d,p) Opt Freq RESP SMD(water) TightSCF",
        f"%pal nprocs {nprocs} end",
        f"%maxcore {maxcore}",
        "%chelpg",
        "  RESPPENALTY HYPERBOLIC",
        "  RESPWA 0.0005",
        "  RESPWB 0.1",
        "end",
        "%geom",
        "  MaxIter 100",
        "end",
        "",
        f"* xyz 0 1",
    ]
    for atom in atoms:
        lines.append(f"  {atom.element:<2s} {atom.x:12.6f} {atom.y:12.6f} {atom.z:12.6f}")
    lines.append("*")
    lines.append("")
    return "\n".join(lines)


def write_xyz(path: Path, atoms: list[QAtom]) -> None:
    lines = [str(len(atoms)), path.stem]
    for atom in atoms:
        lines.append(f"{atom.element:<2s} {atom.x:12.6f} {atom.y:12.6f} {atom.z:12.6f}  # {atom.name} {atom.role}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def generate(workdir: Path, nprocs: int, maxcore: int, residues: list[str], use_current_xyz: bool) -> None:
    workdir.mkdir(parents=True, exist_ok=True)
    mapping_path = workdir / "atom_mapping.json"
    constraints_path = workdir / "charge_constraints.json"
    mappings = json.loads(mapping_path.read_text(encoding="utf-8")) if mapping_path.exists() else {}
    constraints = json.loads(constraints_path.read_text(encoding="utf-8")) if constraints_path.exists() else {}
    for residue in residues:
        residue_dir = workdir / residue
        residue_dir.mkdir(parents=True, exist_ok=True)
        atoms = atoms_for_input(residue, residue_dir, use_current_xyz)
        (residue_dir / f"{residue}.inp").write_text(orca_input_text(residue, atoms, nprocs, maxcore), encoding="utf-8")
        write_xyz(residue_dir / f"{residue}_capped_start.xyz", atoms)
        mappings[residue] = {
            "model_atoms": [
                {"index_1based": i, "name": atom.name, "element": atom.element, "role": atom.role}
                for i, atom in enumerate(atoms, 1)
            ],
            "residue_atoms": residue_atom_names(residue),
            "ignored_cap_atoms": [atom.name for atom in atoms if atom.role == "cap"],
        }
        constraints[residue] = {
            "equivalent_atoms": EQUIVALENCE_GROUPS[residue],
            "mapped_residue_net_charge": 0.0,
            "rounding": "3 decimals; residual after rounding is assigned to C1",
        }

    (workdir / "atom_mapping.json").write_text(json.dumps(mappings, indent=2) + "\n", encoding="utf-8")
    (workdir / "charge_constraints.json").write_text(json.dumps(constraints, indent=2) + "\n", encoding="utf-8")
    (workdir / "method_decision.md").write_text(method_decision_text(nprocs, maxcore), encoding="utf-8")


def method_decision_text(nprocs: int, maxcore: int) -> str:
    multiwfn = shutil.which("Multiwfn") or "/home/terry/Desktop/Software/Multiwfn_3.8_dev_bin_Linux/Multiwfn"
    multiwfn_status = "found" if Path(multiwfn).exists() or shutil.which("Multiwfn") else "not found in PATH"
    return f"""# RESP Method Decision

Reference Gaussian route from `1R.gjf`:

```text
{reference_route()}
```

Automated ORCA route used here:

```text
! B3LYP 6-311G(d,p) Opt Freq RESP SMD(water) TightSCF
%geom
  MaxIter 100
end
```

ORCA resource settings:

```text
nprocs = {nprocs}
maxcore = {maxcore} MB
```

Multiwfn status: `{multiwfn_status}` (`{multiwfn}`)

Multiwfn remains the preferred traditional RESP fitting tool for the larger
workflow. For this smoke workflow, ORCA 6 `!RESP` is used first because it is
noninteractive, reproducible from a single input file, and avoids unvalidated
menu-driving scripts. The fitted ORCA RESP charges are then post-processed with
explicit residue-level equivalence groups and neutral mapped-residue constraints
recorded in `charge_constraints.json`.

Important limitation: ORCA notes that its RESP implementation may not reproduce
other RESP programs exactly because grid choices and multilevel fitting details
can differ. This is acceptable for the current topology smoke test, but the
final general workflow should later validate a Multiwfn or AmberTools RESP path.

Run note: the first `PEX` optimization from the rough hand-built geometry reached
the optimization limit before frequency calculation. The workflow was recovered
by regenerating `PEX.inp` from ORCA's latest `PEX.xyz` geometry with
`--residues PEX --use-current-xyz`; the restarted `PEX` job then converged and
completed the frequency calculation.
"""


def resolve_orca(orca: str) -> str:
    if Path(orca).is_absolute():
        return orca
    if orca == "orca" and LOCAL_ORCA.exists():
        return str(LOCAL_ORCA)
    orca_path = shutil.which(orca)
    if not orca_path:
        raise FileNotFoundError(f"Could not find ORCA executable: {orca}")
    return orca_path


def run_orca(workdir: Path, orca: str, residues: list[str]) -> None:
    orca_path = resolve_orca(orca)
    for residue in residues:
        residue_dir = workdir / residue
        inp = residue_dir / f"{residue}.inp"
        out = residue_dir / f"{residue}.out"
        with out.open("w", encoding="utf-8") as fh:
            subprocess.run([orca_path, inp.name], cwd=residue_dir, stdout=fh, stderr=subprocess.STDOUT, check=True)
        text = out.read_text(encoding="utf-8", errors="ignore")
        if "ORCA TERMINATED NORMALLY" not in text:
            raise RuntimeError(f"ORCA did not terminate normally for {residue}; inspect {out}")
        if "The optimization did not converge" in text:
            raise RuntimeError(f"ORCA optimization did not converge for {residue}; inspect {out}")
        if "VIBRATIONAL FREQUENCIES" not in text:
            raise RuntimeError(f"ORCA frequency calculation did not complete for {residue}; inspect {out}")


def parse_resp_charges(out_path: Path, atoms: list[QAtom]) -> dict[str, float]:
    text = out_path.read_text(encoding="utf-8", errors="ignore").splitlines()
    charges_by_index: dict[int, float] = {}
    in_resp = False
    for line in text:
        upper = line.upper()
        if "RESP" in upper and "CHARGE" in upper:
            in_resp = True
            charges_by_index = {}
            continue
        if not in_resp:
            continue
        if "SUM OF ATOMIC CHARGES" in upper or "DIPOLE" in upper or "TIMINGS" in upper:
            if charges_by_index:
                break
        match = re.match(r"\s*(\d+)\s+([A-Za-z]+)\s*[:=]?\s*([-+]?\d+\.\d+(?:[Ee][-+]?\d+)?)", line)
        if match:
            index = int(match.group(1))
            # ORCA population tables can be zero- or one-based. Normalize later.
            charges_by_index[index] = float(match.group(3))

    if not charges_by_index:
        raise ValueError(f"Could not parse RESP charges from {out_path}")

    max_index = max(charges_by_index)
    min_index = min(charges_by_index)
    zero_based = min_index == 0 and max_index == len(atoms) - 1
    one_based = min_index == 1 and max_index == len(atoms)
    if not zero_based and not one_based:
        raise ValueError(f"Unexpected RESP charge index range in {out_path}: {min_index}..{max_index}")

    charges = {}
    for i, atom in enumerate(atoms, 1):
        key = i - 1 if zero_based else i
        charges[atom.name] = charges_by_index[key]
    return charges


def constrained_residue_charges(residue: str, raw: dict[str, float]) -> dict[str, float]:
    residue_atoms = residue_atom_names(residue)
    charges = {atom: raw[atom] for atom in residue_atoms}
    for group in EQUIVALENCE_GROUPS[residue]:
        mean = sum(charges[atom] for atom in group) / len(group)
        for atom in group:
            charges[atom] = mean

    total = sum(charges.values())
    carbon_atoms = [atom for atom in residue_atoms if atom.startswith("C")]
    correction = total / len(carbon_atoms)
    for atom in carbon_atoms:
        charges[atom] -= correction

    rounded = {atom: round(charges[atom], 3) for atom in residue_atoms}
    residual = round(sum(rounded.values()), 3)
    if residual:
        rounded["C1"] = round(rounded["C1"] - residual, 3)
    return rounded


def collect(workdir: Path) -> None:
    residue_charges = {}
    raw_resp = {}
    totals = {}
    for residue in RESIDUES:
        atoms = model_atoms(residue)
        raw = parse_resp_charges(workdir / residue / f"{residue}.out", atoms)
        constrained = constrained_residue_charges(residue, raw)
        residue_charges[residue] = constrained
        raw_resp[residue] = raw
        totals[residue] = {
            "raw_mapped_residue_total": sum(raw[atom] for atom in residue_atom_names(residue)),
            "constrained_rounded_total": round(sum(constrained.values()), 6),
        }

    payload = {
        "source": "ORCA !RESP B3LYP/6-311G(d,p) Opt Freq SMD(water)",
        "reference": str(REFERENCE_GJF),
        "residue_charges": residue_charges,
        "raw_model_resp_charges": raw_resp,
        "charge_totals": totals,
    }
    (workdir / "resp_charges.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("command", choices=["generate", "run", "collect", "all"])
    parser.add_argument("--workdir", type=Path, default=DEFAULT_WORKDIR)
    parser.add_argument("--orca", default="orca")
    parser.add_argument("--nprocs", type=int, default=1)
    parser.add_argument("--maxcore", type=int, default=2000)
    parser.add_argument("--residues", nargs="+", choices=RESIDUES, default=list(RESIDUES))
    parser.add_argument("--use-current-xyz", action="store_true", help="Use existing RES/RES.xyz coordinates when regenerating ORCA inputs")
    args = parser.parse_args()

    workdir = args.workdir.resolve()
    if args.command in {"generate", "all"}:
        generate(workdir, args.nprocs, args.maxcore, args.residues, args.use_current_xyz)
    if args.command in {"run", "all"}:
        run_orca(workdir, args.orca, args.residues)
    if args.command in {"collect", "all"}:
        collect(workdir)
    print(f"RESP workflow {args.command} complete in {workdir}")


if __name__ == "__main__":
    main()
