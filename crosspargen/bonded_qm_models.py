from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
from pathlib import Path
from typing import Any

import numpy as np

from rdkit import Chem
from rdkit.Chem import AllChem

from .audit import utc_timestamp, write_json
from .bonded_parameter_resolution import canonical_types
from .chemical_input import attempt_foyer_atom_typing_for_mol2
from .copolymer_input import _sybyl_atom_type
from .clp_ionic_parameter_layer import external_type_registry


# The neutral ring N retains the tertiary-carbon polymer environment used by
# the post-reaction branch state; a methyl cap would change Foyer recognition.
ENDPOINT_SMILES = "CC(C)n1c[n+](CC(O)OC)cc1"
IONIC_TYPE_REMAP = {
    "opls_557": "xpoly_clp_na",
    "opls_559": "xpoly_clp_na",
    "opls_558": "xpoly_clp_cr",
    "opls_560": "xpoly_clp_cw",
    "opls_561": "xpoly_clp_cw",
}
DEFAULT_TARGET_ANGLE_CLASSES = {"CO CT XINA"}
DEFAULT_TARGET_TORSION_CLASSES = {
    "CO CT XINA XICR",
    "CO CT XINA XICW",
    "CT CO OH HO",
    "HC CO CT HC",
    "HC CO CT XINA",
    "HC CO OH HO",
    "HC CT CO OH",
    "OH CO CT XINA",
    "OS CO CT XINA",
}


def _embed(smiles: str, seed: int) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise RuntimeError(f"RDKit embedding failed for {smiles}")
    if AllChem.MMFFHasAllMoleculeParams(mol):
        AllChem.MMFFOptimizeMolecule(mol, maxIters=1000)
    else:
        AllChem.UFFOptimizeMolecule(mol, maxIters=1000)
    return mol


def _write_mol2(mol: Chem.Mol, path: Path, name: str) -> None:
    conformer = mol.GetConformer()
    lines = [
        "@<TRIPOS>MOLECULE",
        name,
        f"{mol.GetNumAtoms()} {mol.GetNumBonds()} 1 0 0",
        "SMALL",
        "USER_CHARGES",
        "",
        "@<TRIPOS>ATOM",
    ]
    for atom in mol.GetAtoms():
        position = conformer.GetAtomPosition(atom.GetIdx())
        atom_name = f"{atom.GetSymbol()}{atom.GetIdx() + 1}"
        lines.append(
            f"{atom.GetIdx() + 1:>7} {atom_name:<8} {position.x:>11.5f} "
            f"{position.y:>11.5f} {position.z:>11.5f} "
            f"{_sybyl_atom_type(atom):<6} 1 {name[:12]:<12} 0.0000"
        )
    lines.append("@<TRIPOS>BOND")
    for index, bond in enumerate(mol.GetBonds(), start=1):
        order = "ar" if bond.GetIsAromatic() else str(int(bond.GetBondTypeAsDouble()))
        lines.append(
            f"{index:>6} {bond.GetBeginAtomIdx() + 1:>5} "
            f"{bond.GetEndAtomIdx() + 1:>5} {order}"
        )
    lines.extend(
        ["@<TRIPOS>SUBSTRUCTURE", f"1 {name[:12]} 1 RESIDUE 0 **** **** 0 ROOT"]
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_xyz(mol: Chem.Mol, path: Path) -> None:
    conformer = mol.GetConformer()
    lines = [str(mol.GetNumAtoms()), "CrossParGen reduced bonded-parameter QM model"]
    for atom in mol.GetAtoms():
        position = conformer.GetAtomPosition(atom.GetIdx())
        lines.append(
            f"{atom.GetSymbol():2s} {position.x: .10f} {position.y: .10f} {position.z: .10f}"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _gromacs_classes(ffnonbonded: Path) -> dict[str, str]:
    classes: dict[str, str] = {
        "xpoly_clp_na": "XINA",
        "xpoly_clp_cr": "XICR",
        "xpoly_clp_cw": "XICW",
    }
    section = ""
    for raw in ffnonbonded.read_text(encoding="utf-8", errors="ignore").splitlines():
        line = raw.split(";", 1)[0].strip()
        if line.startswith("[") and line.endswith("]"):
            section = line.strip("[]").strip().lower()
            continue
        if section != "atomtypes" or not line:
            continue
        fields = line.split()
        if len(fields) >= 2:
            classes[fields[0]] = fields[1]
    classes.update(
        {name: str(row["class"]) for name, row in external_type_registry().items()}
    )
    return classes


def _positive_ring_atoms(mol: Chem.Mol) -> set[int]:
    selected: set[int] = set()
    for ring in mol.GetRingInfo().AtomRings():
        if any(
            mol.GetAtomWithIdx(index).GetSymbol() == "N"
            and mol.GetAtomWithIdx(index).GetFormalCharge() > 0
            for index in ring
        ):
            selected.update(ring)
    return selected


def _active_ionic_types(mol: Chem.Mol, foyer_types: list[str]) -> tuple[list[str], str]:
    ring_atoms = _positive_ring_atoms(mol)
    positive_nitrogens = [
        atom
        for atom in mol.GetAtoms()
        if atom.GetIdx() in ring_atoms
        and atom.GetSymbol() == "N"
        and atom.GetFormalCharge() > 0
    ]
    if len(positive_nitrogens) != 1:
        raise ValueError("Expected exactly one positively charged aromatic ring nitrogen.")
    ring_sizes = {
        len(ring)
        for ring in mol.GetRingInfo().AtomRings()
        if positive_nitrogens[0].GetIdx() in ring
    }
    active_types = list(foyer_types)
    if 6 in ring_sizes:
        for index in ring_atoms:
            atom = mol.GetAtomWithIdx(index)
            active_types[index] = (
                "xpoly_clp_pyn" if atom.GetSymbol() == "N" else "xpoly_clp_pyca"
            )
        for atom in mol.GetAtoms():
            if atom.GetSymbol() != "H":
                continue
            neighbors = list(atom.GetNeighbors())
            if len(neighbors) == 1 and neighbors[0].GetIdx() in ring_atoms:
                active_types[atom.GetIdx()] = "xpoly_clp_pyha"
        return active_types, "XPYN"
    if 5 in ring_sizes:
        for index, value in enumerate(foyer_types):
            if index in ring_atoms:
                active_types[index] = IONIC_TYPE_REMAP.get(value, value)
        return active_types, "XINA"
    raise ValueError(f"Unsupported positive aromatic ring sizes: {sorted(ring_sizes)}")


def _path_rows(mol: Chem.Mol, classes: list[str], arity: int) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    if arity == 3:
        for center in mol.GetAtoms():
            neighbors = sorted(neighbor.GetIdx() for neighbor in center.GetNeighbors())
            for left_index, left in enumerate(neighbors):
                for right in neighbors[left_index + 1 :]:
                    indices = (left, center.GetIdx(), right)
                    rows.append(
                        {
                            "atom_indices_zero_based": list(indices),
                            "atom_indices_one_based": [index + 1 for index in indices],
                            "classes": list(classes[index] for index in indices),
                            "canonical_classes": " ".join(
                                canonical_types(classes[index] for index in indices)
                            ),
                        }
                    )
    elif arity == 4:
        for bond in mol.GetBonds():
            middle_left = bond.GetBeginAtomIdx()
            middle_right = bond.GetEndAtomIdx()
            left_neighbors = sorted(
                neighbor.GetIdx()
                for neighbor in mol.GetAtomWithIdx(middle_left).GetNeighbors()
                if neighbor.GetIdx() != middle_right
            )
            right_neighbors = sorted(
                neighbor.GetIdx()
                for neighbor in mol.GetAtomWithIdx(middle_right).GetNeighbors()
                if neighbor.GetIdx() != middle_left
            )
            for left in left_neighbors:
                for right in right_neighbors:
                    indices = (left, middle_left, middle_right, right)
                    rows.append(
                        {
                            "atom_indices_zero_based": list(indices),
                            "atom_indices_one_based": [index + 1 for index in indices],
                            "classes": list(classes[index] for index in indices),
                            "canonical_classes": " ".join(
                                canonical_types(classes[index] for index in indices)
                            ),
                            "central_bond_zero_based": sorted((middle_left, middle_right)),
                        }
                    )
    return rows


def prepare_endpoint_model(
    out_dir: Path,
    foyer_xml: Path,
    ffnonbonded: Path,
    foyer_python: str,
    seed: int = 20260821,
    endpoint_smiles: str = ENDPOINT_SMILES,
    target_angle_classes: set[str] | None = None,
    target_torsion_classes: set[str] | None = None,
) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    foyer_python = str(Path(foyer_python).expanduser().resolve())
    mol = _embed(endpoint_smiles, seed)
    mol2 = out_dir / "plus1_crosslink_endpoint.mol2"
    xyz = out_dir / "plus1_crosslink_endpoint.xyz"
    _write_mol2(mol, mol2, "plus1_endpoint")
    _write_xyz(mol, xyz)
    typing = attempt_foyer_atom_typing_for_mol2(
        mol2,
        out_dir,
        audit_name="plus1_crosslink_endpoint_foyer_typing_audit",
        atom_types_csv="plus1_crosslink_endpoint_foyer_types.csv",
        python_executable=foyer_python,
        forcefield_xml=str(foyer_xml),
    )
    foyer_by_index = {
        int(row["idx"]): str(row["type"])
        for row in typing.get("assigned_atom_types", [])
    }
    unresolved_indices = {
        int(row["idx"])
        for row in typing.get("typing_diagnostic", {}).get(
            "unresolved_or_ambiguous_atoms", []
        )
    }
    positive_ring_atoms = _positive_ring_atoms(mol)
    unresolved_outside_ionic_ring = unresolved_indices - positive_ring_atoms
    if unresolved_outside_ionic_ring:
        raise RuntimeError(
            "Foyer failed outside the CL&P-controlled positive aromatic ring: "
            f"atom indices {sorted(unresolved_outside_ionic_ring)}"
        )
    foyer_types = [
        foyer_by_index.get(index, "") for index in range(mol.GetNumAtoms())
    ]
    active_types, ionic_nitrogen_class = _active_ionic_types(mol, foyer_types)
    unresolved_after_ionic_override = [
        index for index, atom_type in enumerate(active_types) if not atom_type
    ]
    if unresolved_after_ionic_override:
        raise RuntimeError(
            "Atom typing remains incomplete after the CL&P ionic-ring override: "
            f"atom indices {unresolved_after_ionic_override}"
        )
    class_map = _gromacs_classes(ffnonbonded)
    classes = [class_map[value] for value in active_types]
    atom_rows = []
    for atom in mol.GetAtoms():
        index = atom.GetIdx()
        atom_rows.append(
            {
                "atom_index_zero_based": index,
                "atom_index_one_based": index + 1,
                "element": atom.GetSymbol(),
                "formal_charge": atom.GetFormalCharge(),
                "foyer_type": foyer_types[index],
                "active_type": active_types[index],
                "gromacs_bonded_class": classes[index],
            }
        )
    with (out_dir / "plus1_crosslink_endpoint_typed_atoms.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=list(atom_rows[0]))
        writer.writeheader()
        writer.writerows(atom_rows)

    targets = {
        "angles": target_angle_classes or DEFAULT_TARGET_ANGLE_CLASSES,
        "torsions": target_torsion_classes or DEFAULT_TARGET_TORSION_CLASSES,
    }
    angles = [
        row for row in _path_rows(mol, classes, 3)
        if row["canonical_classes"] in targets["angles"]
    ]
    torsions = [
        row for row in _path_rows(mol, classes, 4)
        if row["canonical_classes"] in targets["torsions"]
    ]
    orca_input = out_dir / "plus1_crosslink_endpoint_opt_freq.inp"
    orca_input.write_text(
        """# CrossParGen targeted bonded-parameter model; not a RESP charge job.
! B3LYP 6-311G(d,p) Opt Freq SMD(water) TightSCF
%pal nprocs 8 end
%maxcore 1200
%geom
  MaxIter 300
end

* xyzfile 1 1 plus1_crosslink_endpoint.xyz
""",
        encoding="utf-8",
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "targeted_bonded_qm_model_preparation",
        "canonical_smiles": Chem.MolToSmiles(mol),
        "input_endpoint_smiles": endpoint_smiles,
        "ionic_nitrogen_class": ionic_nitrogen_class,
        "net_formal_charge": sum(atom.GetFormalCharge() for atom in mol.GetAtoms()),
        "multiplicity": 1,
        "atom_count": mol.GetNumAtoms(),
        "mol2": str(mol2),
        "xyz": str(xyz),
        "orca_input": str(orca_input),
        "foyer_typing_success": bool(typing.get("success")),
        "foyer_partial_assignment_accepted_via_clp_ring_override": bool(
            unresolved_indices and unresolved_indices <= positive_ring_atoms
        ),
        "foyer_unresolved_indices_before_clp_override": sorted(unresolved_indices),
        "unresolved_indices_after_clp_override": unresolved_after_ionic_override,
        "matched_target_angle_instances": angles,
        "matched_target_torsion_instances": torsions,
        "matched_target_angle_classes": sorted({row["canonical_classes"] for row in angles}),
        "matched_target_torsion_classes": sorted({row["canonical_classes"] for row in torsions}),
        "accepted": (
            targets["angles"] == {row["canonical_classes"] for row in angles}
            and targets["torsions"] == {row["canonical_classes"] for row in torsions}
        ),
    }
    write_json(out_dir / "plus1_crosslink_endpoint_model_audit.json", audit)
    return audit


def _read_xyz(path: Path) -> tuple[list[str], np.ndarray]:
    lines = path.read_text(encoding="utf-8").splitlines()
    count = int(lines[0].strip())
    records = [line.split() for line in lines[2 : 2 + count]]
    return [row[0] for row in records], np.array(
        [[float(value) for value in row[1:4]] for row in records], dtype=float
    )


def _angle_degrees(coordinates: np.ndarray, indices: list[int]) -> float:
    left, center, right = (coordinates[index] for index in indices)
    first = left - center
    second = right - center
    cosine = np.dot(first, second) / (np.linalg.norm(first) * np.linalg.norm(second))
    return math.degrees(math.acos(float(np.clip(cosine, -1.0, 1.0))))


def _dihedral_degrees(coordinates: np.ndarray, indices: list[int]) -> float:
    p0, p1, p2, p3 = (coordinates[index] for index in indices)
    b0 = -(p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    b1 /= np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return math.degrees(math.atan2(np.dot(np.cross(b1, v), w), np.dot(v, w)))


def prepare_relaxed_scans(
    model_audit: Path,
    optimized_xyz: Path,
    out_dir: Path,
) -> dict[str, Any]:
    model = json.loads(model_audit.read_text(encoding="utf-8"))
    elements, coordinates = _read_xyz(optimized_xyz)
    out_dir.mkdir(parents=True, exist_ok=True)
    local_xyz = out_dir / "plus1_crosslink_endpoint_optimized.xyz"
    shutil.copy2(optimized_xyz, local_xyz)
    groups: dict[str, dict[str, Any]] = {}
    ionic_nitrogen_class = str(model["ionic_nitrogen_class"])
    for row in model["matched_target_torsion_instances"]:
        central = tuple(sorted(row["classes"][1:3]))
        label = {
            tuple(sorted(("CT", ionic_nitrogen_class))): (
                f"{ionic_nitrogen_class.lower()}_ct"
            ),
            ("CO", "CT"): "ct_co",
            ("CO", "OH"): "co_oh",
        }.get(central)
        if label is not None and label not in groups:
            groups[label] = row
    expected_groups = {f"{ionic_nitrogen_class.lower()}_ct", "ct_co", "co_oh"}
    if set(groups) != expected_groups:
        raise ValueError(f"Expected central-bond groups {expected_groups}, found {set(groups)}")

    scan_rows: list[dict[str, Any]] = []
    common = (
        "! B3LYP 6-311G(d,p) Opt SMD(water) TightSCF\n"
        "%pal nprocs 8 end\n%maxcore 1200\n"
    )
    for label, row in sorted(groups.items()):
        indices = row["atom_indices_zero_based"]
        start = _dihedral_degrees(coordinates, indices)
        input_path = out_dir / f"torsion_{label}.inp"
        input_path.write_text(
            common
            + f"%geom Scan D {' '.join(map(str, indices))} = {start:.6f}, "
            + f"{start + 330.0:.6f}, 12 end end\n"
            + "* xyzfile 1 1 plus1_crosslink_endpoint_optimized.xyz\n",
            encoding="utf-8",
        )
        scan_rows.append(
            {
                "kind": "torsion",
                "label": label,
                "indices_zero_based": indices,
                "initial_value_degrees": start,
                "step_degrees": 30.0,
                "point_count": 12,
                "input": str(input_path),
                "coupled_missing_classes": sorted(
                    {
                        item["canonical_classes"]
                        for item in model["matched_target_torsion_instances"]
                        if tuple(sorted(item["classes"][1:3]))
                        == tuple(sorted(row["classes"][1:3]))
                    }
                ),
            }
        )

    angle = model["matched_target_angle_instances"][0]
    angle_indices = angle["atom_indices_zero_based"]
    equilibrium = _angle_degrees(coordinates, angle_indices)
    angle_label = "_".join(value.lower() for value in angle["classes"])
    angle_input = out_dir / f"angle_{angle_label}.inp"
    angle_input.write_text(
        common
        + f"%geom Scan A {' '.join(map(str, angle_indices))} = "
        + f"{equilibrium - 15.0:.6f}, {equilibrium + 15.0:.6f}, 13 end end\n"
        + "* xyzfile 1 1 plus1_crosslink_endpoint_optimized.xyz\n",
        encoding="utf-8",
    )
    scan_rows.append(
        {
            "kind": "angle",
            "label": angle_label,
            "indices_zero_based": angle_indices,
            "initial_value_degrees": equilibrium,
            "range_degrees": [equilibrium - 15.0, equilibrium + 15.0],
            "point_count": 13,
            "input": str(angle_input),
            "coupled_missing_classes": [angle["canonical_classes"]],
        }
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "orca_relaxed_scan_preparation",
        "optimized_xyz": str(optimized_xyz),
        "orca_atom_indices_zero_based": True,
        "scan_count": len(scan_rows),
        "scans": scan_rows,
        "accepted": len(scan_rows) == 4,
        "official_orca_syntax": (
            "https://www.faccts.de/docs/orca/6.1/manual/contents/"
            "structurereactivity/optimizations_scans.html"
        ),
    }
    write_json(out_dir / "relaxed_scan_preparation_audit.json", audit)
    return audit


def prepare_neutral_backbone_scan(
    optimized_xyz: Path,
    source_hessian: Path,
    out_dir: Path,
) -> dict[str, Any]:
    elements, coordinates = _read_xyz(optimized_xyz)
    # H(backbone)-C(backbone)-C(N-vinyl)-N(imidazole), zero-based ORCA indices.
    indices = [13, 6, 0, 1]
    observed = [elements[index] for index in indices]
    if observed != ["H", "C", "C", "N"]:
        raise ValueError(f"Unexpected neutral CU1 scan quartet elements: {observed}")
    out_dir.mkdir(parents=True, exist_ok=True)
    local_xyz = out_dir / "neutral_cu1_optimized.xyz"
    shutil.copy2(optimized_xyz, local_xyz)
    start = _dihedral_degrees(coordinates, indices)
    input_path = out_dir / "torsion_neutral_hc_ct_ct_na.inp"
    input_path.write_text(
        "! B3LYP 6-311G(d,p) Opt SMD(water) TightSCF\n"
        "%pal nprocs 8 end\n%maxcore 1200\n"
        f"%geom Scan D {' '.join(map(str, indices))} = {start:.6f}, "
        f"{start + 330.0:.6f}, 12 end end\n"
        "* xyzfile 0 1 neutral_cu1_optimized.xyz\n",
        encoding="utf-8",
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "neutral_polymer_backbone_relaxed_scan_preparation",
        "optimized_xyz": str(optimized_xyz),
        "source_hessian": str(source_hessian),
        "target_canonical_class": "HC CT CT NA",
        "indices_zero_based": indices,
        "initial_value_degrees": start,
        "step_degrees": 30.0,
        "point_count": 12,
        "input": str(input_path),
        "accepted": optimized_xyz.is_file() and source_hessian.is_file(),
    }
    write_json(out_dir / "neutral_backbone_scan_preparation_audit.json", audit)
    return audit


def main() -> int:
    parser = argparse.ArgumentParser(description="Prepare reduced QM models for missing bonded parameters.")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--foyer-xml", type=Path, required=True)
    parser.add_argument("--ffnonbonded", type=Path, required=True)
    parser.add_argument("--foyer-python", required=True)
    parser.add_argument("--endpoint-smiles", default=ENDPOINT_SMILES)
    parser.add_argument(
        "--target-angle-class", nargs=3, action="append", default=[]
    )
    parser.add_argument(
        "--target-torsion-class", nargs=4, action="append", default=[]
    )
    args = parser.parse_args()
    audit = prepare_endpoint_model(
        args.out_dir,
        args.foyer_xml,
        args.ffnonbonded,
        args.foyer_python,
        endpoint_smiles=args.endpoint_smiles,
        target_angle_classes=(
            {" ".join(canonical_types(row)) for row in args.target_angle_class}
            if args.target_angle_class
            else None
        ),
        target_torsion_classes=(
            {" ".join(canonical_types(row)) for row in args.target_torsion_class}
            if args.target_torsion_class
            else None
        ),
    )
    print(json.dumps({"accepted": audit["accepted"], "atom_count": audit["atom_count"]}))
    return 0 if audit["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
