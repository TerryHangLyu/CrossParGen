#!/usr/bin/env python3
"""LAMMPS soft-potential relaxation helpers for the PE C-C smoke workflow.

The default LAMMPS profile follows the 20260702 workflow's soft-potential
schedule: soft pair interactions, an initial CG minimization, high-temperature
NPT relaxation, and a final CG minimization.  A shorter ``smoke`` profile is
kept for debugging the converter itself.
"""
from __future__ import annotations

import argparse
import json
import math
from dataclasses import dataclass
from pathlib import Path


@dataclass
class GroAtom:
    resid: int
    resname: str
    atomname: str
    atomid: int
    x: float
    y: float
    z: float


@dataclass
class TopAtom:
    atomid: int
    atomtype: str
    resnr: int
    residue: str
    atom: str
    cgnr: int
    charge: float
    mass: float


@dataclass(frozen=True)
class TopAngle:
    atom_i: int
    atom_j: int
    atom_k: int
    theta0_deg: float
    ktheta_gmx: float
    source: str


def strip_comment(line: str) -> str:
    return line.split(";", 1)[0].strip()


def parse_gro(path: Path) -> tuple[str, list[GroAtom], tuple[float, float, float]]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    if len(lines) < 3:
        raise ValueError(f"{path} is too short to be a GRO file")
    title = lines[0].rstrip()
    natoms = int(lines[1].strip())
    atoms: list[GroAtom] = []
    for line in lines[2 : 2 + natoms]:
        atoms.append(
            GroAtom(
                resid=int(line[0:5]),
                resname=line[5:10].strip(),
                atomname=line[10:15].strip(),
                atomid=int(line[15:20]),
                x=float(line[20:28]),
                y=float(line[28:36]),
                z=float(line[36:44]),
            )
        )
    box_parts = lines[2 + natoms].split()
    if len(box_parts) < 3:
        raise ValueError(f"{path} does not have a rectangular 3-vector box")
    box = tuple(float(v) for v in box_parts[:3])
    return title, atoms, box  # nm


def parse_topology(path: Path) -> tuple[list[TopAtom], list[tuple[int, int]]]:
    atoms, bonds, _angles, _audit = parse_topology_with_angles(path, None, None)
    return atoms, bonds


def parse_atom_bonded_types(path: Path) -> dict[str, str]:
    if not path.is_file():
        return {}
    bonded_type: dict[str, str] = {}
    section = None
    with path.open(encoding="utf-8", errors="ignore") as fh:
        for raw in fh:
            line = strip_comment(raw)
            if not line:
                continue
            if line.startswith("[") and line.endswith("]"):
                section = line.strip("[]").strip()
                continue
            if section != "atomtypes":
                continue
            parts = line.split()
            if len(parts) >= 2:
                bonded_type[parts[0]] = parts[1]
    return bonded_type


def parse_angletypes(path: Path) -> dict[tuple[str, str, str], tuple[float, float]]:
    if not path.is_file():
        return {}
    angletypes: dict[tuple[str, str, str], tuple[float, float]] = {}
    section = None
    with path.open(encoding="utf-8", errors="ignore") as fh:
        for raw in fh:
            line = strip_comment(raw)
            if not line:
                continue
            if line.startswith("[") and line.endswith("]"):
                section = line.strip("[]").strip()
                continue
            if section != "angletypes":
                continue
            parts = line.split()
            if len(parts) < 6:
                continue
            try:
                func = int(parts[3])
                theta0 = float(parts[4])
                ktheta = float(parts[5])
            except ValueError:
                continue
            if func != 1:
                continue
            key = (parts[0], parts[1], parts[2])
            angletypes[key] = (theta0, ktheta)
            angletypes[(parts[2], parts[1], parts[0])] = (theta0, ktheta)
    return angletypes


def parse_topology_with_angles(
    path: Path,
    ffnonbonded: Path | None,
    ffbonded: Path | None,
) -> tuple[list[TopAtom], list[tuple[int, int]], list[TopAngle], dict[str, object]]:
    atoms: list[TopAtom] = []
    bonds: list[tuple[int, int]] = []
    raw_angles: list[tuple[int, int, int, float | None, float | None, str]] = []
    section = None
    with path.open(encoding="utf-8", errors="ignore") as fh:
        for raw in fh:
            line = strip_comment(raw)
            if not line:
                continue
            if line.startswith("[") and line.endswith("]"):
                section = line.strip("[]").strip()
                continue
            parts = line.split()
            if section == "atoms" and len(parts) >= 8:
                atoms.append(
                    TopAtom(
                        atomid=int(parts[0]),
                        atomtype=parts[1],
                        resnr=int(parts[2]),
                        residue=parts[3],
                        atom=parts[4],
                        cgnr=int(parts[5]),
                        charge=float(parts[6]),
                        mass=float(parts[7]),
                    )
                )
            elif section == "bonds" and len(parts) >= 2:
                try:
                    a, b = int(parts[0]), int(parts[1])
                except ValueError:
                    continue
                bonds.append((a, b))
            elif section == "angles" and len(parts) >= 4:
                try:
                    ai, aj, ak = int(parts[0]), int(parts[1]), int(parts[2])
                    func = int(parts[3])
                except ValueError:
                    continue
                if func != 1:
                    continue
                theta0 = None
                ktheta = None
                source = "angletypes"
                if len(parts) >= 6:
                    try:
                        theta0 = float(parts[4])
                        ktheta = float(parts[5])
                        source = "explicit_topology"
                    except ValueError:
                        theta0 = None
                        ktheta = None
                raw_angles.append((ai, aj, ak, theta0, ktheta, source))
    if not atoms:
        raise ValueError(f"No [ atoms ] records parsed from {path}")
    if not bonds:
        raise ValueError(f"No [ bonds ] records parsed from {path}")
    atom_by_id = {atom.atomid: atom for atom in atoms}
    bonded_type = parse_atom_bonded_types(ffnonbonded) if ffnonbonded else {}
    angletypes = parse_angletypes(ffbonded) if ffbonded else {}
    angles: list[TopAngle] = []
    missing_angle_params = 0
    for ai, aj, ak, theta0, ktheta, source in raw_angles:
        if theta0 is None or ktheta is None:
            if ai not in atom_by_id or aj not in atom_by_id or ak not in atom_by_id:
                missing_angle_params += 1
                continue
            key = (
                bonded_type.get(atom_by_id[ai].atomtype, atom_by_id[ai].atomtype),
                bonded_type.get(atom_by_id[aj].atomtype, atom_by_id[aj].atomtype),
                bonded_type.get(atom_by_id[ak].atomtype, atom_by_id[ak].atomtype),
            )
            param = angletypes.get(key)
            if param is None:
                missing_angle_params += 1
                continue
            theta0, ktheta = param
        angles.append(TopAngle(ai, aj, ak, theta0, ktheta, source))
    audit = {
        "raw_angle_count": len(raw_angles),
        "angle_count_written": len(angles),
        "missing_angle_param_count": missing_angle_params,
        "ffnonbonded": None if ffnonbonded is None else str(ffnonbonded),
        "ffbonded": None if ffbonded is None else str(ffbonded),
        "conversion": (
            "GROMACS harmonic angle ktheta in kJ/mol/rad^2 is converted to "
            "LAMMPS real harmonic K in kcal/mol/rad^2 using K = 0.5 * ktheta / 4.184."
        ),
    }
    return atoms, bonds, angles, audit


def minimum_image(delta: float, box_len: float) -> float:
    return delta - round(delta / box_len) * box_len


def distance(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return math.sqrt(sum((b[i] - a[i]) ** 2 for i in range(3)))


def mic_distance(
    a: tuple[float, float, float],
    b: tuple[float, float, float],
    box: tuple[float, float, float],
) -> float:
    return math.sqrt(sum(minimum_image(b[i] - a[i], box[i]) ** 2 for i in range(3)))


def write_qc(
    path: Path,
    gro_atoms: list[GroAtom],
    bonds: list[tuple[int, int]],
    box_nm: tuple[float, float, float],
    direct_warn_a: float,
    mic_warn_a: float,
) -> dict[str, float | int | None]:
    coords_a = {atom.atomid: (atom.x * 10.0, atom.y * 10.0, atom.z * 10.0) for atom in gro_atoms}
    box_a = tuple(v * 10.0 for v in box_nm)
    out_of_box = 0
    for atom in gro_atoms:
        xyz = (atom.x, atom.y, atom.z)
        if any(xyz[i] < -1e-6 or xyz[i] > box_nm[i] + 1e-6 for i in range(3)):
            out_of_box += 1

    direct_gt = 0
    mic_gt = 0
    max_direct: tuple[float, tuple[int, int, int] | None] = (0.0, None)
    max_mic: tuple[float, tuple[int, int, int] | None] = (0.0, None)
    for bond_id, (a, b) in enumerate(bonds, 1):
        d_direct = distance(coords_a[a], coords_a[b])
        d_mic = mic_distance(coords_a[a], coords_a[b], box_a)
        if d_direct > direct_warn_a:
            direct_gt += 1
        if d_mic > mic_warn_a:
            mic_gt += 1
        if d_direct > max_direct[0]:
            max_direct = (d_direct, (bond_id, a, b))
        if d_mic > max_mic[0]:
            max_mic = (d_mic, (bond_id, a, b))

    with path.open("w", encoding="utf-8") as out:
        out.write("metric\tvalue\tbond_id\tatom_i\tatom_j\n")
        out.write(f"out_of_box_atoms\t{out_of_box}\t\t\t\n")
        out.write(f"direct_bonds_gt_{direct_warn_a:g}A\t{direct_gt}\t\t\t\n")
        out.write(f"mic_bonds_gt_{mic_warn_a:g}A\t{mic_gt}\t\t\t\n")
        if max_direct[1] is not None:
            out.write(
                f"max_direct_bond_A\t{max_direct[0]:.6f}\t"
                f"{max_direct[1][0]}\t{max_direct[1][1]}\t{max_direct[1][2]}\n"
            )
        if max_mic[1] is not None:
            out.write(
                f"max_min_image_bond_A\t{max_mic[0]:.6f}\t"
                f"{max_mic[1][0]}\t{max_mic[1][1]}\t{max_mic[1][2]}\n"
            )
    return {
        "out_of_box_atoms": out_of_box,
        "direct_bonds_gt_warn": direct_gt,
        "mic_bonds_gt_warn": mic_gt,
        "max_direct_bond_A": max_direct[0],
        "max_min_image_bond_A": max_mic[0],
    }


def count_out_of_box(gro_atoms: list[GroAtom], box_nm: tuple[float, float, float]) -> int:
    count = 0
    for atom in gro_atoms:
        xyz = (atom.x, atom.y, atom.z)
        if any(xyz[i] < -1e-6 or xyz[i] > box_nm[i] + 1e-6 for i in range(3)):
            count += 1
    return count


def make_lammps_box_atoms(
    gro_atoms: list[GroAtom],
    box_nm: tuple[float, float, float],
    padding_nm: float,
) -> tuple[list[GroAtom], tuple[float, float, float], dict[str, object]]:
    original_out_of_box = count_out_of_box(gro_atoms, box_nm)
    if original_out_of_box == 0:
        return gro_atoms, box_nm, {"applied": False, "original_out_of_box_atoms": 0}

    mins = [min((atom.x, atom.y, atom.z)[i] for atom in gro_atoms) for i in range(3)]
    maxs = [max((atom.x, atom.y, atom.z)[i] for atom in gro_atoms) for i in range(3)]
    shifted = [
        GroAtom(
            resid=atom.resid,
            resname=atom.resname,
            atomname=atom.atomname,
            atomid=atom.atomid,
            x=wrap_nm(atom.x, box_nm[0]),
            y=wrap_nm(atom.y, box_nm[1]),
            z=wrap_nm(atom.z, box_nm[2]),
        )
        for atom in gro_atoms
    ]
    return shifted, box_nm, {
        "applied": True,
        "method": "wrap_to_original_box",
        "original_out_of_box_atoms": original_out_of_box,
        "original_box_nm": list(box_nm),
        "coordinate_min_nm": mins,
        "coordinate_max_nm": maxs,
        "lammps_box_nm": list(box_nm),
    }


def write_lammps_data(
    path: Path,
    gro_atoms: list[GroAtom],
    top_atoms: list[TopAtom],
    bonds: list[tuple[int, int]],
    angles: list[TopAngle],
    box_nm: tuple[float, float, float],
    hybrid_bond_coeffs: bool,
    include_angles: bool,
    angle_force_scale: float,
) -> tuple[list[dict[str, object]], dict[str, object]]:
    if len(gro_atoms) != len(top_atoms):
        raise ValueError(f"GRO atom count {len(gro_atoms)} != topology atom count {len(top_atoms)}")

    type_ids: dict[str, int] = {}
    type_masses: dict[int, float] = {}
    for atom in top_atoms:
        if atom.atomtype not in type_ids:
            type_ids[atom.atomtype] = len(type_ids) + 1
            type_masses[type_ids[atom.atomtype]] = atom.mass

    coords_a = {atom.atomid: (atom.x * 10.0, atom.y * 10.0, atom.z * 10.0) for atom in gro_atoms}
    box_a = tuple(v * 10.0 for v in box_nm)
    bond_coeffs: list[tuple[int, float, float]] = []
    for bond_id, (a, b) in enumerate(bonds, 1):
        r0 = max(mic_distance(coords_a[a], coords_a[b], box_a), 0.5)
        bond_coeffs.append((bond_id, 200.0, r0))

    atom_map: list[dict[str, object]] = []
    angle_type_ids: dict[tuple[float, float], int] = {}
    lammps_angles: list[tuple[int, int, int, int, float, float]] = []
    if include_angles:
        for angle in angles:
            k_lammps = 0.5 * angle.ktheta_gmx / 4.184 * angle_force_scale
            key = (round(angle.theta0_deg, 6), round(k_lammps, 8))
            angle_type = angle_type_ids.setdefault(key, len(angle_type_ids) + 1)
            lammps_angles.append((angle_type, angle.atom_i, angle.atom_j, angle.atom_k, angle.theta0_deg, k_lammps))

    with path.open("w", encoding="utf-8") as out:
        angle_type_count = len(angle_type_ids)
        dihedral_type_count = 1 if hybrid_bond_coeffs else 0
        out.write("PE C-C smoke soft-relax data generated from GROMACS\n\n")
        out.write(f"{len(top_atoms)} atoms\n")
        out.write(f"{len(bonds)} bonds\n\n")
        out.write(f"{len(lammps_angles)} angles\n")
        out.write("0 dihedrals\n")
        out.write("0 impropers\n\n")
        out.write(f"{len(type_ids)} atom types\n")
        out.write(f"{len(bonds)} bond types\n\n")
        out.write(f"{angle_type_count} angle types\n")
        out.write(f"{dihedral_type_count} dihedral types\n")
        out.write("0 improper types\n\n")
        out.write(f"0.000000 {box_a[0]:.6f} xlo xhi\n")
        out.write(f"0.000000 {box_a[1]:.6f} ylo yhi\n")
        out.write(f"0.000000 {box_a[2]:.6f} zlo zhi\n\n")

        out.write("Masses\n\n")
        for type_id in sorted(type_masses):
            out.write(f"{type_id} {type_masses[type_id]:.6f} # {next(k for k, v in type_ids.items() if v == type_id)}\n")

        out.write("\nBond Coeffs\n\n")
        for bond_type, k, r0 in bond_coeffs:
            if hybrid_bond_coeffs:
                out.write(f"{bond_type} harmonic {k:.6f} {r0:.6f}\n")
            else:
                out.write(f"{bond_type} {k:.6f} {r0:.6f}\n")

        if angle_type_ids:
            out.write("\nAngle Coeffs\n\n")
            for (theta0, k_lammps), angle_type in sorted(angle_type_ids.items(), key=lambda item: item[1]):
                if hybrid_bond_coeffs:
                    out.write(f"{angle_type} harmonic {k_lammps:.8f} {theta0:.6f}\n")
                else:
                    out.write(f"{angle_type} {k_lammps:.8f} {theta0:.6f}\n")
        if hybrid_bond_coeffs:
            out.write("\nDihedral Coeffs\n\n")
            out.write("1 multi/harmonic 0.000000 0.000000 0.000000 0.000000 0.000000\n")

        out.write("\nAtoms # full\n\n")
        for gro, top in zip(gro_atoms, top_atoms, strict=True):
            if gro.atomid != top.atomid:
                raise ValueError(f"Atom order mismatch: GRO {gro.atomid} vs topology {top.atomid}")
            x, y, z = gro.x * 10.0, gro.y * 10.0, gro.z * 10.0
            mol = top.cgnr
            type_id = type_ids[top.atomtype]
            out.write(
                f"{top.atomid} {mol} {type_id} {top.charge:.6f} "
                f"{x:.6f} {y:.6f} {z:.6f} # {top.residue}:{top.atom}\n"
            )
            atom_map.append(
                {
                    "atomid": top.atomid,
                    "resid": gro.resid,
                    "resname": gro.resname,
                    "atomname": gro.atomname,
                    "top_residue": top.residue,
                    "top_atom": top.atom,
                    "atomtype": top.atomtype,
                    "charge": top.charge,
                    "mass": top.mass,
                }
            )

        out.write("\nBonds\n\n")
        for bond_id, (a, b) in enumerate(bonds, 1):
            out.write(f"{bond_id} {bond_id} {a} {b}\n")

        if lammps_angles:
            out.write("\nAngles\n\n")
            for angle_id, (angle_type, ai, aj, ak, _theta0, _k_lammps) in enumerate(lammps_angles, 1):
                out.write(f"{angle_id} {angle_type} {ai} {aj} {ak}\n")

    angle_audit = {
        "include_angles": include_angles,
        "angle_count_written": len(lammps_angles),
        "angle_type_count": len(angle_type_ids),
        "angle_force_scale": angle_force_scale,
    }
    return atom_map, angle_audit


def default_run_steps(profile: str) -> int:
    if profile == "production_20260702":
        return 200000
    if profile in {"smoke", "xy_min"}:
        return 500
    raise ValueError(f"Unknown LAMMPS profile: {profile}")


def write_soft_input(
    path: Path,
    data_file: str,
    profile: str,
    run_steps: int,
    spring_k: float,
    comm_cutoff_a: float,
    with_walls: bool,
    special_14_scale: float | None,
    soft_a: float,
    soft_cutoff_a: float,
) -> None:
    special_bonds_line = ""
    if special_14_scale is not None:
        special_bonds_line = f"special_bonds lj/coul 0.0 0.0 {special_14_scale:.6g}\n"
    if profile == "production_20260702":
        text = f"""units real
comm_modify cutoff {comm_cutoff_a:.6g}
atom_style full

dimension 3
boundary p p p

bond_style hybrid harmonic
angle_style hybrid harmonic
dihedral_style hybrid multi/harmonic

read_data {data_file}
{special_bonds_line}

pair_style soft {soft_cutoff_a:.6g}
pair_coeff * * {soft_a:.6g}

# define variables that reference current box edges
variable ztop equal zhi
variable zbot equal zlo

# walls whose positions are variables -> will update each timestep (units box)
fix wall_lo all wall/lj126 zlo v_zbot 1.0 1.0 2.5 units box pbc yes
fix wall_hi all wall/lj126 zhi v_ztop 1.0 1.0 2.5 units box pbc yes

thermo 50
thermo_style custom step time temp ebond eangle edihed eimp epair pe
dump 1 all atom 1000 soft_min.lammpstrj

min_style cg
minimize 1e-8 1e-8 10000 10000

write_data soft_min.data

timestep       1.0
velocity       all create 1000.0 4928459
fix            1 all npt temp 1000.0 1000.0 100 x 1.0 1.0 1000 y 1.0 1.0 1000 couple xy
run            {run_steps}
unfix          1
write_data     npt.final.data

min_style cg
minimize 1e-8 1e-8 10000 10000
write_data soft_min.lammps-data
"""
    elif profile == "xy_min":
        wall_block = ""
        if with_walls:
            wall_block = """
# define variables that reference current box edges
variable ztop equal zhi
variable zbot equal zlo

# walls whose positions are variables -> will update each timestep (units box)
fix wall_lo all wall/lj126 zlo v_zbot 1.0 1.0 2.5 units box pbc yes
fix wall_hi all wall/lj126 zhi v_ztop 1.0 1.0 2.5 units box pbc yes
"""
        text = f"""units real
comm_modify cutoff {comm_cutoff_a:.6g}
atom_style full

dimension 3
boundary p p p

bond_style hybrid harmonic
angle_style hybrid harmonic
dihedral_style hybrid multi/harmonic

read_data {data_file}
{special_bonds_line}

pair_style soft {soft_cutoff_a:.6g}
pair_coeff * * {soft_a:.6g}
neighbor 2.0 bin
neigh_modify every 1 delay 0 check yes
{wall_block}

thermo 50
thermo_style custom step time temp ebond eangle edihed eimp epair pe press pxx pyy pzz lx ly lz
dump 1 all atom 1000 soft_min.lammpstrj

# Guarded xy-isotropic box relaxation.  The artificial soft-pair pressure is
# not a physical production pressure, so keep the box motion deliberately tiny
# before the fixed-box minimization.
fix relaxbox all box/relax x 1.0 y 1.0 couple xy vmax 0.00001
min_style cg
minimize 1e-8 1e-8 200 200
unfix relaxbox

min_style cg
minimize 1e-8 1e-8 10000 10000

write_data soft_xy_min.lammps-data
write_data soft_min.lammps-data
"""
    elif profile == "smoke":
        wall_block = ""
        if with_walls:
            wall_block = """
# define variables that reference current box edges
variable ztop equal zhi
variable zbot equal zlo

# walls whose positions are variables -> will update each timestep (units box)
fix wall_lo all wall/lj126 zlo v_zbot 1.0 1.0 2.5 units box pbc yes
fix wall_hi all wall/lj126 zhi v_ztop 1.0 1.0 2.5 units box pbc yes
"""
        text = f"""units real
atom_style full
boundary p p p
comm_modify cutoff {comm_cutoff_a:.6g}

bond_style harmonic
angle_style harmonic
read_data {data_file}
{special_bonds_line}

pair_style soft {soft_cutoff_a:.6g}
pair_coeff * * {soft_a:.6g}
neighbor 2.0 bin
neigh_modify every 1 delay 0 check yes
{wall_block}

thermo 25
thermo_style custom step temp ebond eangle epair pe
dump softdump all atom 100 soft_min.lammpstrj

fix restrain all spring/self {spring_k:.6f}
min_style cg
minimize 1e-8 1e-8 1000 1000

velocity all create 300.0 4928459
fix relax all nve/limit 0.05
run {run_steps}
unfix relax

min_style cg
minimize 1e-8 1e-8 1000 1000
unfix restrain

write_data soft_min.lammps-data
"""
    else:
        raise ValueError(f"Unknown LAMMPS profile: {profile}")
    path.write_text(text, encoding="utf-8")


def parse_lammps_atoms(data_path: Path) -> dict[int, tuple[float, float, float]]:
    lines = data_path.read_text(encoding="utf-8", errors="ignore").splitlines()
    starts: dict[str, int] = {}
    for i, line in enumerate(lines):
        text = line.strip()
        if text.startswith("Atoms"):
            starts["Atoms"] = i
        elif text in {"Velocities", "Bonds", "Angles", "Dihedrals", "Impropers"}:
            starts[text] = i
    if "Atoms" not in starts:
        raise ValueError(f"No Atoms section found in {data_path}")
    following = [idx for name, idx in starts.items() if idx > starts["Atoms"]]
    end = min(following) if following else len(lines)
    coords: dict[int, tuple[float, float, float]] = {}
    for raw in lines[starts["Atoms"] + 2 : end]:
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        parts = line.split()
        if len(parts) < 7:
            continue
        atomid = int(parts[0])
        coords[atomid] = (float(parts[4]), float(parts[5]), float(parts[6]))
    if not coords:
        raise ValueError(f"No atom coordinates parsed from {data_path}")
    return coords


def parse_lammps_bounds(data_path: Path) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    xlo = ylo = zlo = None
    xhi = yhi = zhi = None
    for raw in data_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        parts = raw.split()
        if len(parts) >= 4 and parts[2:4] == ["xlo", "xhi"]:
            xlo = float(parts[0])
            xhi = float(parts[1])
        elif len(parts) >= 4 and parts[2:4] == ["ylo", "yhi"]:
            ylo = float(parts[0])
            yhi = float(parts[1])
        elif len(parts) >= 4 and parts[2:4] == ["zlo", "zhi"]:
            zlo = float(parts[0])
            zhi = float(parts[1])
    if xlo is None or xhi is None or ylo is None or yhi is None or zlo is None or zhi is None:
        raise ValueError(f"Could not parse box from {data_path}")
    lo_nm = (xlo / 10.0, ylo / 10.0, zlo / 10.0)
    box_nm = ((xhi - xlo) / 10.0, (yhi - ylo) / 10.0, (zhi - zlo) / 10.0)
    return lo_nm, box_nm


def parse_lammps_box(data_path: Path) -> tuple[float, float, float]:
    _lo_nm, box_nm = parse_lammps_bounds(data_path)
    return box_nm


def wrap_nm(value: float, box_len: float) -> float:
    if box_len <= 0:
        return value
    return value % box_len


def atom_map_from_gro(gro_path: Path) -> list[dict[str, object]]:
    _title, atoms, _box = parse_gro(gro_path)
    return [
        {
            "atomid": atom.atomid,
            "resid": atom.resid,
            "resname": atom.resname,
            "atomname": atom.atomname,
        }
        for atom in atoms
    ]


def write_gro_from_lammps(
    data_path: Path,
    atom_map_path: Path | None,
    out_path: Path,
    title: str,
    gro_template_path: Path | None = None,
) -> None:
    coords_a = parse_lammps_atoms(data_path)
    lo_nm, box_nm = parse_lammps_bounds(data_path)
    if gro_template_path is not None:
        atom_map = atom_map_from_gro(gro_template_path)
    elif atom_map_path is not None:
        atom_map = json.loads(atom_map_path.read_text(encoding="utf-8"))
    else:
        raise ValueError("Either atom_map_path or gro_template_path is required")
    with out_path.open("w", encoding="utf-8") as out:
        out.write(f"{title}\n")
        out.write(f"{len(atom_map):5d}\n")
        for rec in atom_map:
            atomid = int(rec["atomid"])
            x_a, y_a, z_a = coords_a[atomid]
            x = wrap_nm(x_a / 10.0 - lo_nm[0], box_nm[0])
            y = wrap_nm(y_a / 10.0 - lo_nm[1], box_nm[1])
            z = wrap_nm(z_a / 10.0 - lo_nm[2], box_nm[2])
            out.write(
                f"{int(rec['resid']) % 100000:5d}{str(rec['resname'])[:5]:>5s}"
                f"{str(rec['atomname'])[:5]:>5s}{atomid % 100000:5d}"
                f"{x:8.3f}{y:8.3f}{z:8.3f}\n"
            )
        out.write(f"{box_nm[0]:10.5f}{box_nm[1]:10.5f}{box_nm[2]:10.5f}\n")


def prepare(args: argparse.Namespace) -> None:
    workdir = Path(args.workdir)
    title, gro_atoms, box = parse_gro(workdir / args.gro)
    top_atoms, bonds, angles, topology_angle_audit = parse_topology_with_angles(
        workdir / args.top,
        workdir / args.ffnonbonded,
        workdir / args.ffbonded,
    )
    lammps_atoms, lammps_box, coordinate_fix = make_lammps_box_atoms(gro_atoms, box, args.padding_nm)
    (workdir / "lammps_coordinate_fix.json").write_text(json.dumps(coordinate_fix, indent=2) + "\n", encoding="utf-8")
    qc = write_qc(
        workdir / "lammps_bond_geometry_qc.tsv",
        lammps_atoms,
        bonds,
        lammps_box,
        args.direct_warn_a,
        args.mic_warn_a,
    )
    if qc["out_of_box_atoms"] or qc["mic_bonds_gt_warn"]:
        raise SystemExit(
            "Geometry QC failed before LAMMPS: "
            f"out_of_box_atoms={qc['out_of_box_atoms']} mic_bonds_gt_warn={qc['mic_bonds_gt_warn']}"
        )
    run_steps = args.run_steps if args.run_steps is not None else default_run_steps(args.lammps_profile)
    atom_map, lammps_angle_audit = write_lammps_data(
        workdir / args.data,
        lammps_atoms,
        top_atoms,
        bonds,
        angles,
        lammps_box,
        hybrid_bond_coeffs=args.lammps_profile in {"production_20260702", "xy_min"},
        include_angles=args.include_angles,
        angle_force_scale=args.angle_force_scale,
    )
    (workdir / "lammps_atom_map.json").write_text(json.dumps(atom_map, indent=2) + "\n", encoding="utf-8")
    write_soft_input(
        workdir / args.input,
        args.data,
        args.lammps_profile,
        run_steps,
        args.spring_k,
        args.comm_cutoff_a,
        args.with_walls,
        args.special_14_scale,
        args.soft_a,
        args.soft_cutoff_a,
    )
    summary = {
        "source_gro": args.gro,
        "source_top": args.top,
        "lammps_data": args.data,
        "soft_input": args.input,
        "lammps_profile": args.lammps_profile,
        "run_steps": run_steps,
        "comm_cutoff_a": args.comm_cutoff_a,
        "special_14_scale": args.special_14_scale,
        "soft_a": args.soft_a,
        "soft_cutoff_a": args.soft_cutoff_a,
        "with_walls": args.with_walls or args.lammps_profile == "production_20260702",
        "atom_count": len(top_atoms),
        "bond_count": len(bonds),
        "angle_count": len(angles),
        "topology_angle_audit": topology_angle_audit,
        "lammps_angle_audit": lammps_angle_audit,
        "qc": qc,
        "coordinate_fix": coordinate_fix,
        "note": (
            "LAMMPS soft relaxation uses generic bond restraints plus optional "
            "GROMACS-derived harmonic angle restraints, then returns to GROMACS "
            "topology for validation."
        ),
    }
    (workdir / "lammps_soft_relax_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {workdir / args.data}")
    print(f"wrote {workdir / args.input}")
    print(f"wrote {workdir / 'lammps_bond_geometry_qc.tsv'}")


def collect(args: argparse.Namespace) -> None:
    workdir = Path(args.workdir)
    gro_template = workdir / args.gro_template if args.gro_template else None
    atom_map_path = None if gro_template is not None else workdir / "lammps_atom_map.json"
    write_gro_from_lammps(workdir / args.data, atom_map_path, workdir / args.out, args.title, gro_template)
    print(f"wrote {workdir / args.out}")


def write_input(args: argparse.Namespace) -> None:
    workdir = Path(args.workdir)
    run_steps = args.run_steps if args.run_steps is not None else default_run_steps(args.lammps_profile)
    write_soft_input(
        workdir / args.input,
        args.data,
        args.lammps_profile,
        run_steps,
        args.spring_k,
        args.comm_cutoff_a,
        args.with_walls,
        args.special_14_scale,
        args.soft_a,
        args.soft_cutoff_a,
    )
    summary = {
        "lammps_data": args.data,
        "soft_input": args.input,
        "lammps_profile": args.lammps_profile,
        "run_steps": run_steps,
        "comm_cutoff_a": args.comm_cutoff_a,
        "special_14_scale": args.special_14_scale,
        "soft_a": args.soft_a,
        "soft_cutoff_a": args.soft_cutoff_a,
        "with_walls": args.with_walls or args.lammps_profile == "production_20260702",
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {workdir / args.input}")


def bond_qc_command(args: argparse.Namespace) -> None:
    workdir = Path(args.workdir)
    _title, gro_atoms, box = parse_gro(workdir / args.gro)
    _top_atoms, bonds = parse_topology(workdir / args.top)
    qc = write_qc(workdir / args.out, gro_atoms, bonds, box, args.direct_warn_a, args.mic_warn_a)
    summary = {
        "source_gro": args.gro,
        "source_top": args.top,
        "direct_warn_a": args.direct_warn_a,
        "mic_warn_a": args.mic_warn_a,
        "qc": qc,
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        f"bond_qc out_of_box={qc['out_of_box_atoms']} "
        f"mic_bonds_gt_warn={qc['mic_bonds_gt_warn']} "
        f"max_mic_A={qc['max_min_image_bond_A']:.6f}"
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(required=True)

    p_prepare = sub.add_parser("prepare")
    p_prepare.add_argument("--workdir", default=".")
    p_prepare.add_argument("--gro", default="conf.gro")
    p_prepare.add_argument("--top", default="topol.top")
    p_prepare.add_argument("--ffnonbonded", default="10Q5.ff/ffnonbonded.itp")
    p_prepare.add_argument("--ffbonded", default="10Q5.ff/ffbonded.itp")
    p_prepare.add_argument("--data", default="conf_converted.lmp")
    p_prepare.add_argument("--input", default="soft_eq.input")
    p_prepare.add_argument("--lammps-profile", choices=("production_20260702", "smoke", "xy_min"), default="production_20260702")
    p_prepare.add_argument("--run-steps", type=int, default=None)
    p_prepare.add_argument("--comm-cutoff-a", type=float, default=40.0)
    p_prepare.add_argument("--spring-k", type=float, default=1.0)
    p_prepare.add_argument("--padding-nm", type=float, default=0.5)
    p_prepare.add_argument("--direct-warn-a", type=float, default=100.0)
    p_prepare.add_argument("--mic-warn-a", type=float, default=40.0)
    p_prepare.add_argument("--with-walls", action="store_true", help="Add the 20260702 z wall/lj126 fixes to the LAMMPS input.")
    p_prepare.add_argument(
        "--special-14-scale",
        type=float,
        default=None,
        help="If set, add special_bonds lj/coul 0 0 SCALE so soft relaxation sees explicit 1-4 contacts.",
    )
    p_prepare.add_argument("--soft-a", type=float, default=5.0, help="LAMMPS soft pair A coefficient in kcal/mol.")
    p_prepare.add_argument("--soft-cutoff-a", type=float, default=1.0, help="LAMMPS soft pair cutoff in Angstrom.")
    p_prepare.add_argument("--include-angles", action=argparse.BooleanOptionalAction, default=True, help="Include GROMACS-derived harmonic angles in the LAMMPS soft data.")
    p_prepare.add_argument("--angle-force-scale", type=float, default=1.0, help="Scale factor applied after converting GROMACS angle force constants to LAMMPS real units.")
    p_prepare.set_defaults(func=prepare)

    p_collect = sub.add_parser("collect")
    p_collect.add_argument("--workdir", default=".")
    p_collect.add_argument("--data", default="soft_min.lammps-data")
    p_collect.add_argument("--out", default="soft_min_z_centered.gro")
    p_collect.add_argument("--title", default="PE C-C smoke after LAMMPS soft relaxation")
    p_collect.add_argument("--gro-template", default=None, help="Use this GRO file for residue and atom names instead of lammps_atom_map.json.")
    p_collect.set_defaults(func=collect)

    p_write_input = sub.add_parser("write-input")
    p_write_input.add_argument("--workdir", default=".")
    p_write_input.add_argument("--data", default="conf_converted.lmp")
    p_write_input.add_argument("--input", default="soft_eq.input")
    p_write_input.add_argument("--summary", default="lammps_soft_input_summary.json")
    p_write_input.add_argument("--lammps-profile", choices=("production_20260702", "smoke", "xy_min"), default="xy_min")
    p_write_input.add_argument("--run-steps", type=int, default=None)
    p_write_input.add_argument("--comm-cutoff-a", type=float, default=40.0)
    p_write_input.add_argument("--spring-k", type=float, default=1.0)
    p_write_input.add_argument("--with-walls", action="store_true", help="Add the 20260702 z wall/lj126 fixes to the LAMMPS input.")
    p_write_input.add_argument(
        "--special-14-scale",
        type=float,
        default=None,
        help="If set, add special_bonds lj/coul 0 0 SCALE so soft relaxation sees explicit 1-4 contacts.",
    )
    p_write_input.add_argument("--soft-a", type=float, default=5.0, help="LAMMPS soft pair A coefficient in kcal/mol.")
    p_write_input.add_argument("--soft-cutoff-a", type=float, default=1.0, help="LAMMPS soft pair cutoff in Angstrom.")
    p_write_input.set_defaults(func=write_input)

    p_bond_qc = sub.add_parser("bond-qc")
    p_bond_qc.add_argument("--workdir", default=".")
    p_bond_qc.add_argument("--gro", default="conf.gro")
    p_bond_qc.add_argument("--top", default="topol.top")
    p_bond_qc.add_argument("--out", default="bond_geometry_qc.tsv")
    p_bond_qc.add_argument("--summary", default="bond_geometry_qc.json")
    p_bond_qc.add_argument("--direct-warn-a", type=float, default=100.0)
    p_bond_qc.add_argument("--mic-warn-a", type=float, default=3.0)
    p_bond_qc.set_defaults(func=bond_qc_command)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
