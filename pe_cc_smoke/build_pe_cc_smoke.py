#!/usr/bin/env python3
"""Build the direct C-C crosslinked PE smoke-test input set.

This script creates a self-contained GROMACS working directory:

- a copied and patched 10Q5 force-field directory
- local specbond.dat and residuetypes.dat files
- a two-chain DP10 PE PDB with one PEX:C1-PEX:C1 crosslink candidate
- expected crosslink/atom-count metadata
- a minimal energy-minimization mdp file

It intentionally follows the existing 20260702 workflow style: local residue
states are represented explicitly, and pdb2gmx/specbond is responsible for
writing the final crosslink topology.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
from dataclasses import dataclass
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SOURCE_FF = ROOT / "20260702" / "10Q5.ff"
SOURCE_SPECBOND = ROOT / "20260702" / "specbond.dat"
SOURCE_RESIDUETYPES = ROOT / "20260702" / "residuetypes.dat"

RESIDUE_STATES = ("PEH", "PE", "PEU", "PEX", "PED", "PET")
CHAIN_ID_POOL = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789@$"
CROSSLINK_DISTANCE_A = 1.54
BOX_A = (60.0, 40.0, 40.0)

PRESETS = {
    "smoke1": {"chain_count": 2, "dp": 10, "crosslinks": 1},
    "smoke2": {"chain_count": 4, "dp": 12, "crosslinks": 2},
    "small16_dp30_x8": {"chain_count": 16, "dp": 30, "crosslinks": 8},
    "small16_dp30_x24": {"chain_count": 16, "dp": 30, "crosslinks": 24},
    "small16_dp50_x24": {"chain_count": 16, "dp": 50, "crosslinks": 24},
    "formal64_dp50_x64": {"chain_count": 64, "dp": 50, "crosslinks": 64},
}


@dataclass(frozen=True)
class Crosslink:
    link_id: int
    chain_a: str
    chain_b: str
    repeat: int


@dataclass(frozen=True)
class BuildConfig:
    chain_count: int
    dp: int
    crosslinks: int


@dataclass
class Atom:
    serial: int
    name: str
    resname: str
    chain: str
    resseq: int
    x: float
    y: float
    z: float
    element: str


def chain_ids(chain_count: int) -> list[str]:
    if chain_count > len(CHAIN_ID_POOL):
        raise ValueError(f"chain_count={chain_count} exceeds available single-character PDB chain IDs ({len(CHAIN_ID_POOL)})")
    return list(CHAIN_ID_POOL[:chain_count])


def crosslink_repeats_for_pair(dp: int, n_links_for_pair: int) -> list[int]:
    if n_links_for_pair <= 0:
        return []
    allowed = list(range(3, dp - 1))
    if not allowed:
        raise ValueError(f"dp={dp} leaves no internal repeats for PEX with PEU/PED neighbors")
    if n_links_for_pair == 1:
        return [allowed[len(allowed) // 2]]
    step = max(3, len(allowed) // n_links_for_pair)
    repeats = []
    for i in range(n_links_for_pair):
        idx = min(len(allowed) - 1, int(round((i + 0.5) * len(allowed) / n_links_for_pair)))
        candidate = allowed[idx]
        while any(abs(candidate - existing) < 3 for existing in repeats):
            candidate += 1
            if candidate > allowed[-1]:
                candidate = allowed[0]
            if all(abs(candidate - existing) >= 3 for existing in repeats):
                break
        if any(abs(candidate - existing) < 3 for existing in repeats):
            raise ValueError(f"Could not place {n_links_for_pair} crosslinks with min_sep=3 for dp={dp}")
        repeats.append(candidate)
    repeats.sort()
    return repeats


def plan_crosslinks(config: BuildConfig) -> list[Crosslink]:
    ids = chain_ids(config.chain_count)
    if config.chain_count < 2:
        raise ValueError("At least two chains are required for direct C-C crosslinking")
    pair_count = config.chain_count // 2
    if config.crosslinks < 1:
        raise ValueError("At least one crosslink is required")
    base = config.crosslinks // pair_count
    remainder = config.crosslinks % pair_count
    links: list[Crosslink] = []
    link_id = 1
    for pair_idx in range(pair_count):
        n_for_pair = base + (1 if pair_idx < remainder else 0)
        repeats = crosslink_repeats_for_pair(config.dp, n_for_pair)
        a = ids[2 * pair_idx]
        b = ids[2 * pair_idx + 1]
        for repeat in repeats:
            links.append(Crosslink(link_id, a, b, repeat))
            link_id += 1
    if len(links) != config.crosslinks:
        raise ValueError(f"Planned {len(links)} crosslinks, expected {config.crosslinks}")
    return links


def residue_name_for_repeat(i: int, dp: int, pex_repeats: set[int]) -> str:
    if i == 1:
        return "PEH"
    if i == dp:
        return "PET"
    if i in pex_repeats:
        return "PEX"
    if i + 1 in pex_repeats:
        return "PEU"
    if i - 1 in pex_repeats:
        return "PED"
    return "PE"


def atoms_for_residue(resname: str) -> list[str]:
    if resname == "PEH":
        return ["C1", "H11", "H12", "H13", "C2", "H21", "H22"]
    if resname == "PET":
        return ["C1", "H11", "H12", "C2", "H21", "H22", "H23"]
    if resname == "PEX":
        return ["C1", "H12", "C2", "H21", "H22"]
    return ["C1", "H11", "H12", "C2", "H21", "H22"]


def default_charges() -> dict[str, dict[str, tuple[str, float]]]:
    return {
        "PEH": {
            "C1": ("opls_135", -0.180), "H11": ("opls_140", 0.060), "H12": ("opls_140", 0.060), "H13": ("opls_140", 0.060),
            "C2": ("opls_136", -0.120), "H21": ("opls_140", 0.060), "H22": ("opls_140", 0.060),
        },
        "PE": {
            "C1": ("opls_136", -0.120), "H11": ("opls_140", 0.060), "H12": ("opls_140", 0.060),
            "C2": ("opls_136", -0.120), "H21": ("opls_140", 0.060), "H22": ("opls_140", 0.060),
        },
        "PEU": {
            "C1": ("opls_136", -0.120), "H11": ("opls_140", 0.060), "H12": ("opls_140", 0.060),
            "C2": ("opls_136", -0.120), "H21": ("opls_140", 0.060), "H22": ("opls_140", 0.060),
        },
        "PEX": {
            "C1": ("opls_137", -0.060), "H12": ("opls_140", 0.060),
            "C2": ("opls_136", -0.120), "H21": ("opls_140", 0.060), "H22": ("opls_140", 0.060),
        },
        "PED": {
            "C1": ("opls_136", -0.120), "H11": ("opls_140", 0.060), "H12": ("opls_140", 0.060),
            "C2": ("opls_136", -0.120), "H21": ("opls_140", 0.060), "H22": ("opls_140", 0.060),
        },
        "PET": {
            "C1": ("opls_136", -0.120), "H11": ("opls_140", 0.060), "H12": ("opls_140", 0.060),
            "C2": ("opls_135", -0.180), "H21": ("opls_140", 0.060), "H22": ("opls_140", 0.060), "H23": ("opls_140", 0.060),
        },
    }


def chain_base(pair_index: int, in_pair_index: int) -> tuple[float, float, float]:
    col = pair_index % 8
    row = pair_index // 8
    base_y = 8.0 + col * 6.0
    base_z = 8.0 + row * 8.0
    return (8.0, base_y + in_pair_index * CROSSLINK_DISTANCE_A, base_z)


def carbon_positions(dp: int, start: tuple[float, float, float]) -> list[tuple[float, float, float]]:
    """Return 2*DP carbon positions for one chain in Angstrom."""
    positions: list[tuple[float, float, float]] = [start]
    bond = 1.54
    # A planar all-trans-like zigzag: adjacent bond directions differ by 68 deg,
    # giving a 112 deg C-C-C angle at each internal carbon.
    angles = (math.radians(34.0), math.radians(-34.0))
    for idx in range(1, dp * 2):
        theta = angles[(idx - 1) % 2]
        dx = bond * math.cos(theta)
        dy = bond * math.sin(theta)
        last = positions[-1]
        positions.append((last[0] + dx, last[1] + dy, last[2]))
    return positions


def hydrogen_position(
    carbon_pos: tuple[float, float, float],
    atom_name: str,
    chain_y: float,
    chain_index: int,
) -> tuple[float, float, float]:
    """Place hydrogens in simple non-overlapping positions for the smoke test."""
    x, y, z = carbon_pos
    side = 1.0 if chain_index == 0 else -1.0
    offsets = {
        "H11": (-0.35, 0.00, 0.98),
        "H12": (0.35, 0.00, -0.98),
        "H13": (-0.65, 0.55 * side, -0.55),
        "H21": (-0.35, 0.00, -0.98),
        "H22": (0.35, 0.00, 0.98),
        "H23": (0.65, -0.55 * side, -0.55),
    }
    dx, dy, dz = offsets[atom_name]
    return (x + dx, y + dy, z + dz)


def build_atoms(config: BuildConfig, crosslinks: list[Crosslink]) -> tuple[list[Atom], dict[tuple[str, int], int]]:
    atoms: list[Atom] = []
    serial = 1
    expected_c1: dict[tuple[str, int], int] = {}
    ids = chain_ids(config.chain_count)
    pex_by_chain: dict[str, set[int]] = {chain_id: set() for chain_id in ids}
    for link in crosslinks:
        pex_by_chain[link.chain_a].add(link.repeat)
        pex_by_chain[link.chain_b].add(link.repeat)

    for chain_index, chain_id in enumerate(ids):
        pair_index = chain_index // 2
        in_pair_index = chain_index % 2
        start = chain_base(pair_index, in_pair_index)
        cpos = carbon_positions(config.dp, start)
        for repeat in range(1, config.dp + 1):
            resname = residue_name_for_repeat(repeat, config.dp, pex_by_chain[chain_id])
            resseq = repeat
            c1_pos = cpos[(repeat - 1) * 2]
            c2_pos = cpos[(repeat - 1) * 2 + 1]
            coords = {"C1": c1_pos, "C2": c2_pos}
            for atom_name in atoms_for_residue(resname):
                if atom_name not in coords:
                    parent = c1_pos if atom_name.startswith("H1") else c2_pos
                    coords[atom_name] = hydrogen_position(parent, atom_name, start[1], chain_index)
                x, y, z = coords[atom_name]
                element = "C" if atom_name.startswith("C") else "H"
                atoms.append(Atom(serial, atom_name, resname, chain_id, resseq, x, y, z, element))
                if resname == "PEX" and atom_name == "C1":
                    expected_c1[(chain_id, repeat)] = serial
                serial += 1

    return atoms, expected_c1


def pdb_atom_line(atom: Atom) -> str:
    # PDB columns: atom name (13-16), altLoc blank, residue name (18-20),
    # chain ID (22), residue number (23-26). Keep residue names at three
    # characters so pdb2gmx does not merge them with the chain ID.
    return (
        f"ATOM  {atom.serial:5d} {atom.name:<4s} {atom.resname:>3s} {atom.chain:1s}"
        f"{atom.resseq:4d}    {atom.x:8.3f}{atom.y:8.3f}{atom.z:8.3f}"
        f"  1.00  0.00          {atom.element:>2s}\n"
    )


def write_pdb(path: Path, atoms: list[Atom]) -> None:
    with path.open("w", encoding="utf-8") as fh:
        fh.write(
            f"CRYST1{BOX_A[0]:9.3f}{BOX_A[1]:9.3f}{BOX_A[2]:9.3f}"
            "  90.00  90.00  90.00 P 1           1\n"
        )
        last_chain = None
        for atom in atoms:
            if last_chain is not None and atom.chain != last_chain:
                fh.write("TER\n")
            fh.write(pdb_atom_line(atom))
            last_chain = atom.chain
        fh.write("TER\nEND\n")


def load_charge_overrides(path: Path | None) -> dict[str, dict[str, float]]:
    if path is None:
        return {}
    data = json.loads(path.read_text(encoding="utf-8"))
    charges = data.get("residue_charges", data)
    overrides: dict[str, dict[str, float]] = {}
    for resname, atom_charges in charges.items():
        overrides[resname] = {atom: float(charge) for atom, charge in atom_charges.items()}
    return overrides


def residue_charge_table(charge_overrides: dict[str, dict[str, float]] | None = None) -> dict[str, dict[str, tuple[str, float]]]:
    charges = default_charges()
    if not charge_overrides:
        return charges
    for resname, atom_charges in charge_overrides.items():
        if resname not in charges:
            raise ValueError(f"Unknown residue in charge file: {resname}")
        for atom_name, charge in atom_charges.items():
            if atom_name not in charges[resname]:
                raise ValueError(f"Unknown atom in charge file: {resname}:{atom_name}")
            atom_type, _old_charge = charges[resname][atom_name]
            charges[resname][atom_name] = (atom_type, charge)
    return charges


def pe_rtp_text(charge_overrides: dict[str, dict[str, float]] | None = None) -> str:
    bondedtypes = """[ bondedtypes ]
; bonds  angles  dihedrals  impropers all_dihedrals nrexcl HH14 RemoveDih
     1       1          3          1        1         3      1     0

"""

    def block(name: str, atom_rows: list[tuple[str, str, float, int]], bonds: list[tuple[str, str]]) -> str:
        out = [f"[ {name} ]", " [ atoms ]"]
        for atom, atom_type, charge, group in atom_rows:
            out.append(f"  {atom:<4s} {atom_type:<9s} {charge:8.3f} {group:5d}")
        out.append(" [ bonds ]")
        for a, b in bonds:
            out.append(f"  {a:<4s} {b:<4s}")
        out.append("")
        return "\n".join(out)

    charges = residue_charge_table(charge_overrides)

    def atom_rows(resname: str) -> list[tuple[str, str, float, int]]:
        rows = []
        for atom_name in atoms_for_residue(resname):
            atom_type, charge = charges[resname][atom_name]
            rows.append((atom_name, atom_type, charge, 1))
        return rows

    head_bonds = [("C1", "H11"), ("C1", "H12"), ("C1", "H13"), ("C1", "C2"), ("C2", "H21"), ("C2", "H22"), ("C2", "+C1")]
    internal_bonds = [("-C2", "C1"), ("C1", "H11"), ("C1", "H12"), ("C1", "C2"), ("C2", "H21"), ("C2", "H22"), ("C2", "+C1")]
    xlink_bonds = [("-C2", "C1"), ("C1", "H12"), ("C1", "C2"), ("C2", "H21"), ("C2", "H22"), ("C2", "+C1")]
    tail_bonds = [("-C2", "C1"), ("C1", "H11"), ("C1", "H12"), ("C1", "C2"), ("C2", "H21"), ("C2", "H22"), ("C2", "H23")]

    blocks = [
        block("PEH", atom_rows("PEH"), head_bonds),
        block("PE", atom_rows("PE"), internal_bonds),
        block("PEU", atom_rows("PEU"), internal_bonds),
        block("PEX", atom_rows("PEX"), xlink_bonds),
        block("PED", atom_rows("PED"), internal_bonds),
        block("PET", atom_rows("PET"), tail_bonds),
    ]
    return bondedtypes + "\n".join(blocks) + "\n"


def read_specbond_body(path: Path) -> list[str]:
    lines = [ln.rstrip("\n") for ln in path.read_text(encoding="utf-8").splitlines()]
    if lines and lines[0].strip().isdigit():
        return [ln for ln in lines[1:] if ln.strip()]
    return [ln for ln in lines if ln.strip()]


def write_specbond(path: Path) -> None:
    body = read_specbond_body(SOURCE_SPECBOND)
    rule = "PEX C1 1 PEX C1 1 0.170000 PEX PEX"
    keys = {tuple(ln.split()[i] for i in (0, 1, 2, 3, 4, 5, 7, 8)) for ln in body if len(ln.split()) >= 9}
    key = tuple(rule.split()[i] for i in (0, 1, 2, 3, 4, 5, 7, 8))
    if key not in keys:
        body.append(rule)
    path.write_text(str(len(body)) + "\n" + "\n".join(body) + "\n", encoding="utf-8")


def write_residuetypes(path: Path) -> None:
    text = SOURCE_RESIDUETYPES.read_text(encoding="utf-8")
    existing = {ln.split()[0] for ln in text.splitlines() if ln.split()}
    additions = "".join(f"{res:<7s} 10Q\n" for res in RESIDUE_STATES if res not in existing)
    path.write_text(text.rstrip() + "\n" + additions, encoding="utf-8")


def write_em_mdp(path: Path) -> None:
    path.write_text(
        """integrator  = steep
nsteps      = 100
emtol       = 1000.0
emstep      = 0.001
cutoff-scheme = Verlet
nstlist     = 10
rlist       = 1.0
coulombtype = Cut-off
rcoulomb    = 1.0
vdwtype     = Cut-off
rvdw        = 1.0
pbc         = xyz
constraints = none
""",
        encoding="utf-8",
    )


def write_metadata(
    path: Path,
    config: BuildConfig,
    atoms: list[Atom],
    crosslinks: list[Crosslink],
    expected_c1: dict[tuple[str, int], int],
    charge_source: str,
) -> None:
    expected_crosslinks = []
    for link in crosslinks:
        expected_crosslinks.append(
            {
                "crosslink_id": link.link_id,
                "chain_a": link.chain_a,
                "resseq_a": link.repeat,
                "atom_a": "C1",
                "pdb_serial_a": expected_c1[(link.chain_a, link.repeat)],
                "chain_b": link.chain_b,
                "resseq_b": link.repeat,
                "atom_b": "C1",
                "pdb_serial_b": expected_c1[(link.chain_b, link.repeat)],
                "target_distance_A": CROSSLINK_DISTANCE_A,
            }
        )
    expected = {
        "chain_count": config.chain_count,
        "dp": config.dp,
        "crosslink_count": config.crosslinks,
        "expected_atom_count": len(atoms),
        "expected_crosslinks": expected_crosslinks,
        "residue_states": list(RESIDUE_STATES),
        "reactive_atom": "C1",
        "deleted_hydrogen": "H11",
        "charge_source": charge_source,
    }
    path.write_text(json.dumps(expected, indent=2) + "\n", encoding="utf-8")


def write_selection_map(path: Path, crosslinks: list[Crosslink]) -> None:
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["crosslink_id", "chain_a", "resseq_a", "resname_a", "atom_a", "chain_b", "resseq_b", "resname_b", "atom_b"])
        for link in crosslinks:
            writer.writerow([link.link_id, link.chain_a, link.repeat, "PEX", "C1", link.chain_b, link.repeat, "PEX", "C1"])


def prepare_workdir(workdir: Path, config: BuildConfig, charge_file: Path | None = None) -> None:
    if workdir.exists():
        shutil.rmtree(workdir)
    workdir.mkdir(parents=True)
    shutil.copytree(SOURCE_FF, workdir / "10Q5.ff")
    charge_overrides = load_charge_overrides(charge_file)
    charge_source = str(charge_file) if charge_file else "temporary_opls_alkane_debug_charges"
    (workdir / "10Q5.ff" / "pe_cc.rtp").write_text(pe_rtp_text(charge_overrides), encoding="utf-8")
    write_specbond(workdir / "specbond.dat")
    write_specbond(workdir / "10Q5.ff" / "specbond.dat")
    write_residuetypes(workdir / "residuetypes.dat")
    crosslinks = plan_crosslinks(config)
    atoms, expected_c1 = build_atoms(config, crosslinks)
    write_pdb(workdir / "pe_cc_smoke.pdb", atoms)
    write_metadata(workdir / "expected_crosslinks.json", config, atoms, crosslinks, expected_c1, charge_source)
    write_selection_map(workdir / "selection_map.csv", crosslinks)
    write_em_mdp(workdir / "em.mdp")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default="pe_cc_smoke/work", help="Directory to create")
    parser.add_argument("--preset", choices=sorted(PRESETS), default=None, help="Named Future size ladder preset")
    parser.add_argument("--chain-count", type=int, default=2)
    parser.add_argument("--dp", type=int, default=10, help="Ethylene repeat units per chain")
    parser.add_argument("--crosslinks", type=int, default=1)
    parser.add_argument("--charge-file", type=Path, default=None, help="RESP charge JSON to write into pe_cc.rtp")
    args = parser.parse_args()
    if args.preset:
        config = BuildConfig(**PRESETS[args.preset])
    else:
        config = BuildConfig(chain_count=args.chain_count, dp=args.dp, crosslinks=args.crosslinks)
    workdir = (ROOT / args.workdir).resolve() if not Path(args.workdir).is_absolute() else Path(args.workdir)
    charge_file = args.charge_file.resolve() if args.charge_file else None
    prepare_workdir(workdir, config, charge_file)
    print(f"Wrote PE C-C smoke-test inputs to {workdir}")
    print(f"System: chain_count={config.chain_count}, dp={config.dp}, crosslinks={config.crosslinks}")
    print("Next:")
    print("  cd", workdir)
    print("  module load GROMACS")
    print("  gmx pdb2gmx -f pe_cc_smoke.pdb -ff 10Q5 -water none -merge all -o conf.gro -p topol.top > pdb2gmx.log 2>&1")


if __name__ == "__main__":
    main()
