#!/usr/bin/env python3
"""Prepare a lightweight 20260702 crosslink-insertion probe directory."""
from __future__ import annotations

import argparse
import re
import shutil
from pathlib import Path

from lammps_soft_relax import parse_gro, parse_topology


CHAIN_IDS = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"


def extract_2c_template(make_script: Path, length: int, out_path: Path) -> None:
    text = make_script.read_text(encoding="utf-8", errors="ignore")
    pattern = (
        rf"echo \"[^\"]*Length_of_Crosslinker={length}[^\"]*\"\s*"
        rf"\ncat <<'EOF' > 2C\.pdb\n(.*?)\nEOF"
    )
    match = re.search(pattern, text, flags=re.S)
    if not match:
        raise ValueError(f"Could not extract Length_of_Crosslinker={length} 2C.pdb block from {make_script}")
    out_path.write_text(match.group(1), encoding="utf-8")


def extract_named_heredoc(make_script: Path, target_name: str, out_path: Path) -> None:
    text = make_script.read_text(encoding="utf-8", errors="ignore")
    pattern = rf"cat <<'EOF' > {re.escape(target_name)}\n(.*?)\nEOF"
    match = re.search(pattern, text, flags=re.S)
    if not match:
        raise ValueError(f"Could not extract {target_name} heredoc from {make_script}")
    out_path.write_text(match.group(1), encoding="utf-8")


def residue_sequence(atoms):
    sequence = []
    last = None
    for atom in atoms:
        key = (atom.resid, atom.resname)
        if key != last:
            sequence.append(key)
            last = key
    return sequence


def infer_chain_for_residues(atoms, residues_per_chain: int) -> dict[tuple[int, str, int], str]:
    mapping: dict[tuple[int, str, int], str] = {}
    chain_index = 0
    residue_index = -1
    last = None
    for atom in atoms:
        key_plain = (atom.resid, atom.resname)
        if key_plain != last:
            residue_index += 1
            last = key_plain
            if residue_index > 0 and residue_index % residues_per_chain == 0:
                chain_index += 1
            if chain_index >= len(CHAIN_IDS):
                raise ValueError("Too many chains for one-character PDB chain identifiers")
        mapping[(atom.resid, atom.resname, residue_index)] = CHAIN_IDS[chain_index]
    return mapping


def write_main_chains_pdb(
    out_path: Path,
    gro_path: Path,
    top_path: Path,
    residues_per_chain: int,
    exclude_resnames: set[str],
) -> None:
    _title, gro_atoms, box = parse_gro(gro_path)
    _top_atoms, bonds = parse_topology(top_path)
    kept = [atom for atom in gro_atoms if atom.resname not in exclude_resnames]
    old_to_new = {atom.atomid: i + 1 for i, atom in enumerate(kept)}
    chain_by_residue = infer_chain_for_residues(kept, residues_per_chain)

    residue_counter = -1
    last = None
    residue_local_index: dict[tuple[int, str, int], int] = {}
    chain_resseq_counter: dict[str, int] = {}
    for atom in kept:
        key_plain = (atom.resid, atom.resname)
        if key_plain != last:
            residue_counter += 1
            last = key_plain
            chain = chain_by_residue[(atom.resid, atom.resname, residue_counter)]
            chain_resseq_counter[chain] = chain_resseq_counter.get(chain, 0) + 1
            residue_local_index[(atom.resid, atom.resname, residue_counter)] = chain_resseq_counter[chain]

    residue_counter = -1
    last = None
    atom_residue_index: dict[int, int] = {}
    for atom in kept:
        key_plain = (atom.resid, atom.resname)
        if key_plain != last:
            residue_counter += 1
            last = key_plain
        atom_residue_index[atom.atomid] = residue_counter

    with out_path.open("w", encoding="utf-8") as out:
        out.write("REMARK generated lightweight xlink probe from 20260702 common_uncrosslinked.gro\n")
        out.write(
            f"CRYST1{box[0] * 10.0:9.3f}{box[1] * 10.0:9.3f}{box[2] * 10.0:9.3f}"
            "  90.00  90.00  90.00 P 1           1\n"
        )
        for atom in kept:
            ridx = atom_residue_index[atom.atomid]
            chain = chain_by_residue[(atom.resid, atom.resname, ridx)]
            resseq = residue_local_index[(atom.resid, atom.resname, ridx)]
            element = atom.atomname[0].upper()
            out.write(
                f"ATOM  {old_to_new[atom.atomid]:5d} {atom.atomname[:4]:>4s} {atom.resname[:4]:>4s}"
                f"{chain:1s}{resseq:4d}    "
                f"{atom.x * 10.0:8.3f}{atom.y * 10.0:8.3f}{atom.z * 10.0:8.3f}"
                f"  1.00  0.00          {element:>2s}\n"
            )
        conect: dict[int, set[int]] = {}
        for atom_i, atom_j in bonds:
            if atom_i not in old_to_new or atom_j not in old_to_new:
                continue
            new_i = old_to_new[atom_i]
            new_j = old_to_new[atom_j]
            conect.setdefault(new_i, set()).add(new_j)
            conect.setdefault(new_j, set()).add(new_i)
        for atom_i in sorted(conect):
            neighbors = sorted(conect[atom_i])
            for start in range(0, len(neighbors), 4):
                chunk = neighbors[start : start + 4]
                out.write("CONECT%5d%s\n" % (atom_i, "".join(f"{n:5d}" for n in chunk)))
        out.write("END\n")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-dir", default="20260702/dry_membrane_candidate_source")
    parser.add_argument("--make-script", default="20260702/make_dry_membrane.sh")
    parser.add_argument("--pipeline", default="20260702/xlink_full_pipeline_v5.py")
    parser.add_argument("--outdir", default="xlink_probe_20260702")
    parser.add_argument("--crosslinker-length", type=int, default=5)
    parser.add_argument("--residues-per-chain", type=int, default=150)
    args = parser.parse_args()

    source_dir = Path(args.source_dir)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    write_main_chains_pdb(
        outdir / "main_chains.pdb",
        source_dir / "common_uncrosslinked.gro",
        source_dir / "start.top",
        residues_per_chain=args.residues_per_chain,
        exclude_resnames={"SOL"},
    )
    extract_2c_template(Path(args.make_script), args.crosslinker_length, outdir / "2C.pdb")
    extract_named_heredoc(Path(args.make_script), "CL.pdb", outdir / "CL.pdb")
    shutil.copy2(args.pipeline, outdir / "xlink_full_pipeline.py")
    shutil.copytree(source_dir / "10Q5.ff", outdir / "10Q5.ff", dirs_exist_ok=True)
    shutil.copy2(source_dir / "specbond.dat", outdir / "specbond.dat")
    shutil.copy2(source_dir / "residuetypes.dat", outdir / "residuetypes.dat")
    print(f"wrote {outdir / 'main_chains.pdb'}")
    print(f"wrote {outdir / '2C.pdb'}")
    print(f"wrote {outdir / 'CL.pdb'}")
    print(f"wrote {outdir / 'xlink_full_pipeline.py'}")


if __name__ == "__main__":
    main()
