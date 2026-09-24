#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import subprocess
from dataclasses import dataclass
from pathlib import Path
from statistics import mean, pstdev

from crosspargen.pe_aromatic_cleanup import _qc


@dataclass
class Atom:
    resid: int
    resname: str
    name: str
    serial: int
    x: float
    y: float
    z: float


def run(cmd: list[str], cwd: Path, stdout: Path) -> int:
    with stdout.open("w", encoding="utf-8") as handle:
        proc = subprocess.run(cmd, cwd=cwd, text=True, stdout=handle, stderr=subprocess.STDOUT)
    return proc.returncode


def parse_gro(path: Path) -> tuple[str, list[Atom], tuple[float, float, float]]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    atoms: list[Atom] = []
    for line in lines[2:-1]:
        atoms.append(
            Atom(
                resid=int(line[0:5]),
                resname=line[5:10].strip(),
                name=line[10:15].strip(),
                serial=int(line[15:20]),
                x=float(line[20:28]),
                y=float(line[28:36]),
                z=float(line[36:44]),
            )
        )
    box_parts = lines[-1].split()
    box = (float(box_parts[0]), float(box_parts[1]), float(box_parts[2]))
    return lines[0], atoms, box


def parse_fmax(log_path: Path) -> float | None:
    if not log_path.exists():
        return None
    text = log_path.read_text(encoding="utf-8", errors="ignore")
    matches = re.findall(r"Maximum force\s+=\s+([0-9.Ee+-]+)", text)
    return float(matches[-1]) if matches else None


def link_forcefield_for_qc(top: Path, workdir: Path) -> None:
    text = top.read_text(encoding="utf-8", errors="ignore")
    match = re.search(r'#include\s+"([^"]+/[^"/]+\.ff)/forcefield\.itp"', text)
    if not match:
        return
    ff_dir = Path(match.group(1))
    link = workdir / "10Q5.ff"
    if link.exists() or link.is_symlink():
        return
    try:
        link.symlink_to(ff_dir)
    except OSError:
        pass


def write_anneal_mdp(path: Path, nsteps: int, dt_ps: float, high_temp: float) -> None:
    total_ps = nsteps * dt_ps
    half_ps = total_ps / 2.0
    path.write_text(
        f"""; Dry membrane short annealing validation.
integrator              = md
dt                      = {dt_ps}
nsteps                  = {nsteps}
comm-mode               = Linear
nstxout-compressed      = 1000
nstenergy               = 1000
nstlog                  = 1000
continuation            = no
constraints             = none
cutoff-scheme           = Verlet
nstlist                 = 20
rlist                   = 1.2
coulombtype             = Cut-off
rcoulomb                = 1.2
vdwtype                 = Cut-off
rvdw                    = 1.2
vdw-modifier            = Potential-shift
DispCorr                = EnerPres
tcoupl                  = v-rescale
tc-grps                 = System
tau_t                   = 1.0
ref_t                   = 300
annealing               = single
annealing-npoints       = 3
annealing-time          = 0 {half_ps:.4f} {total_ps:.4f}
annealing-temp          = 300 {high_temp:.1f} 300
pcoupl                  = no
pbc                     = xyz
periodic-molecules      = no
gen_vel                 = yes
gen_temp                = 300
gen_seed                = 4928459
""",
        encoding="utf-8",
    )


def write_hight_mdp(path: Path, nsteps: int, dt_ps: float, high_temp: float) -> None:
    path.write_text(
        f"""; Dry membrane high-temperature relaxation validation.
integrator              = md
dt                      = {dt_ps}
nsteps                  = {nsteps}
comm-mode               = Linear
nstxout-compressed      = 1000
nstenergy               = 1000
nstlog                  = 1000
continuation            = yes
constraints             = none
cutoff-scheme           = Verlet
nstlist                 = 20
rlist                   = 1.2
coulombtype             = Cut-off
rcoulomb                = 1.2
vdwtype                 = Cut-off
rvdw                    = 1.2
vdw-modifier            = Potential-shift
DispCorr                = EnerPres
tcoupl                  = v-rescale
tc-grps                 = System
tau_t                   = 1.0
ref_t                   = {high_temp:.1f}
pcoupl                  = no
pbc                     = xyz
periodic-molecules      = no
gen_vel                 = no
""",
        encoding="utf-8",
    )


def write_em_mdp(path: Path) -> None:
    path.write_text(
        """; Final post-anneal steepest-descent cleanup.
integrator              = steep
emtol                   = 500.0
emstep                  = 0.003
nsteps                  = 10000
nstxout-compressed      = 500
nstenergy               = 500
nstlog                  = 500
cutoff-scheme           = Verlet
nstlist                 = 20
rlist                   = 1.2
coulombtype             = Cut-off
rcoulomb                = 1.2
vdwtype                 = Cut-off
rvdw                    = 1.2
vdw-modifier            = Potential-shift
DispCorr                = EnerPres
pbc                     = xyz
periodic-molecules      = yes
constraints             = none
""",
        encoding="utf-8",
    )


def bin_index(value: float, box_len: float, bins: int) -> int:
    if box_len <= 0:
        return 0
    return max(0, min(bins - 1, int((value % box_len) / box_len * bins)))


def uniformity_metrics(gro: Path, insertion_csv: Path | None, out_prefix: Path, bins: int) -> dict:
    _, atoms, box = parse_gro(gro)
    polymer_atoms = [a for a in atoms if a.resname != "CL"]
    heavy_atoms = [a for a in polymer_atoms if not a.name.startswith("H")]
    counts = [[0 for _ in range(bins)] for _ in range(bins)]
    zvals: list[list[list[float]]] = [[[] for _ in range(bins)] for _ in range(bins)]
    for atom in heavy_atoms:
        ix = bin_index(atom.x, box[0], bins)
        iy = bin_index(atom.y, box[1], bins)
        counts[ix][iy] += 1
        zvals[ix][iy].append(atom.z)
    flat_counts = [v for row in counts for v in row]
    nonzero_counts = [v for v in flat_counts if v > 0]
    thickness = [max(cell) - min(cell) for row in zvals for cell in row if cell]

    cross_counts = [[0 for _ in range(bins)] for _ in range(bins)]
    crosslink_centers = 0
    if insertion_csv and insertion_csv.exists():
        by_link: dict[str, list[int]] = {}
        with insertion_csv.open(newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                by_link.setdefault(row["link_id"], []).append(int(row["linker_atom_serial"]))
        atom_by_serial = {a.serial: a for a in atoms}
        for serials in by_link.values():
            pts = [atom_by_serial[s] for s in serials if s in atom_by_serial]
            if not pts:
                continue
            x = mean([p.x for p in pts])
            y = mean([p.y for p in pts])
            cross_counts[bin_index(x, box[0], bins)][bin_index(y, box[1], bins)] += 1
            crosslink_centers += 1
    flat_cross = [v for row in cross_counts for v in row]

    def cv(values: list[float]) -> float | None:
        vals = [float(v) for v in values]
        if not vals or mean(vals) == 0:
            return None
        return pstdev(vals) / mean(vals)

    density_csv = out_prefix.with_name(out_prefix.name + "_xy_density_bins.csv")
    with density_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["ix", "iy", "heavy_atom_count", "crosslink_count", "thickness_nm"])
        for ix in range(bins):
            for iy in range(bins):
                cell_z = zvals[ix][iy]
                writer.writerow([ix, iy, counts[ix][iy], cross_counts[ix][iy], (max(cell_z) - min(cell_z)) if cell_z else ""])

    return {
        "source_gro": str(gro),
        "box_nm": box,
        "bins": bins,
        "heavy_atom_count": len(heavy_atoms),
        "xy_density": {
            "mean_heavy_atoms_per_bin": mean(flat_counts),
            "cv_all_bins": cv(flat_counts),
            "cv_nonzero_bins": cv(nonzero_counts),
            "empty_bin_count": sum(1 for v in flat_counts if v == 0),
        },
        "crosslink_distribution": {
            "crosslink_centers": crosslink_centers,
            "mean_crosslinks_per_bin": mean(flat_cross),
            "cv_all_bins": cv(flat_cross),
            "empty_bin_count": sum(1 for v in flat_cross if v == 0),
        },
        "thickness": {
            "mean_nm": mean(thickness) if thickness else None,
            "std_nm": pstdev(thickness) if len(thickness) > 1 else 0.0,
            "cv": cv(thickness),
            "min_nm": min(thickness) if thickness else None,
            "max_nm": max(thickness) if thickness else None,
        },
        "bin_csv": str(density_csv),
    }


def gromacs_stage(gmx: str, workdir: Path, prefix: str, mdp: Path, gro: Path, top: Path, ntomp: int, gpu: bool) -> dict:
    workdir = workdir.resolve()
    mdp = mdp.resolve()
    gro = gro.resolve()
    top = top.resolve()
    tpr = workdir / f"{prefix}.tpr"
    grompp_log = workdir / f"{prefix}.grompp.log"
    mdrun_log = workdir / f"{prefix}.mdrun.stdout"
    grompp_rc = run([gmx, "grompp", "-f", str(mdp), "-c", str(gro), "-p", str(top), "-o", str(tpr), "-maxwarn", "2"], workdir, grompp_log)
    mdrun_rc = None
    if grompp_rc == 0:
        cmd = [gmx, "mdrun", "-deffnm", str(workdir / prefix), "-ntmpi", "1", "-ntomp", str(ntomp)]
        if gpu:
            cmd += ["-nb", "gpu", "-pme", "cpu", "-bonded", "cpu"]
        mdrun_rc = run(cmd, workdir, mdrun_log)
    return {
        "prefix": prefix,
        "mdp": str(mdp),
        "input_gro": str(gro),
        "topology": str(top),
        "grompp_rc": grompp_rc,
        "mdrun_rc": mdrun_rc,
        "output_gro": str(workdir / f"{prefix}.gro"),
        "grompp_log": str(grompp_log),
        "mdrun_stdout": str(mdrun_log),
        "fmax": parse_fmax(workdir / f"{prefix}.mdrun.stdout"),
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--system", required=True)
    parser.add_argument("--input-gro", required=True)
    parser.add_argument("--top", required=True)
    parser.add_argument("--insertion-csv")
    parser.add_argument("--workdir", required=True)
    parser.add_argument("--gmx", default="gmx")
    parser.add_argument("--ntomp", type=int, default=8)
    parser.add_argument("--bins", type=int, default=5)
    parser.add_argument("--anneal-steps", type=int, default=5000)
    parser.add_argument("--hight-steps", type=int, default=10000)
    parser.add_argument("--dt-ps", type=float, default=0.001)
    parser.add_argument("--high-temp", type=float, default=600.0)
    parser.add_argument("--gpu", action="store_true")
    args = parser.parse_args()

    workdir = Path(args.workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    input_gro = Path(args.input_gro).resolve()
    top = Path(args.top).resolve()
    local_gro = workdir / "input.gro"
    local_top = workdir / "topol.top"
    local_gro.write_text(input_gro.read_text(encoding="utf-8", errors="ignore"), encoding="utf-8")
    local_top.write_text(top.read_text(encoding="utf-8", errors="ignore"), encoding="utf-8")
    link_forcefield_for_qc(local_top, workdir)

    anneal_mdp = workdir / "anneal.mdp"
    hight_mdp = workdir / "highT_relax.mdp"
    em_mdp = workdir / "post_anneal_final_em.mdp"
    write_anneal_mdp(anneal_mdp, args.anneal_steps, args.dt_ps, args.high_temp)
    write_hight_mdp(hight_mdp, args.hight_steps, args.dt_ps, args.high_temp)
    write_em_mdp(em_mdp)

    stages = []
    stages.append(gromacs_stage(args.gmx, workdir, "anneal", anneal_mdp, local_gro, local_top, args.ntomp, args.gpu))
    if stages[-1]["mdrun_rc"] != 0:
        if args.gpu:
            stages[-1]["gpu_failed_fallback_needed"] = True
        audit = {"system": args.system, "accepted": False, "stages": stages}
        (workdir / "stage2_production_prep_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
        print(json.dumps(audit, indent=2))
        return 1
    stages.append(gromacs_stage(args.gmx, workdir, "highT_relax", hight_mdp, workdir / "anneal.gro", local_top, args.ntomp, args.gpu))
    if stages[-1]["mdrun_rc"] != 0:
        audit = {"system": args.system, "accepted": False, "stages": stages}
        (workdir / "stage2_production_prep_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
        print(json.dumps(audit, indent=2))
        return 1
    stages.append(gromacs_stage(args.gmx, workdir, "post_anneal_final_em", em_mdp, workdir / "highT_relax.gro", local_top, args.ntomp, args.gpu))

    qc = _qc(workdir, "post_anneal_final_em.gro", "post_anneal_final_qc", jobs=max(args.ntomp, 1))
    uniformity = uniformity_metrics(
        workdir / "post_anneal_final_em.gro",
        Path(args.insertion_csv).resolve() if args.insertion_csv else None,
        workdir / "post_anneal_uniformity",
        args.bins,
    )
    accepted = (
        stages[-1]["mdrun_rc"] == 0
        and (stages[-1]["fmax"] is not None and stages[-1]["fmax"] < 500.0)
        and qc["accepted_geometry"]
    )
    audit = {
        "system": args.system,
        "accepted": accepted,
        "stage_order": ["anneal", "highT_relax", "post_anneal_final_em", "final_qc", "uniformity_qc"],
        "settings": {
            "anneal_steps": args.anneal_steps,
            "highT_steps": args.hight_steps,
            "dt_ps": args.dt_ps,
            "high_temp_K": args.high_temp,
            "bins": args.bins,
            "ntomp": args.ntomp,
            "gpu_requested": args.gpu,
        },
        "stages": stages,
        "final_qc": qc,
        "uniformity": uniformity,
    }
    (workdir / "stage2_production_prep_audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(audit, indent=2))
    return 0 if accepted else 2


if __name__ == "__main__":
    raise SystemExit(main())
