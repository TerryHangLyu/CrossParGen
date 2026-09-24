#!/usr/bin/env python3
"""Segmented post-minimization loop for hard post-crosslink structures."""
from __future__ import annotations

import argparse
import json
import os
import re
import shlex
import sys
from pathlib import Path

from run_post_xlink_geometry_pipeline import (
    ROOT,
    bond_qc,
    bond_repair,
    cpu_bound_command,
    detect,
    run,
    targeted_untangle_mode,
)


SEGMENT_MDP = """; Finite-step 3D minimization segment for iterative repair.
integrator        = steep
emtol             = 500.0
emstep            = 0.0002
nsteps            = {nsteps}

nstxout_compressed = 0
nstvout            = 0
nstfout            = 0
nstenergy          = 500
nstlog             = 500

nstlist           = 1
cutoff-scheme     = Verlet
rlist             = 1.5
rcoulomb          = 1.2
rvdw              = 1.2
rvdw-switch       = 0.9
vdw-modifier      = Potential-shift-Verlet
DispCorr          = EnerPres

pbc                   = xyz
coulombtype           = PME
periodic_molecules    = yes
"""

LBFGS_MDP = """; 3D-PBC L-BFGS finish after strict geometry QC is already clean.
integrator        = l-bfgs
emtol             = 500.0
emstep            = 0.01
nsteps            = {nsteps}

nstxout_compressed = 500
nstvout            = 0
nstfout            = 0
nstenergy          = 500
nstlog             = 500

nstlist           = 1
cutoff-scheme     = Verlet
rlist             = 1.5
rcoulomb          = 1.2
rvdw              = 1.2
rvdw-switch       = 0.9
vdw-modifier      = Potential-shift-Verlet
DispCorr          = EnerPres

pbc                   = xyz
coulombtype           = PME
periodic_molecules    = yes
"""


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def write_segment_mdp(workdir: Path, filename: str, nsteps: int) -> None:
    (workdir / filename).write_text(SEGMENT_MDP.format(nsteps=nsteps), encoding="utf-8")


def write_lbfgs_mdp(workdir: Path, filename: str, nsteps: int) -> None:
    (workdir / filename).write_text(LBFGS_MDP.format(nsteps=nsteps), encoding="utf-8")


def parse_max_force(log_path: Path) -> float | None:
    if not log_path.exists():
        return None
    text = log_path.read_text(encoding="utf-8", errors="replace")
    if re.search(r"Maximum force\s+=\s+inf", text):
        return float("inf")
    matches = re.findall(r"Maximum force\s+=\s+([0-9.eE+-]+)", text)
    if matches:
        return float(matches[-1])
    if re.search(r"F-max\s+=\s+inf", text):
        return float("inf")
    step_matches = re.findall(r"Fmax=\s*([0-9.eE+-]+)", text)
    if step_matches:
        return float(step_matches[-1])
    return None


def relieve_pairs(
    workdir: Path,
    gro: str,
    prefix: str,
    cutoff_a: float,
    target_a: float,
    heavy_action: str,
    max_heavy_step_a: float,
) -> tuple[str, dict]:
    out = f"{prefix}_pairfix.gro"
    summary = f"{prefix}_pairfix.json"
    cmd = [
        sys.executable,
        str(ROOT / "pe_cc_smoke" / "relieve_close_pairs.py"),
        "--workdir",
        ".",
        "--gro",
        gro,
        "--top",
        "topol.top",
        "--out",
        out,
        "--summary",
        summary,
        "--cycles-tsv",
        f"{prefix}_pairfix_cycles.tsv",
        "--report",
        f"{prefix}_pairfix_report.tsv",
        "--cutoff-a",
        str(cutoff_a),
        "--target-a",
        str(target_a),
        "--max-cycles",
        "60",
        "--max-pairs-per-cycle",
        "300",
        "--heavy-action",
        heavy_action,
        "--max-heavy-step-a",
        str(max_heavy_step_a),
    ]
    run(cmd, workdir, allow_fail=True)
    return out, read_json(workdir / summary)


def short_gmx_min(workdir: Path, gro: str, prefix: str, nsteps: int, ntomp: int) -> tuple[str, dict]:
    mdp = f"{prefix}.mdp"
    deffnm = f"{prefix}_gmx"
    write_segment_mdp(workdir, mdp, nsteps)
    grompp = run(
        [
            "gmx",
            "grompp",
            "-f",
            mdp,
            "-c",
            gro,
            "-p",
            "topol.top",
            "-o",
            f"{deffnm}.tpr",
            "-maxwarn",
            "2",
        ],
        workdir,
        log=f"{deffnm}.grompp.log",
        allow_fail=True,
    )
    if grompp.returncode:
        return f"{deffnm}.gro", {"ok": False, "stage": "grompp", "returncode": grompp.returncode, "maximum_force": None}
    mdrun = run(
        [
            "gmx",
            "mdrun",
            "-ntmpi",
            "1",
            "-ntomp",
            str(ntomp),
            "-pin",
            "off",
            "-rdd",
            "1.0",
            "-deffnm",
            deffnm,
            "-s",
            f"{deffnm}.tpr",
        ],
        workdir,
        log=f"{deffnm}.mdrun.stdout",
        allow_fail=True,
    )
    max_force = parse_max_force(workdir / f"{deffnm}.log")
    bad = False
    if (workdir / f"{deffnm}.log").exists():
        log_text = (workdir / f"{deffnm}.log").read_text(encoding="utf-8", errors="replace")
        bad = "Fatal error" in log_text or "not finite" in log_text or "Maximum force     =            inf" in log_text
    return (
        f"{deffnm}.gro",
        {
            "ok": mdrun.returncode == 0 and not bad and max_force is not None,
            "stage": "mdrun",
            "returncode": mdrun.returncode,
            "maximum_force": max_force,
            "mdp": mdp,
        },
    )


def lbfgs_finish(workdir: Path, gro: str, prefix: str, nsteps: int, ntomp: int) -> tuple[str, dict]:
    mdp = f"{prefix}_xyz_lbfgs.mdp"
    deffnm = f"{prefix}_xyz_lbfgs"
    write_lbfgs_mdp(workdir, mdp, nsteps)
    grompp = run(
        [
            "gmx",
            "grompp",
            "-f",
            mdp,
            "-c",
            gro,
            "-p",
            "topol.top",
            "-o",
            f"{deffnm}.tpr",
            "-maxwarn",
            "2",
        ],
        workdir,
        log=f"{deffnm}.grompp.log",
        allow_fail=True,
    )
    if grompp.returncode:
        return f"{deffnm}.gro", {"ok": False, "stage": "grompp", "returncode": grompp.returncode, "maximum_force": None}
    mdrun = run(
        [
            "gmx",
            "mdrun",
            "-ntmpi",
            "1",
            "-ntomp",
            str(ntomp),
            "-pin",
            "off",
            "-rdd",
            "1.0",
            "-deffnm",
            deffnm,
            "-s",
            f"{deffnm}.tpr",
        ],
        workdir,
        log=f"{deffnm}.mdrun.stdout",
        allow_fail=True,
    )
    max_force = parse_max_force(workdir / f"{deffnm}.log")
    bad = False
    if (workdir / f"{deffnm}.log").exists():
        log_text = (workdir / f"{deffnm}.log").read_text(encoding="utf-8", errors="replace")
        bad = "Fatal error" in log_text or "not finite" in log_text or "Maximum force     =            inf" in log_text
    return (
        f"{deffnm}.gro",
        {
            "ok": mdrun.returncode == 0 and not bad and max_force is not None,
            "stage": "lbfgs",
            "returncode": mdrun.returncode,
            "maximum_force": max_force,
            "mdp": mdp,
        },
    )


def geometry_qc(workdir: Path, gro: str, prefix: str, jobs: int) -> dict:
    bond = bond_qc(workdir, gro, prefix)
    ring = detect(workdir, gro, prefix, jobs)
    return {
        "gro": gro,
        "bond": bond,
        "detect": ring,
        "geometry_ok": bond["missing_param_count"] == 0 and bond["fail_count"] == 0 and ring["piercing_count"] == 0,
    }


def refresh_symlink(link: Path, target: Path) -> None:
    if link.exists() or link.is_symlink():
        link.unlink()
    link.symlink_to(target)


def lammps_soft_precondition(
    workdir: Path,
    gro: str,
    prefix: str,
    lammps_command: str,
    lammps_profile: str,
    lammps_run_steps: int,
    soft_a: float,
    soft_cutoff_a: float,
    special_14_scale: float | None,
    ntomp: int,
) -> tuple[str, dict]:
    pre_dir = workdir / f"{prefix}_lmpsoft"
    pre_dir.mkdir(exist_ok=True)
    refresh_symlink(pre_dir / "start.gro", (workdir / gro).resolve())
    refresh_symlink(pre_dir / "topol.top", (workdir / "topol.top").resolve())
    ff_dir = workdir / "10Q5.ff"
    if ff_dir.exists():
        refresh_symlink(pre_dir / "10Q5.ff", ff_dir.resolve())
    run(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "repair_bonded_images.py"),
            "--workdir",
            ".",
            "--gro",
            "start.gro",
            "--top",
            "topol.top",
            "--out",
            "start_repaired.gro",
            "--summary",
            "start_repair_bonded_images.json",
            "--warn-a",
            "3.0",
        ],
        pre_dir,
    )

    run(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "lammps_soft_relax.py"),
            "prepare",
            "--workdir",
            ".",
            "--gro",
            "start_repaired.gro",
            "--top",
            "topol.top",
            "--data",
            "conf_converted.lmp",
            "--input",
            "soft_xy.input",
            "--lammps-profile",
            lammps_profile,
            "--run-steps",
            str(lammps_run_steps),
            "--with-walls",
            "--soft-a",
            str(soft_a),
            "--soft-cutoff-a",
            str(soft_cutoff_a),
            "--comm-cutoff-a",
            "40.0",
        ]
        + ([] if special_14_scale is None else ["--special-14-scale", str(special_14_scale)]),
        pre_dir,
    )
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(ntomp)
    command = cpu_bound_command(shlex.split(lammps_command) + ["-in", "soft_xy.input"])
    print("RUN", " ".join(command), flush=True)
    import subprocess

    with (pre_dir / "lammps_soft.log").open("w", encoding="utf-8") as handle:
        proc = subprocess.run(command, cwd=pre_dir, env=env, text=True, stdout=handle, stderr=subprocess.STDOUT)
    if proc.returncode:
        raise SystemExit(f"LAMMPS soft precondition failed with returncode={proc.returncode}: {' '.join(command)}")
    run(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "lammps_soft_relax.py"),
            "collect",
            "--workdir",
            ".",
            "--data",
            "soft_min.lammps-data",
            "--out",
            "soft_xy_min.gro",
            "--title",
            f"{prefix} LAMMPS soft precondition",
            "--gro-template",
            "start_repaired.gro",
        ],
        pre_dir,
    )
    repaired = bond_repair(
        pre_dir,
        "soft_xy_min.gro",
        "soft_xy_min_bondfix",
        max_step_a=0.02,
        max_bonds=80,
        target_delta_a=0.03,
        threshold_a=0.15,
        max_cycles=250,
        same_residue_depth=3,
        cross_residue_depth=1,
        atom_depth_cross=1,
        decay=0.55,
    )
    summary = {
        "directory": pre_dir.name,
        "start_gro": gro,
        "start_repaired_gro": "start_repaired.gro",
        "soft_gro": "soft_xy_min.gro",
        "repaired_gro": repaired,
        "soft_a": soft_a,
        "soft_cutoff_a": soft_cutoff_a,
        "special_14_scale": special_14_scale,
        "lammps_profile": lammps_profile,
        "lammps_run_steps": lammps_run_steps,
        "lammps_command": lammps_command,
    }
    (pre_dir / "precondition_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return f"{pre_dir.name}/{repaired}", summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", required=True)
    parser.add_argument("--start-gro", required=True)
    parser.add_argument("--prefix", default="segpost")
    parser.add_argument("--rounds", type=int, default=6)
    parser.add_argument("--nsteps", type=int, default=2500)
    parser.add_argument("--lbfgs-nsteps", type=int, default=20000)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--ntomp", type=int, default=8)
    parser.add_argument("--pair-cutoff-a", type=float, default=0.5)
    parser.add_argument("--pair-target-a", type=float, default=1.05)
    parser.add_argument("--pair-heavy-action", choices=("ignore", "atomwise"), default="ignore")
    parser.add_argument("--pair-max-heavy-step-a", type=float, default=0.02)
    parser.add_argument("--no-pre-lbfgs", action="store_true", help="Skip the L-BFGS attempt immediately after clean geometry QC.")
    parser.add_argument("--lammps-soft-pre", action="store_true", help="Run an xy_min LAMMPS soft preconditioning stage before segmented GROMACS repair.")
    parser.add_argument("--lammps-command", default="lmp", help="LAMMPS command string, e.g. 'lmp' or 'conda run -p /path/env lmp'.")
    parser.add_argument("--lammps-profile", choices=("production_20260702", "smoke", "xy_min"), default="xy_min")
    parser.add_argument("--lammps-run-steps", type=int, default=0)
    parser.add_argument("--soft-a", type=float, default=20.0, help="LAMMPS soft pair A coefficient for --lammps-soft-pre.")
    parser.add_argument("--soft-cutoff-a", type=float, default=2.5, help="LAMMPS soft pair cutoff in Angstrom for --lammps-soft-pre.")
    parser.add_argument("--special-14-scale", type=float, default=0.5, help="LAMMPS special_bonds 1-4 scale for --lammps-soft-pre.")
    args = parser.parse_args()

    workdir = Path(args.workdir).resolve()
    current = args.start_gro
    attempts: list[dict] = []
    precondition_summary = None

    if args.lammps_soft_pre:
        current, precondition_summary = lammps_soft_precondition(
            workdir,
            current,
            args.prefix,
            args.lammps_command,
            args.lammps_profile,
            args.lammps_run_steps,
            args.soft_a,
            args.soft_cutoff_a,
            args.special_14_scale,
            args.ntomp,
        )

    for round_id in range(1, args.rounds + 1):
        prefix = f"{args.prefix}_r{round_id}"
        current, pair_summary = relieve_pairs(
            workdir,
            current,
            prefix,
            args.pair_cutoff_a,
            args.pair_target_a,
            args.pair_heavy_action,
            args.pair_max_heavy_step_a,
        )
        qc0 = geometry_qc(workdir, current, f"{prefix}_prebond", args.jobs)

        if qc0["bond"]["fail_count"] > 0:
            current = bond_repair(
                workdir,
                current,
                f"{prefix}_bondfix",
                max_step_a=0.035,
                max_bonds=120,
                target_delta_a=0.03,
                threshold_a=0.15,
                max_cycles=250,
                same_residue_depth=3,
                cross_residue_depth=1,
                atom_depth_cross=1,
                decay=0.55,
            )
            qc0 = geometry_qc(workdir, current, f"{prefix}_postbond", args.jobs)

        if qc0["detect"]["piercing_count"] > 0:
            current = targeted_untangle_mode(
                workdir,
                current,
                f"{prefix}_untangle",
                args.jobs,
                mode="ring-residue",
                max_cycles=6,
                margin_a=0.3,
                max_step_a=0.25,
                neighbor_depth=1,
            )
            qc0 = geometry_qc(workdir, current, f"{prefix}_postuntangle", args.jobs)

        pre_lbfgs_summary = None
        pre_lbfgs_qc = None
        accepted = False
        if qc0["geometry_ok"] and not args.no_pre_lbfgs:
            lbfgs_gro, pre_lbfgs_summary = lbfgs_finish(workdir, current, f"{prefix}_pre", args.lbfgs_nsteps, args.ntomp)
            if (workdir / lbfgs_gro).exists():
                pre_lbfgs_qc = geometry_qc(workdir, lbfgs_gro, f"{prefix}_pre_postlbfgs", args.jobs)
                accepted = (
                    bool(pre_lbfgs_summary.get("ok"))
                    and pre_lbfgs_summary.get("maximum_force") is not None
                    and float(pre_lbfgs_summary["maximum_force"]) < 500.0
                    and pre_lbfgs_qc["geometry_ok"]
                )
                if accepted:
                    current = lbfgs_gro

        if accepted:
            attempt = {
                "round": round_id,
                "pair": pair_summary,
                "pre_min_qc": qc0,
                "pre_lbfgs": pre_lbfgs_summary,
                "post_pre_lbfgs_qc": pre_lbfgs_qc,
                "gmx": None,
                "post_min_qc": None,
                "lbfgs": None,
                "post_lbfgs_qc": None,
                "accepted": True,
            }
            attempts.append(attempt)
            break

        min_gro, min_summary = short_gmx_min(workdir, current, prefix, args.nsteps, args.ntomp)
        if (workdir / min_gro).exists():
            qc1 = geometry_qc(workdir, min_gro, f"{prefix}_postgmx", args.jobs)
            current = min_gro
        else:
            qc1 = {"gro": min_gro, "geometry_ok": False, "bond": {}, "detect": {}}

        accepted = (
            bool(min_summary.get("ok"))
            and min_summary.get("maximum_force") is not None
            and float(min_summary["maximum_force"]) < 500.0
            and qc1["geometry_ok"]
        )
        lbfgs_summary = None
        lbfgs_qc = None
        if not accepted and qc1["geometry_ok"]:
            lbfgs_gro, lbfgs_summary = lbfgs_finish(workdir, min_gro, prefix, args.lbfgs_nsteps, args.ntomp)
            if (workdir / lbfgs_gro).exists():
                lbfgs_qc = geometry_qc(workdir, lbfgs_gro, f"{prefix}_postlbfgs", args.jobs)
                current = lbfgs_gro
                accepted = (
                    bool(lbfgs_summary.get("ok"))
                    and lbfgs_summary.get("maximum_force") is not None
                    and float(lbfgs_summary["maximum_force"]) < 500.0
                    and lbfgs_qc["geometry_ok"]
                )
        attempt = {
            "round": round_id,
            "pair": pair_summary,
            "pre_min_qc": qc0,
            "pre_lbfgs": pre_lbfgs_summary,
            "post_pre_lbfgs_qc": pre_lbfgs_qc,
            "gmx": min_summary,
            "post_min_qc": qc1,
            "lbfgs": lbfgs_summary,
            "post_lbfgs_qc": lbfgs_qc,
            "accepted": accepted,
        }
        attempts.append(attempt)
        if accepted:
            break

    summary = {
        "workdir": str(workdir),
        "start_gro": args.start_gro,
        "final_gro": current,
        "accepted": bool(attempts and attempts[-1]["accepted"]),
        "precondition": precondition_summary,
        "attempts": attempts,
    }
    (workdir / f"{args.prefix}_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)
    raise SystemExit(0 if summary["accepted"] else 2)


if __name__ == "__main__":
    main()
