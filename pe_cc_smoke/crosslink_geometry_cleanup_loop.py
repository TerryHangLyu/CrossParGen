#!/usr/bin/env python3
"""Run a conservative geometry cleanup loop for crosslinked structures.

This driver combines the small tools developed for post-crosslink insertion
cleanup:

1. all-bonds bond-through-ring detection;
2. hybrid local untangling with selected residues moved rigidly;
3. bonded-image repair;
4. nonbonded clash relief, including same-residue H clashes;
5. bond-length QC.

It intentionally keeps GROMACS/LAMMPS optimization outside the mandatory loop so
the geometry operations can be tested independently and inserted before either
optimizer.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GEOMETRY = ROOT / "pe_cc_smoke" / "geometry_untangle.py"
REPAIR = ROOT / "pe_cc_smoke" / "repair_bonded_images.py"
RELIEVE = ROOT / "pe_cc_smoke" / "relieve_clashes.py"
SOFT = ROOT / "pe_cc_smoke" / "lammps_soft_relax.py"


def run_command(cmd: list[str], cwd: Path) -> subprocess.CompletedProcess[str]:
    print("RUN", " ".join(cmd), flush=True)
    return subprocess.run(cmd, cwd=cwd, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=True)


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def detect(workdir: Path, gro: str, top: str, prefix: str, jobs: int) -> dict:
    summary = f"{prefix}_detect_all.json"
    run_command(
        [
            sys.executable,
            str(GEOMETRY),
            "detect",
            "--workdir",
            ".",
            "--gro",
            gro,
            "--top",
            top,
            "--auto-rings",
            "--bond-scope",
            "all",
            "--long-bond-a",
            "2.0",
            "--min-segment-t",
            "0.15",
            "--max-segment-t",
            "0.85",
            "--edge-tol-a",
            "0.03",
            "--jobs",
            str(jobs),
            "--out",
            f"{prefix}_detect_all.tsv",
            "--summary",
            summary,
        ],
        workdir,
    )
    return read_json(workdir / summary)


def bond_qc(workdir: Path, gro: str, top: str, prefix: str) -> dict:
    summary = f"{prefix}_bond_qc.json"
    run_command(
        [
            sys.executable,
            str(SOFT),
            "bond-qc",
            "--workdir",
            ".",
            "--gro",
            gro,
            "--top",
            top,
            "--out",
            f"{prefix}_bond_qc.tsv",
            "--summary",
            summary,
            "--mic-warn-a",
            "3.0",
        ],
        workdir,
    )
    return read_json(workdir / summary)


def repair(workdir: Path, gro: str, top: str, prefix: str) -> str:
    out = f"{prefix}_repaired.gro"
    run_command(
        [
            sys.executable,
            str(REPAIR),
            "--workdir",
            ".",
            "--gro",
            gro,
            "--top",
            top,
            "--out",
            out,
            "--summary",
            f"{prefix}_repair.json",
            "--warn-a",
            "3.0",
        ],
        workdir,
    )
    return out


def untangle(workdir: Path, gro: str, top: str, prefix: str, args: argparse.Namespace) -> str:
    out = f"{prefix}_untangled.gro"
    cmd = [
        sys.executable,
        str(GEOMETRY),
        "untangle",
        "--workdir",
        ".",
        "--gro",
        gro,
        "--top",
        top,
        "--auto-rings",
        "--bond-scope",
        "all",
        "--long-bond-a",
        "2.0",
        "--min-segment-t",
        "0.15",
        "--max-segment-t",
        "0.85",
        "--edge-tol-a",
        "0.03",
        "--jobs",
        str(args.jobs),
        "--max-cycles",
        str(args.untangle_cycles),
        "--margin-a",
        str(args.margin_a),
        "--max-step-a",
        str(args.max_step_a),
        "--neighbor-depth",
        str(args.neighbor_depth),
        "--move-mode",
        "local",
        "--rigid-resnames",
        args.rigid_resnames,
        "--out",
        out,
        "--summary",
        f"{prefix}_untangle.json",
        "--cycles-tsv",
        f"{prefix}_untangle_cycles.tsv",
        "--report-prefix",
        f"{prefix}_untangle_detect",
        "--out-prefix",
        f"{prefix}_untangled",
    ]
    run_command(cmd, workdir)
    return out


def relieve_clashes(workdir: Path, gro: str, top: str, prefix: str, args: argparse.Namespace) -> str:
    out = f"{prefix}_clash_relieved.gro"
    cmd = [
        sys.executable,
        str(RELIEVE),
        "--workdir",
        ".",
        "--gro",
        gro,
        "--top",
        top,
        "--out",
        out,
        "--summary",
        f"{prefix}_clash_relief.json",
        "--cycles-tsv",
        f"{prefix}_clash_relief_cycles.tsv",
        "--cutoff-a",
        str(args.clash_cutoff_a),
        "--max-step-a",
        str(args.clash_max_step_a),
        "--max-cycles",
        str(args.clash_cycles),
        "--max-clashes-per-cycle",
        str(args.max_clashes_per_cycle),
        "--exclude-depth",
        str(args.exclude_depth),
        "--include-same-residue-h",
    ]
    run_command(cmd, workdir)
    return out


def cleanup(args: argparse.Namespace) -> None:
    workdir = Path(args.workdir).resolve()
    current = args.gro
    records: list[dict] = []

    for outer in range(args.outer_cycles + 1):
        prefix = f"{args.prefix}_cycle{outer}"
        detect_summary = detect(workdir, current, args.top, prefix, args.jobs)
        bond_summary = bond_qc(workdir, current, args.top, prefix)
        record = {
            "cycle": outer,
            "input_gro": current,
            "piercing_count": detect_summary["piercing_count"],
            "mic_bonds_gt_3A": bond_summary["qc"]["mic_bonds_gt_warn"],
            "max_mic_bond_A": bond_summary["qc"]["max_min_image_bond_A"],
        }
        records.append(record)
        if detect_summary["piercing_count"] == 0 and outer > 0:
            # Still run clash relief once after reaching zero piercing, because
            # GROMACS inf-force failures often come from sub-0.5 A H clashes.
            clash_prefix = f"{prefix}_postzero"
            current = relieve_clashes(workdir, current, args.top, clash_prefix, args)
            current = repair(workdir, current, args.top, clash_prefix)
            post_detect = detect(workdir, current, args.top, clash_prefix, args.jobs)
            post_bond = bond_qc(workdir, current, args.top, clash_prefix)
            records.append(
                {
                    "cycle": f"{outer}_postzero",
                    "input_gro": current,
                    "piercing_count": post_detect["piercing_count"],
                    "mic_bonds_gt_3A": post_bond["qc"]["mic_bonds_gt_warn"],
                    "max_mic_bond_A": post_bond["qc"]["max_min_image_bond_A"],
                }
            )
            if post_detect["piercing_count"] == 0:
                break
        if outer == args.outer_cycles:
            break
        if detect_summary["piercing_count"] > 0:
            current = untangle(workdir, current, args.top, prefix, args)
            current = repair(workdir, current, args.top, prefix)
        current = relieve_clashes(workdir, current, args.top, prefix, args)
        current = repair(workdir, current, args.top, f"{prefix}_after_clash")

    final_summary = {
        "start_gro": args.gro,
        "final_gro": current,
        "top": args.top,
        "records": records,
    }
    (workdir / args.summary).write_text(json.dumps(final_summary, indent=2), encoding="utf-8")
    print(f"cleanup_loop_complete final_gro={current} summary={args.summary}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--gro", required=True)
    parser.add_argument("--top", default="topol.top")
    parser.add_argument("--prefix", default="cleanup_loop")
    parser.add_argument("--summary", default="cleanup_loop_summary.json")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--outer-cycles", type=int, default=4)
    parser.add_argument("--untangle-cycles", type=int, default=4)
    parser.add_argument("--margin-a", type=float, default=1.0)
    parser.add_argument("--max-step-a", type=float, default=1.5)
    parser.add_argument("--neighbor-depth", type=int, default=2)
    parser.add_argument("--rigid-resnames", default="2C5,2CD,2CU,CL")
    parser.add_argument("--clash-cutoff-a", type=float, default=0.5)
    parser.add_argument("--clash-max-step-a", type=float, default=0.8)
    parser.add_argument("--clash-cycles", type=int, default=20)
    parser.add_argument("--max-clashes-per-cycle", type=int, default=20)
    parser.add_argument("--exclude-depth", type=int, default=2)
    args = parser.parse_args()
    cleanup(args)


if __name__ == "__main__":
    main()
