#!/usr/bin/env python3
"""Experimental ring-plane alignment plus LAMMPS soft loop.

This probe intentionally stays outside the accepted production workflow.  It
tests whether repeatedly rotating pierced ring neighborhoods toward a
bond-parallel ring plane, followed by a short LAMMPS soft relaxation, improves
post-crosslink geometry before an ordinary GROMACS EM audit.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
import time
from pathlib import Path

from run_post_xlink_geometry_pipeline import (
    ROOT,
    default_lammps_command,
    final_qc,
    lammps_subprocess_env,
    run_lbfgs,
)


def cpu_bound_command(cmd: list[str]) -> list[str]:
    cpuset = os.environ.get("XPOLY_CPUSET", "").strip()
    if not cpuset or cmd[:2] == ["taskset", "-c"]:
        return cmd
    return ["taskset", "-c", cpuset] + cmd


def run_logged(cmd: list[str], cwd: Path, log_name: str, env: dict[str, str] | None = None, allow_codes: set[int] | None = None) -> int:
    allow_codes = allow_codes or {0}
    run_cmd = cpu_bound_command(cmd)
    print("RUN", " ".join(run_cmd), flush=True)
    with (cwd / log_name).open("w", encoding="utf-8") as handle:
        proc = subprocess.run(run_cmd, cwd=cwd, env=env, text=True, stdout=handle, stderr=subprocess.STDOUT)
    if proc.returncode not in allow_codes:
        raise RuntimeError(f"command failed returncode={proc.returncode}: {' '.join(run_cmd)}")
    return proc.returncode


def ring_align(workdir: Path, gro: str, prefix: str, args: argparse.Namespace) -> tuple[str, dict]:
    out_gro = f"{prefix}_aligned.gro"
    summary = f"{prefix}_align.json"
    run_logged(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "experimental_align_ring_piercing.py"),
            "--workdir",
            ".",
            "--gro",
            gro,
            "--top",
            "topol.top",
            "--out",
            out_gro,
            "--summary",
            summary,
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
            str(args.edge_tol_a),
            "--jobs",
            str(args.jobs),
            "--rounds",
            str(args.align_rounds),
            "--max-events",
            str(args.max_events),
            "--neighbor-depth",
            str(args.neighbor_depth),
            "--max-rotation-deg",
            str(args.max_rotation_deg),
            "--rotation-fraction",
            str(args.rotation_fraction),
        ],
        workdir,
        f"{prefix}_align.stdout",
    )
    return out_gro, json.loads((workdir / summary).read_text(encoding="utf-8"))


def lammps_soft(workdir: Path, gro: str, prefix: str, args: argparse.Namespace) -> tuple[str, dict]:
    lammps_command = args.lammps_command or default_lammps_command()
    env = lammps_subprocess_env(lammps_command)
    zsafe_gro = f"{prefix}_zsafe.gro"
    run_logged(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "adjust_gro_z_simple.py"),
            gro,
            zsafe_gro,
            "--margin-a",
            str(args.z_margin_a),
        ],
        workdir,
        f"{prefix}_zsafe.stdout",
    )
    proc_code = run_logged(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "run_segmented_postmin_loop.py"),
            "--workdir",
            str(workdir),
            "--start-gro",
            zsafe_gro,
            "--prefix",
            prefix,
            "--rounds",
            "0",
            "--jobs",
            str(args.jobs),
            "--ntomp",
            str(args.ntomp),
            "--lammps-soft-pre",
            "--lammps-command",
            lammps_command,
            "--lammps-profile",
            args.lammps_profile,
            "--lammps-run-steps",
            str(args.lammps_run_steps),
            "--soft-a",
            str(args.soft_a),
            "--soft-cutoff-a",
            str(args.soft_cutoff_a),
            "--special-14-scale",
            str(args.special_14_scale),
        ],
        ROOT,
        f"{prefix}.stdout",
        env=env,
        allow_codes={0, 2},
    )
    summary_path = workdir / f"{prefix}_summary.json"
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    summary["returncode"] = proc_code
    return str(summary["final_gro"]), summary


def choose_start_gro(sample_dir: Path, requested: str | None) -> str:
    if requested:
        return requested
    for name in ("auto_geom_template.gro", "conf.gro"):
        if (sample_dir / name).exists():
            return name
    raise SystemExit(f"no usable start gro in {sample_dir}")


def run_one(sample_dir: Path, sample: str, args: argparse.Namespace) -> dict:
    start = time.time()
    current = choose_start_gro(sample_dir, args.start_gro)
    attempts: list[dict] = []
    initial_qc = final_qc(sample_dir, current, f"{args.prefix}_initial", args.jobs)

    for round_id in range(args.rounds):
        round_prefix = f"{args.prefix}_r{round_id + 1}"
        aligned_gro, align_summary = ring_align(sample_dir, current, round_prefix, args)
        align_qc = final_qc(sample_dir, aligned_gro, f"{round_prefix}_aligned_qc", args.jobs)
        soft_gro, soft_summary = lammps_soft(sample_dir, aligned_gro, f"{round_prefix}_soft", args)
        soft_qc = final_qc(sample_dir, soft_gro, f"{round_prefix}_soft_qc", args.jobs)
        attempts.append(
            {
                "round": round_id + 1,
                "input_gro": current,
                "aligned_gro": aligned_gro,
                "align": align_summary,
                "align_qc": align_qc,
                "soft_gro": soft_gro,
                "soft": soft_summary,
                "soft_qc": soft_qc,
            }
        )
        current = soft_gro
        if (
            soft_qc["bond"]["missing_param_count"] == 0
            and soft_qc["bond"]["fail_count"] == 0
            and soft_qc["detect"]["piercing_count"] == 0
        ):
            break

    em_gro, em_summary = run_lbfgs(sample_dir, current, f"{args.prefix}_final_em", args.ntomp, allow_fail=True)
    final = final_qc(sample_dir, em_gro, f"{args.prefix}_final_em_qc", args.jobs) if (sample_dir / em_gro).exists() else None
    accepted = (
        final is not None
        and bool(em_summary.get("lbfgs_ok"))
        and em_summary.get("maximum_force") is not None
        and float(em_summary["maximum_force"]) < 500.0
        and final["bond"]["missing_param_count"] == 0
        and final["bond"]["fail_count"] == 0
        and final["detect"]["piercing_count"] == 0
    )
    summary = {
        "sample": sample,
        "sample_dir": str(sample_dir),
        "start_gro": choose_start_gro(sample_dir, args.start_gro),
        "initial_qc": initial_qc,
        "attempts": attempts,
        "pre_em_gro": current,
        "final_em_gro": em_gro,
        "final_em": em_summary,
        "final_qc": final,
        "accepted": accepted,
        "elapsed_s": time.time() - start,
    }
    (sample_dir / f"{args.prefix}_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return {
        "sample": sample,
        "accepted": accepted,
        "start_gro": summary["start_gro"],
        "pre_em_gro": current,
        "final_em_gro": em_gro,
        "fmax": em_summary.get("maximum_force"),
        "lbfgs_ok": em_summary.get("lbfgs_ok"),
        "missing_params": "" if final is None else final["bond"].get("missing_param_count"),
        "bond_fail_count": "" if final is None else final["bond"].get("fail_count"),
        "bond_warn_count": "" if final is None else final["bond"].get("warn_count"),
        "max_abs_delta_a": "" if final is None else final["bond"].get("max_abs_delta_a"),
        "piercing_count": "" if final is None else final["detect"].get("piercing_count"),
        "initial_bond_fail": initial_qc["bond"].get("fail_count"),
        "initial_piercing": initial_qc["detect"].get("piercing_count"),
        "rounds_used": len(attempts),
        "elapsed_s": f"{summary['elapsed_s']:.3f}",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--batch-dir", default="xlink50_parallel_20260709_endpoint_selection")
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--stop", type=int, default=10)
    parser.add_argument("--start-gro", default=None)
    parser.add_argument("--prefix", default="ring_align_lammps_probe")
    parser.add_argument("--summary", default="ring_align_lammps_probe_summary.csv")
    parser.add_argument("--rounds", type=int, default=3)
    parser.add_argument("--align-rounds", type=int, default=1)
    parser.add_argument("--max-events", type=int, default=40)
    parser.add_argument("--neighbor-depth", type=int, default=1)
    parser.add_argument("--max-rotation-deg", type=float, default=12.0)
    parser.add_argument("--rotation-fraction", type=float, default=0.5)
    parser.add_argument("--edge-tol-a", type=float, default=0.03)
    parser.add_argument("--z-margin-a", type=float, default=1.5)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--ntomp", type=int, default=8)
    parser.add_argument("--lammps-command", default=None)
    parser.add_argument("--lammps-profile", choices=("production_20260702", "smoke", "xy_min"), default="smoke")
    parser.add_argument("--lammps-run-steps", type=int, default=5000)
    parser.add_argument("--soft-a", type=float, default=20.0)
    parser.add_argument("--soft-cutoff-a", type=float, default=2.5)
    parser.add_argument("--special-14-scale", type=float, default=0.5)
    args = parser.parse_args()

    batch_dir = Path(args.batch_dir)
    rows: list[dict] = []
    for index in range(args.start, args.stop):
        sample = f"sample_{index:02d}"
        sample_dir = batch_dir / sample
        print(f"=== {sample} ===", flush=True)
        try:
            rows.append(run_one(sample_dir, sample, args))
        except Exception as exc:
            rows.append(
                {
                    "sample": sample,
                    "accepted": False,
                    "start_gro": args.start_gro or "",
                    "pre_em_gro": "",
                    "final_em_gro": "",
                    "fmax": "",
                    "lbfgs_ok": False,
                    "missing_params": "",
                    "bond_fail_count": "",
                    "bond_warn_count": "",
                    "max_abs_delta_a": "",
                    "piercing_count": "",
                    "initial_bond_fail": "",
                    "initial_piercing": "",
                    "rounds_used": "",
                    "elapsed_s": "",
                    "message": str(exc),
                }
            )
            print(f"{sample} accepted=False error={exc}", flush=True)
            continue
        print(
            f"{sample} accepted={rows[-1]['accepted']} fmax={rows[-1]['fmax']} "
            f"bond_fail={rows[-1]['bond_fail_count']} piercing={rows[-1]['piercing_count']}",
            flush=True,
        )

    fields = [
        "sample",
        "accepted",
        "start_gro",
        "pre_em_gro",
        "final_em_gro",
        "fmax",
        "lbfgs_ok",
        "missing_params",
        "bond_fail_count",
        "bond_warn_count",
        "max_abs_delta_a",
        "piercing_count",
        "initial_bond_fail",
        "initial_piercing",
        "rounds_used",
        "elapsed_s",
        "message",
    ]
    out = batch_dir / args.summary
    with out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    ok = sum(1 for row in rows if row["accepted"])
    print(f"SUMMARY accepted={ok} failed={len(rows) - ok} total={len(rows)}")
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
