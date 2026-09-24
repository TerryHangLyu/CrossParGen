#!/usr/bin/env python3
"""Push piercing bonds outward, then run InterMol-backed LAMMPS soft loops.

This is an experimental runner for the post-crosslink cleanup idea:

detect piercing -> push the piercing bond past the nearest ring edge ->
InterMol-backed LAMMPS soft relaxation -> QC -> repeat until clean -> final
ordinary GROMACS EM -> final QC.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

from run_post_xlink_geometry_pipeline import ROOT, final_qc, run_lbfgs
from run_ring_align_intermol_soft_loop import choose_start_gro, intermol_soft, is_clean, run_logged


def push_outward(workdir: Path, gro: str, prefix: str, args: argparse.Namespace) -> tuple[str, dict]:
    out_gro = f"{prefix}_pushout.gro"
    summary = f"{prefix}_pushout.json"
    cmd = [
        sys.executable,
        str(ROOT / "pe_cc_smoke" / "experimental_push_piercing_bonds_outward.py"),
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
        str(args.long_bond_a),
        "--min-segment-t",
        str(args.min_segment_t),
        "--max-segment-t",
        str(args.max_segment_t),
        "--edge-tol-a",
        str(args.edge_tol_a),
        "--jobs",
        str(args.jobs),
        "--rounds",
        str(args.push_rounds),
        "--max-events",
        str(args.push_max_events),
        "--edge-clearance-a",
        str(args.edge_clearance_a),
        "--max-step-a",
        str(args.push_max_step_a),
        "--neighbor-depth",
        str(args.push_neighbor_depth),
        "--decay",
        str(args.push_decay),
    ]
    if args.push_rigid_resnames:
        cmd.extend(["--rigid-resnames", args.push_rigid_resnames])
    run_logged(cmd, workdir, f"{prefix}_pushout.stdout")
    return out_gro, json.loads((workdir / summary).read_text(encoding="utf-8"))


def applied_push_events(summary: dict) -> int:
    return sum(int(item.get("applied_events", 0)) for item in summary.get("rounds", []))


def clean_counts(qc: dict | None) -> tuple[str | int, str | int]:
    if qc is None:
        return "", ""
    return qc["bond"].get("fail_count", ""), qc["detect"].get("piercing_count", "")


def run_one(sample_dir: Path, sample: str, args: argparse.Namespace) -> dict:
    start_time = time.time()
    current = choose_start_gro(sample_dir, args.start_gro)
    initial_qc = final_qc(sample_dir, current, f"{args.prefix}_initial", args.jobs)
    attempts: list[dict] = []
    pre_em_gro = current
    pre_em_qc = initial_qc

    for round_id in range(1, args.max_rounds + 1):
        round_prefix = f"{args.prefix}_r{round_id}"
        round_input_qc = pre_em_qc if round_id == 1 else final_qc(
            sample_dir, current, f"{round_prefix}_input_qc", args.jobs
        )
        if is_clean(round_input_qc):
            pre_em_gro = current
            pre_em_qc = round_input_qc
            break

        if int(round_input_qc["detect"].get("piercing_count", 0)) > 0:
            pushed_gro, push_summary = push_outward(sample_dir, current, round_prefix, args)
            push_qc = final_qc(sample_dir, pushed_gro, f"{round_prefix}_pushout_qc", args.jobs)
            soft_start = pushed_gro
        else:
            pushed_gro = current
            push_summary = {"skipped": "no_piercing"}
            push_qc = round_input_qc
            soft_start = current

        soft_gro, soft_summary = intermol_soft(sample_dir, soft_start, f"{round_prefix}_soft", args)
        soft_qc = final_qc(sample_dir, soft_gro, f"{round_prefix}_soft_qc", args.jobs)
        attempts.append(
            {
                "round": round_id,
                "input_gro": current,
                "input_qc": round_input_qc,
                "pushed_gro": pushed_gro,
                "push": push_summary,
                "push_qc": push_qc,
                "soft_gro": soft_gro,
                "soft": soft_summary,
                "soft_qc": soft_qc,
            }
        )
        current = soft_gro
        pre_em_gro = soft_gro
        pre_em_qc = soft_qc
        if is_clean(soft_qc):
            break

    em_gro, em_summary = run_lbfgs(sample_dir, pre_em_gro, f"{args.prefix}_final_em", args.ntomp, allow_fail=True)
    final = final_qc(sample_dir, em_gro, f"{args.prefix}_final_em_qc", args.jobs) if (sample_dir / em_gro).exists() else None
    accepted = (
        final is not None
        and bool(em_summary.get("lbfgs_ok"))
        and em_summary.get("maximum_force") is not None
        and float(em_summary["maximum_force"]) < args.final_fmax
        and is_clean(final)
    )
    total_push_events = sum(applied_push_events(item["push"]) for item in attempts)
    summary = {
        "sample": sample,
        "sample_dir": str(sample_dir),
        "start_gro": choose_start_gro(sample_dir, args.start_gro),
        "initial_qc": initial_qc,
        "attempts": attempts,
        "pre_em_gro": pre_em_gro,
        "pre_em_qc": pre_em_qc,
        "final_em_gro": em_gro,
        "final_em": em_summary,
        "final_qc": final,
        "accepted": accepted,
        "total_push_events": total_push_events,
        "elapsed_s": time.time() - start_time,
    }
    (sample_dir / f"{args.prefix}_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    pre_bond_fail, pre_piercing = clean_counts(pre_em_qc)
    final_bond_fail, final_piercing = clean_counts(final)
    return {
        "sample": sample,
        "accepted": accepted,
        "start_gro": summary["start_gro"],
        "pre_em_gro": pre_em_gro,
        "pre_em_bond_fail": pre_bond_fail,
        "pre_em_piercing": pre_piercing,
        "final_em_gro": em_gro,
        "fmax": em_summary.get("maximum_force"),
        "lbfgs_ok": em_summary.get("lbfgs_ok"),
        "missing_params": "" if final is None else final["bond"].get("missing_param_count"),
        "bond_fail_count": final_bond_fail,
        "bond_warn_count": "" if final is None else final["bond"].get("warn_count"),
        "max_abs_delta_a": "" if final is None else final["bond"].get("max_abs_delta_a"),
        "piercing_count": final_piercing,
        "initial_bond_fail": initial_qc["bond"].get("fail_count"),
        "initial_piercing": initial_qc["detect"].get("piercing_count"),
        "rounds_used": len(attempts),
        "total_push_events": total_push_events,
        "elapsed_s": f"{summary['elapsed_s']:.3f}",
        "message": "",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--batch-dir", default="xlink50_pushout_intermol_20260711")
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--stop", type=int, default=50)
    parser.add_argument("--start-gro", default="auto_geom_postlbfgs_bondrepair.gro")
    parser.add_argument("--prefix", default="pushout_intermol_soft")
    parser.add_argument("--summary", default="pushout_intermol_soft_summary.csv")
    parser.add_argument("--max-rounds", type=int, default=6)
    parser.add_argument("--push-rounds", type=int, default=1)
    parser.add_argument("--push-max-events", type=int, default=4)
    parser.add_argument("--push-max-step-a", type=float, default=1.0)
    parser.add_argument("--push-neighbor-depth", type=int, default=3)
    parser.add_argument("--push-decay", type=float, default=0.55)
    parser.add_argument("--push-rigid-resnames", default="2C5,2CD,2CU")
    parser.add_argument("--edge-clearance-a", type=float, default=1.0)
    parser.add_argument("--edge-tol-a", type=float, default=0.03)
    parser.add_argument("--long-bond-a", type=float, default=2.0)
    parser.add_argument("--min-segment-t", type=float, default=0.15)
    parser.add_argument("--max-segment-t", type=float, default=0.85)
    parser.add_argument("--z-margin-a", type=float, default=1.5)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--ntomp", type=int, default=8)
    parser.add_argument("--lammps-command", default=None)
    parser.add_argument("--mpiexec-command", default="mpiexec")
    parser.add_argument("--lammps-np", type=int, default=1)
    parser.add_argument("--lammps-profile", choices=("nve_limit", "production_20260702"), default="nve_limit")
    parser.add_argument("--production-staged-local-repair", action="store_true")
    parser.add_argument("--intermol-python", default=None)
    parser.add_argument("--lammps-run-steps", type=int, default=5000)
    parser.add_argument("--soft-a", type=float, default=20.0)
    parser.add_argument("--soft-cutoff-a", type=float, default=2.5)
    parser.add_argument("--comm-cutoff-a", type=float, default=40.0)
    parser.add_argument("--with-walls", action="store_true")
    parser.add_argument("--pre-lammps-local-bond-repair", action="store_true")
    parser.add_argument("--local-bond-repair-trigger-a", type=float, default=2.5)
    parser.add_argument("--local-bond-repair-direct-trigger-a", type=float, default=8.0)
    parser.add_argument("--local-bond-repair-fail-delta-a", type=float, default=1.0)
    parser.add_argument("--local-bond-repair-max-component-atoms", type=int, default=12)
    parser.add_argument("--local-bond-repair-max-step-a", type=float, default=100.0)
    parser.add_argument("--local-bond-repair-max-cycles", type=int, default=4)
    parser.add_argument("--local-bond-repair-max-events-per-cycle", type=int, default=500)
    parser.add_argument("--final-fmax", type=float, default=500.0)
    args = parser.parse_args()

    batch_dir = Path(args.batch_dir)
    rows: list[dict] = []
    for index in range(args.start, args.stop):
        sample = f"sample_{index:02d}"
        sample_dir = batch_dir / sample
        print(f"=== {sample} ===", flush=True)
        try:
            row = run_one(sample_dir, sample, args)
        except Exception as exc:  # noqa: BLE001 - batch runner should report all sample failures
            row = {
                "sample": sample,
                "accepted": False,
                "start_gro": args.start_gro or "",
                "pre_em_gro": "",
                "pre_em_bond_fail": "",
                "pre_em_piercing": "",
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
                "total_push_events": "",
                "elapsed_s": "",
                "message": str(exc),
            }
            print(f"{sample} accepted=False error={exc}", flush=True)
        rows.append(row)
        print(
            f"{sample} accepted={row['accepted']} fmax={row['fmax']} "
            f"bond_fail={row['bond_fail_count']} piercing={row['piercing_count']} "
            f"pre_em_bond_fail={row['pre_em_bond_fail']} pre_em_piercing={row['pre_em_piercing']} "
            f"rounds={row['rounds_used']} push_events={row['total_push_events']}",
            flush=True,
        )

    fields = [
        "sample",
        "accepted",
        "start_gro",
        "pre_em_gro",
        "pre_em_bond_fail",
        "pre_em_piercing",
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
        "total_push_events",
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
