#!/usr/bin/env python3
"""Batch post-crosslink geometry cleanup for xlink50 sample directories."""
from __future__ import annotations

import argparse
import concurrent.futures as futures
import csv
import json
import os
import subprocess
import sys
import time
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
PIPELINE = ROOT / "pe_cc_smoke" / "run_post_xlink_geometry_pipeline.py"


def read_summary(sample_dir: Path) -> dict | None:
    path = sample_dir / "auto_geom_pipeline_summary.json"
    if not path.exists():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


def summarize_existing(sample_dir: Path, sample: str) -> dict | None:
    summary = read_summary(sample_dir)
    if summary is None:
        return None
    return {
        "sample": sample,
        "status": "ok" if summary.get("accepted") else "fail",
        "accepted": bool(summary.get("accepted")),
        "returncode": 0,
        "elapsed_s": 0.0,
        "final_gro": summary.get("final_gro", ""),
        "maximum_force": summary.get("final_lbfgs", {}).get("maximum_force", ""),
        "bond_fail_count": summary.get("final_bond_fail_count", ""),
        "bond_warn_count": summary.get("final_bond_warn_count", ""),
        "max_abs_delta_a": summary.get("final_max_abs_delta_a", ""),
        "missing_params": summary.get("final_missing_params", ""),
        "piercing_count": summary.get("final_piercing_count", ""),
        "message": "existing",
    }


def cpu_bound_command(cmd: list[str]) -> list[str]:
    cpuset = os.environ.get("XPOLY_CPUSET", "").strip()
    if not cpuset or cmd[:2] == ["taskset", "-c"]:
        return cmd
    return ["taskset", "-c", cpuset] + cmd


def run_one(index: int, args: argparse.Namespace) -> dict:
    sample = f"sample_{index:02d}"
    sample_dir = Path(args.batch_dir) / sample
    if not sample_dir.exists():
        return {
            "sample": sample,
            "status": "fail",
            "accepted": False,
            "returncode": -1,
            "elapsed_s": 0.0,
            "final_gro": "",
            "maximum_force": "",
            "bond_fail_count": "",
            "bond_warn_count": "",
            "max_abs_delta_a": "",
            "missing_params": "",
            "piercing_count": "",
            "message": "missing_sample_dir",
        }
    existing = summarize_existing(sample_dir, sample)
    if existing and existing["accepted"] and not args.force:
        return existing

    cmd = [
        sys.executable,
        str(PIPELINE),
        "--workdir",
        str(sample_dir),
        "--jobs",
        str(args.inner_jobs),
        "--ntomp",
        str(args.ntomp),
    ]
    run_cmd = cpu_bound_command(cmd)
    start = time.time()
    with (sample_dir / "auto_geom_pipeline_batch.log").open("w", encoding="utf-8") as log:
        log.write("COMMAND " + " ".join(run_cmd) + "\n")
        log.flush()
        proc = subprocess.run(run_cmd, text=True, stdout=log, stderr=subprocess.STDOUT, timeout=args.timeout_s)
    elapsed = time.time() - start
    summary = read_summary(sample_dir)
    if summary is None:
        return {
            "sample": sample,
            "status": "fail",
            "accepted": False,
            "returncode": proc.returncode,
            "elapsed_s": elapsed,
            "final_gro": "",
            "maximum_force": "",
            "bond_fail_count": "",
            "bond_warn_count": "",
            "max_abs_delta_a": "",
            "missing_params": "",
            "piercing_count": "",
            "message": "missing_auto_summary",
        }
    accepted = bool(summary.get("accepted")) and proc.returncode == 0
    return {
        "sample": sample,
        "status": "ok" if accepted else "fail",
        "accepted": accepted,
        "returncode": proc.returncode,
        "elapsed_s": elapsed,
        "final_gro": summary.get("final_gro", ""),
        "maximum_force": summary.get("final_lbfgs", {}).get("maximum_force", ""),
        "bond_fail_count": summary.get("final_bond_fail_count", ""),
        "bond_warn_count": summary.get("final_bond_warn_count", ""),
        "max_abs_delta_a": summary.get("final_max_abs_delta_a", ""),
        "missing_params": summary.get("final_missing_params", ""),
        "piercing_count": summary.get("final_piercing_count", ""),
        "message": "" if accepted else "pipeline_not_accepted",
    }


def write_summary(path: Path, rows: list[dict]) -> None:
    fields = [
        "sample",
        "status",
        "accepted",
        "returncode",
        "elapsed_s",
        "final_gro",
        "maximum_force",
        "bond_fail_count",
        "bond_warn_count",
        "max_abs_delta_a",
        "missing_params",
        "piercing_count",
        "message",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in sorted(rows, key=lambda r: r["sample"]):
            out = row.copy()
            if isinstance(out.get("elapsed_s"), float):
                out["elapsed_s"] = f"{out['elapsed_s']:.3f}"
            writer.writerow(out)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--batch-dir", default="xlink50_parallel_20260704")
    parser.add_argument("--start", type=int, default=1)
    parser.add_argument("--stop", type=int, default=50, help="Exclusive stop index.")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--inner-jobs", type=int, default=8)
    parser.add_argument("--ntomp", type=int, default=8)
    parser.add_argument("--timeout-s", type=int, default=7200)
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--summary", default="post_geometry_batch_summary.csv")
    args = parser.parse_args()

    batch_dir = Path(args.batch_dir)
    rows: list[dict] = []
    with futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        future_map = {pool.submit(run_one, i, args): i for i in range(args.start, args.stop)}
        for future in futures.as_completed(future_map):
            row = future.result()
            rows.append(row)
            print(
                f"{row['sample']} status={row['status']} accepted={row['accepted']} "
                f"Fmax={row['maximum_force']} bond_fail={row['bond_fail_count']} "
                f"piercing={row['piercing_count']} elapsed={float(row['elapsed_s']):.1f}s "
                f"{row['message']}",
                flush=True,
            )
            write_summary(batch_dir / args.summary, rows)

    write_summary(batch_dir / args.summary, rows)
    ok = sum(1 for row in rows if row["status"] == "ok")
    print(f"SUMMARY ok={ok} fail={len(rows)-ok} total={len(rows)}")
    print(f"Wrote {batch_dir / args.summary}")
    raise SystemExit(0 if ok == len(rows) else 2)


if __name__ == "__main__":
    main()
