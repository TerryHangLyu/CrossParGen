#!/usr/bin/env python3
"""Rank post-cleanup endpoint candidates before ordinary unfrozen EM probes."""
from __future__ import annotations

import argparse
import concurrent.futures as futures
import csv
import json
import subprocess
import sys
from pathlib import Path

from run_post_xlink_geometry_pipeline import ROOT, iter_stable_endpoint_candidates


def run_logged(cmd: list[str], cwd: Path, log: Path) -> int:
    with log.open("w", encoding="utf-8") as handle:
        handle.write("COMMAND " + " ".join(cmd) + "\n")
        handle.flush()
        proc = subprocess.run(cmd, cwd=cwd, text=True, stdout=handle, stderr=subprocess.STDOUT)
    return proc.returncode


def read_json(path: Path) -> dict:
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def scan_one(index: int, candidate: str, args: argparse.Namespace) -> dict:
    workdir = Path(args.workdir)
    prefix = f"{args.prefix}_{index:03d}"
    bond_summary = f"{prefix}_bond_param_qc.json"
    detect_summary = f"{prefix}_detect_all.json"

    bond_rc = run_logged(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "bond_length_param_qc.py"),
            "--workdir",
            ".",
            "--gro",
            candidate,
            "--top",
            "topol.top",
            "--out",
            f"{prefix}_bond_param_qc.csv",
            "--summary",
            bond_summary,
        ],
        workdir,
        workdir / f"{prefix}_bond_param_qc.log",
    )
    bond = read_json(workdir / bond_summary)

    if args.skip_detect:
        detect_rc = 0
        detect = {}
    else:
        detect_rc = run_logged(
            [
                sys.executable,
                str(ROOT / "pe_cc_smoke" / "geometry_untangle.py"),
                "detect",
                "--workdir",
                ".",
                "--gro",
                candidate,
                "--top",
                "topol.top",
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
                str(args.detect_jobs),
                "--out",
                f"{prefix}_detect_all.tsv",
                "--summary",
                detect_summary,
            ],
            workdir,
            workdir / f"{prefix}_detect_all.log",
        )
        detect = read_json(workdir / detect_summary)

    clash_summaries: dict[str, dict] = {}
    for cutoff in args.clash_cutoff_a:
        tag = str(cutoff).replace(".", "p")
        summary = f"{prefix}_clash_{tag}.json"
        run_logged(
            [
                sys.executable,
                str(ROOT / "pe_cc_smoke" / "relieve_clashes.py"),
                "--workdir",
                ".",
                "--gro",
                candidate,
                "--top",
                "topol.top",
                "--out",
                f"{prefix}_clash_{tag}.gro",
                "--summary",
                summary,
                "--cycles-tsv",
                f"{prefix}_clash_{tag}.tsv",
                "--cutoff-a",
                str(cutoff),
                "--max-cycles",
                "0",
                "--max-step-a",
                "0.01",
                "--max-clashes-per-cycle",
                "1",
                "--exclude-depth",
                str(args.exclude_depth),
                "--include-same-residue-h",
                "--pbc",
                args.pbc,
                "--report",
                f"{prefix}_clash_{tag}.report.tsv",
                "--report-limit",
                str(args.report_limit),
            ],
            workdir,
            workdir / f"{prefix}_clash_{tag}.log",
        )
        clash_summaries[tag] = read_json(workdir / summary)

    row = {
        "index": index,
        "candidate": candidate,
        "bond_rc": bond_rc,
        "detect_rc": detect_rc,
        "missing_param_count": bond.get("missing_param_count", ""),
        "bond_fail_count": bond.get("fail_count", ""),
        "bond_warn_count": bond.get("warn_count", ""),
        "max_abs_delta_a": bond.get("max_abs_delta_a", ""),
        "piercing_count": detect.get("piercing_count", ""),
    }
    for cutoff in args.clash_cutoff_a:
        tag = str(cutoff).replace(".", "p")
        clash = clash_summaries.get(tag, {})
        row[f"clash_{tag}_count"] = clash.get("initial_clash_count", "")
        row[f"clash_{tag}_min_a"] = clash.get("final_min_distance_A", "")
    row["accepted_source"] = (
        row["missing_param_count"] == 0
        and row["bond_fail_count"] == 0
        and (args.skip_detect or row["piercing_count"] == 0)
    )
    return row


def as_float(value: object, default: float) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def as_int(value: object, default: int) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def rank_key(row: dict) -> tuple:
    clash02 = as_int(row.get("clash_0p2_count"), 10**9)
    clash04 = as_int(row.get("clash_0p4_count"), 10**9)
    min02 = as_float(row.get("clash_0p2_min_a"), -1.0)
    min04 = as_float(row.get("clash_0p4_min_a"), -1.0)
    return (
        0 if row.get("accepted_source") else 1,
        as_int(row.get("missing_param_count"), 10**9),
        as_int(row.get("bond_fail_count"), 10**9),
        as_int(row.get("piercing_count"), 10**9),
        clash02,
        clash04,
        -min02,
        -min04,
        as_float(row.get("max_abs_delta_a"), 10**9),
        as_int(row.get("bond_warn_count"), 10**9),
        as_int(row.get("index"), 10**9),
    )


def write_csv(path: Path, rows: list[dict]) -> None:
    fields = [
        "rank",
        "index",
        "candidate",
        "accepted_source",
        "missing_param_count",
        "bond_fail_count",
        "bond_warn_count",
        "max_abs_delta_a",
        "piercing_count",
        "clash_0p2_count",
        "clash_0p2_min_a",
        "clash_0p4_count",
        "clash_0p4_min_a",
        "bond_rc",
        "detect_rc",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for rank, row in enumerate(rows, start=1):
            out = dict(row)
            out["rank"] = rank
            writer.writerow(out)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", required=True)
    parser.add_argument("--preferred", nargs="*", default=[])
    parser.add_argument("--max-candidates", type=int, default=160)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--detect-jobs", type=int, default=1)
    parser.add_argument("--skip-detect", action="store_true")
    parser.add_argument("--prefix", default="endpoint_candidate_scan")
    parser.add_argument("--out", default="endpoint_candidate_scan.csv")
    parser.add_argument("--clash-cutoff-a", nargs="+", type=float, default=[0.2, 0.4])
    parser.add_argument("--exclude-depth", type=int, default=2)
    parser.add_argument("--pbc", choices=["xy", "xyz", "none"], default="xy")
    parser.add_argument("--report-limit", type=int, default=20)
    args = parser.parse_args()

    workdir = Path(args.workdir)
    candidates = iter_stable_endpoint_candidates(workdir, args.preferred)[: args.max_candidates]
    rows: list[dict] = []
    with futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        future_map = {
            pool.submit(scan_one, index, candidate, args): (index, candidate)
            for index, candidate in enumerate(candidates)
        }
        for future in futures.as_completed(future_map):
            row = future.result()
            rows.append(row)
            print(
                f"{row['index']:03d} accepted={row['accepted_source']} "
                f"bond_fail={row['bond_fail_count']} pierce={row['piercing_count']} "
                f"clash02={row.get('clash_0p2_count')} clash04={row.get('clash_0p4_count')} "
                f"{row['candidate']}",
                flush=True,
            )

    ranked = sorted(rows, key=rank_key)
    write_csv(workdir / args.out, ranked)
    print(f"Wrote {workdir / args.out}")
    for row in ranked[:10]:
        print(
            f"rank candidate={row['candidate']} accepted={row['accepted_source']} "
            f"bond_fail={row['bond_fail_count']} pierce={row['piercing_count']} "
            f"clash02={row.get('clash_0p2_count')} clash04={row.get('clash_0p4_count')}"
        )


if __name__ == "__main__":
    main()
