#!/usr/bin/env python3
"""Alternate small bond-repair steps with short ring-untangle cleanup."""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def run(cmd: list[str], cwd: Path, allow_fail: bool = False) -> subprocess.CompletedProcess[str]:
    print("RUN", " ".join(cmd), flush=True)
    proc = subprocess.run(cmd, cwd=cwd, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(proc.stdout, end="", flush=True)
    if proc.returncode and not allow_fail:
        raise SystemExit(f"command failed with returncode={proc.returncode}: {' '.join(cmd)}")
    return proc


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def bond_qc(workdir: Path, gro: str, prefix: str) -> dict:
    csv_path = workdir / f"{prefix}_bond_qc.csv"
    summary_path = workdir / f"{prefix}_bond_qc.json"
    run(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "bond_length_param_qc.py"),
            "--workdir",
            ".",
            "--gro",
            gro,
            "--top",
            "topol.top",
            "--out",
            csv_path.name,
            "--summary",
            summary_path.name,
        ],
        workdir,
        allow_fail=True,
    )
    summary = read_json(summary_path)
    fail_delta = float(summary.get("fail_delta_a", 0.25))
    warn_delta = float(summary.get("warn_delta_a", 0.15))
    sum_fail_excess = 0.0
    sum_warn_excess = 0.0
    if csv_path.exists():
        with csv_path.open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle):
                abs_delta = abs(float(row["abs_delta_a"]))
                if abs_delta >= fail_delta:
                    sum_fail_excess += abs_delta - fail_delta
                if abs_delta >= warn_delta:
                    sum_warn_excess += abs_delta - warn_delta
    summary["sum_fail_excess_a"] = sum_fail_excess
    summary["sum_warn_excess_a"] = sum_warn_excess
    return summary


def detect(workdir: Path, gro: str, prefix: str, jobs: int) -> dict:
    run(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "geometry_untangle.py"),
            "detect",
            "--workdir",
            ".",
            "--gro",
            gro,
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
            str(jobs),
            "--out",
            f"{prefix}_detect_all.tsv",
            "--summary",
            f"{prefix}_detect_all.json",
        ],
        workdir,
    )
    return read_json(workdir / f"{prefix}_detect_all.json")


def repair_step(workdir: Path, gro: str, prefix: str, args: argparse.Namespace) -> str:
    out = f"{prefix}_repair.gro"
    run(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "relieve_bond_param_deviations.py"),
            "--workdir",
            ".",
            "--gro",
            gro,
            "--top",
            "topol.top",
            "--out",
            out,
            "--summary",
            f"{prefix}_repair.json",
            "--cycles-csv",
            f"{prefix}_repair_cycles.csv",
            "--threshold-a",
            str(args.threshold_a),
            "--target-delta-a",
            str(args.target_delta_a),
            "--max-step-a",
            str(args.max_step_a),
            "--max-cycles",
            "1",
            "--max-bonds-per-cycle",
            str(args.max_bonds_per_cycle),
            "--same-residue-depth",
            "3",
            "--cross-residue-depth",
            "1",
            "--atom-depth-cross",
            "1",
            "--decay",
            "0.5",
        ],
        workdir,
        allow_fail=True,
    )
    return out


def untangle(workdir: Path, gro: str, prefix: str, mode: str, args: argparse.Namespace) -> str:
    out = f"{prefix}_{mode.replace('-', '')}.gro"
    depth = "1" if mode == "ring-residue" else ("0" if mode == "bond-residue" else "2")
    run(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "geometry_untangle.py"),
            "untangle",
            "--workdir",
            ".",
            "--gro",
            gro,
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
            str(args.jobs),
            "--max-cycles",
            str(args.untangle_cycles),
            "--margin-a",
            str(args.untangle_margin_a),
            "--max-step-a",
            str(args.untangle_step_a),
            "--neighbor-depth",
            depth,
            "--move-mode",
            mode,
            "--rigid-resnames",
            "2C5,2CD,2CU,CL",
            "--out",
            out,
            "--summary",
            f"{prefix}_{mode.replace('-', '')}.json",
            "--cycles-tsv",
            f"{prefix}_{mode.replace('-', '')}_cycles.tsv",
            "--report-prefix",
            f"{prefix}_{mode.replace('-', '')}_detect",
            "--out-prefix",
            f"{prefix}_{mode.replace('-', '')}",
        ],
        workdir,
    )
    return out


def score(bond: dict, det: dict) -> tuple[int, float, float, int, float, int]:
    return (
        int(det["piercing_count"]),
        float(bond.get("sum_fail_excess_a", 0.0)),
        float(bond["max_abs_delta_a"]),
        int(bond["fail_count"]),
        float(bond.get("sum_warn_excess_a", 0.0)),
        int(bond["warn_count"]),
    )


def write_rows(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        return
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--start-gro", required=True)
    parser.add_argument("--prefix", default="alt_bond_untangle")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--rounds", type=int, default=30)
    parser.add_argument("--threshold-a", type=float, default=0.15)
    parser.add_argument("--target-delta-a", type=float, default=0.08)
    parser.add_argument("--max-step-a", type=float, default=0.02)
    parser.add_argument("--max-bonds-per-cycle", type=int, default=5)
    parser.add_argument("--untangle-modes", default="local,residue,ring-residue")
    parser.add_argument("--untangle-cycles", type=int, default=5)
    parser.add_argument("--untangle-margin-a", type=float, default=0.25)
    parser.add_argument("--untangle-step-a", type=float, default=0.04)
    parser.add_argument(
        "--accept-first-improving-untangle",
        action="store_true",
        help="When repair introduces piercing, stop testing untangle modes after the first zero-piercing improving candidate.",
    )
    parser.add_argument("--summary-csv", default=None)
    parser.add_argument("--summary-json", default=None)
    args = parser.parse_args()

    workdir = Path(args.workdir).resolve()
    modes = [mode.strip() for mode in args.untangle_modes.split(",") if mode.strip()]
    rows: list[dict[str, object]] = []
    current = args.start_gro
    current_bond = bond_qc(workdir, current, f"{args.prefix}_r000_current")
    current_det = detect(workdir, current, f"{args.prefix}_r000_current", args.jobs)
    current_score = score(current_bond, current_det)

    for round_id in range(1, args.rounds + 1):
        repair = repair_step(workdir, current, f"{args.prefix}_r{round_id:03d}", args)
        candidates: list[tuple[str, dict, dict, str]] = []
        repair_bond = bond_qc(workdir, repair, f"{args.prefix}_r{round_id:03d}_repair")
        repair_det = detect(workdir, repair, f"{args.prefix}_r{round_id:03d}_repair", args.jobs)
        candidates.append((repair, repair_bond, repair_det, "repair_only"))
        if repair_det["piercing_count"]:
            for mode in modes:
                untangled = untangle(workdir, repair, f"{args.prefix}_r{round_id:03d}", mode, args)
                cand_bond = bond_qc(workdir, untangled, f"{args.prefix}_r{round_id:03d}_{mode.replace('-', '')}")
                cand_det = detect(workdir, untangled, f"{args.prefix}_r{round_id:03d}_{mode.replace('-', '')}", args.jobs)
                candidates.append((untangled, cand_bond, cand_det, f"repair_then_{mode}"))
                if (
                    args.accept_first_improving_untangle
                    and cand_bond["missing_param_count"] == 0
                    and cand_det["piercing_count"] == 0
                    and score(cand_bond, cand_det) < current_score
                ):
                    break

        valid = [
            item
            for item in candidates
            if item[1]["missing_param_count"] == 0
            and item[2]["piercing_count"] == 0
            and score(item[1], item[2]) < current_score
        ]
        if not valid:
            rows.append(
                {
                    "round": round_id,
                    "accepted": False,
                    "gro": current,
                    "operation": "none",
                    "piercing_count": current_det["piercing_count"],
                    "bond_fail_count": current_bond["fail_count"],
                    "bond_warn_count": current_bond["warn_count"],
                    "max_abs_delta_a": f"{float(current_bond['max_abs_delta_a']):.6f}",
                    "sum_fail_excess_a": f"{float(current_bond.get('sum_fail_excess_a', 0.0)):.6f}",
                    "sum_warn_excess_a": f"{float(current_bond.get('sum_warn_excess_a', 0.0)):.6f}",
                    "message": "no improving zero-piercing candidate",
                }
            )
            break
        best = min(valid, key=lambda item: score(item[1], item[2]))
        current, current_bond, current_det, operation = best
        current_score = score(current_bond, current_det)
        rows.append(
            {
                "round": round_id,
                "accepted": True,
                "gro": current,
                "operation": operation,
                "piercing_count": current_det["piercing_count"],
                "bond_fail_count": current_bond["fail_count"],
                "bond_warn_count": current_bond["warn_count"],
                "max_abs_delta_a": f"{float(current_bond['max_abs_delta_a']):.6f}",
                "sum_fail_excess_a": f"{float(current_bond.get('sum_fail_excess_a', 0.0)):.6f}",
                "sum_warn_excess_a": f"{float(current_bond.get('sum_warn_excess_a', 0.0)):.6f}",
                "message": "accepted",
            }
        )
        write_rows(workdir / (args.summary_csv or f"{args.prefix}_summary.csv"), rows)
        print(
            f"round={round_id} accepted {operation} gro={current} "
            f"fail={current_bond['fail_count']} max_delta={float(current_bond['max_abs_delta_a']):.6f}",
            flush=True,
        )
        if current_det["piercing_count"] == 0 and current_bond["missing_param_count"] == 0 and current_bond["fail_count"] == 0:
            break

    write_rows(workdir / (args.summary_csv or f"{args.prefix}_summary.csv"), rows)
    summary = {
        "start_gro": args.start_gro,
        "final_gro": current,
        "final_bond": current_bond,
        "final_detect": current_det,
        "accepted_preclash": (
            current_det["piercing_count"] == 0
            and current_bond["missing_param_count"] == 0
            and current_bond["fail_count"] == 0
        ),
        "summary_csv": args.summary_csv or f"{args.prefix}_summary.csv",
    }
    (workdir / (args.summary_json or f"{args.prefix}_summary.json")).write_text(
        json.dumps(summary, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, indent=2), flush=True)
    raise SystemExit(0 if summary["accepted_preclash"] else 2)


if __name__ == "__main__":
    main()
