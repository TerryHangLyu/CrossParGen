#!/usr/bin/env python3
"""Incremental bond repair guarded by all-bonds ring-piercing QC."""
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
            f"{prefix}_bond_qc.csv",
            "--summary",
            f"{prefix}_bond_qc.json",
        ],
        workdir,
        allow_fail=True,
    )
    return read_json(workdir / f"{prefix}_bond_qc.json")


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


def repair_step(workdir: Path, gro: str, prefix: str, args: argparse.Namespace, max_step_a: float) -> str:
    out = f"{prefix}.gro"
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
            str(max_step_a),
            "--max-cycles",
            "1",
            "--max-bonds-per-cycle",
            str(args.max_bonds_per_cycle),
            "--same-residue-depth",
            str(args.same_residue_depth),
            "--cross-residue-depth",
            str(args.cross_residue_depth),
            "--atom-depth-cross",
            str(args.atom_depth_cross),
            "--decay",
            str(args.decay),
        ],
        workdir,
        allow_fail=True,
    )
    return out


def score(bond: dict, det: dict) -> tuple[int, int, float, int]:
    return (
        int(det["piercing_count"]),
        int(bond["fail_count"]),
        float(bond["max_abs_delta_a"]),
        int(bond["warn_count"]),
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--start-gro", required=True)
    parser.add_argument("--prefix", default="guarded_bond")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--steps", type=int, default=80)
    parser.add_argument("--max-rejects", type=int, default=8)
    parser.add_argument("--threshold-a", type=float, default=0.15)
    parser.add_argument("--target-delta-a", type=float, default=0.08)
    parser.add_argument("--max-step-a", type=float, default=0.02)
    parser.add_argument("--min-step-a", type=float, default=0.005)
    parser.add_argument("--max-bonds-per-cycle", type=int, default=5)
    parser.add_argument("--same-residue-depth", type=int, default=3)
    parser.add_argument("--cross-residue-depth", type=int, default=1)
    parser.add_argument("--atom-depth-cross", type=int, default=1)
    parser.add_argument("--decay", type=float, default=0.5)
    parser.add_argument("--summary-csv", default=None)
    parser.add_argument("--summary-json", default=None)
    args = parser.parse_args()

    workdir = Path(args.workdir).resolve()
    rows: list[dict[str, object]] = []
    current = args.start_gro
    current_bond = bond_qc(workdir, current, f"{args.prefix}_step000")
    current_det = detect(workdir, current, f"{args.prefix}_step000", args.jobs)
    current_score = score(current_bond, current_det)
    best_gro = current
    rejects = 0
    trial_step_a = args.max_step_a

    def add_row(step: int, gro: str, accepted: bool, bond: dict, det: dict, message: str) -> None:
        rows.append(
            {
                "step": step,
                "gro": gro,
                "accepted": accepted,
                "piercing_count": det["piercing_count"],
                "bond_fail_count": bond["fail_count"],
                "bond_warn_count": bond["warn_count"],
                "max_abs_delta_a": f"{float(bond['max_abs_delta_a']):.6f}",
                "missing_params": bond["missing_param_count"],
                "message": message,
            }
        )
        with (workdir / (args.summary_csv or f"{args.prefix}_summary.csv")).open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)

    add_row(0, current, True, current_bond, current_det, "start")
    for step in range(1, args.steps + 1):
        cand = repair_step(workdir, current, f"{args.prefix}_step{step:03d}", args, trial_step_a)
        cand_bond = bond_qc(workdir, cand, f"{args.prefix}_step{step:03d}")
        cand_det = detect(workdir, cand, f"{args.prefix}_step{step:03d}", args.jobs)
        cand_score = score(cand_bond, cand_det)
        accepted = (
            cand_bond["missing_param_count"] == 0
            and cand_det["piercing_count"] <= current_det["piercing_count"]
            and cand_score < current_score
        )
        if accepted:
            current = cand
            current_bond = cand_bond
            current_det = cand_det
            current_score = cand_score
            best_gro = current
            rejects = 0
            trial_step_a = args.max_step_a
            message = "accepted"
        else:
            rejects += 1
            trial_step_a *= 0.5
            message = f"rejected_next_step_a={trial_step_a:.6f}"
        add_row(step, cand, accepted, cand_bond, cand_det, message)
        print(
            f"guarded_step={step} accepted={accepted} "
            f"pierce={cand_det['piercing_count']} fail={cand_bond['fail_count']} "
            f"max_delta_A={float(cand_bond['max_abs_delta_a']):.6f} "
            f"next_step_A={trial_step_a:.6f}",
            flush=True,
        )
        if current_det["piercing_count"] == 0 and current_bond["missing_param_count"] == 0 and current_bond["fail_count"] == 0:
            break
        if rejects >= args.max_rejects or trial_step_a < args.min_step_a:
            break

    summary = {
        "start_gro": args.start_gro,
        "final_gro": best_gro,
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
