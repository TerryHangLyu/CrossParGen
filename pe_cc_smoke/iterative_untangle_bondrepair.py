#!/usr/bin/env python3
"""Alternate short ring-untangle passes with force-field bond repair."""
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
            f"{prefix}_bond_param_qc.csv",
            "--summary",
            f"{prefix}_bond_param_qc.json",
        ],
        workdir,
        allow_fail=True,
    )
    return read_json(workdir / f"{prefix}_bond_param_qc.json")


def untangle(
    workdir: Path,
    gro: str,
    prefix: str,
    jobs: int,
    mode: str,
    cycles: int,
    margin_a: float,
    max_step_a: float,
) -> str:
    out = f"{prefix}_untangled.gro"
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
            str(jobs),
            "--max-cycles",
            str(cycles),
            "--margin-a",
            str(margin_a),
            "--max-step-a",
            str(max_step_a),
            "--neighbor-depth",
            "0" if mode == "bond-residue" else "1",
            "--move-mode",
            mode,
            "--rigid-resnames",
            "2C5,2CD,2CU,CL",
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
        ],
        workdir,
    )
    return out


def repair_bonds(workdir: Path, gro: str, prefix: str, max_step_a: float) -> str:
    out = f"{prefix}_bondrepair.gro"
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
            f"{prefix}_bondrepair_summary.json",
            "--cycles-csv",
            f"{prefix}_bondrepair_cycles.csv",
            "--threshold-a",
            "0.15",
            "--target-delta-a",
            "0.05",
            "--max-step-a",
            str(max_step_a),
            "--max-cycles",
            "300",
            "--max-bonds-per-cycle",
            "30",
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


def write_rows(path: Path, rows: list[dict[str, object]]) -> None:
    fieldnames = [
        "round",
        "stage",
        "gro",
        "piercing_count",
        "fail_count",
        "warn_count",
        "max_abs_delta_a",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--start-gro", required=True)
    parser.add_argument("--prefix", default="iter_untangle")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--rounds", type=int, default=8)
    parser.add_argument("--untangle-cycles", type=int, default=3)
    parser.add_argument("--mode", default="bond-residue", choices=["bond-residue", "ring-residue", "residue", "local"])
    parser.add_argument("--margin-a", type=float, default=0.25)
    parser.add_argument("--max-step-a", type=float, default=0.08)
    parser.add_argument("--bond-max-step-a", type=float, default=0.03)
    args = parser.parse_args()

    workdir = Path(args.workdir).resolve()
    current = args.start_gro
    rows: list[dict[str, object]] = []

    for round_id in range(args.rounds + 1):
        prefix = f"{args.prefix}_r{round_id:02d}"
        det = detect(workdir, current, prefix, args.jobs)
        bond = bond_qc(workdir, current, prefix)
        row = {
            "round": round_id,
            "stage": "start" if round_id == 0 else "postrepair",
            "gro": current,
            "piercing_count": det["piercing_count"],
            "fail_count": bond["fail_count"],
            "warn_count": bond["warn_count"],
            "max_abs_delta_a": bond["max_abs_delta_a"],
        }
        rows.append(row)
        write_rows(workdir / f"{args.prefix}_summary.csv", rows)
        if det["piercing_count"] == 0 and bond["missing_param_count"] == 0 and bond["fail_count"] == 0:
            break
        if round_id == args.rounds:
            break

        untangled = untangle(
            workdir,
            current,
            f"{args.prefix}_r{round_id + 1:02d}",
            args.jobs,
            args.mode,
            args.untangle_cycles,
            args.margin_a,
            args.max_step_a,
        )
        current = repair_bonds(workdir, untangled, f"{args.prefix}_r{round_id + 1:02d}", args.bond_max_step_a)

    summary = {
        "start_gro": args.start_gro,
        "final_gro": current,
        "rounds": rows,
        "accepted_geometry": bool(
            rows
            and rows[-1]["piercing_count"] == 0
            and rows[-1]["fail_count"] == 0
        ),
    }
    (workdir / f"{args.prefix}_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        "iterative_untangle_bondrepair_complete "
        f"accepted={summary['accepted_geometry']} final_gro={current}"
    )


if __name__ == "__main__":
    main()
