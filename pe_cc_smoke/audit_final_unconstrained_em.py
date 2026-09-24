#!/usr/bin/env python3
"""Audit final cleanup structures with one unconstrained GROMACS EM pass."""
from __future__ import annotations

import argparse
import csv
import json
import re
import subprocess
import sys
import time
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def run(cmd: list[str], cwd: Path, log: str, allow_fail: bool = True) -> subprocess.CompletedProcess[str]:
    with (cwd / log).open("w", encoding="utf-8") as handle:
        handle.write("COMMAND " + " ".join(cmd) + "\n")
        handle.flush()
        proc = subprocess.run(cmd, cwd=cwd, text=True, stdout=handle, stderr=subprocess.STDOUT)
    if proc.returncode and not allow_fail:
        raise RuntimeError(f"command failed: {' '.join(cmd)}")
    return proc


def read_final_rows(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def parse_max_force(log_path: Path) -> float | None:
    if not log_path.exists():
        return None
    text = log_path.read_text(encoding="utf-8", errors="replace")
    match = re.search(r"Maximum force\s+=\s+([0-9.eE+-]+)", text)
    if not match:
        return None
    return float(match.group(1))


def log_has_fatal(log_path: Path) -> bool:
    if not log_path.exists():
        return True
    text = log_path.read_text(encoding="utf-8", errors="replace")
    bad_markers = [
        "Fatal error",
        "not finite",
        "Maximum force     =            inf",
        "Norm of force     =            inf",
    ]
    return any(marker in text for marker in bad_markers)


def run_bond_qc(sample_dir: Path, gro: str, prefix: str) -> dict:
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
        sample_dir,
        log=f"{prefix}_bond_param_qc.log",
        allow_fail=True,
    )
    summary = sample_dir / f"{prefix}_bond_param_qc.json"
    if not summary.exists():
        return {}
    return json.loads(summary.read_text(encoding="utf-8"))


def run_piercing_qc(sample_dir: Path, gro: str, prefix: str, jobs: int) -> dict:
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
        sample_dir,
        log=f"{prefix}_detect_all.log",
        allow_fail=True,
    )
    summary = sample_dir / f"{prefix}_detect_all.json"
    if not summary.exists():
        return {}
    return json.loads(summary.read_text(encoding="utf-8"))


def audit_one(batch_dir: Path, row: dict, args: argparse.Namespace) -> dict:
    sample = row["sample"]
    sample_dir = batch_dir / sample
    source_gro = row["final_gro"]
    prefix = args.prefix
    deffnm = prefix
    out_gro = f"{deffnm}.gro"
    start = time.time()

    result = {
        "sample": sample,
        "source_gro": source_gro,
        "audit_gro": out_gro,
        "grompp_returncode": "",
        "mdrun_returncode": "",
        "elapsed_s": "",
        "maximum_force": "",
        "em_ok": False,
        "missing_params": "",
        "bond_fail_count": "",
        "bond_warn_count": "",
        "max_abs_delta_a": "",
        "piercing_count": "",
        "stable_after_unconstrained_em": False,
        "message": "",
    }

    if not sample_dir.exists():
        result["message"] = "missing_sample_dir"
        return result
    if not (sample_dir / source_gro).exists():
        result["message"] = "missing_source_gro"
        return result
    if not (sample_dir / args.mdp).exists():
        result["message"] = f"missing_mdp:{args.mdp}"
        return result

    grompp = run(
        [
            "gmx",
            "grompp",
            "-f",
            args.mdp,
            "-c",
            source_gro,
            "-p",
            "topol.top",
            "-o",
            f"{deffnm}.tpr",
            "-maxwarn",
            str(args.maxwarn),
        ],
        sample_dir,
        log=f"{deffnm}.grompp.log",
        allow_fail=True,
    )
    result["grompp_returncode"] = grompp.returncode
    if grompp.returncode:
        result["message"] = "grompp_failed"
        result["elapsed_s"] = f"{time.time() - start:.3f}"
        return result

    mdrun_cmd = [
        "gmx",
        "mdrun",
        "-ntmpi",
        "1",
        "-ntomp",
        str(args.ntomp),
        "-pin",
        "off",
        "-rdd",
        "1.0",
        "-deffnm",
        deffnm,
        "-v",
    ]
    if args.mdrun_extra:
        mdrun_cmd.extend(args.mdrun_extra.split())
    mdrun = run(mdrun_cmd, sample_dir, log=f"{deffnm}.mdrun.stdout", allow_fail=True)
    result["mdrun_returncode"] = mdrun.returncode
    max_force = parse_max_force(sample_dir / f"{deffnm}.log")
    result["maximum_force"] = "" if max_force is None else max_force
    em_ok = (
        grompp.returncode == 0
        and mdrun.returncode == 0
        and max_force is not None
        and max_force < args.emtol
        and not log_has_fatal(sample_dir / f"{deffnm}.log")
        and (sample_dir / out_gro).exists()
    )
    result["em_ok"] = em_ok
    if not (sample_dir / out_gro).exists():
        result["message"] = "missing_em_gro"
        result["elapsed_s"] = f"{time.time() - start:.3f}"
        return result

    bond = run_bond_qc(sample_dir, out_gro, deffnm)
    detect = run_piercing_qc(sample_dir, out_gro, deffnm, args.jobs)
    result["missing_params"] = bond.get("missing_param_count", "")
    result["bond_fail_count"] = bond.get("fail_count", "")
    result["bond_warn_count"] = bond.get("warn_count", "")
    result["max_abs_delta_a"] = bond.get("max_abs_delta_a", "")
    result["piercing_count"] = detect.get("piercing_count", "")

    stable = (
        em_ok
        and result["missing_params"] == 0
        and result["bond_fail_count"] == 0
        and result["piercing_count"] == 0
    )
    result["stable_after_unconstrained_em"] = stable
    if not stable:
        result["message"] = "unconstrained_em_not_stable"
    result["elapsed_s"] = f"{time.time() - start:.3f}"
    return result


def write_summary(path: Path, rows: list[dict]) -> None:
    fields = [
        "sample",
        "source_gro",
        "audit_gro",
        "grompp_returncode",
        "mdrun_returncode",
        "elapsed_s",
        "maximum_force",
        "em_ok",
        "missing_params",
        "bond_fail_count",
        "bond_warn_count",
        "max_abs_delta_a",
        "piercing_count",
        "stable_after_unconstrained_em",
        "message",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(sorted(rows, key=lambda r: r["sample"]))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--batch-dir", default="xlink50_parallel_20260704")
    parser.add_argument("--final-summary", default="post_geometry_all_samples_summary_final.csv")
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--stop", type=int, default=50, help="Exclusive stop index.")
    parser.add_argument("--mdp", default="opt_2D_lbfgs.mdp")
    parser.add_argument("--prefix", default="final_unconstrained_em")
    parser.add_argument("--summary", default="final_unconstrained_em_audit.csv")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--ntomp", type=int, default=8)
    parser.add_argument("--emtol", type=float, default=500.0)
    parser.add_argument("--maxwarn", type=int, default=3)
    parser.add_argument("--mdrun-extra", default="")
    args = parser.parse_args()

    batch_dir = Path(args.batch_dir)
    final_rows = read_final_rows(batch_dir / args.final_summary)
    selected = []
    for row in final_rows:
        idx = int(row["sample"].split("_")[1])
        if args.start <= idx < args.stop:
            selected.append(row)

    rows: list[dict] = []
    for row in selected:
        result = audit_one(batch_dir, row, args)
        rows.append(result)
        write_summary(batch_dir / args.summary, rows)
        print(
            f"{result['sample']} stable={result['stable_after_unconstrained_em']} "
            f"Fmax={result['maximum_force']} bond_fail={result['bond_fail_count']} "
            f"piercing={result['piercing_count']} msg={result['message']}",
            flush=True,
        )

    write_summary(batch_dir / args.summary, rows)
    stable = sum(1 for row in rows if row["stable_after_unconstrained_em"] is True)
    print(f"SUMMARY stable={stable} unstable={len(rows)-stable} total={len(rows)}")
    print(f"Wrote {batch_dir / args.summary}")
    raise SystemExit(0 if stable == len(rows) else 2)


if __name__ == "__main__":
    main()
