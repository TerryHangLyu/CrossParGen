#!/usr/bin/env python3
"""Find a cleanup endpoint stable under an extra ordinary unfrozen EM audit."""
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
    print("RUN", " ".join(cmd), flush=True)
    with (cwd / log).open("w", encoding="utf-8") as handle:
        handle.write("COMMAND " + " ".join(cmd) + "\n")
        handle.flush()
        proc = subprocess.run(cmd, cwd=cwd, text=True, stdout=handle, stderr=subprocess.STDOUT)
    if proc.returncode and not allow_fail:
        raise RuntimeError(f"command failed: {' '.join(cmd)}")
    return proc


def parse_max_force(log_path: Path) -> tuple[float | None, int | None]:
    if not log_path.exists():
        return None, None
    text = log_path.read_text(encoding="utf-8", errors="replace")
    match = re.search(r"Maximum force\s+=\s+([0-9.eE+-]+)(?:\s+on atom\s+(\d+))?", text)
    if not match:
        return None, None
    atom = int(match.group(2)) if match.group(2) else None
    return float(match.group(1)), atom


def log_has_bad_marker(log_path: Path) -> bool:
    if not log_path.exists():
        return True
    text = log_path.read_text(encoding="utf-8", errors="replace")
    return any(
        marker in text
        for marker in [
            "Fatal error",
            "not finite",
            "Maximum force     =            inf",
            "Norm of force     =            inf",
        ]
    )


def run_em(workdir: Path, gro: str, prefix: str, mdp: str, ntomp: int, maxwarn: int) -> dict:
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
            f"{prefix}.tpr",
            "-maxwarn",
            str(maxwarn),
        ],
        workdir,
        log=f"{prefix}.grompp.log",
        allow_fail=True,
    )
    if grompp.returncode:
        return {
            "gro": f"{prefix}.gro",
            "grompp_returncode": grompp.returncode,
            "mdrun_returncode": None,
            "maximum_force": None,
            "max_force_atom": None,
            "em_ok": False,
        }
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
            prefix,
            "-v",
        ],
        workdir,
        log=f"{prefix}.mdrun.stdout",
        allow_fail=True,
    )
    max_force, max_atom = parse_max_force(workdir / f"{prefix}.log")
    em_ok = (
        grompp.returncode == 0
        and mdrun.returncode == 0
        and max_force is not None
        and max_force < 500.0
        and not log_has_bad_marker(workdir / f"{prefix}.log")
        and (workdir / f"{prefix}.gro").exists()
    )
    return {
        "gro": f"{prefix}.gro",
        "grompp_returncode": grompp.returncode,
        "mdrun_returncode": mdrun.returncode,
        "maximum_force": max_force,
        "max_force_atom": max_atom,
        "em_ok": em_ok,
    }


def run_bond_qc(workdir: Path, gro: str, prefix: str) -> dict:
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
        log=f"{prefix}_bond_qc.log",
    )
    return json.loads((workdir / f"{prefix}_bond_qc.json").read_text(encoding="utf-8"))


def run_detect(workdir: Path, gro: str, prefix: str, jobs: int) -> dict:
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
            f"{prefix}_detect.tsv",
            "--summary",
            f"{prefix}_detect.json",
        ],
        workdir,
        log=f"{prefix}_detect.log",
    )
    return json.loads((workdir / f"{prefix}_detect.json").read_text(encoding="utf-8"))


def final_qc(workdir: Path, gro: str, prefix: str, jobs: int) -> dict:
    bond = run_bond_qc(workdir, gro, prefix)
    detect = run_detect(workdir, gro, prefix, jobs)
    return {
        "gro": gro,
        "bond": bond,
        "detect": detect,
        "geometry_ok": (
            bond.get("missing_param_count") == 0
            and bond.get("fail_count") == 0
            and detect.get("piercing_count") == 0
        ),
    }


def risky_bonds_from_csv(workdir: Path, prefix: str, threshold_a: float) -> tuple[list[str], list[str]]:
    path = workdir / f"{prefix}_bond_qc.csv"
    bond_ids: list[str] = []
    resids: set[str] = set()
    if not path.exists():
        return bond_ids, []
    with path.open(encoding="utf-8", errors="ignore") as handle:
        for row in csv.DictReader(handle):
            try:
                abs_delta = float(row["abs_delta_a"])
            except (KeyError, ValueError):
                continue
            if abs_delta < threshold_a:
                continue
            bond_ids.append(row["bond_id"])
            for key in ("residue_id_i", "residue_id_j"):
                value = row.get(key)
                if value:
                    resids.add(value)
    return bond_ids, sorted(resids, key=lambda x: int(x))


def ordinary_audit(workdir: Path, source_gro: str, prefix: str, args: argparse.Namespace) -> dict:
    em = run_em(workdir, source_gro, prefix, args.mdp, args.ntomp, args.maxwarn)
    if not (workdir / em["gro"]).exists():
        return {"source_gro": source_gro, "em": em, "qc": None, "stable": False}
    qc = final_qc(workdir, em["gro"], prefix, args.jobs)
    stable = bool(em["em_ok"] and qc["geometry_ok"])
    return {"source_gro": source_gro, "em": em, "qc": qc, "stable": stable}


def run_angle_relief(workdir: Path, gro: str, out: str, resids: list[str], args: argparse.Namespace) -> None:
    run(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "relieve_angle_param_deviations.py"),
            "--workdir",
            ".",
            "--gro",
            gro,
            "--top",
            "topol.top",
            "--out",
            out,
            "--summary",
            f"{out[:-4]}_angle.json",
            "--cycles-csv",
            f"{out[:-4]}_angle.csv",
            "--threshold-deg",
            str(args.angle_threshold_deg),
            "--target-deg",
            str(args.angle_target_deg),
            "--max-step-a",
            str(args.angle_max_step_a),
            "--max-cycles",
            str(args.angle_max_cycles),
            "--max-angles-per-cycle",
            str(args.angle_max_per_cycle),
            "--neighbor-depth",
            str(args.angle_neighbor_depth),
            "--decay",
            "0.5",
            "--focus-resids",
            ",".join(resids),
        ],
        workdir,
        log=f"{out[:-4]}_angle.log",
    )


def run_bond_repair(
    workdir: Path,
    gro: str,
    out: str,
    bond_ids: list[str] | None,
    threshold_a: float,
    target_delta_a: float | None,
    target_signed_delta_a: float | None,
    max_step_a: float,
    positive_only: bool,
) -> None:
    cmd = [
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
        f"{out[:-4]}_bond.json",
        "--cycles-csv",
        f"{out[:-4]}_bond.csv",
        "--threshold-a",
        str(threshold_a),
        "--max-step-a",
        str(max_step_a),
        "--max-cycles",
        "160",
        "--max-bonds-per-cycle",
        "40",
        "--same-residue-depth",
        "3",
        "--same-residue-cross-depth",
        "1",
        "--cross-residue-depth",
        "1",
        "--atom-depth-cross",
        "1",
        "--decay",
        "0.5",
    ]
    if target_signed_delta_a is not None:
        cmd.extend(["--target-signed-delta-a", str(target_signed_delta_a)])
    elif target_delta_a is not None:
        cmd.extend(["--target-delta-a", str(target_delta_a)])
    if bond_ids:
        cmd.extend(["--focus-bond-ids", ",".join(bond_ids)])
    if positive_only:
        cmd.append("--positive-only")
    run(cmd, workdir, log=f"{out[:-4]}_bond.log")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", required=True)
    parser.add_argument("--start-gro", required=True)
    parser.add_argument("--prefix", default="stable_unconstrained")
    parser.add_argument("--summary", default="stable_unconstrained_summary.json")
    parser.add_argument("--mdp", default="opt_2D_lbfgs.mdp")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--ntomp", type=int, default=8)
    parser.add_argument("--maxwarn", type=int, default=3)
    parser.add_argument("--max-rounds", type=int, default=8)
    parser.add_argument("--angle-threshold-deg", type=float, default=20.0)
    parser.add_argument("--angle-target-deg", type=float, default=8.0)
    parser.add_argument("--angle-max-step-a", type=float, default=0.025)
    parser.add_argument("--angle-max-cycles", type=int, default=80)
    parser.add_argument("--angle-max-per-cycle", type=int, default=20)
    parser.add_argument("--angle-neighbor-depth", type=int, default=1)
    args = parser.parse_args()

    workdir = Path(args.workdir)
    started = time.time()
    attempts: list[dict] = []

    initial_audit = ordinary_audit(workdir, args.start_gro, f"{args.prefix}_audit0", args)
    attempts.append({"stage": "initial_audit", **initial_audit})
    if initial_audit["stable"]:
        summary = {
            "accepted": True,
            "endpoint_gro": args.start_gro,
            "audit": initial_audit,
            "attempts": attempts,
            "elapsed_s": time.time() - started,
        }
        (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        print(f"stable_endpoint endpoint={args.start_gro} audit_gro={initial_audit['em']['gro']}")
        return

    _ids, resids = risky_bonds_from_csv(workdir, f"{args.prefix}_audit0", threshold_a=0.20)
    if not resids:
        resids = ["115", "119", "120", "1269"]

    angle_gro = f"{args.prefix}_angle.gro"
    run_angle_relief(workdir, args.start_gro, angle_gro, resids, args)
    bond_gro = f"{args.prefix}_angle_bond.gro"
    run_bond_repair(
        workdir,
        angle_gro,
        bond_gro,
        bond_ids=None,
        threshold_a=0.10,
        target_delta_a=0.04,
        target_signed_delta_a=None,
        max_step_a=0.025,
        positive_only=False,
    )
    current_em = run_em(workdir, bond_gro, f"{args.prefix}_angle_em", args.mdp, args.ntomp, args.maxwarn)
    if not (workdir / current_em["gro"]).exists():
        summary = {"accepted": False, "endpoint_gro": None, "attempts": attempts, "message": "angle_em_missing"}
        (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        raise SystemExit(2)
    current = current_em["gro"]
    current_qc = final_qc(workdir, current, f"{args.prefix}_angle_em", args.jobs)
    attempts.append({"stage": "angle_relief_em", "em": current_em, "qc": current_qc})

    for round_id in range(1, args.max_rounds + 1):
        geometry_ok = current_qc["geometry_ok"]
        em_ok = bool(current_em.get("em_ok"))
        if geometry_ok and em_ok:
            audit = ordinary_audit(workdir, current, f"{args.prefix}_r{round_id}_audit", args)
            attempts.append({"stage": f"round{round_id}_audit", **audit})
            if audit["stable"]:
                summary = {
                    "accepted": True,
                    "endpoint_gro": current,
                    "audit": audit,
                    "attempts": attempts,
                    "elapsed_s": time.time() - started,
                }
                (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
                print(f"stable_endpoint endpoint={current} audit_gro={audit['em']['gro']}")
                return
            current = audit["em"]["gro"]
            current_em = audit["em"]
            current_qc = audit["qc"]
            if current_qc is None:
                break

        if geometry_ok and not em_ok:
            current_em = run_em(workdir, current, f"{args.prefix}_r{round_id}_force_em", args.mdp, args.ntomp, args.maxwarn)
            if not (workdir / current_em["gro"]).exists():
                break
            current = current_em["gro"]
            current_qc = final_qc(workdir, current, f"{args.prefix}_r{round_id}_force_em", args.jobs)
            attempts.append({"stage": f"round{round_id}_force_em", "em": current_em, "qc": current_qc})
            continue

        # The current QC files may not share the stage name, so write a fresh QC
        # with a predictable prefix before selecting risky bonds.
        select_prefix = f"{args.prefix}_r{round_id}_select"
        current_qc = final_qc(workdir, current, select_prefix, args.jobs)
        bond_ids, _resids = risky_bonds_from_csv(workdir, select_prefix, threshold_a=0.20)
        if not bond_ids:
            bond_ids, _resids = risky_bonds_from_csv(workdir, select_prefix, threshold_a=0.15)
        repaired = f"{args.prefix}_r{round_id}_repair.gro"
        run_bond_repair(
            workdir,
            current,
            repaired,
            bond_ids=bond_ids,
            threshold_a=0.08,
            target_delta_a=None,
            target_signed_delta_a=-0.02,
            max_step_a=0.018,
            positive_only=True,
        )
        repaired_qc = final_qc(workdir, repaired, f"{args.prefix}_r{round_id}_repair", args.jobs)
        current_em = run_em(workdir, repaired, f"{args.prefix}_r{round_id}_em", args.mdp, args.ntomp, args.maxwarn)
        if not (workdir / current_em["gro"]).exists():
            break
        current = current_em["gro"]
        current_qc = final_qc(workdir, current, f"{args.prefix}_r{round_id}_em", args.jobs)
        attempts.append(
            {
                "stage": f"round{round_id}_repair_em",
                "selected_bond_ids": bond_ids,
                "repair_qc": repaired_qc,
                "em": current_em,
                "qc": current_qc,
            }
        )

    summary = {
        "accepted": False,
        "endpoint_gro": None,
        "attempts": attempts,
        "elapsed_s": time.time() - started,
        "message": "no stable endpoint found",
    }
    (workdir / args.summary).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print("stable_endpoint_not_found", flush=True)
    raise SystemExit(2)


if __name__ == "__main__":
    main()
