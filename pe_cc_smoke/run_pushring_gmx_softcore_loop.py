#!/usr/bin/env python3
"""Push pierced rings as rigid groups, then run GROMACS soft-core loops.

This is intentionally separate from ``run_pushout_intermol_soft_loop.py``.  It
tests the alternative cleanup strategy where the pierced aromatic ring is
translated as a rigid local object instead of moving the piercing bond.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import time
from pathlib import Path

from run_post_xlink_geometry_pipeline import ROOT, ensure_mdp, final_qc
from run_ring_align_intermol_soft_loop import choose_start_gro, is_clean, run_logged


def mdrun_gpu_args(args: argparse.Namespace) -> list[str]:
    return [
        "-ntmpi",
        "1",
        "-ntomp",
        str(args.ntomp),
        "-pin",
        "off",
        "-nb",
        args.gmx_nb,
        "-pme",
        args.gmx_pme,
        "-bonded",
        args.gmx_bonded,
    ]


def parse_max_force(log_path: Path) -> float | None:
    if not log_path.exists():
        return None
    text = log_path.read_text(encoding="utf-8", errors="replace")
    match = re.search(r"Maximum force\s+=\s+([0-9.eE+-]+)", text)
    if not match:
        return None
    return float(match.group(1))


def write_softcore_mdp(workdir: Path, mdp_name: str, args: argparse.Namespace, lambda_value: float) -> None:
    if args.gmx_soft_sc_function == "beutler":
        softcore_block = f"""sc-function             = beutler
sc-alpha                = {args.gmx_soft_sc_alpha}
sc-power                = 1
sc-r-power              = 6
sc-sigma                = {args.gmx_soft_sc_sigma}
sc-coul                 = yes"""
    elif args.gmx_soft_sc_function == "gapsys":
        softcore_block = f"""sc-function             = gapsys
sc-gapsys-scale-linpoint-lj = {args.gmx_soft_gapsys_scale_linpoint_lj}
sc-gapsys-scale-linpoint-q  = {args.gmx_soft_gapsys_scale_linpoint_q}
sc-gapsys-sigma-lj          = {args.gmx_soft_gapsys_sigma_lj}"""
    else:
        raise RuntimeError(f"unsupported soft-core function: {args.gmx_soft_sc_function}")
    mdp = f"""; GROMACS soft-core preprocessing EM for post-crosslink cleanup.
; This is not a production physical ensemble. It weakens non-bonded contacts
; through the free-energy soft-core machinery while keeping bonded terms active.
integrator              = steep
nsteps                  = {args.gmx_soft_nsteps}
emtol                   = {args.gmx_soft_emtol}
emstep                  = {args.gmx_soft_emstep}

nstxout-compressed      = 0
nstvout                 = 0
nstfout                 = 0
nstenergy               = 500
nstlog                  = 500

cutoff-scheme           = Verlet
nstlist                 = 10
rlist                   = {args.gmx_soft_rlist}
verlet-buffer-tolerance = -1
coulombtype             = {args.gmx_soft_coulombtype}
rcoulomb                = {args.gmx_soft_rcoulomb}
vdwtype                 = Cut-off
rvdw                    = {args.gmx_soft_rvdw}
table-extension         = {args.gmx_soft_table_extension}
pbc                     = xyz
periodic_molecules      = yes
constraints             = none

free-energy             = yes
init-lambda-state       = 0
fep-lambdas             = {lambda_value}
calc-lambda-neighbors   = 0
nstdhdl                 = 0
dhdl-derivatives        = no
couple-moltype          = system
couple-lambda0          = none
couple-lambda1          = vdw-q
couple-intramol         = yes
{softcore_block}
"""
    (workdir / mdp_name).write_text(mdp, encoding="utf-8")


def run_gromacs_em(
    workdir: Path,
    gro: str,
    deffnm: str,
    mdp: str,
    args: argparse.Namespace,
    maxwarn: int = 3,
    allow_fail: bool = False,
) -> tuple[str, dict]:
    grompp_code = run_logged(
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
            f"{deffnm}.tpr",
            "-maxwarn",
            str(maxwarn),
        ],
        workdir,
        f"{deffnm}.grompp.log",
        allow_codes={0} if not allow_fail else {0, 1},
    )
    if grompp_code:
        return f"{deffnm}.gro", {
            "ok": False,
            "maximum_force": None,
            "grompp_returncode": grompp_code,
            "mdrun_returncode": None,
            "mdp": mdp,
        }
    mdrun_code = run_logged(
        [
            "gmx",
            "mdrun",
            *mdrun_gpu_args(args),
            "-rdd",
            "1.0",
            "-deffnm",
            deffnm,
            "-v",
        ],
        workdir,
        f"{deffnm}.mdrun.stdout",
        allow_codes={0} if not allow_fail else {0, 1},
    )
    max_force = parse_max_force(workdir / f"{deffnm}.log")
    text = (workdir / f"{deffnm}.log").read_text(encoding="utf-8", errors="replace") if (workdir / f"{deffnm}.log").exists() else ""
    ok = (
        mdrun_code == 0
        and max_force is not None
        and "Fatal error" not in text
        and "not finite" not in text
        and "Maximum force     =            inf" not in text
    )
    return f"{deffnm}.gro", {
        "ok": ok,
        "maximum_force": max_force,
        "grompp_returncode": grompp_code,
        "mdrun_returncode": mdrun_code,
        "mdp": mdp,
        "gmx_nb": args.gmx_nb,
        "gmx_pme": args.gmx_pme,
        "gmx_bonded": args.gmx_bonded,
    }


def gromacs_softcore(workdir: Path, gro: str, prefix: str, args: argparse.Namespace) -> tuple[str, dict]:
    current = gro
    stages = []
    lambdas = [float(item) for item in args.gmx_soft_lambdas.split(",") if item.strip()]
    if not lambdas:
        raise RuntimeError("--gmx-soft-lambdas must contain at least one lambda value")
    for idx, lambda_value in enumerate(lambdas, start=1):
        stage_prefix = f"{prefix}_gmxsoft_l{idx}"
        mdp = f"{stage_prefix}.mdp"
        write_softcore_mdp(workdir, mdp, args, lambda_value)
        out_gro, em_summary = run_gromacs_em(
            workdir,
            current,
            stage_prefix,
            mdp,
            args,
            maxwarn=args.gmx_soft_maxwarn,
            allow_fail=True,
        )
        stages.append({"lambda": lambda_value, "input_gro": current, "output_gro": out_gro, "em": em_summary})
        if not (workdir / out_gro).exists():
            raise RuntimeError(f"GROMACS soft-core EM did not produce {out_gro}")
        current = out_gro
    summary = {
        "source_gro": gro,
        "soft_gro": current,
        "engine": "gromacs_softcore",
        "gmx_soft_lambdas": lambdas,
        "gmx_soft_nsteps": args.gmx_soft_nsteps,
        "gmx_soft_emtol": args.gmx_soft_emtol,
        "gmx_soft_emstep": args.gmx_soft_emstep,
        "gmx_soft_sc_alpha": args.gmx_soft_sc_alpha,
        "gmx_soft_sc_sigma": args.gmx_soft_sc_sigma,
        "gmx_soft_sc_function": args.gmx_soft_sc_function,
        "gmx_soft_gapsys_scale_linpoint_lj": args.gmx_soft_gapsys_scale_linpoint_lj,
        "gmx_soft_gapsys_scale_linpoint_q": args.gmx_soft_gapsys_scale_linpoint_q,
        "gmx_soft_gapsys_sigma_lj": args.gmx_soft_gapsys_sigma_lj,
        "gmx_soft_coulombtype": args.gmx_soft_coulombtype,
        "gmx_soft_rlist": args.gmx_soft_rlist,
        "gmx_soft_table_extension": args.gmx_soft_table_extension,
        "gmx_nb": args.gmx_nb,
        "gmx_pme": args.gmx_pme,
        "gmx_bonded": args.gmx_bonded,
        "stages": stages,
    }
    (workdir / f"{prefix}_gmx_softcore_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return current, summary


def run_lbfgs_gromacs(workdir: Path, gro: str, deffnm: str, args: argparse.Namespace, allow_fail: bool = False) -> tuple[str, dict]:
    mdp = "opt_2D_lbfgs.mdp"
    ensure_mdp(workdir, mdp)
    out_gro, em_summary = run_gromacs_em(workdir, gro, deffnm, mdp, args, maxwarn=3, allow_fail=allow_fail)
    return out_gro, {
        "lbfgs_ok": bool(em_summary.get("ok")) and em_summary.get("maximum_force") is not None and float(em_summary["maximum_force"]) < 500.0,
        "maximum_force": em_summary.get("maximum_force"),
        "grompp_returncode": em_summary.get("grompp_returncode"),
        "mdrun_returncode": em_summary.get("mdrun_returncode"),
        "mdp": mdp,
        "gmx_nb": args.gmx_nb,
        "gmx_pme": args.gmx_pme,
        "gmx_bonded": args.gmx_bonded,
    }


def push_ring(workdir: Path, gro: str, prefix: str, args: argparse.Namespace) -> tuple[str, dict]:
    out_gro = f"{prefix}_pushring.gro"
    summary = f"{prefix}_pushring.json"
    cmd = [
        sys.executable,
        str(ROOT / "pe_cc_smoke" / "experimental_push_pierced_rings_outward.py"),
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
        "--ring-move-mode",
        "ring-atoms",
        "--same-residue-policy",
        "allow",
        "--allow-move-piercing-bond-atoms",
        "--stop-on-stall-rounds",
        str(args.push_stall_rounds),
        "--stall-min-reduction",
        str(args.push_stall_min_reduction),
    ]
    run_logged(cmd, workdir, f"{prefix}_pushring.stdout")
    return out_gro, json.loads((workdir / summary).read_text(encoding="utf-8"))


def applied_push_events(summary: dict) -> int:
    return sum(int(item.get("applied_events", 0)) for item in summary.get("rounds", []))


def clean_counts(qc: dict | None) -> tuple[str | int, str | int]:
    if qc is None:
        return "", ""
    return qc["bond"].get("fail_count", ""), qc["detect"].get("piercing_count", "")


def cleanup_to_soft_clean(
    sample_dir: Path,
    current: str,
    prefix: str,
    args: argparse.Namespace,
    initial_qc: dict | None = None,
) -> tuple[str, dict, list[dict]]:
    attempts: list[dict] = []
    pre_em_gro = current
    pre_em_qc = initial_qc if initial_qc is not None else final_qc(sample_dir, current, f"{prefix}_initial", args.jobs)

    for round_id in range(1, args.max_rounds + 1):
        round_prefix = f"{prefix}_r{round_id}"
        round_input_qc = pre_em_qc if round_id == 1 else final_qc(
            sample_dir,
            current,
            f"{round_prefix}_input_qc",
            args.jobs,
        )
        if is_clean(round_input_qc):
            pre_em_gro = current
            pre_em_qc = round_input_qc
            break

        if int(round_input_qc["detect"].get("piercing_count", 0)) > 0:
            pushed_gro, push_summary = push_ring(sample_dir, current, round_prefix, args)
            push_qc = final_qc(sample_dir, pushed_gro, f"{round_prefix}_pushring_qc", args.jobs)
            soft_start = pushed_gro
        else:
            pushed_gro = current
            push_summary = {"skipped": "no_piercing"}
            push_qc = round_input_qc
            soft_start = current

        soft_gro, soft_summary = gromacs_softcore(sample_dir, soft_start, f"{round_prefix}_soft", args)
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

    return pre_em_gro, pre_em_qc, attempts


def em_is_accepted(em_summary: dict, final: dict | None, args: argparse.Namespace) -> bool:
    return (
        final is not None
        and bool(em_summary.get("lbfgs_ok"))
        and em_summary.get("maximum_force") is not None
        and float(em_summary["maximum_force"]) < args.final_fmax
        and is_clean(final)
    )


def run_one(sample_dir: Path, sample: str, args: argparse.Namespace) -> dict:
    start_time = time.time()
    current = choose_start_gro(sample_dir, args.start_gro)
    initial_qc = final_qc(sample_dir, current, f"{args.prefix}_initial", args.jobs)
    all_attempts: list[dict] = []
    em_attempts: list[dict] = []
    pre_em_gro = current
    pre_em_qc = initial_qc
    em_gro = ""
    em_summary: dict = {"lbfgs_ok": False}
    final: dict | None = None
    accepted = False

    for em_try in range(1, args.final_em_recovery_rounds + 2):
        stage_prefix = args.prefix if em_try == 1 else f"{args.prefix}_emretry{em_try - 1}"
        stage_initial_qc = initial_qc if em_try == 1 else final_qc(
            sample_dir,
            current,
            f"{stage_prefix}_restart_qc",
            args.jobs,
        )
        pre_em_gro, pre_em_qc, attempts = cleanup_to_soft_clean(
            sample_dir,
            current,
            stage_prefix,
            args,
            initial_qc=stage_initial_qc,
        )
        all_attempts.extend(attempts)
        em_prefix = f"{stage_prefix}_final_em"
        em_gro, em_summary = run_lbfgs_gromacs(sample_dir, pre_em_gro, em_prefix, args, allow_fail=True)
        final = final_qc(sample_dir, em_gro, f"{em_prefix}_qc", args.jobs) if (sample_dir / em_gro).exists() else None
        accepted = em_is_accepted(em_summary, final, args)
        em_attempts.append(
            {
                "em_try": em_try,
                "stage_prefix": stage_prefix,
                "pre_em_gro": pre_em_gro,
                "pre_em_qc": pre_em_qc,
                "final_em_gro": em_gro,
                "final_em": em_summary,
                "final_qc": final,
                "accepted": accepted,
            }
        )
        if accepted or final is None:
            break
        current = em_gro

    total_push_events = sum(applied_push_events(item["push"]) for item in all_attempts)
    summary = {
        "sample": sample,
        "sample_dir": str(sample_dir),
        "start_gro": choose_start_gro(sample_dir, args.start_gro),
        "initial_qc": initial_qc,
        "attempts": all_attempts,
        "em_attempts": em_attempts,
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
        "rounds_used": len(all_attempts),
        "em_attempts": len(em_attempts),
        "total_push_events": total_push_events,
        "elapsed_s": f"{summary['elapsed_s']:.3f}",
        "message": "",
    }


def row_from_existing_summary(summary_path: Path) -> dict:
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    pre_bond_fail, pre_piercing = clean_counts(summary.get("pre_em_qc"))
    final_bond_fail, final_piercing = clean_counts(summary.get("final_qc"))
    final = summary.get("final_qc")
    final_em = summary.get("final_em", {})
    initial_qc = summary.get("initial_qc", {})
    initial_bond = initial_qc.get("bond", {})
    initial_detect = initial_qc.get("detect", {})
    em_attempts = summary.get("em_attempts", [])
    attempts = summary.get("attempts", [])
    return {
        "sample": summary.get("sample", summary_path.parent.name),
        "accepted": bool(summary.get("accepted", False)),
        "start_gro": summary.get("start_gro", ""),
        "pre_em_gro": summary.get("pre_em_gro", ""),
        "pre_em_bond_fail": pre_bond_fail,
        "pre_em_piercing": pre_piercing,
        "final_em_gro": summary.get("final_em_gro", ""),
        "fmax": final_em.get("maximum_force"),
        "lbfgs_ok": final_em.get("lbfgs_ok"),
        "missing_params": "" if final is None else final["bond"].get("missing_param_count"),
        "bond_fail_count": final_bond_fail,
        "bond_warn_count": "" if final is None else final["bond"].get("warn_count"),
        "max_abs_delta_a": "" if final is None else final["bond"].get("max_abs_delta_a"),
        "piercing_count": final_piercing,
        "initial_bond_fail": initial_bond.get("fail_count", ""),
        "initial_piercing": initial_detect.get("piercing_count", ""),
        "rounds_used": len(attempts),
        "em_attempts": len(em_attempts),
        "total_push_events": summary.get("total_push_events", ""),
        "elapsed_s": f"{float(summary.get('elapsed_s', 0.0)):.3f}",
        "message": "skipped_existing_summary",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--batch-dir", default="xlink50_pushout_intermol_20260711")
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--stop", type=int, default=50)
    parser.add_argument("--start-gro", default="conf.gro")
    parser.add_argument("--prefix", default="pushring_gmx_softcore")
    parser.add_argument("--summary", default="pushring_gmx_softcore_summary.csv")
    parser.add_argument("--max-rounds", type=int, default=8)
    parser.add_argument("--push-rounds", type=int, default=20)
    parser.add_argument("--push-max-events", type=int, default=10000)
    parser.add_argument("--push-max-step-a", type=float, default=2.0)
    parser.add_argument("--push-stall-rounds", type=int, default=3)
    parser.add_argument("--push-stall-min-reduction", type=int, default=1)
    parser.add_argument("--edge-clearance-a", type=float, default=2.0)
    parser.add_argument("--edge-tol-a", type=float, default=0.03)
    parser.add_argument("--long-bond-a", type=float, default=2.0)
    parser.add_argument("--min-segment-t", type=float, default=0.15)
    parser.add_argument("--max-segment-t", type=float, default=0.85)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--ntomp", type=int, default=8)
    parser.add_argument("--gmx-nb", choices=("auto", "cpu", "gpu"), default="gpu")
    parser.add_argument("--gmx-pme", choices=("auto", "cpu", "gpu"), default="cpu")
    parser.add_argument("--gmx-bonded", choices=("auto", "cpu", "gpu"), default="cpu")
    parser.add_argument("--gmx-soft-lambdas", default="0.45")
    parser.add_argument("--gmx-soft-nsteps", type=int, default=5000)
    parser.add_argument("--gmx-soft-emtol", type=float, default=1000.0)
    parser.add_argument("--gmx-soft-emstep", type=float, default=0.001)
    parser.add_argument("--gmx-soft-rlist", type=float, default=3.8)
    parser.add_argument("--gmx-soft-rcoulomb", type=float, default=1.0)
    parser.add_argument("--gmx-soft-rvdw", type=float, default=1.0)
    parser.add_argument("--gmx-soft-table-extension", type=float, default=6.0)
    parser.add_argument("--gmx-soft-coulombtype", choices=("Cut-off", "PME"), default="PME")
    parser.add_argument("--gmx-soft-sc-function", choices=("beutler", "gapsys"), default="beutler")
    parser.add_argument("--gmx-soft-sc-alpha", type=float, default=0.7)
    parser.add_argument("--gmx-soft-sc-sigma", type=float, default=0.3)
    parser.add_argument("--gmx-soft-gapsys-scale-linpoint-lj", type=float, default=0.85)
    parser.add_argument("--gmx-soft-gapsys-scale-linpoint-q", type=float, default=0.3)
    parser.add_argument("--gmx-soft-gapsys-sigma-lj", type=float, default=0.3)
    parser.add_argument("--gmx-soft-maxwarn", type=int, default=3)
    parser.add_argument("--final-fmax", type=float, default=500.0)
    parser.add_argument("--final-em-recovery-rounds", type=int, default=2)
    parser.add_argument("--skip-existing-summary", action="store_true")
    args = parser.parse_args()

    batch_dir = Path(args.batch_dir)
    rows: list[dict] = []
    for index in range(args.start, args.stop):
        sample = f"sample_{index:02d}"
        sample_dir = batch_dir / sample
        print(f"=== {sample} ===", flush=True)
        existing_summary = sample_dir / f"{args.prefix}_summary.json"
        if args.skip_existing_summary and existing_summary.exists():
            row = row_from_existing_summary(existing_summary)
            rows.append(row)
            print(
                f"{sample} accepted={row['accepted']} fmax={row['fmax']} "
                f"bond_fail={row['bond_fail_count']} piercing={row['piercing_count']} "
                f"pre_em_bond_fail={row['pre_em_bond_fail']} pre_em_piercing={row['pre_em_piercing']} "
                f"rounds={row['rounds_used']} push_events={row['total_push_events']} skipped=existing",
                flush=True,
            )
            continue
        try:
            row = run_one(sample_dir, sample, args)
        except Exception as exc:  # noqa: BLE001 - batch runner should report all failures
            error_summary = {
                "sample": sample,
                "sample_dir": str(sample_dir),
                "start_gro": args.start_gro or "",
                "accepted": False,
                "error": str(exc),
                "elapsed_s": "",
            }
            try:
                (sample_dir / f"{args.prefix}_summary.json").write_text(
                    json.dumps(error_summary, indent=2) + "\n",
                    encoding="utf-8",
                )
            except Exception as write_exc:  # noqa: BLE001 - keep reporting the original run failure
                error_summary["summary_write_error"] = str(write_exc)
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
                "em_attempts": "",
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
        "em_attempts",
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
