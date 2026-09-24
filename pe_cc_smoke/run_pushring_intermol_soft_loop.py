#!/usr/bin/env python3
"""Push pierced rings as rigid groups, then run InterMol-backed soft loops.

This is intentionally separate from ``run_pushout_intermol_soft_loop.py``.  It
tests the alternative cleanup strategy where the pierced aromatic ring is
translated as a rigid local object instead of moving the piercing bond.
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


def guided_piercing_recovery(
    workdir: Path,
    pre_em_gro: str,
    guide_tsv: str,
    prefix: str,
    args: argparse.Namespace,
) -> tuple[str, dict]:
    out_gro = f"{prefix}_guided_piercing.gro"
    summary = f"{prefix}_guided_piercing.json"
    cmd = [
        sys.executable,
        str(ROOT / "pe_cc_smoke" / "experimental_separate_guided_piercing.py"),
        "--workdir",
        ".",
        "--gro",
        pre_em_gro,
        "--top",
        "topol.top",
        "--guide-tsv",
        guide_tsv,
        "--out",
        out_gro,
        "--summary",
        summary,
        "--move-mode",
        args.guided_piercing_move_mode,
        "--clearance-a",
        str(args.guided_piercing_clearance_a),
        "--max-step-a",
        str(args.guided_piercing_max_step_a),
        "--max-events",
        str(args.guided_piercing_max_events),
    ]
    run_logged(cmd, workdir, f"{prefix}_guided_piercing.stdout")
    return out_gro, json.loads((workdir / summary).read_text(encoding="utf-8"))


def guided_bond_squeeze_recovery(
    workdir: Path,
    pre_em_gro: str,
    guide_csv: str,
    prefix: str,
    args: argparse.Namespace,
) -> tuple[str, dict]:
    out_gro = f"{prefix}_guided_bond_squeeze.gro"
    summary = f"{prefix}_guided_bond_squeeze.json"
    cmd = [
        sys.executable,
        str(ROOT / "pe_cc_smoke" / "experimental_squeeze_guided_bonds.py"),
        "--workdir",
        ".",
        "--gro",
        pre_em_gro,
        "--top",
        "topol.top",
        "--guide-csv",
        guide_csv,
        "--out",
        out_gro,
        "--summary",
        summary,
        "--min-guide-delta-a",
        str(args.guided_bond_min_delta_a),
        "--target-extra-a",
        str(args.guided_bond_target_extra_a),
        "--max-step-a",
        str(args.guided_bond_max_step_a),
        "--cycles",
        str(args.guided_bond_cycles),
        "--max-bonds",
        str(args.guided_bond_max_bonds),
        "--repair-short-bonds",
    ]
    if args.guided_bond_shared_center_only:
        cmd.append("--shared-center-only")
    run_logged(cmd, workdir, f"{prefix}_guided_bond_squeeze.stdout")
    return out_gro, json.loads((workdir / summary).read_text(encoding="utf-8"))


def ring_anchor_outside_recovery(
    workdir: Path,
    gro: str,
    guide_tsv: str,
    prefix: str,
    args: argparse.Namespace,
) -> tuple[str, dict]:
    out_gro = f"{prefix}_ring_anchor_outside.gro"
    summary = f"{prefix}_ring_anchor_outside.json"
    cmd = [
        sys.executable,
        str(ROOT / "pe_cc_smoke" / "experimental_place_ring_anchor_outside.py"),
        "--workdir",
        ".",
        "--gro",
        gro,
        "--top",
        "topol.top",
        "--guide-tsv",
        guide_tsv,
        "--out",
        out_gro,
        "--summary",
        summary,
        "--max-events",
        str(args.guided_piercing_max_events),
        "--unbonded-fallback",
    ]
    run_logged(cmd, workdir, f"{prefix}_ring_anchor_outside.stdout")
    return out_gro, json.loads((workdir / summary).read_text(encoding="utf-8"))


def post_anchor_bond_recovery(
    workdir: Path,
    gro: str,
    prefix: str,
    args: argparse.Namespace,
    max_rounds: int = 10,
) -> tuple[str, dict]:
    """Repair local bonds created while moving a residual piercing outside."""
    current = gro
    rounds: list[dict] = []
    final: dict | None = None
    for round_id in range(1, max_rounds + 1):
        qc_prefix = f"{prefix}_post_anchor_r{round_id}_qc"
        final = final_qc(workdir, current, qc_prefix, args.jobs)
        bond_fail = int(final.get("bond", {}).get("fail_count", 0))
        piercing = int(final.get("detect", {}).get("piercing_count", 0))
        record = {
            "round": round_id,
            "input_gro": current,
            "qc": final,
            "bond_fail_count": bond_fail,
            "piercing_count": piercing,
        }
        rounds.append(record)
        if is_clean(final) or piercing > 0 or bond_fail <= 0:
            break
        guide_csv = f"{qc_prefix}_bond_param_qc.csv"
        repaired_gro, repair_summary = guided_bond_squeeze_recovery(
            workdir,
            current,
            guide_csv,
            f"{prefix}_post_anchor_r{round_id}",
            args,
        )
        record["guide"] = guide_csv
        record["repair"] = repair_summary
        record["output_gro"] = repaired_gro
        current = repaired_gro
    if rounds and rounds[-1].get("output_gro") == current:
        final = final_qc(
            workdir,
            current,
            f"{prefix}_post_anchor_final_qc",
            args.jobs,
        )
    return current, {
        "kind": "post_anchor_bidirectional_bond_recovery",
        "rounds": rounds,
        "final_qc": final,
        "accepted_geometry": is_clean(final) if final is not None else False,
    }


def choose_guided_recovery(
    workdir: Path,
    em_prefix: str,
    pre_em_gro: str,
    pre_em_qc: dict,
    final: dict,
    args: argparse.Namespace,
) -> tuple[str | None, dict | None]:
    if not args.final_guided_recovery or not pre_em_qc.get("accepted_geometry"):
        return None, None
    detect = final.get("detect", {})
    bond = final.get("bond", {})
    recovery_prefix = f"{em_prefix}_recovery"
    piercing_count = int(detect.get("piercing_count", 0))
    bond_fail_count = int(bond.get("fail_count", 0))
    if piercing_count > 0 and bond_fail_count > 0:
        guide_csv = f"{em_prefix}_qc_bond_param_qc.csv"
        squeezed_gro, squeeze_summary = guided_bond_squeeze_recovery(
            workdir,
            pre_em_gro,
            guide_csv,
            recovery_prefix,
            args,
        )
        squeezed_qc = final_qc(workdir, squeezed_gro, f"{recovery_prefix}_squeeze_qc", args.jobs)
        if is_clean(squeezed_qc):
            return squeezed_gro, {
                "kind": "final_guided_bond_squeeze",
                "guide": guide_csv,
                "summary": squeeze_summary,
                "post_qc": squeezed_qc,
            }
        squeezed_piercing = int(squeezed_qc.get("detect", {}).get("piercing_count", 0))
        if 0 < squeezed_piercing <= args.soft_guided_piercing_threshold:
            guide_tsv = squeezed_qc.get("detect", {}).get("report", f"{recovery_prefix}_squeeze_qc_detect_all.tsv")
            anchor_gro, anchor_summary = ring_anchor_outside_recovery(
                workdir,
                squeezed_gro,
                guide_tsv,
                recovery_prefix,
                args,
            )
            recovered_gro, post_anchor = post_anchor_bond_recovery(
                workdir,
                anchor_gro,
                recovery_prefix,
                args,
            )
            return recovered_gro, {
                "kind": "final_guided_bond_squeeze_then_ring_anchor_outside",
                "bond_guide": guide_csv,
                "piercing_guide": guide_tsv,
                "squeeze_summary": squeeze_summary,
                "squeeze_qc": squeezed_qc,
                "anchor_summary": anchor_summary,
                "post_anchor_bond_recovery": post_anchor,
            }
        return squeezed_gro, {
            "kind": "final_guided_bond_squeeze",
            "guide": guide_csv,
            "summary": squeeze_summary,
            "post_qc": squeezed_qc,
        }
    if int(detect.get("piercing_count", 0)) > 0:
        guide_tsv = detect.get("report", f"{em_prefix}_qc_detect_all.tsv")
        out_gro, summary = guided_piercing_recovery(workdir, pre_em_gro, guide_tsv, recovery_prefix, args)
        return out_gro, {"kind": "guided_piercing", "guide": guide_tsv, "summary": summary}
    if int(bond.get("fail_count", 0)) > 0:
        guide_csv = f"{em_prefix}_qc_bond_param_qc.csv"
        out_gro, summary = guided_bond_squeeze_recovery(workdir, pre_em_gro, guide_csv, recovery_prefix, args)
        return out_gro, {"kind": "guided_bond_squeeze", "guide": guide_csv, "summary": summary}
    return None, None


def choose_soft_guided_recovery(
    workdir: Path,
    qc_prefix: str,
    gro: str,
    qc: dict,
    args: argparse.Namespace,
) -> tuple[str | None, dict | None]:
    if not args.soft_guided_recovery:
        return None, None
    detect = qc.get("detect", {})
    bond = qc.get("bond", {})
    piercing_count = int(detect.get("piercing_count", 0))
    bond_fail_count = int(bond.get("fail_count", 0))
    recovery_prefix = f"{qc_prefix}_soft_recovery"
    if (
        0 < piercing_count <= args.soft_guided_piercing_threshold
        and 0 < bond_fail_count <= args.soft_guided_bond_threshold
    ):
        guide_csv = f"{qc_prefix}_bond_param_qc.csv"
        squeezed_gro, squeeze_summary = guided_bond_squeeze_recovery(
            workdir,
            gro,
            guide_csv,
            recovery_prefix,
            args,
        )
        squeezed_qc = final_qc(workdir, squeezed_gro, f"{recovery_prefix}_squeeze_qc", args.jobs)
        if is_clean(squeezed_qc):
            return squeezed_gro, {
                "kind": "soft_guided_bond_squeeze",
                "guide": guide_csv,
                "summary": squeeze_summary,
                "post_qc": squeezed_qc,
            }
        squeezed_piercing = int(squeezed_qc.get("detect", {}).get("piercing_count", 0))
        if 0 < squeezed_piercing <= args.soft_guided_piercing_threshold:
            guide_tsv = squeezed_qc.get("detect", {}).get("report", f"{recovery_prefix}_squeeze_qc_detect_all.tsv")
            anchor_gro, anchor_summary = ring_anchor_outside_recovery(
                workdir,
                squeezed_gro,
                guide_tsv,
                recovery_prefix,
                args,
            )
            recovered_gro, post_anchor = post_anchor_bond_recovery(
                workdir,
                anchor_gro,
                recovery_prefix,
                args,
            )
            return recovered_gro, {
                "kind": "soft_guided_bond_squeeze_then_ring_anchor_outside",
                "bond_guide": guide_csv,
                "piercing_guide": guide_tsv,
                "squeeze_summary": squeeze_summary,
                "squeeze_qc": squeezed_qc,
                "anchor_summary": anchor_summary,
                "post_anchor_bond_recovery": post_anchor,
            }
        return squeezed_gro, {
            "kind": "soft_guided_bond_squeeze",
            "guide": guide_csv,
            "summary": squeeze_summary,
            "post_qc": squeezed_qc,
        }
    if 0 < piercing_count <= args.soft_guided_piercing_threshold:
        guide_tsv = detect.get("report", f"{qc_prefix}_detect_all.tsv")
        anchor_gro, anchor_summary = ring_anchor_outside_recovery(
            workdir,
            gro,
            guide_tsv,
            recovery_prefix,
            args,
        )
        recovered_gro, post_anchor = post_anchor_bond_recovery(
            workdir,
            anchor_gro,
            recovery_prefix,
            args,
        )
        return recovered_gro, {
            "kind": "soft_ring_anchor_outside",
            "piercing_guide": guide_tsv,
            "anchor_summary": anchor_summary,
            "post_anchor_bond_recovery": post_anchor,
        }
    if 0 < bond_fail_count <= args.soft_guided_bond_threshold:
        guide_csv = f"{qc_prefix}_bond_param_qc.csv"
        out_gro, summary = guided_bond_squeeze_recovery(workdir, gro, guide_csv, recovery_prefix, args)
        return out_gro, {"kind": "soft_guided_bond_squeeze", "guide": guide_csv, "summary": summary}
    return None, None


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

        soft_gro, soft_summary = intermol_soft(sample_dir, soft_start, f"{round_prefix}_soft", args)
        soft_qc = final_qc(sample_dir, soft_gro, f"{round_prefix}_soft_qc", args.jobs)
        soft_guided_gro = None
        soft_guided_action = None
        if not is_clean(soft_qc):
            soft_guided_gro, soft_guided_action = choose_soft_guided_recovery(
                sample_dir,
                f"{round_prefix}_soft_qc",
                soft_gro,
                soft_qc,
                args,
            )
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
                "soft_guided_recovery_start_gro": soft_guided_gro,
                "soft_guided_recovery": soft_guided_action,
            }
        )
        if soft_guided_gro is not None:
            current = soft_guided_gro
            pre_em_gro = soft_guided_gro
            pre_em_qc = final_qc(sample_dir, current, f"{round_prefix}_soft_recovery_restart_qc", args.jobs)
        else:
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


def force_converged(em_summary: dict, args: argparse.Namespace) -> bool:
    return (
        bool(em_summary.get("lbfgs_ok"))
        and em_summary.get("maximum_force") is not None
        and float(em_summary["maximum_force"]) < args.final_fmax
    )


def recovery_qc_from_action(
    workdir: Path,
    recovery_gro: str,
    recovery_action: dict | None,
    prefix: str,
    jobs: int,
) -> dict:
    if recovery_action:
        post_qc = recovery_action.get("post_qc")
        if isinstance(post_qc, dict):
            return post_qc
        squeeze_qc = recovery_action.get("squeeze_qc")
        if isinstance(squeeze_qc, dict) and is_clean(squeeze_qc):
            return squeeze_qc
    return final_qc(workdir, recovery_gro, prefix, jobs)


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
    accepted_gro = ""
    accepted_qc: dict | None = None
    acceptance_kind = ""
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
        em_gro, em_summary = run_lbfgs(sample_dir, pre_em_gro, em_prefix, args.ntomp, allow_fail=True)
        final = final_qc(sample_dir, em_gro, f"{em_prefix}_qc", args.jobs) if (sample_dir / em_gro).exists() else None
        accepted = em_is_accepted(em_summary, final, args)
        if accepted:
            accepted_gro = em_gro
            accepted_qc = final
            acceptance_kind = "ordinary_final_em"
        recovery_start_gro = None
        recovery_action = None
        if not accepted and final is not None:
            recovery_start_gro, recovery_action = choose_guided_recovery(
                sample_dir,
                em_prefix,
                pre_em_gro,
                pre_em_qc,
                final,
                args,
            )
            if (
                args.accept_post_em_guided_recovery
                and recovery_start_gro is not None
                and force_converged(em_summary, args)
            ):
                recovery_qc = recovery_qc_from_action(
                    sample_dir,
                    recovery_start_gro,
                    recovery_action,
                    f"{em_prefix}_post_em_recovery_qc",
                    args.jobs,
                )
                if is_clean(recovery_qc):
                    accepted = True
                    accepted_gro = recovery_start_gro
                    accepted_qc = recovery_qc
                    kind = recovery_action.get("kind", "guided_recovery") if recovery_action else "guided_recovery"
                    acceptance_kind = f"post_em_guided_recovered_geometry:{kind}"
        em_attempts.append(
            {
                "em_try": em_try,
                "stage_prefix": stage_prefix,
                "pre_em_gro": pre_em_gro,
                "pre_em_qc": pre_em_qc,
                "final_em_gro": em_gro,
                "final_em": em_summary,
                "final_qc": final,
                "guided_recovery_start_gro": recovery_start_gro,
                "guided_recovery": recovery_action,
                "accepted_gro": accepted_gro,
                "accepted_qc": accepted_qc,
                "acceptance_kind": acceptance_kind,
                "accepted": accepted,
            }
        )
        if accepted or final is None:
            break
        current = recovery_start_gro or em_gro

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
        "accepted_gro": accepted_gro,
        "accepted_qc": accepted_qc,
        "acceptance_kind": acceptance_kind,
        "accepted": accepted,
        "total_push_events": total_push_events,
        "elapsed_s": time.time() - start_time,
    }
    (sample_dir / f"{args.prefix}_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    pre_bond_fail, pre_piercing = clean_counts(pre_em_qc)
    final_bond_fail, final_piercing = clean_counts(final)
    accepted_bond_fail, accepted_piercing = clean_counts(accepted_qc)
    return {
        "sample": sample,
        "accepted": accepted,
        "acceptance_kind": acceptance_kind,
        "start_gro": summary["start_gro"],
        "pre_em_gro": pre_em_gro,
        "pre_em_bond_fail": pre_bond_fail,
        "pre_em_piercing": pre_piercing,
        "final_em_gro": em_gro,
        "fmax": em_summary.get("maximum_force"),
        "lbfgs_ok": em_summary.get("lbfgs_ok"),
        "final_em_missing_params": "" if final is None else final["bond"].get("missing_param_count"),
        "final_em_bond_fail_count": final_bond_fail,
        "final_em_piercing_count": final_piercing,
        "accepted_gro": accepted_gro,
        "missing_params": "" if final is None else final["bond"].get("missing_param_count"),
        "bond_fail_count": accepted_bond_fail if accepted_qc is not None else final_bond_fail,
        "bond_warn_count": "" if accepted_qc is None else accepted_qc["bond"].get("warn_count"),
        "max_abs_delta_a": "" if accepted_qc is None else accepted_qc["bond"].get("max_abs_delta_a"),
        "piercing_count": accepted_piercing if accepted_qc is not None else final_piercing,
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
    accepted_qc = summary.get("accepted_qc") or final
    final_em = summary.get("final_em", {})
    initial_qc = summary.get("initial_qc", {})
    initial_bond = initial_qc.get("bond", {})
    initial_detect = initial_qc.get("detect", {})
    em_attempts = summary.get("em_attempts", [])
    attempts = summary.get("attempts", [])
    accepted_bond_fail, accepted_piercing = clean_counts(accepted_qc)
    return {
        "sample": summary.get("sample", summary_path.parent.name),
        "accepted": bool(summary.get("accepted", False)),
        "acceptance_kind": summary.get("acceptance_kind", ""),
        "start_gro": summary.get("start_gro", ""),
        "pre_em_gro": summary.get("pre_em_gro", ""),
        "pre_em_bond_fail": pre_bond_fail,
        "pre_em_piercing": pre_piercing,
        "final_em_gro": summary.get("final_em_gro", ""),
        "fmax": final_em.get("maximum_force"),
        "lbfgs_ok": final_em.get("lbfgs_ok"),
        "final_em_missing_params": "" if final is None else final["bond"].get("missing_param_count"),
        "final_em_bond_fail_count": final_bond_fail,
        "final_em_piercing_count": final_piercing,
        "accepted_gro": summary.get("accepted_gro", ""),
        "missing_params": "" if final is None else final["bond"].get("missing_param_count"),
        "bond_fail_count": accepted_bond_fail,
        "bond_warn_count": "" if accepted_qc is None else accepted_qc["bond"].get("warn_count"),
        "max_abs_delta_a": "" if accepted_qc is None else accepted_qc["bond"].get("max_abs_delta_a"),
        "piercing_count": accepted_piercing,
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
    parser.add_argument("--prefix", default="pushring_intermol_soft")
    parser.add_argument("--summary", default="pushring_intermol_soft_summary.csv")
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
    parser.add_argument("--z-margin-a", type=float, default=1.5)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--ntomp", type=int, default=8)
    parser.add_argument("--lammps-command", default=None)
    parser.add_argument("--mpiexec-command", default="mpiexec")
    parser.add_argument("--lammps-np", type=int, default=1)
    parser.add_argument(
        "--lammps-profile",
        choices=("nve_limit", "production_20260702", "bulk3d_soft_npt"),
        default="nve_limit",
    )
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
    parser.add_argument("--final-guided-recovery", action="store_true")
    parser.add_argument(
        "--accept-post-em-guided-recovery",
        action="store_true",
        help=(
            "If final EM force-converges but recreates a local QC defect, accept a "
            "QC-clean guided recovery from the pre-EM clean structure as a distinct "
            "post_em_guided_recovered_geometry endpoint."
        ),
    )
    parser.add_argument("--guided-piercing-move-mode", choices=("ring-atoms", "same-residue"), default="same-residue")
    parser.add_argument("--guided-piercing-clearance-a", type=float, default=2.0)
    parser.add_argument("--guided-piercing-max-step-a", type=float, default=4.0)
    parser.add_argument("--guided-piercing-max-events", type=int, default=20)
    parser.add_argument("--guided-bond-min-delta-a", type=float, default=0.25)
    parser.add_argument("--guided-bond-target-extra-a", type=float, default=0.03)
    parser.add_argument("--guided-bond-max-step-a", type=float, default=0.20)
    parser.add_argument("--guided-bond-cycles", type=int, default=4)
    parser.add_argument("--guided-bond-max-bonds", type=int, default=20)
    parser.add_argument("--guided-bond-shared-center-only", action="store_true")
    parser.add_argument("--soft-guided-recovery", action="store_true")
    parser.add_argument("--soft-guided-piercing-threshold", type=int, default=15)
    parser.add_argument("--soft-guided-bond-threshold", type=int, default=3)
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
        "acceptance_kind",
        "start_gro",
        "pre_em_gro",
        "pre_em_bond_fail",
        "pre_em_piercing",
        "final_em_gro",
        "fmax",
        "lbfgs_ok",
        "final_em_missing_params",
        "final_em_bond_fail_count",
        "final_em_piercing_count",
        "accepted_gro",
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
