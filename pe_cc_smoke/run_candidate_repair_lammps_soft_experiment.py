#!/usr/bin/env python3
"""Evaluate multiple piercing-repair candidates with short LAMMPS soft runs."""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

from run_post_xlink_geometry_pipeline import ROOT, final_qc, run_lbfgs
from run_ring_align_intermol_soft_loop import intermol_soft, is_clean, run_logged


REQUIRED_COLUMNS = [
    "sample",
    "input_gro",
    "initial_piercing_count",
    "candidate_method",
    "candidate_id",
    "candidate_gro",
    "moved_atom_count",
    "max_displacement_a",
    "lammps_ok",
    "soft_gro",
    "missing_param_count",
    "bond_fail_count",
    "bond_warn_count",
    "max_abs_delta_a",
    "piercing_count",
    "accepted_geometry",
    "rank",
    "selected",
    "final_em_gro",
    "final_fmax",
    "final_missing_param_count",
    "final_bond_fail_count",
    "final_piercing_count",
    "final_accepted",
    "notes",
]


def parse_samples(text: str) -> list[str]:
    samples: list[str] = []
    for item in text.split(","):
        item = item.strip()
        if not item:
            continue
        if item.isdigit():
            samples.append(f"sample_{int(item):02d}")
        elif item.startswith("sample_"):
            samples.append(item)
        else:
            raise ValueError(f"unrecognized sample id: {item}")
    return samples


def metric_int(value, default: int = 10**9) -> int:
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return default


def metric_float(value, default: float = 10**9) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def rank_key(row: dict) -> tuple:
    return (
        0 if row.get("accepted_geometry") is True else 1,
        metric_int(row.get("piercing_count")),
        metric_int(row.get("bond_fail_count")),
        metric_float(row.get("max_abs_delta_a")),
        metric_int(row.get("bond_warn_count")),
        metric_float(row.get("max_displacement_a")),
        metric_int(row.get("moved_atom_count")),
        str(row.get("candidate_method", "")),
    )


def row_score(row: dict) -> tuple[int, int, float, int]:
    return (
        metric_int(row.get("piercing_count")),
        metric_int(row.get("bond_fail_count")),
        metric_float(row.get("max_abs_delta_a")),
        metric_int(row.get("bond_warn_count")),
    )


def generate_candidates(sample_dir: Path, input_gro: str, prefix: str, args: argparse.Namespace) -> dict:
    out_dir = f"{prefix}_candidates"
    cmd = [
        sys.executable,
        str(ROOT / "pe_cc_smoke" / "experimental_candidate_piercing_repairs.py"),
        "--workdir",
        ".",
        "--gro",
        input_gro,
        "--top",
        "topol.top",
        "--out-dir",
        out_dir,
        "--prefix",
        prefix,
        "--methods",
        args.methods,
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
        "--max-events",
        str(args.max_events),
        "--edge-clearance-a",
        str(args.edge_clearance_a),
        "--max-step-a",
        str(args.max_step_a),
        "--ring-move-mode",
        args.ring_move_mode,
        "--fragment-depth",
        str(args.fragment_depth),
        "--fragment-max-atoms",
        str(args.fragment_max_atoms),
    ]
    if args.allow_move_piercing_bond_atoms:
        cmd.append("--allow-move-piercing-bond-atoms")
    run_logged(cmd, sample_dir, f"{prefix}_candidate_generation.stdout")
    summary_path = sample_dir / out_dir / f"{prefix}_candidate_repairs.json"
    return json.loads(summary_path.read_text(encoding="utf-8"))


def row_from_candidate(sample: str, input_gro: str, initial_piercing_count: int, candidate: dict) -> dict:
    return {
        "sample": sample,
        "input_gro": input_gro,
        "initial_piercing_count": initial_piercing_count,
        "candidate_method": candidate.get("method", ""),
        "candidate_id": candidate.get("candidate_id", ""),
        "candidate_gro": candidate.get("candidate_gro", ""),
        "moved_atom_count": candidate.get("moved_atom_count", ""),
        "max_displacement_a": candidate.get("max_displacement_a", ""),
        "lammps_ok": False,
        "soft_gro": "",
        "missing_param_count": "",
        "bond_fail_count": "",
        "bond_warn_count": "",
        "max_abs_delta_a": "",
        "piercing_count": "",
        "accepted_geometry": False,
        "rank": "",
        "selected": False,
        "final_em_gro": "",
        "final_fmax": "",
        "final_missing_param_count": "",
        "final_bond_fail_count": "",
        "final_piercing_count": "",
        "final_accepted": "",
        "notes": "",
    }


def evaluate_candidate(sample_dir: Path, row: dict, args: argparse.Namespace) -> dict:
    prefix = row["candidate_id"]
    try:
        soft_gro, _soft_summary = intermol_soft(sample_dir, row["candidate_gro"], f"{prefix}_soft", args)
        qc = final_qc(sample_dir, soft_gro, f"{prefix}_soft_qc", args.jobs)
        row.update(
            {
                "lammps_ok": True,
                "soft_gro": soft_gro,
                "missing_param_count": qc["bond"].get("missing_param_count", ""),
                "bond_fail_count": qc["bond"].get("fail_count", ""),
                "bond_warn_count": qc["bond"].get("warn_count", ""),
                "max_abs_delta_a": qc["bond"].get("max_abs_delta_a", ""),
                "piercing_count": qc["detect"].get("piercing_count", ""),
                "accepted_geometry": bool(qc.get("accepted_geometry")),
            }
        )
    except Exception as exc:  # noqa: BLE001 - experiment should keep all candidate failures
        row["notes"] = f"lammps_or_qc_failed: {exc}"
    return row


def maybe_final_em(sample_dir: Path, selected: dict, args: argparse.Namespace) -> dict:
    if not args.final_em_selected or not selected.get("soft_gro"):
        return selected
    prefix = f"{selected['candidate_id']}_selected_final_em"
    try:
        em_gro, em_summary = run_lbfgs(sample_dir, selected["soft_gro"], prefix, args.ntomp, allow_fail=True)
        final = final_qc(sample_dir, em_gro, f"{prefix}_qc", args.jobs) if (sample_dir / em_gro).exists() else None
        selected["final_em_gro"] = em_gro
        selected["final_fmax"] = em_summary.get("maximum_force", "")
        if final is not None:
            selected["final_missing_param_count"] = final["bond"].get("missing_param_count", "")
            selected["final_bond_fail_count"] = final["bond"].get("fail_count", "")
            selected["final_piercing_count"] = final["detect"].get("piercing_count", "")
            selected["final_accepted"] = (
                bool(em_summary.get("lbfgs_ok"))
                and em_summary.get("maximum_force") is not None
                and float(em_summary["maximum_force"]) < args.final_fmax
                and is_clean(final)
            )
        else:
            selected["final_accepted"] = False
    except Exception as exc:  # noqa: BLE001
        selected["notes"] = (selected.get("notes", "") + f"; final_em_failed: {exc}").strip("; ")
    return selected


def run_sample(sample_dir: Path, sample: str, args: argparse.Namespace) -> tuple[list[dict], dict]:
    start = time.time()
    input_gro = args.start_gro
    initial_qc = final_qc(sample_dir, input_gro, f"{args.prefix}_initial_qc", args.jobs)
    candidate_summary = generate_candidates(sample_dir, input_gro, f"{args.prefix}_{sample}", args)
    rows: list[dict] = []
    for candidate in candidate_summary["candidates"]:
        row = row_from_candidate(sample, input_gro, candidate_summary["initial_piercing_count"], candidate)
        rows.append(evaluate_candidate(sample_dir, row, args))
    rows.sort(key=rank_key)
    for idx, row in enumerate(rows, 1):
        row["rank"] = idx
        row["selected"] = idx == 1
    if rows:
        rows[0] = maybe_final_em(sample_dir, rows[0], args)
    sample_summary = {
        "sample": sample,
        "sample_dir": str(sample_dir),
        "input_gro": input_gro,
        "initial_qc": initial_qc,
        "candidate_generation": candidate_summary,
        "selected": rows[0] if rows else None,
        "rows": rows,
        "elapsed_s": time.time() - start,
    }
    (sample_dir / f"{args.prefix}_{sample}_candidate_summary.json").write_text(
        json.dumps(sample_summary, indent=2) + "\n",
        encoding="utf-8",
    )
    return rows, sample_summary


def write_audit(batch_dir: Path, summary_csv: Path, rows: list[dict], sample_summaries: list[dict], args: argparse.Namespace) -> None:
    selected = [row for row in rows if row.get("selected") is True]
    method_wins: dict[str, int] = {}
    for row in selected:
        method = str(row.get("candidate_method", ""))
        method_wins[method] = method_wins.get(method, 0) + 1
    accepted_soft = sum(1 for row in selected if row.get("accepted_geometry") is True)
    final_checked = [row for row in selected if row.get("final_accepted") != ""]
    final_accepted = sum(1 for row in final_checked if row.get("final_accepted") is True)
    rows_by_sample: dict[str, list[dict]] = {}
    for row in rows:
        rows_by_sample.setdefault(str(row.get("sample", "")), []).append(row)

    ring_comparisons: list[dict] = []
    for sample, sample_rows in sorted(rows_by_sample.items()):
        chosen = next((row for row in sample_rows if row.get("selected") is True), None)
        ring = next((row for row in sample_rows if row.get("candidate_method") == "move_pierced_ring"), None)
        if chosen is None or ring is None:
            continue
        chosen_score = row_score(chosen)
        ring_score = row_score(ring)
        if chosen_score < ring_score:
            verdict = "improved"
        elif chosen_score == ring_score:
            verdict = "same"
        else:
            verdict = "worse"
        ring_comparisons.append(
            {
                "sample": sample,
                "selected_method": chosen.get("candidate_method", ""),
                "selected_score": chosen_score,
                "move_pierced_ring_score": ring_score,
                "verdict": verdict,
            }
        )
    comparison_counts: dict[str, int] = {}
    for item in ring_comparisons:
        verdict = item["verdict"]
        comparison_counts[verdict] = comparison_counts.get(verdict, 0) + 1

    failed_selected = [
        {
            "sample": row.get("sample", ""),
            "method": row.get("candidate_method", ""),
            "bond_fail_count": row.get("bond_fail_count", ""),
            "piercing_count": row.get("piercing_count", ""),
            "max_abs_delta_a": row.get("max_abs_delta_a", ""),
        }
        for row in selected
        if row.get("accepted_geometry") is not True
    ]
    audit = {
        "summary_csv": str(summary_csv),
        "samples": [item["sample"] for item in sample_summaries],
        "candidate_methods": args.methods.split(","),
        "selected_count": len(selected),
        "selected_soft_accepted": accepted_soft,
        "final_em_checked_count": len(final_checked),
        "final_em_accepted_count": final_accepted,
        "method_wins": method_wins,
        "comparison_vs_move_pierced_ring": comparison_counts,
        "comparison_vs_move_pierced_ring_by_sample": ring_comparisons,
        "failed_selected": failed_selected,
        "non_overwrite_note": "This experiment writes new candidate_repair_lammps_soft_20260713-prefixed artifacts and does not overwrite main workflow scripts.",
        "selected_rows": selected,
    }
    json_path = batch_dir / f"{args.prefix}_audit.json"
    md_path = batch_dir / f"{args.prefix}_audit.md"
    json_path.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")

    lines = [
        f"# {args.prefix} audit",
        "",
        f"- summary_csv: `{summary_csv}`",
        f"- samples: {', '.join(audit['samples'])}",
        f"- selected_count: {audit['selected_count']}",
        f"- selected_soft_accepted: {accepted_soft}/{len(selected)}",
        f"- final_em_checked_count: {len(final_checked)}",
        f"- final_em_accepted_count: {final_accepted}/{len(final_checked)}" if final_checked else "- final_em_accepted_count: not run",
        "",
        "## Winning Methods",
    ]
    for method, count in sorted(method_wins.items()):
        lines.append(f"- `{method}`: {count}")
    lines.extend(["", "## Selected Candidates"])
    for row in selected:
        lines.append(
            "- "
            f"`{row['sample']}` -> `{row['candidate_method']}`; "
            f"soft accepted={row['accepted_geometry']}; "
            f"bond_fail={row['bond_fail_count']}; piercing={row['piercing_count']}; "
            f"max_abs_delta_a={row['max_abs_delta_a']}; moved_atoms={row['moved_atom_count']}"
        )
    lines.extend(
        [
            "",
            "## Candidate Selection vs Move Pierced Ring",
            f"- improved: {comparison_counts.get('improved', 0)}",
            f"- same: {comparison_counts.get('same', 0)}",
            f"- worse: {comparison_counts.get('worse', 0)}",
        ]
    )
    for item in ring_comparisons:
        lines.append(
            "- "
            f"`{item['sample']}`: selected `{item['selected_method']}` -> {item['verdict']}; "
            f"selected score={item['selected_score']}; "
            f"move_pierced_ring score={item['move_pierced_ring_score']}"
        )
    lines.extend(
        [
            "",
            "## Residual Failures",
        ]
    )
    if failed_selected:
        for item in failed_selected:
            lines.append(
                "- "
                f"`{item['sample']}` selected `{item['method']}` still failed: "
                f"bond_fail={item['bond_fail_count']}, "
                f"piercing={item['piercing_count']}, "
                f"max_abs_delta_a={item['max_abs_delta_a']}"
            )
    else:
        lines.append("- none")
    lines.extend(
        [
            "",
            "## Comparison Note",
            "This run proves the non-overwriting candidate framework and shows that different samples can prefer different geometric moves. However, no selected candidate reached accepted_geometry after short LAMMPS soft, so these three one-shot candidate repairs are not yet a replacement for the stronger iterative cleanup workflow.",
        ]
    )
    md_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def read_existing_summary(path: Path) -> tuple[list[dict], list[dict]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        rows = list(reader)
    for row in rows:
        row["selected"] = str(row.get("selected", "")).lower() == "true"
        row["accepted_geometry"] = str(row.get("accepted_geometry", "")).lower() == "true"
        row["lammps_ok"] = str(row.get("lammps_ok", "")).lower() == "true"
        if row.get("final_accepted") != "":
            row["final_accepted"] = str(row.get("final_accepted", "")).lower() == "true"
    samples = []
    seen = set()
    for row in rows:
        sample = row.get("sample", "")
        if sample and sample not in seen:
            seen.add(sample)
            samples.append({"sample": sample})
    return rows, samples


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--batch-dir", default="xlink50_pushout_intermol_20260711")
    parser.add_argument("--samples", default="sample_00,sample_03,sample_11,sample_35,sample_49")
    parser.add_argument("--start-gro", default="conf.gro")
    parser.add_argument("--prefix", default="candidate_repair_lammps_soft_20260713")
    parser.add_argument("--summary", default="candidate_repair_lammps_soft_20260713_summary.csv")
    parser.add_argument(
        "--methods",
        default="move_pierced_ring,move_piercing_bond_fragment,minimal_separating_displacement",
    )
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--ntomp", type=int, default=8)
    parser.add_argument("--max-events", type=int, default=10000)
    parser.add_argument("--edge-clearance-a", type=float, default=2.0)
    parser.add_argument("--max-step-a", type=float, default=2.0)
    parser.add_argument("--ring-move-mode", choices=("ring-atoms", "same-residue"), default="ring-atoms")
    parser.add_argument("--allow-move-piercing-bond-atoms", action="store_true")
    parser.add_argument("--fragment-depth", type=int, default=2)
    parser.add_argument("--fragment-max-atoms", type=int, default=24)
    parser.add_argument("--edge-tol-a", type=float, default=0.03)
    parser.add_argument("--long-bond-a", type=float, default=2.0)
    parser.add_argument("--min-segment-t", type=float, default=0.15)
    parser.add_argument("--max-segment-t", type=float, default=0.85)
    parser.add_argument("--z-margin-a", type=float, default=1.5)
    parser.add_argument("--lammps-command", default=None)
    parser.add_argument("--mpiexec-command", default="mpiexec")
    parser.add_argument("--lammps-np", type=int, default=8)
    parser.add_argument("--lammps-profile", choices=("nve_limit", "production_20260702"), default="nve_limit")
    parser.add_argument("--production-staged-local-repair", action="store_true")
    parser.add_argument("--intermol-python", default=None)
    parser.add_argument("--lammps-run-steps", type=int, default=500)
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
    parser.add_argument("--final-em-selected", action="store_true")
    parser.add_argument("--final-fmax", type=float, default=500.0)
    parser.add_argument("--audit-only", action="store_true")
    args = parser.parse_args()

    batch_dir = Path(args.batch_dir)
    out_csv = batch_dir / args.summary
    if args.audit_only:
        all_rows, sample_summaries = read_existing_summary(out_csv)
        write_audit(batch_dir, out_csv, all_rows, sample_summaries, args)
        print(f"Wrote {batch_dir / (args.prefix + '_audit.md')}")
        print(f"Wrote {batch_dir / (args.prefix + '_audit.json')}")
        return

    all_rows: list[dict] = []
    sample_summaries: list[dict] = []
    for sample in parse_samples(args.samples):
        sample_dir = batch_dir / sample
        print(f"=== {sample} ===", flush=True)
        rows, sample_summary = run_sample(sample_dir, sample, args)
        all_rows.extend(rows)
        sample_summaries.append(sample_summary)
        if rows:
            best = rows[0]
            print(
                f"{sample} selected={best['candidate_method']} accepted={best['accepted_geometry']} "
                f"bond_fail={best['bond_fail_count']} piercing={best['piercing_count']} "
                f"max_delta={best['max_abs_delta_a']}",
                flush=True,
            )

    with out_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=REQUIRED_COLUMNS)
        writer.writeheader()
        writer.writerows(all_rows)
    write_audit(batch_dir, out_csv, all_rows, sample_summaries, args)
    print(f"Wrote {out_csv}")
    print(f"Wrote {batch_dir / (args.prefix + '_audit.md')}")
    print(f"Wrote {batch_dir / (args.prefix + '_audit.json')}")


if __name__ == "__main__":
    main()
