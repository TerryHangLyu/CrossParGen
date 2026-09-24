#!/usr/bin/env python3
"""Promote an existing endpoint that remains stable after ordinary EM."""
from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path

from run_post_xlink_geometry_pipeline import existing_endpoint_stability_probe


def load_summary(path: Path) -> dict:
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    return {}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", required=True)
    parser.add_argument("--candidate", action="append", default=[])
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--ntomp", type=int, default=8)
    parser.add_argument("--prefix", default="auto_geom_promote_endpoint")
    parser.add_argument("--max-candidates", type=int, default=12)
    parser.add_argument("--summary", default="auto_geom_pipeline_summary.json")
    args = parser.parse_args()

    workdir = Path(args.workdir).resolve()
    summary_path = workdir / args.summary
    summary = load_summary(summary_path)

    result = existing_endpoint_stability_probe(
        workdir,
        preferred=args.candidate,
        jobs=args.jobs,
        ntomp=args.ntomp,
        prefix=args.prefix,
        max_candidates=args.max_candidates,
    )

    best = result.get("best") or {}
    if not result.get("accepted") or not best.get("gro"):
        summary["endpoint_promotion"] = result
        summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        raise SystemExit("no stable endpoint found")

    if summary_path.exists():
        backup = summary_path.with_suffix(summary_path.suffix + ".before_promote")
        shutil.copy2(summary_path, backup)

    bond = best.get("bond", {})
    detect = best.get("detect", {})
    summary.update(
        {
            "accepted": True,
            "final_gro": best["gro"],
            "final_lbfgs": best.get("lbfgs", {}),
            "final_missing_params": bond.get("missing_param_count"),
            "final_bond_fail_count": bond.get("fail_count"),
            "final_bond_warn_count": bond.get("warn_count"),
            "final_max_abs_delta_a": bond.get("max_abs_delta_a"),
            "final_piercing_count": detect.get("piercing_count"),
            "endpoint_promotion": result,
        }
    )
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        "promoted "
        f"{best['gro']} fmax={best.get('lbfgs', {}).get('maximum_force')} "
        f"bond_fail={bond.get('fail_count')} piercing={detect.get('piercing_count')}"
    )


if __name__ == "__main__":
    main()
