from __future__ import annotations

import argparse
import traceback
from pathlib import Path

from crosspargen.audit import utc_timestamp, write_json
from crosspargen.membrane_builder import (
    build_all_atom_membrane,
    resolve_membrane_plan,
)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--package-dir", type=Path, required=True)
    parser.add_argument(
        "--allow-extreme-precleanup-bonds",
        action="store_true",
        help=(
            "Experimental only: disable the 4 A raw-build bond guard so the "
            "downstream soft-potential repair can be tested."
        ),
    )
    args = parser.parse_args()
    package_dir = args.package_dir.resolve()
    try:
        plan = resolve_membrane_plan(
            package_dir,
            chains=10,
            cus_per_chain=150,
            crosslinks=120,
            candidate_index=0,
            geometry_mode="dry_2d_membrane",
            selector_distance_policy="topology_only_experimental",
        )
        raw = build_all_atom_membrane(
            package_dir,
            chains=10,
            cus_per_chain=150,
            crosslinks=120,
            candidate_index=0,
            geometry_mode="dry_2d_membrane",
            selector_distance_policy="topology_only_experimental",
            selector_plan=plan,
            experimental_crosslinker_internal_bond_hard_limit_A=(
                None if args.allow_extreme_precleanup_bonds else 4.0
            ),
        )
        result = {
            "created_at": utc_timestamp(),
            "accepted": bool(raw.get("success")),
            "selector_accepted": bool(plan.get("accepted_as_selector_plan")),
            "raw_build": raw,
        }
    except Exception as exc:
        result = {
            "created_at": utc_timestamp(),
            "accepted": False,
            "exception_type": type(exc).__name__,
            "error": str(exc),
            "traceback": traceback.format_exc(),
        }
    output = package_dir.parent / "topology_only_all_atom_probe.json"
    write_json(output, result)
    print(
        f"accepted={result['accepted']} error={result.get('error')} audit={output}"
    )
    return 0 if result["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
