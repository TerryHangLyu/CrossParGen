from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from crosspargen.audit import write_json
from crosspargen.dry2d_integrated import run_counterion_final_validation

from run_staged_batch import selector_view


def read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--batch-dir", type=Path, required=True)
    parser.add_argument("--system", default="181")
    parser.add_argument("--counterions", type=int, required=True)
    parser.add_argument("--gmx", required=True)
    parser.add_argument("--jobs", type=int, default=8)
    args = parser.parse_args()

    batch_dir = args.batch_dir.resolve()
    result_path = batch_dir / "batch_result.json"
    result = read_json(result_path)
    cleanup = result["cleanup"]
    validation = run_counterion_final_validation(
        batch_dir / "package",
        result["topology"],
        system=args.system,
        count=args.counterions,
        gmx_executable=args.gmx,
        jobs=args.jobs,
        ntomp=args.jobs,
        pbc_dimensions="xy",
        source_gro_override=Path(cleanup["final_structure"]),
        source_topology_override=Path(cleanup["final_topology"]),
    )
    write_json(batch_dir / "counterion_final_validation_retry.json", validation)
    result["counterion_final_validation"] = validation
    if validation.get("accepted"):
        final_structure = Path(validation["final_gro"]).resolve()
        next_source = batch_dir / "next_selector_source.gro"
        result["selector_view"] = selector_view(final_structure, next_source)
        result["final_structure"] = str(final_structure)
        result["final_topology"] = str(Path(cleanup["final_topology"]).resolve())
        result["next_selector_source"] = str(next_source)
        result["accepted"] = True
        result["error"] = None
    write_json(result_path, result)
    print(
        f"accepted={validation.get('accepted')} "
        f"audit={batch_dir / 'counterion_final_validation_retry.json'}"
    )
    return 0 if validation.get("accepted") else 2


if __name__ == "__main__":
    raise SystemExit(main())
