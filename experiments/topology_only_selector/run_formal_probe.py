from __future__ import annotations

import argparse
from pathlib import Path

from crosspargen.audit import write_json
from crosspargen.dry2d_integrated import run_formal_post_crosslink_annealing


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--package-dir", type=Path, required=True)
    parser.add_argument("--system", default="181")
    parser.add_argument("--gmx", required=True)
    parser.add_argument("--jobs", type=int, default=8)
    args = parser.parse_args()

    package_dir = args.package_dir.resolve()
    annealing, post_qc = run_formal_post_crosslink_annealing(
        package_dir,
        system=args.system,
        chains=10,
        gmx_executable=args.gmx,
        jobs=args.jobs,
        ntomp=args.jobs,
        request_gpu=True,
        execute=True,
    )
    result = {
        "accepted": bool(annealing.get("accepted") and post_qc.get("accepted")),
        "formal_annealing": annealing,
        "post_annealing_qc": post_qc,
    }
    output = package_dir.parent / "topology_only_formal_annealing_probe.json"
    write_json(output, result)
    print(f"accepted={result['accepted']} audit={output}")
    return 0 if result["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
