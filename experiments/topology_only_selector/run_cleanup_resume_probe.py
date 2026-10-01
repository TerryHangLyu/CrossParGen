from __future__ import annotations

import argparse
from pathlib import Path

from crosspargen.audit import write_json
from crosspargen.copolymer_cleanup import run_copolymer_cleanup


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cleanup-package-dir", type=Path, required=True)
    parser.add_argument("--gmx", required=True)
    parser.add_argument("--lmp", required=True)
    parser.add_argument("--mpiexec", required=True)
    parser.add_argument("--box-height-nm", type=float, required=True)
    parser.add_argument("--jobs", type=int, default=8)
    args = parser.parse_args()

    package_dir = args.cleanup_package_dir.resolve()
    result = run_copolymer_cleanup(
        package_dir,
        gmx_executable=args.gmx,
        jobs=args.jobs,
        ntomp=args.jobs,
        request_gpu=False,
        lammps_command=args.lmp,
        lammps_cpu_command=args.lmp,
        mpiexec_command=args.mpiexec,
        lammps_acceleration="cpu",
        lammps_ranks=args.jobs,
        max_em_attempts=2,
        profile="post_crosslink_product",
        pbc_dimensions="xy",
        target_box_height_nm=args.box_height_nm,
        expected_counterion_count=240,
    )
    output = package_dir / "topology_only_cleanup_resume_probe.json"
    write_json(output, result)
    print(f"accepted={result.get('accepted')} audit={output}")
    return 0 if result.get("accepted") else 2


if __name__ == "__main__":
    raise SystemExit(main())
