from __future__ import annotations

import argparse
import traceback
from pathlib import Path

from crosspargen.audit import read_json, utc_timestamp, write_json
from crosspargen.cleanup_engine import (
    CleanupContract,
    CleanupProfile,
    run_cleanup_profile,
)
from crosspargen.dry2d_integrated import (
    add_chloride_counterions_with_retries,
    run_counterion_final_validation,
    run_cu_state_topology_gate,
    run_pre_relaxation_qc,
)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--package-dir", type=Path, required=True)
    parser.add_argument("--system", default="181")
    parser.add_argument("--box-height-nm", type=float, required=True)
    parser.add_argument("--gmx", required=True)
    parser.add_argument("--lmp", required=True)
    parser.add_argument("--mpiexec", required=True)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--request-gpu", action="store_true")
    args = parser.parse_args()

    package_dir = args.package_dir.resolve()
    result: dict[str, object] = {
        "created_at": utc_timestamp(),
        "phase": "topology_only_extreme_bond_repair_probe",
        "package_dir": str(package_dir),
        "experimental_raw_bond_guard_disabled": True,
    }
    try:
        cleanup_path = (
            package_dir
            / "cleanup_profiles"
            / "post_crosslink_product"
            / "cleanup_profile_audit.json"
        )
        existing_cleanup = read_json(cleanup_path) if cleanup_path.is_file() else {}
        reusable_cleanup = bool(
            existing_cleanup.get("accepted")
            and Path(str(existing_cleanup.get("final_structure", ""))).is_file()
            and Path(str(existing_cleanup.get("final_topology", ""))).is_file()
        )
        if reusable_cleanup:
            topology = read_json(package_dir / "copolymer_topology_audit.json")
            cleanup = existing_cleanup
            result["topology"] = topology
            result["counterions"] = {
                "reused_via_accepted_cleanup_terminal": True
            }
            result["pre_relaxation_qc"] = {
                "reused_via_accepted_cleanup_terminal": True
            }
            result["cleanup_reused"] = True
        else:
            raw = read_json(package_dir / "full_raw_build_audit.json")
            topology = run_cu_state_topology_gate(
                package_dir,
                raw,
                system=args.system,
                gmx_executable=args.gmx,
                pbc_dimensions="xy",
            )
            result["topology"] = topology
            if not topology.get("success"):
                raise RuntimeError("topology_gate_failed")

            counterions = add_chloride_counterions_with_retries(
                package_dir,
                topology,
                system=args.system,
                count=240,
                pbc_dimensions="xy",
            )
            result["counterions"] = counterions
            pre_qc = run_pre_relaxation_qc(
                package_dir,
                topology,
                jobs=args.jobs,
                pbc_dimensions="xy",
            )
            result["pre_relaxation_qc"] = pre_qc

            raw_dir = Path(str(topology["coordinates"])).resolve().parents[1]
            cleanup = run_cleanup_profile(
                package_dir,
                source_gro=raw_dir / "conf.gro",
                source_topology=raw_dir / "topol.top",
                system=args.system,
                contract=CleanupContract(
                    profile=CleanupProfile.POST_CROSSLINK_PRODUCT,
                    expected_component_count=1,
                    crosslinker_resname="XLK",
                    expected_crosslinker_external_bonds=2,
                ),
                gmx_executable=args.gmx,
                jobs=args.jobs,
                ntomp=args.jobs,
                request_gpu=args.request_gpu,
                lammps_command=args.lmp,
                lammps_cpu_command=args.lmp,
                mpiexec_command=args.mpiexec,
                lammps_acceleration="cpu",
                lammps_ranks=args.jobs,
                pbc_dimensions="xy",
                target_box_height_nm=args.box_height_nm,
                expected_counterion_count=240,
            )
        result["cleanup"] = cleanup
        if not cleanup.get("accepted"):
            raise RuntimeError("post_crosslink_cleanup_failed")
        final_validation = run_counterion_final_validation(
            package_dir,
            topology,
            system=args.system,
            count=240,
            gmx_executable=args.gmx,
            jobs=args.jobs,
            ntomp=args.jobs,
            pbc_dimensions="xy",
            source_gro_override=Path(str(cleanup["final_structure"])),
            source_topology_override=Path(str(cleanup["final_topology"])),
        )
        result["counterion_final_validation"] = final_validation
        result["accepted"] = bool(final_validation.get("accepted"))
    except Exception as exc:
        result.update(
            {
                "accepted": False,
                "exception_type": type(exc).__name__,
                "error": str(exc),
                "traceback": traceback.format_exc(),
            }
        )

    output = package_dir.parent / "topology_only_repair_probe.json"
    write_json(output, result)
    print(f"accepted={result['accepted']} error={result.get('error')} audit={output}")
    return 0 if result["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
