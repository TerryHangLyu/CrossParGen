from __future__ import annotations

import argparse
from pathlib import Path

from crosspargen.audit import utc_timestamp, write_json
from crosspargen.copolymer_cleanup import _fixed_z_em_mdp
from crosspargen.fixed_z_box import audit_gro_wall_clearance
from crosspargen.pe_aromatic_cleanup import _qc, _run_lbfgs, _run_steep
from crosspargen.topology import audit_network_connectivity


def _geometry_accepted(qc: dict[str, object]) -> bool:
    return bool(
        int(qc["bond"].get("missing_param_count", -1)) == 0
        and int(qc["bond"].get("fail_count", -1)) == 0
        and int(qc["angle"].get("missing_params", -1)) == 0
        and int(qc["angle"].get("fail_count", -1)) == 0
        and int(qc["detect"].get("piercing_count", -1)) == 0
        and int(qc["planarity"].get("failure_count", -1)) == 0
    )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--input-gro", default="cleanup_pre_em_box_restored.gro")
    parser.add_argument("--gmx", required=True)
    parser.add_argument("--box-height-nm", type=float, required=True)
    parser.add_argument("--jobs", type=int, default=8)
    args = parser.parse_args()

    workdir = args.workdir.resolve()
    prefix = "topology_only_cpu_lbfgs"
    output_gro, em = _run_lbfgs(
        workdir,
        args.input_gro,
        prefix,
        args.gmx,
        args.jobs,
        False,
        mdp_text=_fixed_z_em_mdp(integrator="l-bfgs"),
    )
    qc = _qc(workdir, output_gro, f"{prefix}_qc", args.jobs) if (workdir / output_gro).is_file() else None
    fallback = None
    accepted = bool(em.get("lbfgs_ok")) and qc is not None and _geometry_accepted(qc)
    if not accepted and (qc is None or int(em.get("mdrun_returncode") or 0) != 0):
        output_gro, fallback_em = _run_steep(
            workdir,
            args.input_gro,
            f"{prefix}_steep_fallback",
            args.gmx,
            args.jobs,
            False,
            mdp_text=_fixed_z_em_mdp(integrator="steep"),
        )
        fallback_qc = (
            _qc(workdir, output_gro, f"{prefix}_steep_fallback_qc", args.jobs)
            if (workdir / output_gro).is_file()
            else None
        )
        fallback = {"em": fallback_em, "qc": fallback_qc}
        em = fallback_em
        qc = fallback_qc
        accepted = bool(em.get("steep_ok")) and qc is not None and _geometry_accepted(qc)

    wall = (
        audit_gro_wall_clearance(
            workdir / output_gro,
            target_height_nm=args.box_height_nm,
        )
        if (workdir / output_gro).is_file()
        else {"accepted": False, "reason": "missing_em_output"}
    )
    connectivity = (
        audit_network_connectivity(
            workdir / "topol.top",
            workdir / output_gro,
            excluded_resnames=("CL",),
            crosslinker_resname="XLK",
            expected_crosslinker_external_bonds=2,
            expected_component_count=1,
        )
        if (workdir / output_gro).is_file()
        else {"accepted": False, "reason": "missing_em_output"}
    )
    accepted = bool(accepted and wall.get("accepted") and connectivity.get("accepted"))
    result = {
        "created_at": utc_timestamp(),
        "phase": "topology_only_original_forcefield_cpu_em_probe",
        "accepted": accepted,
        "input_gro": str(workdir / args.input_gro),
        "output_gro": str(workdir / output_gro),
        "em": em,
        "qc": qc,
        "steep_fallback": fallback,
        "wall_clearance": wall,
        "connectivity": connectivity,
        "gpu_requested": False,
    }
    output = workdir.parent / "topology_only_cpu_em_probe.json"
    write_json(output, result)
    print(f"accepted={accepted} output={output_gro} audit={output}")
    return 0 if accepted else 2


if __name__ == "__main__":
    raise SystemExit(main())
