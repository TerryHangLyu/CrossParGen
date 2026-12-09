from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import sys
from pathlib import Path

from .chemical_input import write_pe_aromatic_crosslink_input_package, write_pe_chemical_input_package
from .chemistry_stage_gate import write_chemistry_stage_gate
from .copolymer_input import (
    confirm_automatic_resp_caps_after_ligpargen,
    write_copolymer_input_package,
)
from .copolymer_forcefield import generate_copolymer_forcefield
from .copolymer_build import build_copolymer_target
from .copolymer_cleanup import run_copolymer_cleanup
from .copolymer_resp import MODEL_IDS as COPOLYMER_RESP_MODEL_IDS
from .copolymer_resp import run_copolymer_resp
from .copolymer_regression import run_copolymer_regressions
from .copolymer_topology import run_copolymer_topology
from .copolymer_verify import verify_copolymer_goal
from .cu_state_forcefield import write_cu_state_forcefield_draft, write_cu_state_gromacs_package
from .cu_state_bonded_coverage import write_cu_state_bonded_coverage
from .cu_state_resp import (
    reuse_constrained_resp_charges_by_source_atom,
    run_cu_state_resp,
    write_cu_state_resp_equivalence,
)
from .cu_state_typing import write_cu_state_typing_contexts
from .polyconf_dry_builder import (
    materialize_uncrosslinked_chain_source,
    pack_uncrosslinked_chains,
    run_polyconf_topology_probe,
)
from .polymer_architecture import architecture_cu_sequence
from .cli_architecture import prepare_copolymer_architecture_args
from .capabilities import CAPABILITY_SCHEMA_VERSION, capability_matrix
from .cleanup import evaluate_cleanup_file
from .dgeba_deta import (
    run_dgeba_deta_resp,
    run_dgeba_deta_full_epoxide_resp,
    run_dgeba_deta_stage2_resp,
    write_dgeba_deta_stage3_blocker_audit,
    write_dgeba_deta_full_epoxide_overlay_package,
    write_dgeba_deta_input_package,
    write_dgeba_deta_local_topology,
    write_dgeba_deta_stage2_package,
    write_dgeba_deta_stage2_topology,
)
from .dry2d_integrated import (
    DEFAULT_RUN_ROOT,
    audit_existing_bulk3d_run,
    run_generic_candidate_set as run_generic_dry2d_candidate_set,
    run_one_system as run_one_dry2d_system,
    run_systems as run_dry2d_integrated_systems,
)
from .doctor import PROFILE_REQUIREMENTS, write_doctor_report
from .external_tools import resolve_md_runtime
from .gromacs_bootstrap import run_gromacs_bootstrap
from .slurm_bundle import create_slurm_bundle
from .lammps_acceleration import ACCELERATION_MODES
from .ligpargen_provisional import generate_ligpargen_provisional_parameters
from .ligpargen_full import (
    apply_resp_charges_to_ligpargen_full_package,
    generate_ligpargen_full_package,
)
from .evidence import audit_reference_evidence
from .environment_audit import write_environment_audit
from .pe_aromatic_build import build_target_structure
from .pe_aromatic_cleanup import run_pe_aromatic_cleanup
from .pe_aromatic_forcefield import generate_pe_aromatic_forcefield
from .pe_aromatic_resp import run_pe_aromatic_resp
from .pe_aromatic_topology import run_pe_aromatic_topology
from .pe_aromatic_verify import verify_pe_aromatic_goal
from .references import ReferencePaths, default_project_root
from .regression import audit_native_regressions
from .reproduce import reproduce_20260702, reproduce_ps_dvb
from .run_manifest import create_run_manifest
from .snapshot import create_reference_snapshot
from .system181_membrane import build_system181_all_atom_membrane, write_system181_membrane_plan
from .topology import endpoints_from_mapping_json, endpoints_from_pairs, write_special_bond_check
from .target_system import TargetSystem, build_target_system, infer_system_label
from .bulk3d_pair_rules import bulk3d_pair_contract
from .v5_balanced_selector import (
    DEFAULT_SELECTOR_DISTANCE_WINDOW_A,
    SelectorFailure,
    validate_selector_distance_window,
)
from .workflows import all_specs, write_blueprints
from .audit import read_json, utc_timestamp, write_json
from .annealing_energy_search import run_annealing_energy_search
from .academic_opls_parameterization import (
    SUPPORTED_ACADEMIC_OPLS_BACKENDS,
    backend_root_name,
)
from .portable_package import (
    export_cpgpkg,
    finalize_parameter_readiness,
    normalize_forcefield_directory,
    resolve_build_package,
    validate_cpgpkg,
)
from .runtime_resources import (
    resolve_build_resource_options,
    validate_build_resources,
)


def cmd_audit_references(args: argparse.Namespace) -> int:
    project_root = Path(args.project_root).resolve() if args.project_root else default_project_root(Path.cwd())
    refs = ReferencePaths(project_root=project_root)
    audit = audit_reference_evidence(refs)
    out = Path(args.out).resolve()
    audit.write(out)
    print(f"wrote {out}")
    print(f"passed={audit.passed}")
    return 0 if audit.passed else 2


def cmd_init_run(args: argparse.Namespace) -> int:
    project_root = Path(args.project_root).resolve() if args.project_root else default_project_root(Path.cwd())
    base = Path(args.runs_dir).resolve()
    run_dir = base / args.name
    manifest = create_run_manifest(run_dir, args.name, project_root)
    print(f"wrote {manifest}")
    return 0


def cmd_write_blueprints(args: argparse.Namespace) -> int:
    out_dir = Path(args.out_dir).resolve()
    paths = write_blueprints(out_dir)
    for path in paths:
        print(f"wrote {path}")
    return 0


def cmd_show_workflows(args: argparse.Namespace) -> int:
    for spec in all_specs():
        print(f"{spec.name}:")
        print(f"  charge_constraints={spec.charge_constraints}")
        for index, stage in enumerate(spec.stages, start=1):
            print(f"  {index}. {stage.name} [{stage.implementation_status}]")
    return 0


def cmd_show_capabilities(args: argparse.Namespace) -> int:
    payload = {
        "schema_version": CAPABILITY_SCHEMA_VERSION,
        "capabilities": capability_matrix(),
    }
    if args.out:
        write_json(Path(args.out).resolve(), payload)
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0


def cmd_snapshot_references(args: argparse.Namespace) -> int:
    project_root = Path(args.project_root).resolve() if args.project_root else default_project_root(Path.cwd())
    audit = create_reference_snapshot(ReferencePaths(project_root=project_root), Path(args.out_dir).resolve())
    print(f"wrote {audit['snapshot_dir']}")
    print(f"passed={audit['passed']}")
    return 0 if audit["passed"] else 2


def cmd_check_specbond(args: argparse.Namespace) -> int:
    if args.mapping_json:
        endpoints = endpoints_from_mapping_json(Path(args.mapping_json))
    else:
        endpoints = endpoints_from_pairs(args.endpoint)
    summary = write_special_bond_check(
        top_path=Path(args.top),
        insertion_csv=Path(args.insertion),
        endpoints=endpoints,
        out_csv=Path(args.out_csv),
        summary_json=Path(args.summary_json),
    )
    print(f"checked={summary['checked']} missing={summary['missing']} out={args.out_csv}")
    return 0 if summary["passed"] else 2


def cmd_evaluate_cleanup(args: argparse.Namespace) -> int:
    audit = evaluate_cleanup_file(Path(args.summary), Path(args.out), fmax_limit=args.fmax_limit)
    print(f"passed={audit['passed']} out={args.out}")
    return 0 if audit["passed"] else 2


def cmd_audit_native_regressions(args: argparse.Namespace) -> int:
    project_root = Path(args.project_root).resolve() if args.project_root else default_project_root(Path.cwd())
    audit = audit_native_regressions(ReferencePaths(project_root=project_root), Path(args.out_dir).resolve())
    print(f"passed={audit['passed']} json={audit['json']} csv={audit['csv']}")
    return 0 if audit["passed"] else 2


def cmd_reproduce(args: argparse.Namespace) -> int:
    project_root = Path(args.project_root).resolve() if args.project_root else default_project_root(Path.cwd())
    refs = ReferencePaths(project_root=project_root)
    out_dir = Path(args.out_dir).resolve()
    if args.workflow == "ps-dvb":
        audit = reproduce_ps_dvb(refs, out_dir, execute_cleanup=args.execute_cleanup, timeout_s=args.timeout_s)
        audit_path = out_dir / "reproduce_ps_dvb_audit.json"
    elif args.workflow == "20260702":
        audit = reproduce_20260702(
            refs,
            out_dir,
            execute_cleanup=args.execute_cleanup,
            timeout_s=args.timeout_s,
            quota_trials=args.quota_trials,
        )
        audit_path = out_dir / "reproduce_20260702_audit.json"
    else:
        raise AssertionError(args.workflow)
    print(f"passed={audit['passed']} audit={audit_path}")
    return 0 if audit["passed"] else 2


def cmd_chem_input(args: argparse.Namespace) -> int:
    summary = write_pe_chemical_input_package(
        Path(args.out_dir).resolve(),
        polymer_name=args.name,
        cru=args.cru,
        crosslink_fragment=args.crosslink_fragment,
        head_cap=args.head_cap,
        tail_cap=args.tail_cap,
        resp_head_cap=args.resp_head_cap,
        resp_tail_cap=args.resp_tail_cap,
        run_foyer=args.run_foyer,
        foyer_python=args.foyer_python or sys.executable,
        foyer_xml=args.foyer_xml,
    )
    print(f"passed={summary['passed']} out_dir={summary['out_dir']}")
    print(f"summary={Path(summary['out_dir']) / 'chemical_input_package_summary.json'}")
    return 0 if summary["passed"] else 2


def cmd_pe_aromatic_input(args: argparse.Namespace) -> int:
    summary = write_pe_aromatic_crosslink_input_package(
        Path(args.out_dir).resolve(),
        polymer_name=args.name,
        normal_repeat_residue=args.normal_repeat_residue,
        branching_residue=args.branching_residue,
        crosslinker=args.crosslinker,
        normal_repeat_residue_charge=args.normal_repeat_residue_charge,
        crosslinker_charge=args.crosslinker_charge,
        starting_cap=args.starting_cap,
        ending_cap=args.ending_cap,
        resp_cap=args.resp_cap,
        run_foyer=args.run_foyer,
        foyer_python=args.foyer_python or sys.executable,
        foyer_xml=args.foyer_xml,
        use_suggested_crosslinker=args.use_suggested_crosslinker,
    )
    print(f"passed={summary['passed']} out_dir={summary['out_dir']}")
    print(f"summary={Path(summary['out_dir']) / 'pe_aromatic_input_package_summary.json'}")
    return 0 if summary["passed"] else 2


def cmd_dgeba_deta_input(args: argparse.Namespace) -> int:
    foyer_python = str(Path(args.foyer_python).resolve()) if args.foyer_python else sys.executable
    summary = write_dgeba_deta_input_package(
        out_dir=Path(args.out_dir).resolve(),
        foyer_python=foyer_python,
        run_foyer=args.run_foyer,
    )
    print(f"accepted={summary['accepted']} out_dir={summary['out_dir']}")
    print(f"summary={Path(summary['out_dir']) / 'dgeba_deta_input_package_summary.json'}")
    return 0 if summary["accepted"] else 2


def cmd_dgeba_deta_resp(args: argparse.Namespace) -> int:
    audit = run_dgeba_deta_resp(
        package_dir=Path(args.package_dir).resolve(),
        execute=args.execute,
        orca_executable=args.orca,
        nprocs=args.nprocs,
    )
    print(f"success={audit['success']} audit={Path(args.package_dir).resolve() / 'resp_fit_audit.json'}")
    return 0 if audit["success"] else 2


def cmd_dgeba_deta_local_topology(args: argparse.Namespace) -> int:
    audit = write_dgeba_deta_local_topology(
        package_dir=Path(args.package_dir).resolve(),
        gmx=args.gmx,
        execute=not args.no_execute,
    )
    print(f"accepted={audit['accepted']} audit={Path(args.package_dir).resolve() / 'local_gromacs_topology_audit.json'}")
    return 0 if audit["accepted"] else 2


def cmd_dgeba_deta_stage2(args: argparse.Namespace) -> int:
    foyer_python = str(Path(args.foyer_python).resolve()) if args.foyer_python else sys.executable
    summary = write_dgeba_deta_stage2_package(
        package_dir=Path(args.package_dir).resolve(),
        foyer_python=foyer_python,
    )
    print(f"accepted={summary['accepted']} stage2_dir={summary['stage2_dir']}")
    print(f"summary={Path(summary['stage2_dir']) / 'stage2_package_summary.json'}")
    return 0 if summary["accepted"] else 2


def cmd_dgeba_deta_stage2_resp(args: argparse.Namespace) -> int:
    audit = run_dgeba_deta_stage2_resp(
        package_dir=Path(args.package_dir).resolve(),
        execute=args.execute,
        orca_executable=args.orca,
        nprocs=args.nprocs,
    )
    audit_path = (
        Path(args.package_dir).resolve()
        / "stage2_double_capped_connected"
        / "resp_fit_audit.json"
    )
    print(f"success={audit['success']} audit={audit_path}")
    return 0 if audit["success"] else 2


def cmd_dgeba_deta_stage2_topology(args: argparse.Namespace) -> int:
    audit = write_dgeba_deta_stage2_topology(
        package_dir=Path(args.package_dir).resolve(),
        gmx=args.gmx,
        execute=not args.no_execute,
    )
    audit_path = (
        Path(args.package_dir).resolve()
        / "stage2_double_capped_connected"
        / "stage2_gromacs_topology_audit.json"
    )
    print(f"accepted={audit['accepted']} audit={audit_path}")
    return 0 if audit["accepted"] else 2


def cmd_dgeba_deta_stage3_blocker(args: argparse.Namespace) -> int:
    audit = write_dgeba_deta_stage3_blocker_audit(
        package_dir=Path(args.package_dir).resolve(),
    )
    audit_path = Path(args.package_dir).resolve() / "stage3_small_network_blocker_audit.json"
    print(
        f"accepted_as_stage3_blocker_after_stage2={audit['accepted_as_stage3_blocker_after_stage2']} "
        f"audit={audit_path}"
    )
    return 0 if audit["accepted_as_stage3_blocker_after_stage2"] else 2


def cmd_dgeba_deta_epoxide_overlay(args: argparse.Namespace) -> int:
    foyer_python = str(Path(args.foyer_python).resolve()) if args.foyer_python else sys.executable
    summary = write_dgeba_deta_full_epoxide_overlay_package(
        package_dir=Path(args.package_dir).resolve(),
        foyer_python=foyer_python,
        execute_topology=not args.no_topology,
        gmx=args.gmx,
    )
    print(
        f"accepted_as_feasibility_test={summary['accepted_as_feasibility_test']} "
        f"typing={summary['typing_success']} mapping={summary['mapping_accepted']} "
        f"topology={summary['topology_accepted']} overlay_dir={summary['overlay_dir']}"
    )
    return 0 if summary["accepted_as_feasibility_test"] else 2


def cmd_dgeba_deta_epoxide_overlay_resp(args: argparse.Namespace) -> int:
    audit = run_dgeba_deta_full_epoxide_resp(
        package_dir=Path(args.package_dir).resolve(),
        execute=args.execute,
        orca_executable=args.orca,
        nprocs=args.nprocs,
    )
    audit_path = (
        Path(args.package_dir).resolve()
        / "full_product_epoxide_overlay"
        / "resp_fit_audit.json"
    )
    print(f"success={audit['success']} audit={audit_path}")
    return 0 if audit["success"] else 2


_prepare_copolymer_architecture_args = prepare_copolymer_architecture_args


def _finalize_portable_chemistry_package(
    package_dir: Path,
    args: argparse.Namespace,
    pipeline_audit: dict[str, object],
) -> dict[str, object] | None:
    """Run the final topology gate and freeze an immutable chemistry package."""

    if not getattr(args, "auto_portable_package", False):
        return None
    package_dir = package_dir.resolve()
    normalized = read_json(package_dir / "normalized_chemical_input.json")
    system_name = str(
        read_json(package_dir / "chemical_input_audit.json").get("name")
        or normalized.get("name")
        or package_dir.name
    )
    forcefield = normalize_forcefield_directory(
        package_dir, system_name=system_name
    )
    pipeline_audit["forcefield_dir"] = str(forcefield)

    architecture = architecture_cu_sequence(normalized)
    requested_cus = getattr(args, "cus_per_chain", None)
    if requested_cus is None:
        requested_cus = len(architecture) or max(2, len(normalized.get("ordered_CU", [])))
    runtime = resolve_md_runtime(gmx=getattr(args, "gmx_command", None))
    gmx_executable = runtime.get("tools", {}).get("gmx", {}).get("executable")
    if not gmx_executable:
        raise RuntimeError(
            "A managed or explicitly allowed GROMACS executable is required for "
            "the final portable-package topology probe"
        )
    topology_probe = run_polyconf_topology_probe(
        package_dir,
        gmx_executable=str(gmx_executable),
        system=system_name,
        cus_per_chain=int(requested_cus),
    )
    pipeline_audit["stages"].append(
        {
            "stage": "portable_package_pdb2gmx_grompp_probe",
            "accepted": bool(topology_probe.get("accepted")),
            "cus_per_chain": int(requested_cus),
            "audit": str(package_dir / "polyconf_topology_probe_audit.json"),
        }
    )
    if not topology_probe.get("accepted"):
        raise RuntimeError(
            "The PolyConf chain pdb2gmx/grompp topology probe did not pass"
        )

    readiness = finalize_parameter_readiness(package_dir)
    pipeline_audit["stages"].append(
        {
            "stage": "final_parameter_readiness",
            "accepted": readiness["production_ready"],
            "audit": str(package_dir / "parameter_readiness_audit.json"),
        }
    )

    requested_output = getattr(args, "portable_package_out", None)
    exported = export_cpgpkg(
        package_dir,
        Path(requested_output).resolve() if requested_output else None,
        system_name=system_name,
        require_topology_probe=True,
    )
    pipeline_audit["stages"].append(
        {
            "stage": "immutable_cpgpkg_export",
            "accepted": True,
            "archive": exported["archive"],
            "archive_sha256": exported["archive_sha256"],
            "package_id": exported["package_id"],
            "forcefield_directory": exported["forcefield_directory"],
        }
    )
    pipeline_audit["portable_package"] = exported["archive"]
    pipeline_audit["portable_package_sha256"] = exported["archive_sha256"]
    pipeline_audit["portable_package_id"] = exported["package_id"]
    return exported


def cmd_copolymer_input(args: argparse.Namespace) -> int:
    try:
        architecture_spec = _prepare_copolymer_architecture_args(args)
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    crosslink_fields = (
        args.branching_residue is not None,
        args.branching_index is not None,
        args.crosslinker is not None,
    )
    crosslinked_mode = all(crosslink_fields)
    if any(crosslink_fields) and not crosslinked_mode:
        print(
            "error: --branching-residue, --branching-index, and --crosslinker "
            "must be supplied together, or all omitted for an ordinary polymer",
            file=sys.stderr,
        )
        return 2
    supplied_scale = sum(
        value is not None
        for value in (args.chains, args.cus_per_chain, args.crosslinks)
    )
    multiblock_mode = architecture_spec is not None
    invalid_crosslinked_scale = (
        supplied_scale not in (0, 3)
        if not multiblock_mode
        else sum(value is not None for value in (args.chains, args.crosslinks)) not in (0, 2)
    )
    if crosslinked_mode and invalid_crosslinked_scale:
        print(
            "error: supply --chains and --crosslinks together; --cus-per-chain "
            "is derived for indexed multiblock input"
            if multiblock_mode
            else "error: --chains, --cus-per-chain, and --crosslinks must be supplied together",
            file=sys.stderr,
        )
        return 2
    auto_dry2d = bool(getattr(args, "auto_dry2d", False))
    if auto_dry2d and crosslinked_mode and supplied_scale != 3:
        print(
            "error: --auto-dry2d requires --chains, --cus-per-chain, and "
            "--crosslinks",
            file=sys.stderr,
        )
        return 2
    if auto_dry2d and not crosslinked_mode and args.cus_per_chain is None:
        print(
            "error: ordinary --auto-dry2d requires --cus-per-chain; "
            "--chains defaults to 1 and --crosslinks defaults to 0",
            file=sys.stderr,
        )
        return 2
    if (
        args.force_field_backend == "boss-direct"
        and args.ligpargen_charge_source != "resp"
    ):
        print(
            "error: boss-direct deliberately disables BOSS QM/CM1A charge "
            "generation and therefore requires --ligpargen-charge-source resp",
            file=sys.stderr,
        )
        return 2
    summary = write_copolymer_input_package(
        Path(args.out_dir).resolve(),
        name=args.name,
        cru=args.cru,
        branching_residue=args.branching_residue,
        branching_index=args.branching_index,
        crosslinker=args.crosslinker,
        cu_charge=args.cu_charge,
        starting_cap=args.starting_cap,
        ending_cap=args.ending_cap,
        resp_cap=args.resp_cap,
        auto_resp_cap=bool(getattr(args, "auto_resp_cap", False)),
        crosslinker_charge=args.crosslinker_charge,
        counterion_species=args.counterion,
        chains=args.chains,
        cus_per_chain=args.cus_per_chain,
        crosslinks=args.crosslinks,
        box_height_nm=args.box_height_nm,
        geometry_mode=args.geometry_mode,
        box_nm=tuple(args.box_nm) if args.box_nm is not None else None,
        force_field_backend=args.force_field_backend,
        run_foyer=args.run_foyer,
        foyer_python=args.foyer_python or sys.executable,
        foyer_xml=args.foyer_xml,
        architecture_spec=architecture_spec,
    )
    print(f"passed={summary['passed']} out_dir={summary['out_dir']}")
    print(
        "summary="
        f"{Path(summary['out_dir']) / 'copolymer_input_package_summary.json'}"
    )
    if not summary["passed"]:
        return 2
    if not getattr(args, "auto_resp", False) and not auto_dry2d:
        return 0
    pipeline = _run_copolymer_input_auto_resp(
        Path(summary["out_dir"]), args
    )
    print(
        f"auto_resp_success={pipeline['success']} "
        f"status={pipeline['status']} "
        f"forcefield_dir={pipeline.get('forcefield_dir')} "
        f"audit={Path(summary['out_dir']) / 'copolymer_auto_resp_pipeline_audit.json'}"
    )
    if not pipeline["success"]:
        return 2
    if pipeline.get("portable_package"):
        print(
            f"chemistry_package={pipeline['portable_package']} "
            f"package_id={pipeline.get('portable_package_id')}"
        )
    if not auto_dry2d:
        return 0

    package_dir = Path(summary["out_dir"]).resolve()
    dry2d_run_dir = (
        Path(args.dry2d_run_dir).resolve()
        if args.dry2d_run_dir
        else package_dir.with_name(f"{package_dir.name}_dry2d")
    )
    pipeline_audit_path = package_dir / "copolymer_auto_resp_pipeline_audit.json"
    end_to_end_audit_path = package_dir / "copolymer_end_to_end_pipeline_audit.json"
    pipeline["status"] = "running_dry2d"
    pipeline["dry2d_run_dir"] = str(dry2d_run_dir)
    write_json(pipeline_audit_path, pipeline)
    write_json(end_to_end_audit_path, pipeline)
    dry2d_args = argparse.Namespace(
        package_dir=None if pipeline.get("portable_package") else str(package_dir),
        chemistry_package=pipeline.get("portable_package"),
        run_dir=str(dry2d_run_dir),
        system_label=args.name,
        chains=None,
        cus_per_chain=None,
        crosslinks=None,
        box_height_nm=None,
        candidate_index=0,
        candidate_count=(args.dry2d_candidate_count if crosslinked_mode else 1),
        execute_topology=crosslinked_mode,
        execute_cleanup=True,
        execute_formal_annealing=crosslinked_mode,
        anneal_until_energy_saturated=True,
        annealing_min_cycles=3,
        annealing_max_cycles=10,
        annealing_patience=2,
        annealing_energy_tolerance_per_atom=0.001,
        annealing_pressure_bar=100.0,
        annealing_high_temperature=1500.0,
        annealing_ntomp=None,
        gromacs_ntomp=getattr(args, "gromacs_ntomp", 8),
        lammps_ranks=getattr(args, "lammps_ranks", 8),
        annealing_maxh_per_segment=0.03,
        skip_first_relaxation=False,
        min_successful_candidates=args.dry2d_min_successful_candidates,
        gmx_command=None,
        lammps_command=None,
        mpiexec_command=None,
        lammps_acceleration="auto",
        lammps_gpu_id=0,
        cpu_only=False,
        geometry_mode=(
            "periodic_3d_bulk"
            if args.geometry_mode == "bulk3d"
            else "dry_2d_membrane"
        ),
        box_nm=tuple(args.box_nm) if args.box_nm is not None else None,
    )
    if args.geometry_mode == "bulk3d":
        dry2d_args.candidate_count = 1
        dry2d_args.anneal_until_energy_saturated = False
    dry2d_exception = None
    try:
        dry2d_status = (
            cmd_bulk3d_build(dry2d_args)
            if args.geometry_mode == "bulk3d"
            else cmd_dry2d_build(dry2d_args)
        )
    except Exception as exc:
        dry2d_status = 2
        dry2d_exception = f"{type(exc).__name__}: {exc}"
        print(f"error: automatic dry2d build failed: {dry2d_exception}", file=sys.stderr)
    dry2d_accepted = dry2d_status == 0
    dry2d_audit_path = (
        dry2d_run_dir / "dry2d_candidate_set_summary.json"
        if dry2d_args.candidate_count > 1
        else dry2d_run_dir
        / "package"
        / (
            "bulk3d_completion_audit.json"
            if args.geometry_mode == "bulk3d"
            else "dry2d_completion_audit.json"
        )
    )
    pipeline["stages"].append(
        {
            "stage": "dry2d_build",
            "accepted": dry2d_accepted,
            "run_dir": str(dry2d_run_dir),
            "audit": str(dry2d_audit_path),
            "exception": dry2d_exception,
        }
    )
    pipeline.update(
        {
            "status": "complete" if dry2d_accepted else "blocked",
            "success": dry2d_accepted,
            "blocked_at": None if dry2d_accepted else "dry2d_build",
            "completed_at": utc_timestamp(),
        }
    )
    write_json(pipeline_audit_path, pipeline)
    write_json(end_to_end_audit_path, pipeline)
    print(
        f"auto_dry2d_success={dry2d_accepted} "
        f"run_dir={dry2d_run_dir} audit={end_to_end_audit_path}"
    )
    return dry2d_status


def cmd_copolymer_ligpargen_full(args: argparse.Namespace) -> int:
    package_dir = Path(args.package_dir).resolve()
    if not (
        package_dir
        / "cru_neighborhood_typing/ordinary_cru_neighborhood_typing_model_graph.json"
    ).is_file():
        write_cu_state_typing_contexts(package_dir, run_foyer=False)
    audit = generate_ligpargen_full_package(
        package_dir,
        ligpargen_command=args.ligpargen_command,
        bossdir=args.ligpargen_bossdir,
        charge_model=args.ligpargen_charge_model,
        max_atoms=args.ligpargen_max_atoms,
    )
    resp_audit_path = package_dir / "cu_state_resp_fit_audit.json"
    if resp_audit_path.is_file():
        resp_audit = read_json(resp_audit_path)
        if (
            resp_audit.get("phase") == "cu_state_qm_resp"
            and resp_audit.get("execute") is True
            and resp_audit.get("production_ready") is True
        ):
            apply_resp_charges_to_ligpargen_full_package(package_dir)
            audit = read_json(
                package_dir / "ligpargen_full/ligpargen_full_audit.json"
            )
    print(
        f"success={audit['success']} backend={audit['backend']} "
        f"forcefield_dir={audit['forcefield_dir']} "
        f"audit={package_dir / 'ligpargen_full/ligpargen_full_audit.json'}"
    )
    return 0 if audit["success"] else 2


def cmd_copolymer_boss_direct(args: argparse.Namespace) -> int:
    """Generate a direct-BOSS package without importing or invoking LigParGen."""
    package_dir = Path(args.package_dir).resolve()
    if not (
        package_dir
        / "cru_neighborhood_typing/ordinary_cru_neighborhood_typing_model_graph.json"
    ).is_file():
        write_cu_state_typing_contexts(package_dir, run_foyer=False)
    audit = generate_ligpargen_full_package(
        package_dir,
        bossdir=args.bossdir,
        charge_model="RESP-required",
        max_atoms=args.boss_max_atoms,
        force_field_backend="boss-direct",
    )
    resp_audit_path = package_dir / "cu_state_resp_fit_audit.json"
    if resp_audit_path.is_file():
        resp_audit = read_json(resp_audit_path)
        if (
            resp_audit.get("phase") == "cu_state_qm_resp"
            and resp_audit.get("execute") is True
            and resp_audit.get("production_ready") is True
        ):
            apply_resp_charges_to_ligpargen_full_package(package_dir)
            audit = read_json(
                package_dir / "boss_direct_full/boss_direct_full_audit.json"
            )
    audit_path = package_dir / "boss_direct_full/boss_direct_full_audit.json"
    print(
        f"success={audit['success']} production_ready={audit['production_ready']} "
        f"backend={audit['backend']} forcefield_dir={audit['forcefield_dir']} "
        f"audit={audit_path}"
    )
    return 0 if audit["success"] else 2


def _run_copolymer_input_auto_resp(
    package_dir: Path, args: argparse.Namespace
) -> dict[str, object]:
    """Run typing, parameter gates, RESP, and force-field packaging."""
    package_dir = package_dir.resolve()
    audit_path = package_dir / "copolymer_auto_resp_pipeline_audit.json"
    audit: dict[str, object] = {
        "created_at": utc_timestamp(),
        "phase": "copolymer_input_auto_resp_pipeline",
        "package_dir": str(package_dir),
        "status": "running",
        "success": False,
        "blocked_at": None,
        "settings": {
            "force_field_backend": getattr(
                args, "force_field_backend", "gromacs-oplsaa"
            ),
            "ligpargen_charge_source": getattr(
                args, "ligpargen_charge_source", "resp"
            ),
            "orca": args.orca,
            "qm_backend": getattr(args, "qm_backend", "auto"),
            "qm_python": getattr(args, "qm_python", None),
            "xtb": getattr(args, "xtb", None),
            "qm_memory_mb": getattr(args, "qm_memory_mb", 64000),
            "gpu_headroom_mb": getattr(args, "gpu_headroom_mb", 512),
            "resp_max_parallel": args.resp_max_parallel,
            "resp_nprocs": args.resp_nprocs,
            "frequency_requested": getattr(args, "freq", "yes") == "yes",
            "foyer_python": args.foyer_python or sys.executable,
            "foyer_xml": args.foyer_xml,
            "source_forcefield": args.source_forcefield,
            "missing_parameter_policy": getattr(
                args, "missing_parameter_policy", "fail"
            ),
            "ligpargen_command": getattr(args, "ligpargen_command", None),
            "ligpargen_bossdir": getattr(args, "ligpargen_bossdir", None),
            "ligpargen_fragment_radius": getattr(
                args, "ligpargen_fragment_radius", 2
            ),
            "ligpargen_max_atoms": getattr(args, "ligpargen_max_atoms", 200),
            "ligpargen_max_contexts": getattr(
                args, "ligpargen_max_contexts", 3
            ),
            "automatic_resp_cap": bool(getattr(args, "auto_resp_cap", False)),
        },
        "stages": [
            {
                "stage": "chemical_input",
                "accepted": True,
                "audit": str(package_dir / "copolymer_input_package_summary.json"),
            }
        ],
    }
    write_json(audit_path, audit)

    def block(stage: str, reason: str) -> dict[str, object]:
        audit.update(
            {
                "status": "blocked",
                "success": False,
                "blocked_at": stage,
                "blocker": reason,
                "completed_at": utc_timestamp(),
            }
        )
        write_json(audit_path, audit)
        return audit

    try:
        selected_backend = getattr(
            args, "force_field_backend", "gromacs-oplsaa"
        )
        if selected_backend in SUPPORTED_ACADEMIC_OPLS_BACKENDS:
            context = write_cu_state_typing_contexts(
                package_dir,
                run_foyer=False,
                reference_rtp_dir=None,
            )
            audit["stages"].append(
                {
                    "stage": "complete_neighborhood_graph_generation",
                    "accepted": bool(context.get("accepted")),
                    "foyer_run": False,
                    "audit": str(
                        package_dir
                        / "cru_neighborhood_typing/cru_neighborhood_typing_plan.json"
                    ),
                }
            )
            if not context.get("accepted"):
                return block(
                    "complete_neighborhood_graph_generation",
                    "The complete start-normal-end chemical graph was unaccepted.",
                )
            charge_source = getattr(args, "ligpargen_charge_source", "resp")
            charge_model = (
                "CM1A-LBCC" if charge_source == "cm1a-lbcc"
                else "CM1A" if charge_source == "cm1a"
                else getattr(args, "ligpargen_charge_model", "CM1A-LBCC")
            )
            full = generate_ligpargen_full_package(
                package_dir,
                ligpargen_command=getattr(args, "ligpargen_command", None),
                bossdir=getattr(args, "ligpargen_bossdir", None),
                charge_model=charge_model,
                max_atoms=(
                    getattr(args, "boss_max_atoms", 900)
                    if selected_backend == "boss-direct"
                    else getattr(args, "ligpargen_max_atoms", 200)
                ),
                force_field_backend=selected_backend,
            )
            backend_root = backend_root_name(selected_backend)
            audit["stages"].append(
                {
                    "stage": f"{backend_root}_parameterization",
                    "accepted": full["success"],
                    "production_ready": full["production_ready"],
                    "forcefield_dir": full["forcefield_dir"],
                    "qm_resp_performed": False,
                    "readiness_phase": "before_resp_charge_projection",
                    "audit": str(
                        package_dir
                        / backend_root
                        / f"{backend_root}_audit.json"
                    ),
                }
            )
            write_json(audit_path, audit)
            pre_resp_ready = bool(full["production_ready"])
            if selected_backend == "boss-direct" and charge_source == "resp":
                pre_resp_ready = bool(full["success"])
            if not full["success"] or not pre_resp_ready:
                return block(
                    f"{backend_root}_parameterization",
                    "Academic-OPLS parameterization or its strict provenance/"
                    "consensus/coverage gates were unaccepted.",
                )
            cap_confirmation = confirm_automatic_resp_caps_after_ligpargen(
                package_dir
            )
            if cap_confirmation.get("requested"):
                audit["stages"].append(
                    {
                        "stage": "automatic_resp_cap_post_typing_confirmation",
                        "accepted": bool(cap_confirmation["accepted"]),
                        "requested": True,
                        "status": cap_confirmation.get("typing_confirmation_status"),
                        "audit": str(
                            package_dir / "automatic_resp_cap_assignment_audit.json"
                        ),
                    }
                )
                write_json(audit_path, audit)
                if not cap_confirmation["accepted"]:
                    return block(
                        "automatic_resp_cap_post_typing_confirmation",
                        "One or more automatically inferred RESP-cap attachment "
                        "environments were not confirmed by LigParGen atom typing.",
                    )
            if charge_source == "resp":
                audit["status"] = "running_resp"
                write_json(audit_path, audit)
                resp = run_cu_state_resp(
                    package_dir,
                    execute=True,
                    orca_executable=args.orca,
                    max_parallel=args.resp_max_parallel,
                    nprocs_override=args.resp_nprocs,
                    skip_completed_models=True,
                    backend=getattr(args, "qm_backend", "auto"),
                    qm_python=getattr(args, "qm_python", None),
                    xtb_executable=getattr(args, "xtb", None),
                    memory_mb=getattr(args, "qm_memory_mb", 64000),
                    gpu_headroom_mb=getattr(args, "gpu_headroom_mb", 512),
                    run_frequency=getattr(args, "freq", "yes") == "yes",
                )
                audit["stages"].append(
                    {
                        "stage": "qm_resp",
                        "backend": resp.get("backend"),
                        "frequency_requested": resp.get("frequency_requested"),
                        "accepted": resp["success"],
                        "production_ready": resp["production_ready"],
                        "charge_row_count": resp["charge_row_count"],
                        "uncovered_projected_atom_count": resp[
                            "uncovered_projected_atom_count"
                        ],
                        "audit": str(package_dir / "cu_state_resp_fit_audit.json"),
                    }
                )
                if not resp["success"]:
                    return block(
                        "qm_resp",
                        "One or more QM/RESP models or charge projections failed.",
                    )
                charge_projection = apply_resp_charges_to_ligpargen_full_package(
                    package_dir
                )
                audit["stages"].append(
                    {
                        "stage": f"resp_charge_projection_to_{backend_root}",
                        "accepted": charge_projection["success"],
                        "charge_row_count": charge_projection["charge_row_count"],
                        "audit": str(
                            package_dir
                            / backend_root
                            / "resp_charge_projection_audit.json"
                        ),
                    }
                )
                write_json(audit_path, audit)
                if not charge_projection["success"]:
                    return block(
                        f"resp_charge_projection_to_{backend_root}",
                        "Constrained RESP charges could not be projected onto "
                        "the academic-OPLS RTP package with exact charge closure.",
                    )
            audit["forcefield_dir"] = full["forcefield_dir"]
            normalized = read_json(package_dir / "normalized_chemical_input.json")
            ordinary_target = normalized.get("ordinary_chain_target")
            if ordinary_target and bool(getattr(args, "auto_dry2d", False)):
                chemical_input = read_json(package_dir / "chemical_input_audit.json")
                chain_source = materialize_uncrosslinked_chain_source(
                    package_dir,
                    system=str(chemical_input.get("name") or package_dir.name),
                    cus_per_chain=int(ordinary_target["cus_per_chain"]),
                )
                audit["stages"].append(
                    {
                        "stage": "ordinary_polyconf_chain",
                        "accepted": bool(chain_source.get("accepted")),
                        "chain_pdb": chain_source.get("chain_pdb_path"),
                        "chain_audit": chain_source.get("chain_audit_path"),
                        "cus_per_chain": ordinary_target["cus_per_chain"],
                    }
                )
                if not chain_source.get("accepted"):
                    return block(
                        "ordinary_polyconf_chain",
                        "The ordinary PolyConf chain-source audit was unaccepted.",
                    )
            _finalize_portable_chemistry_package(package_dir, args, audit)
            audit.update(
                {
                    "status": "complete",
                    "success": True,
                    "blocked_at": None,
                    "completed_at": utc_timestamp(),
                }
            )
            write_json(audit_path, audit)
            return audit

        foyer_python = args.foyer_python or sys.executable
        discovered = shutil.which(foyer_python)
        foyer_python = str(Path(discovered or foyer_python).expanduser().resolve())
        foyer_xml = (
            str(Path(args.foyer_xml).expanduser().resolve())
            if args.foyer_xml else None
        )
        typing = write_cu_state_typing_contexts(
            package_dir,
            run_foyer=True,
            foyer_python=foyer_python,
            foyer_xml=foyer_xml,
            reference_rtp_dir=None,
        )
        projection_path = package_dir / "cu_state_projected_atom_types_audit.json"
        projection = read_json(projection_path) if projection_path.exists() else {}
        typing_accepted = bool(typing.get("accepted") and projection.get("success"))
        audit["stages"].append(
            {
                "stage": "foyer_atom_typing",
                "accepted": typing_accepted,
                "projected_atom_count": projection.get("projected_atom_count"),
                "missing_atom_type_count": projection.get("missing_atom_type_count"),
                "audit": str(
                    package_dir
                    / "cru_neighborhood_typing/cru_neighborhood_typing_plan.json"
                ),
            }
        )
        write_json(audit_path, audit)
        if not typing_accepted:
            return block(
                "foyer_atom_typing",
                "Foyer typing or CU-state atom-type projection was unaccepted.",
            )

        coverage = write_cu_state_bonded_coverage(
            package_dir,
            source_forcefield=(
                Path(args.source_forcefield).resolve()
                if args.source_forcefield else None
            ),
        )
        audit["stages"].append(
            {
                "stage": "bonded_parameter_coverage",
                "accepted": coverage["accepted"],
                "unique_requirement_count": coverage["unique_requirement_count"],
                "unresolved_unique_requirement_count": coverage[
                    "unresolved_unique_requirement_count"
                ],
                "audit": str(package_dir / "cu_state_bonded_coverage.json"),
            }
        )
        write_json(audit_path, audit)
        if (
            not coverage["accepted"]
            and getattr(args, "missing_parameter_policy", "fail")
            == "ligpargen-provisional"
        ):
            provisional = generate_ligpargen_provisional_parameters(
                package_dir,
                coverage=coverage,
                ligpargen_command=getattr(args, "ligpargen_command", None),
                bossdir=getattr(args, "ligpargen_bossdir", None),
                radius=getattr(args, "ligpargen_fragment_radius", 2),
                max_atoms=getattr(args, "ligpargen_max_atoms", 200),
                max_contexts=getattr(args, "ligpargen_max_contexts", 3),
            )
            audit["stages"].append(
                {
                    "stage": "ligpargen_provisional_parameters",
                    "accepted": provisional["accepted"],
                    "applied_row_count": provisional["applied_row_count"],
                    "production_ready": False,
                    "audit": str(
                        package_dir
                        / "ligpargen_provisional/accepted_parameters.json"
                    ),
                }
            )
            write_json(audit_path, audit)
            if provisional["accepted"]:
                coverage = write_cu_state_bonded_coverage(
                    package_dir,
                    source_forcefield=(
                        Path(args.source_forcefield).resolve()
                        if args.source_forcefield else None
                    ),
                )
                audit["stages"].append(
                    {
                        "stage": "bonded_parameter_coverage_after_ligpargen",
                        "accepted": coverage["accepted"],
                        "unique_requirement_count": coverage[
                            "unique_requirement_count"
                        ],
                        "unresolved_unique_requirement_count": coverage[
                            "unresolved_unique_requirement_count"
                        ],
                        "audit": str(
                            package_dir / "cu_state_bonded_coverage.json"
                        ),
                    }
                )
                write_json(audit_path, audit)
        if not coverage["accepted"]:
            return block(
                "bonded_parameter_coverage",
                "Bonded-parameter coverage has unresolved or ambiguous requirements.",
            )

        audit["status"] = "running_resp"
        write_json(audit_path, audit)
        resp = run_cu_state_resp(
            package_dir,
            execute=True,
            orca_executable=args.orca,
            max_parallel=args.resp_max_parallel,
            nprocs_override=args.resp_nprocs,
            skip_completed_models=True,
            backend=getattr(args, "qm_backend", "auto"),
            qm_python=getattr(args, "qm_python", None),
            xtb_executable=getattr(args, "xtb", None),
            memory_mb=getattr(args, "qm_memory_mb", 64000),
            gpu_headroom_mb=getattr(args, "gpu_headroom_mb", 512),
            run_frequency=getattr(args, "freq", "yes") == "yes",
        )
        audit["stages"].append(
            {
                "stage": "qm_resp",
                "backend": resp.get("backend"),
                "frequency_requested": resp.get("frequency_requested"),
                "accepted": resp["success"],
                "production_ready": resp["production_ready"],
                "charge_row_count": resp["charge_row_count"],
                "uncovered_projected_atom_count": resp[
                    "uncovered_projected_atom_count"
                ],
                "audit": str(package_dir / "cu_state_resp_fit_audit.json"),
            }
        )
        if not resp["success"]:
            return block(
                "qm_resp",
                "One or more QM models failed the requested optimization/"
                "frequency/RESP policy or charge projection.",
            )

        audit["status"] = "running_gromacs_forcefield_package"
        write_json(audit_path, audit)
        forcefield = write_cu_state_gromacs_package(package_dir)
        forcefield_accepted = bool(forcefield.get("success"))
        audit["stages"].append(
            {
                "stage": "gromacs_forcefield_package",
                "accepted": forcefield_accepted,
                "forcefield_dir": forcefield.get("forcefield_dir"),
                "missing_atomtype_count": len(
                    forcefield.get("missing_atomtype_rows", [])
                ),
                "audit": str(
                    package_dir / "cu_state_gromacs_forcefield_package_audit.json"
                ),
            }
        )
        if not forcefield_accepted:
            return block(
                "gromacs_forcefield_package",
                "RESP completed, but the GROMACS force-field package was unaccepted.",
            )
        audit["forcefield_dir"] = forcefield.get("forcefield_dir")
        normalized_path = package_dir / "normalized_chemical_input.json"
        normalized = read_json(normalized_path) if normalized_path.is_file() else {}
        ordinary_target = normalized.get("ordinary_chain_target")
        if normalized.get("polymer_mode") == "ordinary_polymer" and ordinary_target:
            chemical_input = read_json(package_dir / "chemical_input_audit.json")
            chain_source = materialize_uncrosslinked_chain_source(
                package_dir,
                system=str(chemical_input.get("name") or package_dir.name),
                cus_per_chain=int(ordinary_target["cus_per_chain"]),
            )
            audit["stages"].append(
                {
                    "stage": "ordinary_polyconf_chain",
                    "accepted": bool(chain_source.get("accepted")),
                    "chain_pdb": chain_source.get("chain_pdb_path"),
                    "chain_audit": chain_source.get("chain_audit_path"),
                    "cus_per_chain": ordinary_target["cus_per_chain"],
                }
            )
            if not chain_source.get("accepted"):
                return block(
                    "ordinary_polyconf_chain",
                    "The ordinary PolyConf chain-source audit was unaccepted.",
                )
        _finalize_portable_chemistry_package(package_dir, args, audit)
    except Exception as exc:
        audit["stages"].append(
            {
                "stage": "exception",
                "accepted": False,
                "exception_type": type(exc).__name__,
                "message": str(exc),
            }
        )
        return block("exception", f"{type(exc).__name__}: {exc}")

    audit.update(
        {
            "status": "complete",
            "success": True,
            "blocked_at": None,
            "completed_at": utc_timestamp(),
        }
    )
    write_json(audit_path, audit)
    return audit


def cmd_copolymer_resp(args: argparse.Namespace) -> int:
    audit = run_copolymer_resp(
        Path(args.package_dir),
        execute=args.execute,
        orca_executable=args.orca,
        max_parallel=args.max_parallel,
        models=tuple(args.model) if args.model else None,
        nprocs_override=args.nprocs_override,
        allow_optimization_resp_only=tuple(args.allow_optimization_resp_only or ()),
        reuse_equivalent_from=Path(args.reuse_equivalent_from).resolve()
        if args.reuse_equivalent_from
        else None,
    )
    print(
        f"success={audit['success']} "
        f"audit={Path(args.package_dir).resolve() / 'resp_fit_audit.json'}"
    )
    return 0 if audit["success"] else 2


def _is_cu_state_package(package_dir: Path) -> bool:
    summary_path = package_dir / "copolymer_input_package_summary.json"
    if not summary_path.exists():
        return False
    summary = read_json(summary_path)
    return summary.get("resp_model_plan", {}).get("granularity") == "CU_state"


def _write_cu_state_blocker(package_dir: Path, stage: str) -> dict[str, object]:
    audit = {
        "created_at": utc_timestamp(),
        "stage": stage,
        "success": False,
        "blocked": True,
        "blocker": (
            "This package uses CU-state RESP granularity. The current downstream "
            "copolymer force-field/build/topology modules still require the old "
            "whole-CRU typing schema with ordinary/crosslinked typing model graphs."
        ),
        "required_next_implementation": [
            "CU-state Foyer atom typing projection to residue states",
            "CU-state RTP/HDB/specbond generation from per-state RESP charges",
            "CU-state all-atom 2D membrane coordinate assembly",
            "pdb2gmx/specbond and cleanup integration for multi-branch CU systems",
        ],
    }
    write_json(package_dir / f"{stage}_cu_state_blocker_audit.json", audit)
    return audit


def cmd_copolymer_forcefield(args: argparse.Namespace) -> int:
    package_dir = Path(args.package_dir).resolve()
    if _is_cu_state_package(package_dir):
        audit = _write_cu_state_blocker(package_dir, "copolymer_forcefield")
        print(
            f"success={audit['success']} blocked={audit['blocked']} "
            f"audit={package_dir / 'copolymer_forcefield_cu_state_blocker_audit.json'}"
        )
        return 2
    audit = generate_copolymer_forcefield(Path(args.package_dir))
    print(
        f"success={audit['success']} "
        f"suitability={audit['suitability_status']} "
        f"audit={Path(args.package_dir).resolve() / 'forcefield_generation_audit.json'}"
    )
    return 0 if audit["success"] else 2


def cmd_copolymer_build(args: argparse.Namespace) -> int:
    package_dir = Path(args.package_dir).resolve()
    if _is_cu_state_package(package_dir):
        audit = _write_cu_state_blocker(package_dir, "copolymer_build")
        print(
            f"success={audit['success']} blocked={audit['blocked']} "
            f"audit={package_dir / 'copolymer_build_cu_state_blocker_audit.json'}"
        )
        return 2
    audit = build_copolymer_target(
        Path(args.package_dir),
        chain_count=args.chains,
        crus_per_chain=args.dp,
        crosslink_count=args.crosslinks,
    )
    print(f"success={audit['success']} raw_pdb={audit['raw_pdb']}")
    return 0 if audit["success"] else 2


def cmd_system181_membrane_plan(args: argparse.Namespace) -> int:
    audit = write_system181_membrane_plan(
        Path(args.package_dir),
        chains=args.chains,
        cus_per_chain=args.cus_per_chain,
        crosslinks=args.crosslinks,
    )
    print(
        f"accepted_as_selector_plan={audit['accepted_as_selector_plan']} "
        f"full_all_atom_membrane_built={audit['full_all_atom_membrane_built']} "
        f"audit={Path(args.package_dir).resolve() / 'membrane_build_audit.json'}"
    )
    return 0 if audit["accepted_as_selector_plan"] else 2


def cmd_system181_membrane_build(args: argparse.Namespace) -> int:
    audit = build_system181_all_atom_membrane(
        Path(args.package_dir),
        chains=args.chains,
        cus_per_chain=args.cus_per_chain,
        crosslinks=args.crosslinks,
    )
    print(
        f"success={audit['success']} atom_count={audit['atom_count']} "
        f"raw_pdb={audit['raw_pdb']} "
        f"audit={Path(args.package_dir).resolve() / 'full_raw_build_audit.json'}"
    )
    return 0 if audit["success"] else 2


def cmd_dry2d_integrated(args: argparse.Namespace) -> int:
    summary = run_dry2d_integrated_systems(
        list(args.system),
        run_root=Path(args.run_root),
        chains=args.chains,
        cus_per_chain=args.cus_per_chain,
        crosslinks=args.crosslinks,
        box_height_nm=args.box_height_nm,
        candidate_index=args.candidate_index,
        candidate_count=args.candidate_count,
        execute_topology=args.execute_topology,
        execute_cleanup=args.execute_cleanup,
        execute_formal_annealing=args.execute_formal_annealing,
        execute_first_relaxation=False if args.skip_first_relaxation else None,
        min_successful_candidates=args.min_successful_candidates,
        gmx_executable=args.gmx_command,
        lammps_command=args.lammps_command,
        mpiexec_command=args.mpiexec_command,
        lammps_acceleration=args.lammps_acceleration,
        lammps_gpu_id=args.lammps_gpu_id,
        gromacs_ntomp=args.gromacs_ntomp,
        lammps_ranks=args.lammps_ranks,
    )
    print(
        f"accepted={summary['accepted']} "
        f"summary={Path(summary['run_root']) / 'dry2d_integrated_summary.json'}"
    )
    return 0 if summary["accepted"] else 2


def _build_selector_options(args: argparse.Namespace) -> tuple[str, tuple[float, float]]:
    selector_policy = getattr(args, "selector_distance_policy", "window")
    requested_window = getattr(args, "selector_distance_window_a", None)
    window = tuple(requested_window or DEFAULT_SELECTOR_DISTANCE_WINDOW_A)
    validate_selector_distance_window(window)
    bulk3d_mode = getattr(args, "geometry_mode", None) == "periodic_3d_bulk"
    if requested_window is not None and (bulk3d_mode or selector_policy == "topology-only"):
        raise SelectorFailure(
            "invalid_input", "a selector distance window requires a dry2d window policy"
        )
    return selector_policy, window


def cmd_dry2d_build(args: argparse.Namespace) -> int:
    geometry_mode = getattr(args, "geometry_mode", "dry_2d_membrane")
    bulk3d_mode = geometry_mode == "periodic_3d_bulk"
    selector_policy, selector_distance_window_A = _build_selector_options(args)
    requested_window = getattr(args, "selector_distance_window_a", None)
    run_dir = Path(args.run_dir).resolve()
    try:
        runtime_resources = resolve_build_resource_options(
            gromacs_ntomp=getattr(args, "gromacs_ntomp", None),
            annealing_ntomp=getattr(args, "annealing_ntomp", None),
            lammps_ranks=getattr(args, "lammps_ranks", None),
            lammps_cpu_ranks=getattr(args, "lammps_cpu_ranks", None),
            lammps_gpu_ranks=getattr(args, "lammps_gpu_ranks", None),
            lammps_kokkos_threads=getattr(
                args, "lammps_kokkos_threads", None
            ),
        )
        runtime_resources = validate_build_resources(runtime_resources)
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    if not runtime_resources["accepted"]:
        print(
            "error: " + "; ".join(runtime_resources["failures"]),
            file=sys.stderr,
        )
        return 2
    if getattr(args, "chain_type", None):
        from .multispecies_blend import run_blend_build

        if requested_window is not None or selector_policy != "window":
            raise SelectorFailure("invalid_input", "non-crosslinked blends do not use site selection")
        if args.crosslinks not in (None, 0) or args.chains is not None or args.cus_per_chain is not None:
            print("error: blend chain counts/CUs belong to each --chain-type; crosslinks must be zero", file=sys.stderr)
            return 2
        if args.candidate_count not in (1, 5) or args.candidate_index != 0:
            print("error: non-crosslinked blends do not use selector candidates", file=sys.stderr)
            return 2
        if args.execute_formal_annealing or args.anneal_until_energy_saturated:
            print("error: multi-species formal annealing is not yet validated", file=sys.stderr)
            return 2
        try:
            blend = run_blend_build(
                entries=args.chain_type,
                run_dir=run_dir,
                geometry_mode=geometry_mode,
                box_nm=tuple(args.box_nm) if args.box_nm is not None else None,
                box_height_nm=(
                    float(args.box_height_nm) if args.box_height_nm is not None
                    else float(args.box_nm[2]) if args.box_nm is not None else 10.0
                ),
                gmx=args.gmx_command or os.environ.get("CROSSPARGEN_GMX", "gmx"),
                execute_cleanup=args.execute_cleanup,
                system_label=args.system_label,
                cleanup_options={
                    "ntomp": runtime_resources["effective_gromacs_ntomp"],
                    "lammps_ranks": runtime_resources["effective_lammps_ranks"],
                    "request_gpu": not args.cpu_only,
                    "lammps_command": args.lammps_command,
                    "lammps_cpu_command": args.lammps_cpu_command,
                    "mpiexec_command": args.mpiexec_command or "mpiexec",
                    "lammps_acceleration": args.lammps_acceleration,
                    "lammps_gpu_id": args.lammps_gpu_id,
                    "lammps_gpu_architecture": args.lammps_gpu_architecture,
                },
            )
        except (OSError, RuntimeError, ValueError) as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2
        print(f"accepted={blend['accepted']} phase={blend['completed_phase']} audit={run_dir / 'package' / 'multispecies_blend_audit.json'}")
        return 0 if blend["accepted"] else 2
    try:
        source_package, portable = resolve_build_package(
            package_dir=getattr(args, "package_dir", None),
            chemistry_package=getattr(args, "chemistry_package", None),
            extraction_root=run_dir / ".cpgpkg",
        )
    except (OSError, RuntimeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    system_label = args.system_label or infer_system_label(source_package)
    if portable and not args.system_label:
        system_label = str(portable.get("system_name") or system_label)
    normalized_path = source_package / "normalized_chemical_input.json"
    normalized = read_json(normalized_path) if normalized_path.is_file() else {}
    ordinary_mode = normalized.get("polymer_mode") == "ordinary_polymer"
    if ordinary_mode and (requested_window is not None or selector_policy != "window"):
        raise SelectorFailure("invalid_input", "ordinary polymers do not use site selection")
    ordinary_dry2d_mode = ordinary_mode and not bulk3d_mode
    target_path = source_package / "target_system.json"
    stored_target = None
    if target_path.is_file():
        stored_target = TargetSystem.from_payload(read_json(target_path))
    scale: dict[str, int] = {}
    for argument, attribute in (
        ("--chains", "chains"),
        ("--cus-per-chain", "cus_per_chain"),
        ("--crosslinks", "crosslinks"),
    ):
        explicit = getattr(args, attribute)
        stored = getattr(stored_target, attribute) if stored_target else None
        if (
            explicit is not None
            and stored is not None
            and explicit != stored
            and not (ordinary_dry2d_mode and attribute == "chains")
        ):
            print(
                f"error: {argument}={explicit} conflicts with the chemistry "
                f"package target contract ({stored})",
                file=sys.stderr,
            )
            return 2
        resolved = explicit if explicit is not None else stored
        if resolved is None and ordinary_mode and attribute == "crosslinks":
            resolved = 0
        if resolved is None:
            print(
                f"error: {argument} is required because {target_path} does not "
                "provide a stored system scale",
                file=sys.stderr,
            )
            return 2
        scale[attribute] = int(resolved)
    chains = scale["chains"]
    cus_per_chain = scale["cus_per_chain"]
    crosslinks = scale["crosslinks"]
    explicit_box_height = getattr(args, "box_height_nm", None)
    explicit_box = getattr(args, "box_nm", None)
    stored_box_height = stored_target.box_height_nm if stored_target else None
    if (
        explicit_box_height is not None
        and stored_box_height is not None
        and abs(float(explicit_box_height) - float(stored_box_height)) > 1.0e-9
        and explicit_box is None
        and not ordinary_dry2d_mode
    ):
        print(
            f"error: --box-height-nm={explicit_box_height} conflicts with the "
            f"chemistry package target contract ({stored_box_height})",
            file=sys.stderr,
        )
        return 2
    box_height_nm = float(
        explicit_box_height
        if explicit_box_height is not None
        else stored_box_height
        if stored_box_height is not None
        else 12.0
    )
    stored_box = stored_target.box_lengths_nm if stored_target else None
    if bulk3d_mode:
        box_nm = tuple(float(value) for value in (explicit_box or stored_box or ()))
        if len(box_nm) != 3 or any(value <= 0.0 for value in box_nm):
            print(
                "error: bulk3d-build requires --box-nm X Y Z or a stored "
                "periodic_3d_bulk target contract",
                file=sys.stderr,
            )
            return 2
        if stored_box and explicit_box and any(
            abs(float(a) - float(b)) > 1.0e-9
            for a, b in zip(explicit_box, stored_box)
        ):
            print(
                f"error: --box-nm={tuple(explicit_box)} conflicts with the "
                f"chemistry package target contract ({stored_box})",
                file=sys.stderr,
            )
            return 2
        if args.candidate_count != 1:
            print(
                "error: bulk3d-build currently performs one selector search per "
                "run; use --candidate-count 1 and distinct --run-dir values for "
                "independent bulk candidates",
                file=sys.stderr,
            )
            return 2
    else:
        box_nm = (
            tuple(float(value) for value in explicit_box)
            if explicit_box is not None
            else None
        )
        if box_nm is not None:
            if len(box_nm) != 3 or any(value <= 0.0 for value in box_nm):
                print(
                    "error: dry2d-build --box-nm requires three positive lengths",
                    file=sys.stderr,
                )
                return 2
            if (
                explicit_box_height is not None
                and abs(float(explicit_box_height) - box_nm[2]) > 1.0e-9
            ):
                print(
                    "error: dry2d-build --box-nm Z must equal --box-height-nm",
                    file=sys.stderr,
                )
                return 2
            box_height_nm = box_nm[2]
    bulk3d_strict_pair_cap = getattr(args, "bulk3d_strict_pair_cap", None)
    if bulk3d_mode and not ordinary_mode:
        pair_failure_category = "infeasible_configuration"
        try:
            target = build_target_system(
                source_package, chains=chains, cus_per_chain=cus_per_chain,
                crosslinks=crosslinks, system_label=system_label,
                box_height_nm=box_height_nm, geometry_mode=geometry_mode,
                box_lengths_nm=box_nm,
            )
            pair_contract = bulk3d_pair_contract(
                chains=chains,
                crosslinks=crosslinks,
                eligible_sites_per_chain=target.eligible_sites_per_chain,
                strict_pair_cap=bulk3d_strict_pair_cap,
            )
            existing_completion = run_dir / "package" / "bulk3d_completion_audit.json"
            existing_plan = run_dir / "package" / "membrane_build_audit.json"
            if (
                bulk3d_strict_pair_cap is not None
                and existing_completion.is_file()
                and read_json(existing_completion).get("accepted") is True
            ):
                if not existing_plan.is_file():
                    pair_failure_category = "cached_plan_incompatible"
                    raise ValueError("existing completed bulk3d run lacks selector plan for strict cap verification")
                prior_max = (read_json(existing_plan).get("balance") or {}).get("chain_pair_max")
                if prior_max is None or int(prior_max) > bulk3d_strict_pair_cap:
                    pair_failure_category = "cached_plan_incompatible"
                    raise ValueError(
                        "existing completed bulk3d run is incompatible with "
                        f"strict pair cap {bulk3d_strict_pair_cap}: prior max={prior_max}"
                    )
            write_json(run_dir / "bulk3d_pair_preflight_audit.json", {
                "created_at": utc_timestamp(),
                "accepted": True,
                "failure_category": None,
                "pair_rule_contract": pair_contract,
            })
        except (KeyError, OSError, ValueError, ZeroDivisionError) as exc:
            write_json(run_dir / "bulk3d_pair_preflight_audit.json", {
                "created_at": utc_timestamp(),
                "accepted": False,
                "failure_category": pair_failure_category,
                "reason": str(exc),
                "requested": {"chains": chains, "cus_per_chain": cus_per_chain,
                              "crosslinks": crosslinks, "strict_pair_cap": bulk3d_strict_pair_cap},
            })
            print(f"error: bulk3d preflight: {exc}", file=sys.stderr)
            return 2
    if (
        not ordinary_mode
        and args.anneal_until_energy_saturated
        and not args.execute_formal_annealing
    ):
        print(
            "error: --anneal-until-energy-saturated requires "
            "--execute-formal-annealing",
            file=sys.stderr,
        )
        return 2
    annealing_energy_search_options = {
        "completed_cycles": 2,
        "min_cycles": args.annealing_min_cycles,
        "max_cycles": args.annealing_max_cycles,
        "patience": args.annealing_patience,
        "energy_tolerance_per_atom": (
            args.annealing_energy_tolerance_per_atom
        ),
        "pressure_bar": args.annealing_pressure_bar,
        "high_temperature_k": args.annealing_high_temperature,
        "ntomp": runtime_resources["effective_gromacs_ntomp"],
        "maxh_per_segment": args.annealing_maxh_per_segment,
    }
    candidate_count = 1 if ordinary_mode else args.candidate_count
    selector_distance_policy = (
        "topology_only_experimental"
        if selector_policy == "topology-only"
        else selector_policy
    )
    if candidate_count > 1:
        summary = run_generic_dry2d_candidate_set(
            source_package=source_package,
            target_run_dir=run_dir,
            system=system_label,
            chains=chains,
            cus_per_chain=cus_per_chain,
            crosslinks=crosslinks,
            box_height_nm=box_height_nm,
            box_nm=box_nm,
            candidate_index=args.candidate_index,
            candidate_count=candidate_count,
            execute_topology=args.execute_topology,
            execute_cleanup=args.execute_cleanup,
            execute_formal_annealing=args.execute_formal_annealing,
            anneal_until_energy_saturated=args.anneal_until_energy_saturated,
            annealing_energy_search_options=annealing_energy_search_options,
            execute_first_relaxation=False if args.skip_first_relaxation else None,
            min_successful_candidates=args.min_successful_candidates,
            uniformity_report_only=getattr(args, "uniformity_report_only", False),
            gmx_executable=args.gmx_command,
            lammps_command=args.lammps_command,
            lammps_cpu_command=args.lammps_cpu_command,
            mpiexec_command=args.mpiexec_command,
            lammps_acceleration=args.lammps_acceleration,
            lammps_gpu_id=args.lammps_gpu_id,
            lammps_gpu_architecture=args.lammps_gpu_architecture,
            request_gpu=not args.cpu_only,
            gromacs_ntomp=runtime_resources["effective_gromacs_ntomp"],
            lammps_ranks=runtime_resources["effective_lammps_ranks"],
            runtime_resource_options=runtime_resources,
            original_cli_tokens=tuple(sys.argv[1:]),
            selector_distance_policy=selector_distance_policy,
            selector_distance_window_A=selector_distance_window_A,
        )
        print(
            f"accepted={summary['accepted']} "
            f"attempted={summary['candidate_count_attempted']} "
            f"audit={run_dir / 'dry2d_candidate_set_summary.json'}"
        )
        if not summary["accepted"]:
            failure = (summary.get("candidate_set_selection") or {}).get("primary_candidate_failure")
            if failure:
                print(
                    f"first candidate failure ({failure['primary_failure_code']}): "
                    f"{failure['primary_failure_message']}",
                    file=sys.stderr,
                )
        return 0 if summary["accepted"] else 2

    result = run_one_dry2d_system(
        system_label,
        run_root=run_dir.parent,
        chains=chains,
        cus_per_chain=cus_per_chain,
        crosslinks=crosslinks,
        box_height_nm=box_height_nm,
        candidate_index=args.candidate_index,
        execute_topology=args.execute_topology,
        execute_cleanup=args.execute_cleanup,
        execute_formal_annealing=args.execute_formal_annealing,
        anneal_until_energy_saturated=args.anneal_until_energy_saturated,
        annealing_energy_search_options=annealing_energy_search_options,
        execute_first_relaxation=False if args.skip_first_relaxation else None,
        min_successful_candidates=args.min_successful_candidates,
        uniformity_report_only=getattr(args, "uniformity_report_only", False),
        gmx_executable=args.gmx_command,
        lammps_command=args.lammps_command,
        lammps_cpu_command=args.lammps_cpu_command,
        mpiexec_command=args.mpiexec_command,
        lammps_acceleration=args.lammps_acceleration,
        lammps_gpu_id=args.lammps_gpu_id,
        lammps_gpu_architecture=args.lammps_gpu_architecture,
        request_gpu=not args.cpu_only,
        gromacs_ntomp=runtime_resources["effective_gromacs_ntomp"],
        lammps_ranks=runtime_resources["effective_lammps_ranks"],
        runtime_resource_options=runtime_resources,
        package_dir_override=run_dir / "package",
        source_package=source_package,
        target_run_dir=run_dir,
        original_cli_tokens=tuple(sys.argv[1:]),
        geometry_mode=geometry_mode,
        box_nm=box_nm,
        selector_distance_policy=selector_distance_policy,
        selector_distance_window_A=selector_distance_window_A,
        bulk3d_strict_pair_cap=bulk3d_strict_pair_cap,
    )
    completion_name = (
        "bulk3d_completion_audit.json"
        if bulk3d_mode
        else "dry2d_completion_audit.json"
    )
    print(
        f"accepted={result['accepted']} "
        f"target={run_dir / 'target_system.json'} "
        f"audit={run_dir / 'package' / completion_name}"
    )
    return 0 if result["accepted"] else 2


def cmd_bulk3d_build(args: argparse.Namespace) -> int:
    args.geometry_mode = "periodic_3d_bulk"
    return cmd_dry2d_build(args)


def cmd_build_status(args: argparse.Namespace) -> int:
    from .build_status import inspect_build_status

    if not Path(args.run_dir).is_dir():
        print(f"error: run directory does not exist: {args.run_dir}", file=sys.stderr)
        return 2
    result = inspect_build_status(Path(args.run_dir))
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


def cmd_validate_membrane_release(args: argparse.Namespace) -> int:
    from .membrane_release import validate_membrane_release

    resolved = resolve_md_runtime(gmx=args.gmx_command)
    executable = resolved["tools"]["gmx"].get("executable") or args.gmx_command or "gmx"
    report = validate_membrane_release(
        Path(args.gro), Path(args.top), Path(args.mdp), gmx=executable
    )
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0 if report["accepted"] else 2


def cmd_package_export(args: argparse.Namespace) -> int:
    try:
        result = export_cpgpkg(
            Path(args.package_dir),
            Path(args.out).resolve() if args.out else None,
            system_name=args.system_name,
            require_topology_probe=not args.allow_missing_topology_probe,
        )
    except (OSError, RuntimeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(
        f"accepted=True package={result['archive']} "
        f"package_id={result['package_id']} sha256={result['archive_sha256']}"
    )
    return 0


def cmd_package_validate(args: argparse.Namespace) -> int:
    result = validate_cpgpkg(Path(args.chemistry_package))
    print(
        f"accepted={result['accepted']} package_id={result.get('package_id')} "
        f"system={result.get('system_name')} files={result.get('file_count')} "
        f"warnings={len(result.get('warnings', []))}"
    )
    for warning in result.get("warnings", []):
        print(f"warning: {warning}", file=sys.stderr)
    for failure in result["failures"]:
        print(f"failure: {failure}", file=sys.stderr)
    return 0 if result["accepted"] else 2


def cmd_bulk3d_audit_existing(args: argparse.Namespace) -> int:
    resolved = resolve_md_runtime(gmx=args.gmx_command)
    gmx_executable = resolved["tools"]["gmx"].get("executable")
    if not gmx_executable:
        print("error: no GROMACS executable could be resolved", file=sys.stderr)
        return 2
    audit = audit_existing_bulk3d_run(
        Path(args.package_dir),
        gmx_executable=str(gmx_executable),
        recover_completion=not args.no_recover_completion,
    )
    print(
        f"accepted={audit['accepted']} "
        f"failed={','.join(audit['failed_checks']) or 'none'} "
        f"dynamics_reexecuted={audit['dynamics_reexecuted']} "
        f"audit={Path(args.package_dir).resolve() / 'bulk3d_existing_run_verification_audit.json'}"
    )
    return 0 if audit["accepted"] else 2


def cmd_annealing_energy_search(args: argparse.Namespace) -> int:
    audit = run_annealing_energy_search(
        Path(args.source_dir),
        Path(args.run_dir),
        topology=Path(args.topology) if args.topology else None,
        seed_gro=Path(args.seed_gro) if args.seed_gro else None,
        seed_cpt=Path(args.seed_cpt) if args.seed_cpt else None,
        baseline_em_log=Path(args.baseline_em_log) if args.baseline_em_log else None,
        baseline_em_gro=Path(args.baseline_em_gro) if args.baseline_em_gro else None,
        completed_cycles=args.completed_cycles,
        min_cycles=args.min_cycles,
        max_cycles=args.max_cycles,
        patience=args.patience,
        energy_tolerance_per_atom=args.energy_tolerance_per_atom,
        pressure_bar=args.pressure_bar,
        high_temperature_k=args.high_temperature,
        gmx_executable=args.gmx_command,
        ntomp=args.ntomp,
        request_gpu=not args.cpu_only,
        maxh_per_segment=args.maxh_per_segment,
        execute=args.execute,
    )
    print(
        f"accepted={audit['accepted']} status={audit['status']} "
        f"best_energy={audit['best_energy_kj_mol']} "
        f"cycles={len(audit['cycles'])} "
        f"audit={Path(args.run_dir).resolve() / 'annealing_energy_saturation_audit.json'}"
    )
    return 0 if audit["accepted"] or not args.execute else 2


def cmd_copolymer_cu_state_typing(args: argparse.Namespace) -> int:
    if args.foyer_python:
        discovered_python = shutil.which(args.foyer_python)
        foyer_python = str(
            Path(discovered_python or args.foyer_python).expanduser().resolve()
        )
    else:
        foyer_python = str(Path(sys.executable).resolve())
    foyer_xml = (
        str(Path(args.foyer_xml).expanduser().resolve())
        if args.foyer_xml
        else None
    )
    audit = write_cu_state_typing_contexts(
        Path(args.package_dir).resolve(),
        run_foyer=args.run_foyer,
        foyer_python=foyer_python,
        foyer_xml=foyer_xml,
        reference_rtp_dir=Path(args.reference_rtp_dir).resolve()
        if args.reference_rtp_dir
        else None,
    )
    projection_path = Path(args.package_dir).resolve() / "cu_state_projected_atom_types_audit.json"
    projection = read_json(projection_path) if projection_path.exists() else {}
    print(
        f"accepted={audit['accepted']} foyer_run={audit['foyer_run']} "
        f"projected_atoms={projection.get('projected_atom_count')} "
        f"missing_types={projection.get('missing_atom_type_count')} "
        f"audit={Path(args.package_dir).resolve() / 'cru_neighborhood_typing' / 'cru_neighborhood_typing_plan.json'}"
    )
    return 0 if audit["accepted"] and (not args.run_foyer or projection.get("success")) else 2


def cmd_copolymer_cu_state_bonded_coverage(args: argparse.Namespace) -> int:
    audit = write_cu_state_bonded_coverage(
        Path(args.package_dir),
        source_forcefield=(
            Path(args.source_forcefield).resolve()
            if args.source_forcefield
            else None
        ),
    )
    if (
        not audit["accepted"]
        and args.missing_parameter_policy == "ligpargen-provisional"
    ):
        provisional = generate_ligpargen_provisional_parameters(
            Path(args.package_dir),
            coverage=audit,
            ligpargen_command=args.ligpargen_command,
            bossdir=args.ligpargen_bossdir,
            radius=args.ligpargen_fragment_radius,
            max_atoms=args.ligpargen_max_atoms,
            max_contexts=args.ligpargen_max_contexts,
        )
        print(
            f"ligpargen_provisional_accepted={provisional['accepted']} "
            f"applied_rows={provisional['applied_row_count']} "
            f"audit={Path(args.package_dir).resolve() / 'ligpargen_provisional' / 'accepted_parameters.json'}"
        )
        if provisional["accepted"]:
            audit = write_cu_state_bonded_coverage(
                Path(args.package_dir),
                source_forcefield=(
                    Path(args.source_forcefield).resolve()
                    if args.source_forcefield else None
                ),
            )
    print(
        f"accepted={audit['accepted']} models={audit['model_count']} "
        f"unique_requirements={audit['unique_requirement_count']} "
        f"unresolved={audit['unresolved_unique_requirement_count']} "
        f"audit={Path(args.package_dir).resolve() / 'cu_state_bonded_coverage.json'}"
    )
    return 0 if audit["accepted"] else 2


def cmd_copolymer_uncrosslinked_pack(args: argparse.Namespace) -> int:
    audit = pack_uncrosslinked_chains(
        system=args.system_label,
        chain_pdb=Path(args.chain_pdb),
        output_gro=Path(args.output_gro),
        chain_count=args.chains,
        cus_per_chain=args.cus_per_chain,
        box_nm=tuple(args.box_nm),
        minimum_interchain_distance_nm=args.min_distance,
        maximum_trials_per_chain=args.max_trials,
        random_seed=args.seed,
        chain_audit=Path(args.chain_audit) if args.chain_audit else None,
        require_chain_audit=not args.allow_unvalidated_chain,
    )
    print(
        f"accepted={audit['accepted']} chains={audit['chain_count']} "
        f"cus_per_chain={audit['cus_per_chain']} atoms={audit['atom_count']} "
        f"minimum_interchain_distance_nm={audit['minimum_interchain_distance_nm']} "
        f"output={audit['output_gro']}"
    )
    return 0 if audit["accepted"] else 2


def cmd_copolymer_polyconf_topology_probe(args: argparse.Namespace) -> int:
    audit = run_polyconf_topology_probe(
        Path(args.package_dir),
        gmx_executable=args.gmx,
        system=args.system_label,
        cus_per_chain=args.cus_per_chain,
    )
    print(
        f"accepted={audit['accepted']} atoms={audit['atom_count']} "
        f"inter_residue_bonds={audit['written_inter_residue_bond_count']}/"
        f"{audit['expected_inter_residue_bond_count']} "
        f"charge={audit['chain_charge']:.8f} "
        f"pdb2gmx={audit['pdb2gmx']['returncode']} "
        f"grompp={audit['grompp']['returncode']} "
        f"audit={Path(args.package_dir).resolve() / 'polyconf_topology_probe_audit.json'}"
    )
    return 0 if audit["accepted"] else 2


def cmd_copolymer_cu_state_resp(args: argparse.Namespace) -> int:
    if args.equivalence_only:
        audit = write_cu_state_resp_equivalence(Path(args.package_dir))
        print(
            f"accepted={audit['accepted']} groups={audit['group_count']} "
            f"audit={Path(args.package_dir).resolve() / 'cu_state_resp_equivalent_atoms.json'}"
        )
        return 0 if audit["accepted"] else 2
    audit = run_cu_state_resp(
        Path(args.package_dir),
        execute=args.execute,
        orca_executable=args.orca,
        max_parallel=args.max_parallel,
        models=tuple(args.model) if args.model else None,
        nprocs_override=args.nprocs_override,
        allow_optimization_resp_only=tuple(args.allow_optimization_resp_only or ()),
        reuse_equivalent_from=(
            Path(args.reuse_equivalent_from).resolve()
            if args.reuse_equivalent_from
            else None
        ),
        allow_legacy_terminal_charge_completion=(
            getattr(args, "allow_legacy_terminal_charge_completion", False)
        ),
        allow_unaccepted_bonded_coverage=getattr(
            args, "allow_unaccepted_bonded_coverage", False
        ),
        skip_completed_models=getattr(args, "resume_completed", False),
        backend=getattr(args, "qm_backend", "auto"),
        qm_python=getattr(args, "qm_python", None),
        xtb_executable=getattr(args, "xtb", None),
        memory_mb=getattr(args, "qm_memory_mb", 64000),
        gpu_headroom_mb=getattr(args, "gpu_headroom_mb", 512),
        run_frequency=getattr(args, "freq", "yes") == "yes",
    )
    print(
        f"success={audit['success']} production_ready={audit['production_ready']} "
        f"charge_rows={audit['charge_row_count']} "
        f"uncovered={audit['uncovered_projected_atom_count']} "
        f"audit={Path(args.package_dir).resolve() / 'cu_state_resp_fit_audit.json'}"
    )
    if not audit["success"]:
        return 2
    normalized_path = Path(args.package_dir) / "normalized_chemical_input.json"
    normalized = read_json(normalized_path) if normalized_path.is_file() else {}
    if normalized.get("force_field_backend") in SUPPORTED_ACADEMIC_OPLS_BACKENDS:
        backend = normalized["force_field_backend"]
        backend_root = backend_root_name(backend)
        package = apply_resp_charges_to_ligpargen_full_package(
            Path(args.package_dir)
        )
        print(
            f"academic_opls_resp_projection_success={package['success']} "
            f"backend={backend} "
            f"forcefield_dir={package['forcefield_dir']} "
            f"audit={Path(args.package_dir).resolve() / backend_root / 'resp_charge_projection_audit.json'}"
        )
        return 0 if package["success"] else 2
    package = write_cu_state_gromacs_package(Path(args.package_dir))
    print(
        f"gromacs_package_success={package['success']} "
        f"forcefield_dir={package['forcefield_dir']} "
        f"audit={Path(args.package_dir).resolve() / 'cu_state_gromacs_forcefield_package_audit.json'}"
    )
    return 0 if package["success"] else 2


def cmd_copolymer_cu_state_resp_reuse(args: argparse.Namespace) -> int:
    target_package = Path(args.target_package).resolve()
    audit = reuse_constrained_resp_charges_by_source_atom(
        Path(args.source_package), target_package
    )
    package = apply_resp_charges_to_ligpargen_full_package(target_package)
    print(
        f"accepted={audit['accepted']} "
        f"charge_rows={audit['migrated_charge_row_count']} "
        f"forcefield_dir={package['forcefield_dir']} "
        f"audit={target_package / 'cu_state_resp_charge_reuse_audit.json'}"
    )
    return 0 if audit["accepted"] and package["success"] else 2


def cmd_copolymer_cu_state_forcefield(args: argparse.Namespace) -> int:
    audit = write_cu_state_forcefield_draft(Path(args.package_dir))
    print(
        f"success={audit['success']} production_ready={audit['production_ready']} "
        f"residue_count={audit['residue_count']} "
        f"audit={Path(args.package_dir).resolve() / 'cu_state_forcefield' / 'cu_state_forcefield_draft_audit.json'}"
    )
    return 0 if audit["success"] else 2


def cmd_copolymer_cu_state_gromacs_package(args: argparse.Namespace) -> int:
    audit = write_cu_state_gromacs_package(Path(args.package_dir))
    print(
        f"success={audit['success']} forcefield_dir={audit['forcefield_dir']} "
        f"missing_atomtypes={len(audit['missing_atomtype_rows'])} "
        f"audit={Path(args.package_dir).resolve() / 'cu_state_gromacs_forcefield_package_audit.json'}"
    )
    return 0 if audit["success"] else 2


def cmd_copolymer_stage1_gate(args: argparse.Namespace) -> int:
    audit = write_chemistry_stage_gate(
        Path(args.package_dir),
        Path(args.topology_audit),
        expected_chains=args.chains,
        expected_cus_per_chain=args.cus_per_chain,
        expected_crosslinks=args.crosslinks,
        out_path=Path(args.out) if args.out else None,
    )
    print(
        f"accepted={audit['accepted_for_formal_dry2d_build']} "
        f"failed={','.join(audit['failed_checks']) or 'none'} "
        f"package={Path(args.package_dir).resolve()}"
    )
    return 0 if audit["accepted_for_formal_dry2d_build"] else 2


def cmd_copolymer_topology(args: argparse.Namespace) -> int:
    audit = run_copolymer_topology(
        Path(args.package_dir), gmx_executable=args.gmx
    )
    target = audit["target"]
    print(
        f"success={audit['success']} "
        f"minimal={audit['minimal']['success']} "
        f"target_special_bonds={target.get('special_bonds', {}).get('checked_count', 0)} "
        f"target_missing={target.get('special_bonds', {}).get('missing_count', 200)} "
        f"suitability={audit.get('forcefield_suitability', {}).get('status', 'unknown')} "
        f"production_ready={audit.get('forcefield_suitability', {}).get('production_ready', False)} "
        f"audit={Path(args.package_dir).resolve() / 'copolymer_topology_audit.json'}"
    )
    return 0 if audit["success"] else 2


def cmd_copolymer_cleanup(args: argparse.Namespace) -> int:
    audit = run_copolymer_cleanup(
        Path(args.package_dir),
        gmx_executable=args.gmx,
        jobs=args.jobs,
        ntomp=args.ntomp,
        request_gpu=not args.cpu_only,
        lammps_command=args.lammps,
        mpiexec_command=args.mpiexec,
        lammps_ranks=args.lammps_ranks,
    )
    final = audit["acceptance"]
    print(
        f"accepted={audit['accepted']} missing_params={final['missing_params']} "
        f"bond_fail={final['bond_fail_count']} piercing={final['piercing_count']} "
        f"angle_fail={final['angle_fail_count']} "
        f"planarity_fail={final['planarity_failure_count']} Fmax={final['Fmax']}"
    )
    return 0 if audit["accepted"] else 2


def cmd_environment_audit(args: argparse.Namespace) -> int:
    audit = write_environment_audit(
        Path(args.package_dir),
        orca_executable=args.orca,
        gmx_executable=args.gmx,
        lammps_executable=args.lammps,
        multiwfn_executable=args.multiwfn,
    )
    print(
        f"success={audit['success']} gpu_visible={audit['gpu']['visible']} "
        f"audit={Path(args.package_dir).resolve() / 'environment_audit.json'}"
    )
    return 0 if audit["success"] else 2


def cmd_doctor(args: argparse.Namespace) -> int:
    out = Path(args.out).resolve()
    report = write_doctor_report(
        out,
        profile=args.profile,
        orca=args.orca,
        gmx=args.gmx,
        lammps=args.lammps,
        mpiexec=args.mpiexec,
        strict=args.strict,
        require_active_env_tools=args.require_active_env_tools,
        require_managed_env_tools=args.require_managed_env_tools,
        allow_system_gmx=args.allow_system_gmx,
    )
    identity = report["identity"]
    print(
        f"CrossParGen={identity['imported_version']} source={identity['source_root']} "
        f"python={report['runtime']['python_executable']}"
    )
    for group in ("python_packages", "executables", "bundled_components"):
        for key, item in report[group].items():
            if item["status"] in {"fail", "warn"} or item.get("required"):
                location = item.get("origin") or item.get("executable") or "not found"
                version = item.get("version")
                suffix = f" version={version}" if version else ""
                print(f"{item['status']:>4} {key}: {location}{suffix}")
    for warning in report["warnings"]:
        print(f"warn {warning}: {identity['message']}")
    for failure in report["failures"]:
        print(f"failure {failure}")
    print(
        f"success={report['success']} profile={report['profile']} "
        f"failures={len(report['failures'])} warnings={len(report['warnings'])} "
        f"audit={out}"
    )
    return 0 if report["success"] else 2


def cmd_bootstrap_gromacs(args: argparse.Namespace) -> int:
    source_root = Path(__file__).resolve().parent.parent
    result = run_gromacs_bootstrap(
        out=Path(args.out).resolve(),
        execute=args.execute,
        gmx=args.gmx,
        gromacs_module=args.gromacs_module,
        cuda_root=args.cuda_root,
        cuda_module=args.cuda_module,
        prefix=Path(args.prefix).expanduser().resolve() if args.prefix else None,
        force_source_build=args.force_source_build,
        work_dir=Path(args.work_dir).expanduser().resolve() if args.work_dir else None,
        jobs=args.jobs,
        source_root=source_root,
        source_archive=(
            Path(args.source_archive).expanduser().resolve()
            if args.source_archive
            else None
        ),
    )
    print(
        f"success={result['success']} status={result['status']} "
        f"strategy={result.get('strategy')} blocker={result.get('blocker')} "
        f"audit={Path(args.out).resolve()}"
    )
    return 0 if result["success"] else 2


def cmd_slurm_bundle(args: argparse.Namespace) -> int:
    source_root = Path(__file__).resolve().parent.parent
    try:
        result = create_slurm_bundle(
            out=Path(args.out),
            source_root=source_root,
            main_prefix=Path(args.main_prefix) if args.main_prefix else None,
            qm_prefix=Path(args.qm_prefix) if args.qm_prefix else None,
            lammps_prefix=Path(args.lammps_prefix) if args.lammps_prefix else None,
            conda_pack=args.conda_pack,
            force=args.force,
        )
    except (FileExistsError, RuntimeError) as exc:
        print(f"CrossParGen: Slurm bundle creation failed: {exc}", file=sys.stderr)
        return 2
    print(
        f"success={result['success']} bundle={result['bundle']} "
        f"size_bytes={result['bundle_size_bytes']} "
        f"audit={result['bundle']}.audit.json"
    )
    return 0


def cmd_copolymer_regression(args: argparse.Namespace) -> int:
    audit = run_copolymer_regressions(Path(args.run_dir))
    print(
        f"passed={audit['passed']} "
        f"audit={Path(args.run_dir).resolve() / 'package' / 'regression_audit.json'}"
    )
    return 0 if audit["passed"] else 2


def cmd_copolymer_verify(args: argparse.Namespace) -> int:
    audit = verify_copolymer_goal(Path(args.package_dir))
    failed = [row["index"] for row in audit["requirements"] if not row["passed"]]
    print(
        f"passed={audit['passed']} failed_requirements={failed} "
        f"audit={Path(args.package_dir).resolve() / 'goal_20260724_0_completion_audit.json'}"
    )
    return 0 if audit["passed"] else 2


def cmd_pe_aromatic_resp(args: argparse.Namespace) -> int:
    audit = run_pe_aromatic_resp(
        Path(args.package_dir),
        execute=args.execute,
        orca_executable=args.orca,
        max_parallel=args.max_parallel,
        models=tuple(args.model) if args.model else None,
        nprocs_override=args.nprocs_override,
    )
    print(f"success={audit['success']} audit={Path(args.package_dir).resolve() / 'resp_fit_audit.json'}")
    return 0 if audit["success"] else 2


def cmd_pe_aromatic_forcefield(args: argparse.Namespace) -> int:
    audit = generate_pe_aromatic_forcefield(Path(args.package_dir))
    print(f"success={audit['success']} audit={Path(args.package_dir).resolve() / 'forcefield_generation_audit.json'}")
    return 0 if audit["success"] else 2


def cmd_pe_aromatic_build(args: argparse.Namespace) -> int:
    audit = build_target_structure(Path(args.package_dir))
    print(f"success={audit['success']} raw_pdb={audit['raw_pdb']}")
    return 0 if audit["success"] else 2


def cmd_pe_aromatic_topology(args: argparse.Namespace) -> int:
    audit = run_pe_aromatic_topology(Path(args.package_dir), gmx_executable=args.gmx)
    print(
        f"success={audit['success']} expected_special_bonds={audit['special_bonds']['expected_count']} "
        f"missing={audit['special_bonds']['missing_count']} "
        f"audit={Path(args.package_dir).resolve() / 'pdb2gmx_special_bond_check.json'}"
    )
    return 0 if audit["success"] else 2


def cmd_pe_aromatic_cleanup(args: argparse.Namespace) -> int:
    audit = run_pe_aromatic_cleanup(
        Path(args.package_dir),
        gmx_executable=args.gmx,
        jobs=args.jobs,
        ntomp=args.ntomp,
        request_gpu=not args.cpu_only,
    )
    final = audit["acceptance"]
    print(
        f"accepted={audit['accepted']} missing_params={final['missing_params']} "
        f"bond_fail={final['bond_fail_count']} piercing={final['piercing_count']} Fmax={final['Fmax']}"
    )
    return 0 if audit["accepted"] else 2


def cmd_pe_aromatic_verify(args: argparse.Namespace) -> int:
    audit = verify_pe_aromatic_goal(Path(args.package_dir))
    failed = [row["index"] for row in audit["requirements"] if not row["passed"]]
    print(
        f"passed={audit['passed']} failed_requirements={failed} "
        f"audit={Path(args.package_dir).resolve() / 'goal_20260723_0_completion_audit.json'}"
    )
    return 0 if audit["passed"] else 2


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="crosspargen")
    parser.add_argument("--project-root", default=None)
    sub = parser.add_subparsers(dest="command", required=True)

    audit = sub.add_parser("audit-references", help="Read-only audit of validated reference workflow evidence")
    audit.add_argument("--project-root", default=None)
    audit.add_argument("--out", default="runs/reference_evidence_audit.json")
    audit.set_defaults(func=cmd_audit_references)

    init = sub.add_parser("init-run", help="Create a mainline run directory and manifest")
    init.add_argument("--project-root", default=None)
    init.add_argument("--name", required=True)
    init.add_argument("--runs-dir", default="runs")
    init.set_defaults(func=cmd_init_run)

    blueprints = sub.add_parser("write-blueprints", help="Write auditable workflow stage specifications")
    blueprints.add_argument("--out-dir", default="runs/workflow_blueprints")
    blueprints.set_defaults(func=cmd_write_blueprints)

    show = sub.add_parser("show-workflows", help="Print the current mainline workflow stage table")
    show.set_defaults(func=cmd_show_workflows)

    capabilities = sub.add_parser(
        "show-capabilities",
        help="Print the supported architecture/reaction/force-field matrix",
    )
    capabilities.add_argument("--out", default=None)
    capabilities.set_defaults(func=cmd_show_capabilities)

    snapshot = sub.add_parser("snapshot-references", help="Copy key reference evidence into a mainline run directory with SHA256 records")
    snapshot.add_argument("--project-root", default=None)
    snapshot.add_argument("--out-dir", default="runs/reference_snapshot")
    snapshot.set_defaults(func=cmd_snapshot_references)

    specbond = sub.add_parser("check-specbond", help="Check expected special bonds in a GROMACS topology")
    specbond.add_argument("--top", required=True)
    specbond.add_argument("--insertion", required=True)
    specbond.add_argument("--out-csv", required=True)
    specbond.add_argument("--summary-json", required=True)
    specbond.add_argument("--mapping-json")
    specbond.add_argument("--endpoint", action="append", default=[])
    specbond.set_defaults(func=cmd_check_specbond)

    cleanup = sub.add_parser("evaluate-cleanup", help="Normalize and evaluate final cleanup QC from JSON or CSV")
    cleanup.add_argument("--summary", required=True)
    cleanup.add_argument("--out", required=True)
    cleanup.add_argument("--fmax-limit", type=float, default=500.0)
    cleanup.set_defaults(func=cmd_evaluate_cleanup)

    native = sub.add_parser("audit-native-regressions", help="Run mainline native checks against PS-DVB and 20260702 reference outputs")
    native.add_argument("--project-root", default=None)
    native.add_argument("--out-dir", default="runs/native_regression_audit")
    native.set_defaults(func=cmd_audit_native_regressions)

    chem = sub.add_parser("chem-input", help="Normalize polymer CRU/crosslink chemical input and write auditable planning files")
    chem.add_argument("--name", default="PE")
    chem.add_argument("--CRU", "--cru", dest="cru", required=True)
    chem.add_argument("--crosslink-fragment", default=None)
    chem.add_argument("--out-dir", required=True)
    chem.add_argument("--head-cap", default="H")
    chem.add_argument("--tail-cap", default="H")
    chem.add_argument("--resp-head-cap", default="CH3")
    chem.add_argument("--resp-tail-cap", default="CH3")
    chem.add_argument("--run-foyer", action="store_true", help="Attempt Foyer atom typing on the generated PE oligomer")
    chem.add_argument("--foyer-python", default=None, help="Python executable containing foyer/parmed/openmm; defaults to current Python")
    chem.add_argument("--foyer-xml", default=None, help="Explicit Foyer XML force-field file; defaults to detected OPLS-AA XML")
    chem.set_defaults(func=cmd_chem_input)

    copolymer = sub.add_parser(
        "copolymer-input",
        help="Build ordered multi-CU ordinary/crosslinked models and run auditable Foyer atom typing",
    )
    copolymer.add_argument("--name", required=True)
    copolymer.add_argument(
        "--CRU",
        "--cru",
        dest="cru",
        nargs="+",
        default=None,
        help="Ordered constitutional-unit SMILES; each CU must contain two polymer ports",
    )
    copolymer.add_argument(
        "--CRU-block",
        dest="cru_blocks",
        action="append",
        nargs="+",
        default=None,
        help=argparse.SUPPRESS,
    )
    copolymer.add_argument(
        "--CRU-repeat",
        "--cru-repeat",
        dest="cru_repeat",
        type=int,
        nargs="+",
        default=None,
        help="Repeat count for each indexed --CRU0/--CRU1 block, in block order.",
    )
    copolymer.add_argument(
        "--branching-residue",
        "--branching_residue",
        dest="branching_residue",
        default=None,
        help="Post-reaction branching residue; omit with the other crosslink fields for an ordinary polymer.",
    )
    copolymer.add_argument(
        "--branching-index",
        "--branching_index",
        dest="branching_index",
        type=int,
        nargs="+",
        default=None,
        help=(
            "Zero-based CU index, or indices, replaced by the post-reaction "
            "branching residue. With legacy --CRU this is the CU position "
            "inside that CRU; with indexed --CRU0/--CRU1 blocks it indexes "
            "the CU library obtained by flattening all blocks in block order. "
            "For new indexed input, prefer one --branching-indexN declaration "
            "per --CRUN block, using block-local indices or 'none'."
        ),
    )
    copolymer.add_argument(
        "--branching-index-block",
        dest="branching_index_blocks",
        action="append",
        nargs="+",
        default=None,
        help=argparse.SUPPRESS,
    )
    copolymer.add_argument(
        "--crosslinker",
        default=None,
        help="Bifunctional crosslinker; omit in ordinary-polymer mode.",
    )
    copolymer.add_argument(
        "--CU-charge",
        "--CU_charge",
        "--cu-charge",
        dest="cu_charge",
        type=int,
        nargs="+",
        default=None,
    )
    copolymer.add_argument(
        "--CU-charge-block",
        dest="cu_charge_blocks",
        action="append",
        nargs="+",
        default=None,
        help=argparse.SUPPRESS,
    )
    copolymer.add_argument(
        "--starting-cap", "--starting_cap", dest="starting_cap", default="H"
    )
    copolymer.add_argument(
        "--ending-cap", "--ending_cap", dest="ending_cap", default="H"
    )
    copolymer.add_argument(
        "--resp-cap", "--resp_cap", dest="resp_cap", nargs="+", default=None
    )
    copolymer.add_argument(
        "--auto-resp-cap",
        action="store_true",
        help=(
            "Infer directional first-shell RESP caps from the expanded chain "
            "connectivity. This is automatic when ligpargen-full uses RESP and "
            "no explicit --resp-cap is supplied; explicit user caps take priority."
        ),
    )
    copolymer.add_argument(
        "--resp-cap-block",
        dest="resp_cap_blocks",
        action="append",
        nargs="+",
        default=None,
        help=argparse.SUPPRESS,
    )
    copolymer.add_argument(
        "--crosslinker-charge",
        "--crosslinker_charge",
        dest="crosslinker_charge",
        type=int,
        default=0,
    )
    copolymer.add_argument(
        "--counterion",
        choices=("AUTO", "CL", "BR", "NA"),
        default="AUTO",
        help=(
            "Monovalent counterion for a charged crosslinked product. AUTO "
            "selects CL for a positive product and NA for a negative product; "
            "BR and NA use audited active BOSS 5.1 records 402 and 407."
        ),
    )
    copolymer.add_argument(
        "--chains",
        type=int,
        default=None,
        help=(
            "Number of polymer chains in the target system. Supply together "
            "with --cus-per-chain. Crosslinked mode also requires --crosslinks."
        ),
    )
    copolymer.add_argument(
        "--cus-per-chain",
        type=int,
        default=None,
        help=(
            "Total constitutional units per chain. Supply together with "
            "--chains. Crosslinked mode also requires --crosslinks."
        ),
    )
    copolymer.add_argument(
        "--crosslinks",
        type=int,
        default=None,
        help=(
            "Absolute number of bifunctional crosslinkers. Supply together "
            "with --chains and --cus-per-chain."
        ),
    )
    copolymer.add_argument(
        "--box-height-nm",
        type=float,
        default=12.0,
        help=(
            "Initial dry-membrane box height and z-wall separation in nm. "
            "The relaxed membrane thickness and xy dimensions are outputs, "
            "not user targets (default: 12.0)."
        ),
    )
    copolymer.add_argument(
        "--geometry-mode",
        choices=("dry2d", "bulk3d"),
        default="dry2d",
        help=(
            "Target geometry. dry2d uses xy periodicity and z walls; bulk3d "
            "uses a fully periodic xyz cell."
        ),
    )
    copolymer.add_argument(
        "--box-nm",
        type=float,
        nargs=3,
        metavar=("X", "Y", "Z"),
        default=None,
        help="Initial orthorhombic box lengths for --geometry-mode bulk3d.",
    )
    copolymer.add_argument("--run-foyer", action="store_true")
    copolymer.add_argument("--foyer-python", default=None)
    copolymer.add_argument("--foyer-xml", default=None)
    copolymer.add_argument(
        "--force-field-backend",
        choices=("gromacs-oplsaa", "ligpargen-full", "boss-direct"),
        default="gromacs-oplsaa",
        help=(
            "Force-field source policy. gromacs-oplsaa keeps the established "
            "Foyer/GROMACS/RESP workflow. ligpargen-full obtains atom types, "
            "LJ, bonded terms, impropers, and OPLS 1-4 conventions from one "
            "coherent set of overlapping LigParGen/BOSS neighborhood models, "
            "including the reacted branch-linker product when supplied. "
            "boss-direct uses autozmat, typeQLJ(no QM), and BOSS 5.1 FULLM "
            "without a LigParGen runtime dependency, then requires CrossParGen RESP."
        ),
    )
    copolymer.add_argument(
        "--ligpargen-charge-model",
        choices=("CM1A", "CM1A-LBCC"),
        default="CM1A-LBCC",
        help=(
            "LigParGen baseline charge generation used when the selected "
            "charge source does not explicitly choose CM1A or CM1A-LBCC."
        ),
    )
    copolymer.add_argument(
        "--ligpargen-charge-source",
        choices=("resp", "cm1a-lbcc", "cm1a"),
        default="resp",
        help=(
            "Charge source for ligpargen-full. Default resp keeps all non-charge "
            "parameters from LigParGen/BOSS and projects CrossParGen constrained RESP "
            "onto the RTP. Select cm1a-lbcc or cm1a for an all-LigParGen baseline."
        ),
    )
    copolymer.add_argument(
        "--auto-resp",
        "--run-through-resp",
        dest="auto_resp",
        action="store_true",
        help=(
            "Run parameterization and GROMACS packaging after chemical-input "
            "generation. The default backend runs Foyer, bonded coverage, and "
            "GPU4PySCF/PySCF RESP. ligpargen-full runs overlapping "
            "LigParGen/BOSS neighborhood assignments and also runs QM RESP "
            "when its charge source is resp (the default)."
        ),
    )
    copolymer.set_defaults(auto_portable_package=True)
    copolymer.add_argument(
        "--no-portable-package",
        dest="auto_portable_package",
        action="store_false",
        help=(
            "Do not run the final pdb2gmx/grompp probe or create the default "
            "immutable .cpgpkg after parameterization. Intended for diagnostics."
        ),
    )
    copolymer.add_argument(
        "--portable-package-out",
        default=None,
        help=(
            "Output path for the immutable chemistry archive. Defaults to a "
            "system-qualified .cpgpkg inside --out-dir."
        ),
    )
    copolymer.add_argument(
        "--auto-dry2d",
        action="store_true",
        help=(
            "After the automatic RESP and force-field stages pass, launch "
            "dry-film construction. Crosslinked chemistry runs the full "
            "reaction, cleanup, and post-crosslink annealing workflow; ordinary "
            "chemistry runs packed-source cleanup, first relaxation, final "
            "cleanup, and adaptive energy-saturation annealing. "
            "Implies --auto-resp."
        ),
    )
    copolymer.add_argument(
        "--dry2d-run-dir",
        default=None,
        help=(
            "Run directory for --auto-dry2d; defaults to <out-dir>_dry2d."
        ),
    )
    copolymer.add_argument(
        "--dry2d-candidate-count",
        type=int,
        default=5,
        help="Maximum network candidates attempted by --auto-dry2d.",
    )
    copolymer.add_argument(
        "--dry2d-min-successful-candidates",
        type=int,
        default=1,
        help="Successful candidates required before --auto-dry2d stops.",
    )
    copolymer.add_argument(
        "--gromacs-ntomp",
        type=int,
        default=8,
        help="OpenMP threads for every auto-dry2d GROMACS mdrun stage.",
    )
    copolymer.add_argument(
        "--lammps-ranks",
        type=int,
        default=8,
        help="MPI ranks for every auto-dry2d multi-rank LAMMPS stage.",
    )
    copolymer.add_argument(
        "--orca",
        default="orca",
        help="ORCA executable used only when --qm-backend orca is selected.",
    )
    copolymer.add_argument(
        "--qm-backend",
        choices=("auto", "gpu4pyscf", "gpu4pyscf-aodirect", "pyscf", "orca"),
        default="auto",
        help=(
            "RESP QM backend. auto selects GPU4PySCF density fitting when VRAM "
            "permits, otherwise uses lower-memory GPU AO-direct, then falls back "
            "to PySCF CPU with an explicit audit. gpu4pyscf preserves the original "
            "density-fitting route; gpu4pyscf-aodirect forces AO-direct."
        ),
    )
    copolymer.add_argument("--qm-python", default=None, help="Managed QM-sidecar Python executable.")
    copolymer.add_argument("--xtb", default=None, help="xTB executable, or 'none' to disable preoptimization.")
    copolymer.add_argument("--qm-memory-mb", type=int, default=64000)
    copolymer.add_argument(
        "--gpu-headroom-mb",
        type=int,
        default=512,
        help="Free-VRAM reserve applied before attempting GPU4PySCF.",
    )
    copolymer.add_argument(
        "--resp-max-parallel",
        type=int,
        default=1,
        help="Maximum simultaneous RESP molecular models for --auto-resp.",
    )
    copolymer.add_argument(
        "--resp-nprocs",
        type=int,
        default=min(16, os.cpu_count() or 1),
        help="CPU threads per QM molecular model (default: up to 16).",
    )
    copolymer.add_argument(
        "--freq",
        choices=("yes", "no"),
        default="yes",
        help=(
            "Whether QM RESP models run a harmonic-frequency calculation after "
            "geometry optimization. yes (default) verifies a local minimum; no "
            "skips the Hessian and proceeds directly to ESP/RESP while recording "
            "the reduced validation level in all audits."
        ),
    )
    copolymer.add_argument(
        "--source-forcefield",
        default=None,
        help=(
            "Optional GROMACS force-field directory for the automatic bonded-"
            "coverage gate; defaults to stock oplsaa.ff from the managed or "
            "detected GROMACS installation."
        ),
    )
    copolymer.add_argument(
        "--missing-parameter-policy",
        choices=("fail", "ligpargen-provisional"),
        default="fail",
        help=(
            "How to handle bonded terms unresolved after native GROMACS and "
            "documented parameter layers. Default fail is production-safe; "
            "ligpargen-provisional imports only audited bonded terms and retains "
            "a non-production caveat."
        ),
    )
    copolymer.add_argument("--ligpargen-command", default=None)
    copolymer.add_argument(
        "--bossdir",
        "--ligpargen-bossdir",
        dest="ligpargen_bossdir",
        default=None,
        help="BOSS 5.1 installation root (or set BOSSdir).",
    )
    copolymer.add_argument(
        "--ligpargen-bond-shell-depth",
        "--ligpargen-fragment-radius",
        dest="ligpargen_fragment_radius",
        type=int,
        default=2,
        help=(
            "Chemical-graph bond hops around a missing interaction; the old "
            "--ligpargen-fragment-radius spelling remains an alias."
        ),
    )
    copolymer.add_argument(
        "--ligpargen-max-atoms", type=int, default=200,
        help="Maximum atoms, including boundary caps, in a LigParGen model.",
    )
    copolymer.add_argument(
        "--boss-max-atoms",
        type=int,
        default=900,
        help=(
            "Maximum local-model atoms admitted to boss-direct before BOSS's "
            "own documented array/coverage gates are evaluated (default: 900)."
        ),
    )
    copolymer.add_argument(
        "--ligpargen-max-contexts", type=int, default=3,
        help="Maximum distinct occurrence contexts sampled per missing class.",
    )
    copolymer.add_argument("--out-dir", required=True)
    copolymer.set_defaults(func=cmd_copolymer_input)

    ligpargen_full = sub.add_parser(
        "copolymer-ligpargen-full-package",
        help=(
            "Generate a strict LigParGen/BOSS-only force-field package for an "
            "existing ordinary or crosslinked polymer chemical-input package."
        ),
    )
    ligpargen_full.add_argument("--package-dir", required=True)
    ligpargen_full.add_argument("--ligpargen-command", default=None)
    ligpargen_full.add_argument("--ligpargen-bossdir", default=None)
    ligpargen_full.add_argument(
        "--ligpargen-charge-model",
        choices=("CM1A", "CM1A-LBCC"),
        default="CM1A-LBCC",
    )
    ligpargen_full.add_argument("--ligpargen-max-atoms", type=int, default=200)
    ligpargen_full.set_defaults(func=cmd_copolymer_ligpargen_full)

    boss_direct = sub.add_parser(
        "copolymer-boss-direct-package",
        help=(
            "Generate a strict direct-BOSS 5.1 current-academic-OPLS package "
            "without importing or executing LigParGen. RESP remains required "
            "before production use."
        ),
    )
    boss_direct.add_argument("--package-dir", required=True)
    boss_direct.add_argument(
        "--bossdir",
        default=None,
        help="BOSS 5.1 installation root (or set BOSSdir).",
    )
    boss_direct.add_argument("--boss-max-atoms", type=int, default=900)
    boss_direct.set_defaults(func=cmd_copolymer_boss_direct)

    copolymer_resp = sub.add_parser(
        "copolymer-resp",
        help="Execute and constrain whole-CRU ORCA RESP calculations",
    )
    copolymer_resp.add_argument("--package-dir", required=True)
    copolymer_resp.add_argument("--execute", action="store_true")
    copolymer_resp.add_argument("--orca", default="orca")
    copolymer_resp.add_argument("--max-parallel", type=int, default=4)
    copolymer_resp.add_argument(
        "--model", action="append", choices=COPOLYMER_RESP_MODEL_IDS
    )
    copolymer_resp.add_argument("--nprocs-override", type=int)
    copolymer_resp.add_argument(
        "--allow-optimization-resp-only",
        action="append",
        choices=COPOLYMER_RESP_MODEL_IDS,
        help=(
            "Explicitly allow a model with converged ORCA optimization and "
            "parsable RESP charges to pass charge fitting even if the frequency "
            "gate did not complete. The audit records this as a non-production "
            "frequency fallback."
        ),
    )
    copolymer_resp.set_defaults(func=cmd_copolymer_resp)

    copolymer_ff = sub.add_parser(
        "copolymer-forcefield",
        help="Generate whole-CRU RTP, improper, and specbond force-field files",
    )
    copolymer_ff.add_argument("--package-dir", required=True)
    copolymer_ff.set_defaults(func=cmd_copolymer_forcefield)

    copolymer_build = sub.add_parser(
        "copolymer-build",
        help="Build a parameterized raw crosslinked copolymer target",
    )
    copolymer_build.add_argument("--package-dir", required=True)
    copolymer_build.add_argument("--chains", type=int, default=10)
    copolymer_build.add_argument("--dp", type=int, default=50)
    copolymer_build.add_argument("--crosslinks", type=int, default=100)
    copolymer_build.set_defaults(func=cmd_copolymer_build)

    system181_plan = sub.add_parser(
        "system181-membrane-plan",
        help="Write the 10-chain 2D membrane crosslink selection plan/audits for system 181",
    )
    system181_plan.add_argument("--package-dir", required=True)
    system181_plan.add_argument("--chains", type=int, default=10)
    system181_plan.add_argument("--cus-per-chain", type=int, default=150)
    system181_plan.add_argument("--crosslinks", type=int, default=120)
    system181_plan.set_defaults(func=cmd_system181_membrane_plan)

    system181_build = sub.add_parser(
        "system181-membrane-build",
        help="Build the full raw all-atom 10-chain 2D membrane structure for system 181",
    )
    system181_build.add_argument("--package-dir", required=True)
    system181_build.add_argument("--chains", type=int, default=10)
    system181_build.add_argument("--cus-per-chain", type=int, default=150)
    system181_build.add_argument("--crosslinks", type=int, default=120)
    system181_build.set_defaults(func=cmd_system181_membrane_build)

    package_export = sub.add_parser(
        "package-export",
        help="Freeze a completed parameterization directory as an immutable .cpgpkg",
    )
    package_export.add_argument("--package-dir", required=True)
    package_export.add_argument("--out", default=None)
    package_export.add_argument("--system-name", default=None)
    package_export.add_argument(
        "--allow-missing-topology-probe",
        action="store_true",
        help="Migration-only escape hatch; production exports should not use this.",
    )
    package_export.set_defaults(func=cmd_package_export)

    package_validate = sub.add_parser(
        "package-validate",
        help="Verify the manifest, content hashes, and identity of a .cpgpkg",
    )
    package_validate.add_argument("--chemistry-package", required=True)
    package_validate.set_defaults(func=cmd_package_validate)

    status = sub.add_parser("status", help="Inspect build lifecycle and the last recorded audit")
    status.add_argument("run_dir")
    status.set_defaults(func=cmd_build_status)

    release = sub.add_parser(
        "validate-membrane-release", help="Run grompp using only a relocated topology and structure"
    )
    release.add_argument("--gro", required=True)
    release.add_argument("--top", required=True)
    release.add_argument("--mdp", required=True)
    release.add_argument("--gmx-command", default=None)
    release.set_defaults(func=cmd_validate_membrane_release)

    dry2d_build = sub.add_parser(
        "dry2d-build",
        help=(
            "Build one dry 2D membrane from an explicit CU-state chemistry "
            "package and audited system-scale inputs"
        ),
    )
    dry2d_source = dry2d_build.add_mutually_exclusive_group(required=True)
    dry2d_source.add_argument(
        "--package-dir", help="Legacy mutable chemistry-package directory."
    )
    dry2d_source.add_argument(
        "--chemistry-package",
        help="Immutable, cross-machine .cpgpkg produced by CrossParGen.",
    )
    dry2d_source.add_argument(
        "--chain-type", action="append", nargs=3, default=None,
        metavar=("PACKAGE", "CHAINS", "CUS"),
        help="Repeat for each non-crosslinked blend species: package, chain count, CUs per chain.",
    )
    dry2d_build.add_argument("--run-dir", required=True)
    dry2d_build.add_argument("--system-label", default=None)
    dry2d_build.add_argument(
        "--chains",
        type=int,
        default=None,
        help="Override or inherit the chain count stored by copolymer-input.",
    )
    dry2d_build.add_argument(
        "--cus-per-chain",
        type=int,
        default=None,
        help=(
            "Total constitutional units per polymer chain (not CRUs); "
            "defaults to the copolymer-input target contract."
        ),
    )
    dry2d_build.add_argument(
        "--crosslinks",
        type=int,
        default=None,
        help=(
            "Absolute number of bifunctional crosslinker molecules; defaults "
            "to the copolymer-input target contract."
        ),
    )
    dry2d_build.add_argument(
        "--box-height-nm",
        type=float,
        default=None,
        help=(
            "Override or inherit the initial z box height stored by "
            "copolymer-input. An explicit conflicting value is rejected."
        ),
    )
    dry2d_build.add_argument(
        "--box-nm",
        type=float,
        nargs=3,
        metavar=("X", "Y", "Z"),
        default=None,
        help=(
            "Explicit initial dry2d packing box in nm. Without this option, "
            "CrossParGen calculates x/y from the current chain atom count and "
            "uses --box-height-nm for z; source.json box values are not reused."
        ),
    )
    dry2d_build.add_argument("--candidate-index", type=int, default=0)
    dry2d_build.add_argument(
        "--selector-distance-policy",
        choices=("window", "strict-window", "topology-only"),
        default="window",
        help=(
            "Crosslink-chain-pair eligibility policy. The default first tries "
            "the 10-50 A window and automatically falls back to the complete "
            "cross-chain graph only when the window cannot satisfy topology "
            "hard gates. 'strict-window' never falls back. "
            "'topology-only' requests the complete graph directly."
        ),
    )
    dry2d_build.add_argument(
        "--selector-distance-window-a",
        type=float,
        nargs=2,
        metavar=("MIN", "MAX"),
        help="Cross-chain endpoint distance bounds in angstroms (default: 10 50).",
    )
    dry2d_build.add_argument(
        "--candidate-count",
        type=int,
        default=5,
        help=(
            "Maximum deterministic network candidates to try. Candidates "
            "reuse one accepted first-dry membrane and stop early once "
            "--min-successful-candidates is reached. Use 1 for the legacy "
            "single-candidate behavior."
        ),
    )
    dry2d_build.add_argument("--execute-topology", action="store_true")
    dry2d_build.add_argument("--execute-cleanup", action="store_true")
    dry2d_build.add_argument("--execute-formal-annealing", action="store_true")
    dry2d_build.add_argument(
        "--anneal-until-energy-saturated",
        action="store_true",
        help=(
            "After formal annealing, continue standardized annealing/EM cycles "
            "until the best-observed quenched energy satisfies the patience "
            "criterion, then run final QC on that best structure."
        ),
    )
    dry2d_build.add_argument("--annealing-min-cycles", type=int, default=3)
    dry2d_build.add_argument("--annealing-max-cycles", type=int, default=10)
    dry2d_build.add_argument("--annealing-patience", type=int, default=2)
    dry2d_build.add_argument(
        "--annealing-energy-tolerance-per-atom",
        type=float,
        default=0.001,
        help="Significant quenched-energy decrease in kJ mol^-1 per atom.",
    )
    dry2d_build.add_argument(
        "--annealing-pressure-bar", type=float, default=100.0
    )
    dry2d_build.add_argument(
        "--annealing-high-temperature", type=float, default=1500.0
    )
    dry2d_build.add_argument(
        "--gromacs-ntomp",
        type=int,
        default=None,
        help="OpenMP threads for every GROMACS mdrun stage (default: 8).",
    )
    dry2d_build.add_argument(
        "--annealing-ntomp",
        type=int,
        default=None,
        help="Deprecated alias for --gromacs-ntomp.",
    )
    dry2d_build.add_argument(
        "--lammps-ranks",
        type=int,
        default=None,
        help="Deprecated alias for --lammps-cpu-ranks.",
    )
    dry2d_build.add_argument(
        "--lammps-cpu-ranks",
        type=int,
        default=None,
        help="MPI ranks for explicit CPU LAMMPS execution (default: 8).",
    )
    dry2d_build.add_argument(
        "--lammps-gpu-ranks",
        type=int,
        default=None,
        help="MPI ranks for GPU LAMMPS; normally one per visible GPU (default: 1).",
    )
    dry2d_build.add_argument(
        "--lammps-kokkos-threads",
        type=int,
        default=None,
        help=(
            "Host threads per Kokkos GPU rank (default: 1); values above one "
            "require a CUDA+OpenMP Kokkos build."
        ),
    )
    dry2d_build.add_argument(
        "--annealing-maxh-per-segment", type=float, default=0.03
    )
    dry2d_build.add_argument("--skip-first-relaxation", action="store_true")
    dry2d_build.add_argument("--min-successful-candidates", type=int, default=1)
    dry2d_build.add_argument(
        "--uniformity-report-only",
        action="store_true",
        help=(
            "Record topology and spatial uniformity gates without rejecting an "
            "otherwise QC-clean candidate; exact crosslink count and final "
            "chemical/geometry QC remain mandatory."
        ),
    )
    dry2d_build.add_argument("--gmx-command", default=None)
    dry2d_build.add_argument("--lammps-command", default=None)
    dry2d_build.add_argument(
        "--lammps-cpu-command",
        default=None,
        help=(
            "Optional CPU LAMMPS executable. Explicit CPU mode permits a "
            "CUDA-linked MPI build under stage-local CUDA/MPI isolation; "
            "auto selection requires a genuinely CPU-only executable."
        ),
    )
    dry2d_build.add_argument("--mpiexec-command", default=None)
    dry2d_build.add_argument(
        "--lammps-acceleration",
        choices=ACCELERATION_MODES,
        default="auto",
    )
    dry2d_build.add_argument("--lammps-gpu-id", type=int, default=0)
    dry2d_build.add_argument(
        "--lammps-gpu-architecture",
        default=os.environ.get("CROSSPARGEN_GPU_ARCH"),
        help=(
            "Required native CUDA architecture, for example sm_89 for L40S. "
            "GPU execution fails closed when this cubin is absent."
        ),
    )
    dry2d_build.add_argument("--cpu-only", action="store_true")
    dry2d_build.set_defaults(func=cmd_dry2d_build)

    bulk3d_build = sub.add_parser(
        "bulk3d-build",
        help=(
            "Build a fully periodic 3D crosslinked polymer bulk with balanced "
            "topological and spatial crosslink selection"
        ),
    )
    bulk3d_source = bulk3d_build.add_mutually_exclusive_group(required=True)
    bulk3d_source.add_argument(
        "--package-dir", help="Legacy mutable chemistry-package directory."
    )
    bulk3d_source.add_argument(
        "--chemistry-package",
        help="Immutable, cross-machine .cpgpkg produced by CrossParGen.",
    )
    bulk3d_source.add_argument(
        "--chain-type", action="append", nargs=3, default=None,
        metavar=("PACKAGE", "CHAINS", "CUS"),
        help="Repeat for each non-crosslinked blend species: package, chain count, CUs per chain.",
    )
    bulk3d_build.add_argument("--run-dir", required=True)
    bulk3d_build.add_argument("--system-label", default=None)
    bulk3d_build.add_argument("--chains", type=int, default=None)
    bulk3d_build.add_argument("--cus-per-chain", type=int, default=None)
    bulk3d_build.add_argument("--crosslinks", type=int, default=None)
    bulk3d_build.add_argument(
        "--bulk3d-strict-pair-cap", type=int, default=None,
        help="Hard maximum crosslinks per chain pair; infeasible requests fail before MD.",
    )
    bulk3d_build.add_argument("--box-height-nm", type=float, default=None)
    bulk3d_build.add_argument(
        "--box-nm",
        type=float,
        nargs=3,
        metavar=("X", "Y", "Z"),
        default=None,
        help="Initial fully periodic orthorhombic box lengths in nm.",
    )
    bulk3d_build.add_argument("--candidate-index", type=int, default=0)
    bulk3d_build.add_argument("--candidate-count", type=int, default=1)
    bulk3d_build.add_argument("--execute-topology", action="store_true")
    bulk3d_build.add_argument("--execute-cleanup", action="store_true")
    bulk3d_build.add_argument("--execute-formal-annealing", action="store_true")
    bulk3d_build.add_argument(
        "--anneal-until-energy-saturated",
        action="store_true",
        help="Reserved until a bulk-specific adaptive energy-search protocol is validated.",
    )
    bulk3d_build.add_argument("--annealing-min-cycles", type=int, default=3)
    bulk3d_build.add_argument("--annealing-max-cycles", type=int, default=10)
    bulk3d_build.add_argument("--annealing-patience", type=int, default=2)
    bulk3d_build.add_argument(
        "--annealing-energy-tolerance-per-atom", type=float, default=0.001
    )
    bulk3d_build.add_argument("--annealing-pressure-bar", type=float, default=100.0)
    bulk3d_build.add_argument(
        "--annealing-high-temperature", type=float, default=1500.0
    )
    bulk3d_build.add_argument(
        "--gromacs-ntomp",
        type=int,
        default=None,
        help="OpenMP threads for every GROMACS mdrun stage (default: 8).",
    )
    bulk3d_build.add_argument(
        "--annealing-ntomp",
        type=int,
        default=None,
        help="Deprecated alias for --gromacs-ntomp.",
    )
    bulk3d_build.add_argument(
        "--lammps-ranks",
        type=int,
        default=None,
        help="Deprecated alias for --lammps-cpu-ranks.",
    )
    bulk3d_build.add_argument(
        "--lammps-cpu-ranks", type=int, default=None,
        help="MPI ranks for explicit CPU LAMMPS execution (default: 8).",
    )
    bulk3d_build.add_argument(
        "--lammps-gpu-ranks", type=int, default=None,
        help="MPI ranks for GPU LAMMPS; normally one per visible GPU (default: 1).",
    )
    bulk3d_build.add_argument(
        "--lammps-kokkos-threads", type=int, default=None,
        help=(
            "Host threads per Kokkos GPU rank (default: 1); values above one "
            "require a CUDA+OpenMP Kokkos build."
        ),
    )
    bulk3d_build.add_argument("--annealing-maxh-per-segment", type=float, default=0.03)
    bulk3d_build.add_argument("--skip-first-relaxation", action="store_true")
    bulk3d_build.add_argument("--min-successful-candidates", type=int, default=1)
    bulk3d_build.add_argument("--gmx-command", default=None)
    bulk3d_build.add_argument("--lammps-command", default=None)
    bulk3d_build.add_argument(
        "--lammps-cpu-command", default=None,
        help=(
            "Optional CPU LAMMPS executable. Explicit CPU mode permits a "
            "CUDA-linked MPI build under stage-local CUDA/MPI isolation; "
            "auto selection requires a genuinely CPU-only executable."
        ),
    )
    bulk3d_build.add_argument("--mpiexec-command", default=None)
    bulk3d_build.add_argument(
        "--lammps-acceleration", choices=ACCELERATION_MODES, default="auto"
    )
    bulk3d_build.add_argument("--lammps-gpu-id", type=int, default=0)
    bulk3d_build.add_argument(
        "--lammps-gpu-architecture",
        default=os.environ.get("CROSSPARGEN_GPU_ARCH"),
        help="Required native CUDA architecture, for example sm_89 for L40S.",
    )
    bulk3d_build.add_argument("--cpu-only", action="store_true")
    bulk3d_build.set_defaults(
        func=cmd_bulk3d_build, geometry_mode="periodic_3d_bulk"
    )

    bulk3d_audit = sub.add_parser(
        "bulk3d-audit-existing",
        help=(
            "Verify an existing completed bulk3d run and backfill final "
            "thermodynamic records without rerunning construction or dynamics"
        ),
    )
    bulk3d_audit.add_argument("--package-dir", required=True)
    bulk3d_audit.add_argument("--gmx-command", default=None)
    bulk3d_audit.add_argument("--no-recover-completion", action="store_true")
    bulk3d_audit.set_defaults(func=cmd_bulk3d_audit_existing)

    energy_search = sub.add_parser(
        "annealing-energy-search",
        help=(
            "Continue a completed dry2d candidate through identical annealing "
            "cycles and stop after quenched-EM energy ceases to improve"
        ),
    )
    energy_search.add_argument("--source-dir", required=True)
    energy_search.add_argument("--run-dir", required=True)
    energy_search.add_argument("--topology", default=None)
    energy_search.add_argument("--seed-gro", default=None)
    energy_search.add_argument("--seed-cpt", default=None)
    energy_search.add_argument("--baseline-em-log", default=None)
    energy_search.add_argument("--baseline-em-gro", default=None)
    energy_search.add_argument("--completed-cycles", type=int, default=2)
    energy_search.add_argument("--min-cycles", type=int, default=3)
    energy_search.add_argument("--max-cycles", type=int, default=10)
    energy_search.add_argument("--patience", type=int, default=2)
    energy_search.add_argument(
        "--energy-tolerance-per-atom",
        type=float,
        default=0.001,
        help="Significant quenched-EM energy decrease in kJ mol^-1 per atom.",
    )
    energy_search.add_argument("--pressure-bar", type=float, default=100.0)
    energy_search.add_argument("--high-temperature", type=float, default=1500.0)
    energy_search.add_argument("--ntomp", type=int, default=8)
    energy_search.add_argument("--gmx-command", default=None)
    energy_search.add_argument("--maxh-per-segment", type=float, default=0.03)
    energy_search.add_argument("--cpu-only", action="store_true")
    energy_search.add_argument("--execute", action="store_true")
    energy_search.set_defaults(func=cmd_annealing_energy_search)

    dry2d = sub.add_parser(
        "dry2d-integrated",
        help=(
            "Stage existing CU-state RTP packages and run the dry 2D membrane "
            "integration front-end for systems such as 181/271/361"
        ),
    )
    dry2d.add_argument("--system", nargs="+", choices=("181", "271", "361"), default=("181", "271", "361"))
    dry2d.add_argument("--run-root", default=str(DEFAULT_RUN_ROOT))
    dry2d.add_argument("--chains", type=int, default=10)
    dry2d.add_argument("--cus-per-chain", type=int, default=150)
    dry2d.add_argument("--crosslinks", type=int, default=120)
    dry2d.add_argument("--box-height-nm", type=float, default=12.0)
    dry2d.add_argument(
        "--candidate-index",
        type=int,
        default=0,
        help="Deterministic crosslink endpoint-selection variant index.",
    )
    dry2d.add_argument(
        "--candidate-count",
        type=int,
        default=1,
        help="Generate this many deterministic candidate variants per system.",
    )
    dry2d.add_argument("--execute-topology", action="store_true")
    dry2d.add_argument("--execute-cleanup", action="store_true")
    dry2d.add_argument("--execute-formal-annealing", action="store_true")
    dry2d.add_argument(
        "--skip-first-relaxation",
        action="store_true",
        help=(
            "Debug only: do not execute the first uncrosslinked dry-film "
            "EM/anneal even when cleanup or formal annealing is requested."
        ),
    )
    dry2d.add_argument("--min-successful-candidates", type=int, default=3)
    dry2d.add_argument("--gmx-command", default=None)
    dry2d.add_argument("--lammps-command", default=None)
    dry2d.add_argument("--mpiexec-command", default=None)
    dry2d.add_argument(
        "--lammps-acceleration",
        choices=ACCELERATION_MODES,
        default="auto",
    )
    dry2d.add_argument("--lammps-gpu-id", type=int, default=0)
    dry2d.add_argument("--gromacs-ntomp", type=int, default=8)
    dry2d.add_argument("--lammps-ranks", type=int, default=8)
    dry2d.set_defaults(func=cmd_dry2d_integrated)

    cu_state_typing = sub.add_parser(
        "copolymer-cu-state-typing",
        help="Generate CRU-neighborhood atom-typing contexts and project types to CU-state templates",
    )
    cu_state_typing.add_argument("--package-dir", required=True)
    cu_state_typing.add_argument("--run-foyer", action="store_true")
    cu_state_typing.add_argument("--foyer-python", default=None)
    cu_state_typing.add_argument("--foyer-xml", default=None)
    cu_state_typing.add_argument(
        "--reference-rtp-dir",
        default=None,
        help="Optional audited fallback source for atom types when Foyer cannot type a context",
    )
    cu_state_typing.set_defaults(func=cmd_copolymer_cu_state_typing)

    cu_state_bonded = sub.add_parser(
        "copolymer-cu-state-bonded-coverage",
        help=(
            "Audit all typed CRU-neighborhood bonds, angles, proper/improper "
            "dihedrals, and 1-4 paths before ORCA RESP execution"
        ),
    )
    cu_state_bonded.add_argument("--package-dir", required=True)
    cu_state_bonded.add_argument(
        "--source-forcefield",
        default=None,
        help=(
            "Optional GROMACS force-field directory; defaults to stock "
            "oplsaa.ff from the managed or detected GROMACS installation."
        ),
    )
    cu_state_bonded.add_argument(
        "--missing-parameter-policy",
        choices=("fail", "ligpargen-provisional"),
        default="fail",
    )
    cu_state_bonded.add_argument("--ligpargen-command", default=None)
    cu_state_bonded.add_argument("--ligpargen-bossdir", default=None)
    cu_state_bonded.add_argument(
        "--ligpargen-bond-shell-depth",
        "--ligpargen-fragment-radius",
        dest="ligpargen_fragment_radius",
        type=int,
        default=2,
    )
    cu_state_bonded.add_argument(
        "--ligpargen-max-atoms", type=int, default=200
    )
    cu_state_bonded.add_argument(
        "--ligpargen-max-contexts", type=int, default=3
    )
    cu_state_bonded.set_defaults(func=cmd_copolymer_cu_state_bonded_coverage)

    uncrosslinked_pack = sub.add_parser(
        "copolymer-uncrosslinked-pack",
        help=(
            "Insert rigid copies of one validated PolyConf-built uncrosslinked "
            "chain into an xy-periodic, direct-z dry box"
        ),
    )
    uncrosslinked_pack.add_argument("--system-label", required=True)
    uncrosslinked_pack.add_argument("--chain-pdb", required=True)
    uncrosslinked_pack.add_argument("--chain-audit", default=None)
    uncrosslinked_pack.add_argument("--output-gro", required=True)
    uncrosslinked_pack.add_argument("--chains", type=int, required=True)
    uncrosslinked_pack.add_argument("--cus-per-chain", type=int, required=True)
    uncrosslinked_pack.add_argument(
        "--box-nm", type=float, nargs=3, default=(34.643224, 34.643224, 12.0),
        metavar=("LX", "LY", "LZ"),
    )
    uncrosslinked_pack.add_argument("--min-distance", type=float, default=0.25)
    uncrosslinked_pack.add_argument("--max-trials", type=int, default=500_000)
    uncrosslinked_pack.add_argument("--seed", type=int, default=42)
    uncrosslinked_pack.add_argument(
        "--allow-unvalidated-chain",
        action="store_true",
        help=(
            "Expert override: permit packing without a matching accepted chain "
            "audit; the override is recorded"
        ),
    )
    uncrosslinked_pack.set_defaults(func=cmd_copolymer_uncrosslinked_pack)

    polyconf_topology_probe = sub.add_parser(
        "copolymer-polyconf-topology-probe",
        help=(
            "Build one PolyConf chain and audit pdb2gmx, every inter-residue "
            "bond, integer charge, LigParGen explicit terms, and grompp coverage"
        ),
    )
    polyconf_topology_probe.add_argument("--package-dir", required=True)
    polyconf_topology_probe.add_argument("--gmx", default="gmx")
    polyconf_topology_probe.add_argument("--system-label", default=None)
    polyconf_topology_probe.add_argument("--cus-per-chain", type=int, default=None)
    polyconf_topology_probe.set_defaults(func=cmd_copolymer_polyconf_topology_probe)

    cu_state_resp = sub.add_parser(
        "copolymer-cu-state-resp",
        help="Run or collect CU/state QM RESP jobs and write CU-state residue charge tables",
    )
    cu_state_resp.add_argument("--package-dir", required=True)
    cu_state_resp.add_argument("--execute", action="store_true")
    cu_state_resp.add_argument("--equivalence-only", action="store_true")
    cu_state_resp.add_argument("--orca", default="orca")
    cu_state_resp.add_argument(
        "--qm-backend",
        choices=("auto", "gpu4pyscf", "gpu4pyscf-aodirect", "pyscf", "orca"),
        default="auto",
    )
    cu_state_resp.add_argument("--qm-python", default=None)
    cu_state_resp.add_argument("--xtb", default=None)
    cu_state_resp.add_argument("--qm-memory-mb", type=int, default=64000)
    cu_state_resp.add_argument("--gpu-headroom-mb", type=int, default=512)
    cu_state_resp.add_argument("--max-parallel", type=int, default=4)
    cu_state_resp.add_argument("--model", action="append")
    cu_state_resp.add_argument("--nprocs-override", type=int)
    cu_state_resp.add_argument(
        "--freq",
        choices=("yes", "no"),
        default="yes",
        help=(
            "Run (yes, default) or skip (no) the harmonic-frequency/Hessian "
            "stage after geometry optimization."
        ),
    )
    cu_state_resp.add_argument(
        "--reuse-equivalent-from",
        help=(
            "Reuse strict ORCA outputs from another package only when RESP "
            "equivalence keys, immutable model graphs, and normalized ORCA "
            "chemistry protocols match."
        ),
    )
    cu_state_resp.add_argument(
        "--allow-optimization-resp-only",
        action="append",
        help=(
            "Explicitly allow a CU/state model with converged ORCA optimization "
            "and parsable RESP charges even if the frequency gate did not pass."
        ),
    )
    cu_state_resp.add_argument(
        "--allow-legacy-terminal-charge-completion",
        action="store_true",
        help=(
            "Explicit compatibility opt-in for old compact RESP packages that "
            "lack dedicated starting/ending models. New packages never need it."
        ),
    )
    cu_state_resp.add_argument(
        "--allow-unaccepted-bonded-coverage",
        action="store_true",
        help=(
            "Expert override: execute ORCA despite an absent or unaccepted "
            "pre-RESP bonded coverage audit; the override is recorded"
        ),
    )
    cu_state_resp.add_argument(
        "--resume-completed",
        action="store_true",
        help=(
            "Do not rerun models whose existing backend outputs already pass the "
            "strict optimization/frequency/RESP checks."
        ),
    )
    cu_state_resp.set_defaults(func=cmd_copolymer_cu_state_resp)

    cu_state_resp_reuse = sub.add_parser(
        "copolymer-cu-state-resp-reuse",
        help=(
            "Migrate an audited constrained RESP table to a retyped package by "
            "stable CU-state source-atom identity, then update RTP charges"
        ),
    )
    cu_state_resp_reuse.add_argument("--source-package", required=True)
    cu_state_resp_reuse.add_argument("--target-package", required=True)
    cu_state_resp_reuse.set_defaults(func=cmd_copolymer_cu_state_resp_reuse)

    cu_state_ff = sub.add_parser(
        "copolymer-cu-state-forcefield",
        help="Write an auditable CU-state RTP/specbond draft from projected atom types",
    )
    cu_state_ff.add_argument("--package-dir", required=True)
    cu_state_ff.set_defaults(func=cmd_copolymer_cu_state_forcefield)

    cu_state_gmx_ff = sub.add_parser(
        "copolymer-cu-state-gromacs-package",
        help="Copy the reference GROMACS force field and install CU-state RTP/specbond files",
    )
    cu_state_gmx_ff.add_argument("--package-dir", required=True)
    cu_state_gmx_ff.set_defaults(func=cmd_copolymer_cu_state_gromacs_package)

    stage1_gate = sub.add_parser(
        "copolymer-stage1-gate",
        help="Aggregate strict chemistry/force-field/topology evidence before formal dry2d building",
    )
    stage1_gate.add_argument("--package-dir", required=True)
    stage1_gate.add_argument("--topology-audit", required=True)
    stage1_gate.add_argument("--chains", type=int)
    stage1_gate.add_argument("--cus-per-chain", type=int)
    stage1_gate.add_argument("--crosslinks", type=int)
    stage1_gate.add_argument("--out")
    stage1_gate.set_defaults(func=cmd_copolymer_stage1_gate)

    copolymer_topology = sub.add_parser(
        "copolymer-topology",
        help="Run minimal and configured-target pdb2gmx/specbond/grompp gates",
    )
    copolymer_topology.add_argument("--package-dir", required=True)
    copolymer_topology.add_argument("--gmx", default="gmx")
    copolymer_topology.set_defaults(func=cmd_copolymer_topology)

    copolymer_cleanup = sub.add_parser(
        "copolymer-cleanup",
        help="Run the validated cleanup and final QC on the configured target",
    )
    copolymer_cleanup.add_argument("--package-dir", required=True)
    copolymer_cleanup.add_argument("--gmx", default="gmx")
    copolymer_cleanup.add_argument("--lammps", default=None)
    copolymer_cleanup.add_argument("--mpiexec", default="mpiexec")
    copolymer_cleanup.add_argument("--jobs", type=int, default=32)
    copolymer_cleanup.add_argument("--ntomp", type=int, default=8)
    copolymer_cleanup.add_argument("--lammps-ranks", type=int, default=8)
    copolymer_cleanup.add_argument("--cpu-only", action="store_true")
    copolymer_cleanup.set_defaults(func=cmd_copolymer_cleanup)

    environment = sub.add_parser(
        "environment-audit",
        help="Record executable, package, CPU, GPU, and module provenance",
    )
    environment.add_argument("--package-dir", required=True)
    environment.add_argument("--orca", required=True)
    environment.add_argument("--gmx", default="gmx")
    environment.add_argument("--lammps", default="lmp")
    environment.add_argument("--multiwfn", default="Multiwfn")
    environment.set_defaults(func=cmd_environment_audit)

    doctor = sub.add_parser(
        "doctor",
        help="Check CrossParGen source identity, Python packages, and external executables",
    )
    doctor.add_argument(
        "--profile",
        choices=tuple(PROFILE_REQUIREMENTS),
        default="full",
    )
    doctor.add_argument("--out", default="crosspargen_doctor.json")
    doctor.add_argument("--orca", default=None)
    doctor.add_argument("--gmx", default=None)
    doctor.add_argument("--lammps", default=None)
    doctor.add_argument("--mpiexec", default=None)
    doctor.add_argument(
        "--require-active-env-tools",
        action="store_true",
        help="Require GROMACS, LAMMPS, and MPI to resolve inside the active conda environment",
    )
    doctor.add_argument(
        "--require-managed-env-tools",
        action="store_true",
        help=(
            "Require GROMACS in the active conda environment and LAMMPS/MPI "
            "in one coherent active or crosspargen-lammps sidecar environment"
        ),
    )
    doctor.add_argument(
        "--allow-system-gmx",
        action="store_true",
        help=(
            "Allow a site-provided GROMACS outside the active conda environment "
            "while retaining managed LAMMPS/MPI cohesion checks"
        ),
    )
    doctor.add_argument(
        "--strict",
        action="store_true",
        help="Treat source/distribution identity warnings as failures",
    )
    doctor.set_defaults(func=cmd_doctor)

    bootstrap_gromacs = sub.add_parser(
        "bootstrap-gromacs",
        help=(
            "Reuse a qualified system GROMACS or build GROMACS 2024.5 with "
            "an existing host CUDA Toolkit"
        ),
    )
    bootstrap_gromacs.add_argument("--execute", action="store_true")
    bootstrap_gromacs.add_argument("--out", default="crosspargen_gromacs_bootstrap.json")
    bootstrap_gromacs.add_argument("--gmx", default=None)
    bootstrap_gromacs.add_argument("--gromacs-module", default=None)
    bootstrap_gromacs.add_argument("--cuda-root", default=None)
    bootstrap_gromacs.add_argument("--cuda-module", default=None)
    bootstrap_gromacs.add_argument(
        "--force-source-build",
        action="store_true",
        help=(
            "Skip system GROMACS discovery and exercise the host-CUDA "
            "GROMACS 2024.5 source-build path"
        ),
    )
    bootstrap_gromacs.add_argument("--prefix", default=None)
    bootstrap_gromacs.add_argument(
        "--work-dir", default=None, help="Source archive and build cache directory"
    )
    bootstrap_gromacs.add_argument(
        "--source-archive",
        default=None,
        help="Optional pre-downloaded official gromacs-2024.5.tar.gz",
    )
    bootstrap_gromacs.add_argument(
        "--jobs", type=int, default=max(1, min(16, os.cpu_count() or 1))
    )
    bootstrap_gromacs.set_defaults(func=cmd_bootstrap_gromacs)

    slurm_bundle = sub.add_parser(
        "slurm-bundle",
        help=(
            "Pack the managed CrossParGen, QM, and LAMMPS environments into an "
            "offline relocatable Slurm deployment bundle"
        ),
    )
    slurm_bundle.add_argument("--out", required=True)
    slurm_bundle.add_argument("--main-prefix", default=None)
    slurm_bundle.add_argument("--qm-prefix", default=None)
    slurm_bundle.add_argument("--lammps-prefix", default=None)
    slurm_bundle.add_argument("--conda-pack", default=None)
    slurm_bundle.add_argument(
        "--force", action="store_true", help="Replace an existing output archive."
    )
    slurm_bundle.set_defaults(func=cmd_slurm_bundle)

    copolymer_regression = sub.add_parser(
        "copolymer-regression",
        help="Run current smoke/native/protected-reference regression gates",
    )
    copolymer_regression.add_argument("--run-dir", required=True)
    copolymer_regression.set_defaults(func=cmd_copolymer_regression)

    copolymer_verify = sub.add_parser(
        "copolymer-verify",
        help="Run the requirement-by-requirement goal_20260724_0 completion audit",
    )
    copolymer_verify.add_argument("--package-dir", required=True)
    copolymer_verify.set_defaults(func=cmd_copolymer_verify)

    pe_arom = sub.add_parser(
        "pe-aromatic-input",
        help="Build the auditable PE aromatic-crosslink chemical-input, atom-typing, and RESP-planning package",
    )
    pe_arom.add_argument("--name", default="PE")
    pe_arom.add_argument("--normal-repeat-residue", default="[*]CC[*]")
    pe_arom.add_argument("--branching-residue", default="[*]C[*]C[*]")
    pe_arom.add_argument("--crosslinker", default="[*]c1ccc([*])ccc1")
    pe_arom.add_argument("--normal-repeat-residue-charge", type=int, default=0)
    pe_arom.add_argument("--crosslinker-charge", type=int, default=0)
    pe_arom.add_argument("--starting-cap", default="H")
    pe_arom.add_argument("--ending-cap", default="H")
    pe_arom.add_argument("--resp-cap", default="CH3")
    pe_arom.add_argument("--out-dir", required=True)
    pe_arom.add_argument(
        "--use-suggested-crosslinker",
        action="store_true",
        help="If the user crosslinker is invalid, explicitly use the audited para-phenylene suggestion",
    )
    pe_arom.add_argument("--run-foyer", action="store_true")
    pe_arom.add_argument("--foyer-python", default=None)
    pe_arom.add_argument("--foyer-xml", default=None)
    pe_arom.set_defaults(func=cmd_pe_aromatic_input)

    pe_resp = sub.add_parser(
        "pe-aromatic-resp",
        help="Run or collect the four ORCA RESP jobs and enforce explicit charge/equivalence constraints",
    )
    pe_resp.add_argument("--package-dir", required=True)
    pe_resp.add_argument("--execute", action="store_true", help="Run ORCA before collecting RESP charges")
    pe_resp.add_argument("--orca", default="orca")
    pe_resp.add_argument("--max-parallel", type=int, default=4)
    pe_resp.add_argument("--model", action="append", choices=[
        "starting_residue_resp",
        "normal_residue_resp",
        "ending_residue_resp",
        "crosslinked_residue_resp",
    ])
    pe_resp.add_argument("--nprocs-override", type=int, default=None)
    pe_resp.set_defaults(func=cmd_pe_aromatic_resp)

    pe_ff = sub.add_parser(
        "pe-aromatic-forcefield",
        help="Merge Foyer atom types and constrained RESP charges into RTP/specbond force-field files",
    )
    pe_ff.add_argument("--package-dir", required=True)
    pe_ff.set_defaults(func=cmd_pe_aromatic_forcefield)

    pe_build = sub.add_parser(
        "pe-aromatic-build",
        help="Build the 10-chain DP150 PE raw model with 120 four-port aromatic crosslink residues",
    )
    pe_build.add_argument("--package-dir", required=True)
    pe_build.set_defaults(func=cmd_pe_aromatic_build)

    pe_top = sub.add_parser(
        "pe-aromatic-topology",
        help="Run pdb2gmx/specbond and the GROMACS runtime parameter-completeness gate",
    )
    pe_top.add_argument("--package-dir", required=True)
    pe_top.add_argument("--gmx", default="gmx")
    pe_top.set_defaults(func=cmd_pe_aromatic_topology)

    pe_cleanup = sub.add_parser(
        "pe-aromatic-cleanup",
        help="Run latest QC/repair/InterMol-soft/L-BFGS/final-QC cleanup logic",
    )
    pe_cleanup.add_argument("--package-dir", required=True)
    pe_cleanup.add_argument("--gmx", default="gmx")
    pe_cleanup.add_argument("--jobs", type=int, default=32)
    pe_cleanup.add_argument("--ntomp", type=int, default=8)
    pe_cleanup.add_argument("--cpu-only", action="store_true")
    pe_cleanup.set_defaults(func=cmd_pe_aromatic_cleanup)

    pe_verify = sub.add_parser(
        "pe-aromatic-verify",
        help="Run the requirement-by-requirement goal_20260723_0 completion audit",
    )
    pe_verify.add_argument("--package-dir", required=True)
    pe_verify.set_defaults(func=cmd_pe_aromatic_verify)

    dgeba_deta = sub.add_parser(
        "dgeba-deta-input",
        help="Build the audited DGEBA-DETA epoxy-amine local product input package",
    )
    dgeba_deta.add_argument("--out-dir", required=True)
    dgeba_deta.add_argument("--run-foyer", action="store_true")
    dgeba_deta.add_argument("--foyer-python", default=None)
    dgeba_deta.set_defaults(func=cmd_dgeba_deta_input)

    dgeba_deta_resp = sub.add_parser(
        "dgeba-deta-resp",
        help="Run or plan the DGEBA-DETA capped local-product ORCA RESP smoke test",
    )
    dgeba_deta_resp.add_argument("--package-dir", required=True)
    dgeba_deta_resp.add_argument("--execute", action="store_true")
    dgeba_deta_resp.add_argument("--orca", default="orca")
    dgeba_deta_resp.add_argument("--nprocs", type=int, default=8)
    dgeba_deta_resp.set_defaults(func=cmd_dgeba_deta_resp)

    dgeba_deta_top = sub.add_parser(
        "dgeba-deta-local-topology",
        help="Build and validate a local GROMACS topology for the DGEBA-DETA capped product",
    )
    dgeba_deta_top.add_argument("--package-dir", required=True)
    dgeba_deta_top.add_argument("--gmx", default="gmx")
    dgeba_deta_top.add_argument("--no-execute", action="store_true")
    dgeba_deta_top.set_defaults(func=cmd_dgeba_deta_local_topology)

    dgeba_deta_stage2 = sub.add_parser(
        "dgeba-deta-stage2",
        help="Build the audited DGEBA-DETA Stage 2 double-capped connected product package",
    )
    dgeba_deta_stage2.add_argument("--package-dir", required=True)
    dgeba_deta_stage2.add_argument("--foyer-python", default=None)
    dgeba_deta_stage2.set_defaults(func=cmd_dgeba_deta_stage2)

    dgeba_deta_stage2_resp = sub.add_parser(
        "dgeba-deta-stage2-resp",
        help="Run or plan ORCA RESP for the DGEBA-DETA Stage 2 connected product",
    )
    dgeba_deta_stage2_resp.add_argument("--package-dir", required=True)
    dgeba_deta_stage2_resp.add_argument("--execute", action="store_true")
    dgeba_deta_stage2_resp.add_argument("--orca", default="orca")
    dgeba_deta_stage2_resp.add_argument("--nprocs", type=int, default=8)
    dgeba_deta_stage2_resp.set_defaults(func=cmd_dgeba_deta_stage2_resp)

    dgeba_deta_stage2_top = sub.add_parser(
        "dgeba-deta-stage2-topology",
        help="Build and validate a GROMACS topology for the DGEBA-DETA Stage 2 connected product",
    )
    dgeba_deta_stage2_top.add_argument("--package-dir", required=True)
    dgeba_deta_stage2_top.add_argument("--gmx", default="gmx")
    dgeba_deta_stage2_top.add_argument("--no-execute", action="store_true")
    dgeba_deta_stage2_top.set_defaults(func=cmd_dgeba_deta_stage2_topology)

    dgeba_deta_stage3 = sub.add_parser(
        "dgeba-deta-stage3-blocker",
        help="Record the DGEBA-DETA Stage 3 small-network architecture blocker after Stage 2 passes",
    )
    dgeba_deta_stage3.add_argument("--package-dir", required=True)
    dgeba_deta_stage3.set_defaults(func=cmd_dgeba_deta_stage3_blocker)

    dgeba_deta_epox = sub.add_parser(
        "dgeba-deta-epoxide-overlay",
        help="Run a provisional full-product epoxide Foyer/GROMACS overlay feasibility test",
    )
    dgeba_deta_epox.add_argument("--package-dir", required=True)
    dgeba_deta_epox.add_argument("--foyer-python", default=None)
    dgeba_deta_epox.add_argument("--gmx", default="gmx")
    dgeba_deta_epox.add_argument("--no-topology", action="store_true")
    dgeba_deta_epox.set_defaults(func=cmd_dgeba_deta_epoxide_overlay)

    dgeba_deta_epox_resp = sub.add_parser(
        "dgeba-deta-epoxide-overlay-resp",
        help="Run or plan ORCA RESP for the full retained-epoxide DGEBA-DETA product",
    )
    dgeba_deta_epox_resp.add_argument("--package-dir", required=True)
    dgeba_deta_epox_resp.add_argument("--execute", action="store_true")
    dgeba_deta_epox_resp.add_argument("--orca", default="orca")
    dgeba_deta_epox_resp.add_argument("--nprocs", type=int, default=8)
    dgeba_deta_epox_resp.set_defaults(func=cmd_dgeba_deta_epoxide_overlay_resp)

    reproduce = sub.add_parser("reproduce", help="Execute a non-overwriting mainline reproduction run")
    reproduce.add_argument("workflow", choices=["ps-dvb", "20260702"])
    reproduce.add_argument("--project-root", default=None)
    reproduce.add_argument("--out-dir", required=True)
    reproduce.add_argument("--execute-cleanup", action="store_true")
    reproduce.add_argument("--timeout-s", type=float, default=None)
    reproduce.add_argument("--quota-trials", type=int, default=80)
    reproduce.set_defaults(func=cmd_reproduce)
    return parser


def _rewrite_indexed_copolymer_options(argv: list[str]) -> list[str]:
    """Translate open-ended --CRU0-style aliases into argparse-owned options."""

    rewritten: list[str] = []
    patterns = (
        (re.compile(r"--CRU(\d+)$", re.IGNORECASE), "--CRU-block"),
        (re.compile(r"--CU[-_]charge(\d+)$", re.IGNORECASE), "--CU-charge-block"),
        (re.compile(r"--resp[-_]cap(\d+)$", re.IGNORECASE), "--resp-cap-block"),
        (
            re.compile(r"--branching[-_]index(\d+)$", re.IGNORECASE),
            "--branching-index-block",
        ),
    )
    for token in argv:
        replacement = None
        for pattern, option in patterns:
            match = pattern.fullmatch(token)
            if match:
                replacement = (option, match.group(1))
                break
        if replacement is None:
            rewritten.append(token)
        else:
            rewritten.extend(replacement)
    return rewritten


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    args = parser.parse_args(_rewrite_indexed_copolymer_options(raw_argv))
    try:
        if args.command in {"dry2d-build", "bulk3d-build"}:
            from .build_status import run_recorded_build

            _build_selector_options(args)
            return run_recorded_build(Path(args.run_dir), args.command, lambda: args.func(args))
        return args.func(args)
    except SelectorFailure as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
