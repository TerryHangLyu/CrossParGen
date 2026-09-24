from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path
from typing import Any

from .audit import read_json, utc_timestamp, write_json
from .cleanup import evaluate_cleanup_file
from .cleanup_runtime import require_cleanup_runtime
from .references import ReferencePaths
from .regression import audit_charge_constraints
from .replacement import audit_fragment_replacement_outputs
from .stage_runner import run_command_with_audit
from .topology import endpoints_from_mapping_json, endpoints_from_pairs, write_special_bond_check


def gromacs_env() -> dict[str, str]:
    env = os.environ.copy()
    env["GMX_MAXBACKUP"] = "-1"
    extra_libs = env.get("CROSSPARGEN_GROMACS_LD_LIBRARY_PATH")
    if extra_libs:
        existing = env.get("LD_LIBRARY_PATH", "")
        env["LD_LIBRARY_PATH"] = (
            os.pathsep.join([extra_libs, existing]) if existing else extra_libs
        )
    return env


def _copy_reference(path: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if path.is_dir():
        if dst.exists():
            shutil.rmtree(dst)
        shutil.copytree(path, dst)
    else:
        shutil.copy2(path, dst)


def default_lammps_command() -> str:
    return os.environ.get("CROSSPARGEN_LAMMPS") or shutil.which("lmp") or "lmp"


def default_intermol_python() -> str:
    return os.environ.get("CROSSPARGEN_INTERMOL_PYTHON", sys.executable)


def _copy_ps_dvb_mdp_files(refs: ReferencePaths, workdir: Path) -> list[str]:
    copied: list[str] = []
    source_dir = refs.ps_dvb / "work_ps_dvb_spacing4"
    for name in ("opt_2D_lbfgs.mdp", "opt_2D_lbfgs_emtol100.mdp"):
        source = source_dir / name
        target = workdir / name
        if source.exists():
            shutil.copy2(source, target)
            copied.append(name)
    return copied


def _run_gromacs_em(
    *,
    workdir: Path,
    out_dir: Path,
    input_gro: str,
    mdp: str,
    deffnm: str,
    ntomp: int,
    timeout_s: float | None,
    stages: list[dict[str, Any]],
) -> bool:
    grompp = run_command_with_audit(
        ["gmx", "grompp", "-f", mdp, "-c", input_gro, "-p", "topol.top", "-o", f"{deffnm}.tpr", "-maxwarn", "3"],
        workdir,
        out_dir / f"stage_{deffnm}_grompp.json",
        env=gromacs_env(),
        timeout_s=timeout_s,
    )
    stages.append({"stage": f"{deffnm}_grompp", **grompp.__dict__})
    if grompp.returncode != 0:
        return False
    mdrun = run_command_with_audit(
        ["gmx", "mdrun", "-ntmpi", "1", "-ntomp", str(ntomp), "-pin", "off", "-rdd", "1.0", "-deffnm", deffnm, "-v"],
        workdir,
        out_dir / f"stage_{deffnm}_mdrun.json",
        env=gromacs_env(),
        timeout_s=timeout_s,
    )
    stages.append({"stage": f"{deffnm}_mdrun", **mdrun.__dict__})
    return mdrun.returncode == 0


def _run_bond_qc(
    *,
    refs: ReferencePaths,
    workdir: Path,
    out_dir: Path,
    gro: str,
    prefix: str,
    timeout_s: float | None,
    stages: list[dict[str, Any]],
) -> dict[str, Any] | None:
    summary_name = f"{prefix}_bond_param_qc.json"
    result = run_command_with_audit(
        [
            sys.executable,
            str(require_cleanup_runtime() / "bond_length_param_qc.py"),
            "--workdir",
            str(workdir),
            "--gro",
            gro,
            "--top",
            "topol.top",
            "--out",
            f"{prefix}_bond_param_qc.csv",
            "--summary",
            summary_name,
        ],
        refs.project_root,
        out_dir / f"stage_{prefix}_bond_qc.json",
        env=gromacs_env(),
        timeout_s=timeout_s,
    )
    stages.append({"stage": f"{prefix}_bond_qc", **result.__dict__})
    summary = workdir / summary_name
    return read_json(summary) if summary.exists() else None


def _run_piercing_qc(
    *,
    refs: ReferencePaths,
    workdir: Path,
    out_dir: Path,
    gro: str,
    prefix: str,
    jobs: int,
    timeout_s: float | None,
    stages: list[dict[str, Any]],
) -> dict[str, Any] | None:
    summary_name = f"{prefix}_detect_all.json"
    result = run_command_with_audit(
        [
            sys.executable,
            str(require_cleanup_runtime() / "geometry_untangle.py"),
            "detect",
            "--workdir",
            str(workdir),
            "--gro",
            gro,
            "--top",
            "topol.top",
            "--auto-rings",
            "--bond-scope",
            "all",
            "--long-bond-a",
            "2.0",
            "--min-segment-t",
            "0.15",
            "--max-segment-t",
            "0.85",
            "--edge-tol-a",
            "0.03",
            "--jobs",
            str(jobs),
            "--out",
            f"{prefix}_detect_all.tsv",
            "--summary",
            summary_name,
        ],
        refs.project_root,
        out_dir / f"stage_{prefix}_piercing_qc.json",
        env=gromacs_env(),
        timeout_s=timeout_s,
    )
    stages.append({"stage": f"{prefix}_piercing_qc", **result.__dict__})
    summary = workdir / summary_name
    return read_json(summary) if summary.exists() else None


def _run_bond_relief(
    *,
    refs: ReferencePaths,
    workdir: Path,
    out_dir: Path,
    gro: str,
    out_gro: str,
    prefix: str,
    timeout_s: float | None,
    stages: list[dict[str, Any]],
) -> dict[str, Any] | None:
    summary_name = f"{prefix}_summary.json"
    result = run_command_with_audit(
        [
            sys.executable,
            str(require_cleanup_runtime() / "relieve_bond_param_deviations.py"),
            "--workdir",
            str(workdir),
            "--gro",
            gro,
            "--top",
            "topol.top",
            "--out",
            out_gro,
            "--summary",
            summary_name,
            "--cycles-csv",
            f"{prefix}_cycles.csv",
            "--threshold-a",
            "0.245",
            "--target-delta-a",
            "0.02",
            "--max-step-a",
            "0.01",
            "--max-cycles",
            "20",
            "--max-bonds-per-cycle",
            "20",
            "--same-residue-depth",
            "2",
            "--same-residue-cross-depth",
            "0",
            "--cross-residue-depth",
            "0",
            "--atom-depth-cross",
            "1",
            "--decay",
            "0.5",
            "--positive-only",
        ],
        refs.project_root,
        out_dir / f"stage_{prefix}.json",
        env=gromacs_env(),
        timeout_s=timeout_s,
    )
    stages.append({"stage": prefix, **result.__dict__})
    summary = workdir / summary_name
    return read_json(summary) if summary.exists() else None


def prepare_ps_dvb_cleanup_start(
    *,
    refs: ReferencePaths,
    workdir: Path,
    out_dir: Path,
    start_gro: str,
    jobs: int,
    ntomp: int,
    timeout_s: float | None,
) -> dict[str, Any]:
    stages: list[dict[str, Any]] = []
    copied_mdps = _copy_ps_dvb_mdp_files(refs, workdir)
    direct_ok = _run_gromacs_em(
        workdir=workdir,
        out_dir=out_dir,
        input_gro=start_gro,
        mdp="opt_2D_lbfgs.mdp",
        deffnm="mainline_ps_dvb_preclean_direct_em",
        ntomp=ntomp,
        timeout_s=timeout_s,
        stages=stages,
    )
    if not direct_ok:
        audit = {
            "created_at": utc_timestamp(),
            "phase": "ps_dvb_precleanup_relax",
            "copied_mdps": copied_mdps,
            "stages": stages,
            "out_gro": None,
            "passed": False,
            "stop_reason": "direct EM failed",
        }
        write_json(out_dir / "ps_dvb_precleanup_relax_audit.json", audit)
        return audit

    direct_gro = "mainline_ps_dvb_preclean_direct_em.gro"
    direct_bond = _run_bond_qc(refs=refs, workdir=workdir, out_dir=out_dir, gro=direct_gro, prefix="mainline_ps_dvb_preclean_direct_em", timeout_s=timeout_s, stages=stages)
    direct_piercing = _run_piercing_qc(refs=refs, workdir=workdir, out_dir=out_dir, gro=direct_gro, prefix="mainline_ps_dvb_preclean_direct_em", jobs=jobs, timeout_s=timeout_s, stages=stages)

    relief1 = _run_bond_relief(
        refs=refs,
        workdir=workdir,
        out_dir=out_dir,
        gro=direct_gro,
        out_gro="mainline_ps_dvb_preclean_relief1.gro",
        prefix="mainline_ps_dvb_preclean_relief1",
        timeout_s=timeout_s,
        stages=stages,
    )
    if not relief1 or int(relief1.get("final_bad_bond_count", 999999)) != 0:
        passed = False
        stop_reason = "relief1 did not clear selected bond deviations"
    else:
        passed = _run_gromacs_em(
            workdir=workdir,
            out_dir=out_dir,
            input_gro="mainline_ps_dvb_preclean_relief1.gro",
            mdp="opt_2D_lbfgs.mdp",
            deffnm="mainline_ps_dvb_preclean_relief1_final_em",
            ntomp=ntomp,
            timeout_s=timeout_s,
            stages=stages,
        )
        stop_reason = None if passed else "relief1 final EM failed"

    relief1_em_bond = None
    relief1_em_piercing = None
    relief2 = None
    if passed:
        relief1_em_gro = "mainline_ps_dvb_preclean_relief1_final_em.gro"
        relief1_em_bond = _run_bond_qc(refs=refs, workdir=workdir, out_dir=out_dir, gro=relief1_em_gro, prefix="mainline_ps_dvb_preclean_relief1_final_em", timeout_s=timeout_s, stages=stages)
        relief1_em_piercing = _run_piercing_qc(refs=refs, workdir=workdir, out_dir=out_dir, gro=relief1_em_gro, prefix="mainline_ps_dvb_preclean_relief1_final_em", jobs=jobs, timeout_s=timeout_s, stages=stages)
        relief2 = _run_bond_relief(
            refs=refs,
            workdir=workdir,
            out_dir=out_dir,
            gro=relief1_em_gro,
            out_gro="mainline_ps_dvb_preclean_relief2.gro",
            prefix="mainline_ps_dvb_preclean_relief2",
            timeout_s=timeout_s,
            stages=stages,
        )
        passed = bool(relief2 and int(relief2.get("final_bad_bond_count", 999999)) == 0)
        stop_reason = None if passed else "relief2 did not clear selected bond deviations"

    out_gro = "mainline_ps_dvb_preclean_relief2.gro" if passed else None
    final_bond = None
    final_piercing = None
    if out_gro:
        final_bond = _run_bond_qc(refs=refs, workdir=workdir, out_dir=out_dir, gro=out_gro, prefix="mainline_ps_dvb_preclean_relief2", timeout_s=timeout_s, stages=stages)
        final_piercing = _run_piercing_qc(refs=refs, workdir=workdir, out_dir=out_dir, gro=out_gro, prefix="mainline_ps_dvb_preclean_relief2", jobs=jobs, timeout_s=timeout_s, stages=stages)
        passed = (
            final_bond is not None
            and final_piercing is not None
            and final_bond.get("missing_param_count") == 0
            and final_bond.get("fail_count") == 0
            and final_piercing.get("piercing_count") == 0
        )
        stop_reason = None if passed else "precleanup final QC failed"

    audit = {
        "created_at": utc_timestamp(),
        "phase": "ps_dvb_precleanup_relax",
        "input_gro": start_gro,
        "out_gro": out_gro,
        "copied_mdps": copied_mdps,
        "parameters": {
            "direct_em_mdp": "opt_2D_lbfgs.mdp",
            "final_cleanup_mdp": "opt_2D_lbfgs_emtol100.mdp",
            "bond_relief_threshold_a": 0.245,
            "bond_relief_target_delta_a": 0.02,
            "bond_relief_max_step_a": 0.01,
            "bond_relief_max_cycles": 20,
            "bond_relief_max_bonds_per_cycle": 20,
        },
        "direct_em_bond_qc": direct_bond,
        "direct_em_piercing_qc": direct_piercing,
        "relief1": relief1,
        "relief1_final_em_bond_qc": relief1_em_bond,
        "relief1_final_em_piercing_qc": relief1_em_piercing,
        "relief2": relief2,
        "final_bond_qc": final_bond,
        "final_piercing_qc": final_piercing,
        "stages": stages,
        "passed": passed,
        "stop_reason": stop_reason,
    }
    write_json(out_dir / "ps_dvb_precleanup_relax_audit.json", audit)
    return audit


def reproduce_ps_dvb(refs: ReferencePaths, out_dir: Path, *, execute_cleanup: bool = False, timeout_s: float | None = None) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    workdir = out_dir / "work_ps_dvb"
    workdir.mkdir(parents=True, exist_ok=True)
    stages: list[dict[str, Any]] = []

    manifest = refs.ps_dvb / "ps_dvb_build_manifest_spacing4.json"
    build_cmd = [
        sys.executable,
        str(refs.ps_dvb / "build_ps_dvb_crosslinked_pdb.py"),
        "--manifest",
        str(manifest),
        "--out-pdb",
        str(workdir / "out_ps_dvb_crosslinked.pdb"),
        "--insertion-map",
        str(workdir / "ps_dvb_insertion_map.csv"),
        "--endpoint-map",
        str(workdir / "ps_dvb_endpoint_mapping.csv"),
        "--audit",
        str(workdir / "ps_dvb_crosslinked_pdb_build_audit.json"),
    ]
    build_result = run_command_with_audit(build_cmd, refs.project_root, out_dir / "stage_build_ps_dvb.json", env=gromacs_env(), timeout_s=timeout_s)
    stages.append({"stage": "fragment_replacement_execute", **build_result.__dict__})
    if build_result.returncode != 0:
        audit = {
            "created_at": utc_timestamp(),
            "workflow": "reproduce_ps_dvb",
            "out_dir": str(out_dir),
            "workdir": str(workdir),
            "execute_cleanup": execute_cleanup,
            "stages": stages,
            "passed": False,
            "stop_reason": "fragment replacement command failed",
        }
        write_json(out_dir / "reproduce_ps_dvb_audit.json", audit)
        return audit

    replacement = audit_fragment_replacement_outputs(
        insertion_csv=workdir / "ps_dvb_insertion_map.csv",
        endpoint_csv=workdir / "ps_dvb_endpoint_mapping.csv",
        out_structure=workdir / "out_ps_dvb_crosslinked.pdb",
        expected_fragment_count=120,
        expected_endpoint_count=480,
        out_json=out_dir / "ps_dvb_fragment_replacement_audit.json",
        build_audit_json=workdir / "ps_dvb_crosslinked_pdb_build_audit.json",
    )

    pdb2gmx_cmd = [
        sys.executable,
        str(refs.ps_dvb / "run_ps_dvb_pdb2gmx.py"),
        "--workdir",
        str(workdir),
        "--crosslinked-pdb",
        str(workdir / "out_ps_dvb_crosslinked.pdb"),
        "--insertion-map",
        str(workdir / "ps_dvb_insertion_map.csv"),
        "--mapping-json",
        str(refs.ps_dvb / "inputs" / "ps_dvb_fragment_mapping.json"),
        "--overlay-dir",
        str(refs.ps_dvb / "inputs" / "10Q5_ps_dvb_overlay"),
        "--audit",
        str(workdir / "ps_dvb_pdb2gmx_audit.json"),
        "--execute",
        "--overwrite",
    ]
    pdb2gmx_result = run_command_with_audit(pdb2gmx_cmd, refs.project_root, out_dir / "stage_pdb2gmx_ps_dvb.json", env=gromacs_env(), timeout_s=timeout_s)
    stages.append({"stage": "pdb2gmx_execute", **pdb2gmx_result.__dict__})
    if pdb2gmx_result.returncode != 0:
        audit = {
            "created_at": utc_timestamp(),
            "workflow": "reproduce_ps_dvb",
            "out_dir": str(out_dir),
            "workdir": str(workdir),
            "execute_cleanup": execute_cleanup,
            "stages": stages,
            "replacement": replacement,
            "passed": False,
            "stop_reason": "pdb2gmx command failed",
        }
        write_json(out_dir / "reproduce_ps_dvb_audit.json", audit)
        return audit

    specbond = write_special_bond_check(
        top_path=workdir / "topol.top",
        insertion_csv=workdir / "ps_dvb_insertion_map.csv",
        endpoints=endpoints_from_mapping_json(refs.ps_dvb / "inputs" / "ps_dvb_fragment_mapping.json"),
        out_csv=out_dir / "ps_dvb_specbond_check.csv",
        summary_json=out_dir / "ps_dvb_specbond_check.json",
    )

    precleanup_audit: dict[str, Any] | None = None
    cleanup_audit: dict[str, Any] | None = None
    if execute_cleanup:
        rigidfit_cmd = [
            sys.executable,
            str(refs.ps_dvb / "rigidify_ps_dvb_fragments_in_gro.py"),
            "--gro",
            str(workdir / "conf.gro"),
            "--insertion-map",
            str(workdir / "ps_dvb_insertion_map.csv"),
            "--out",
            str(workdir / "conf_pdv_rigidfit.gro"),
            "--audit",
            str(workdir / "pdv_rigidfit_audit.json"),
        ]
        rigidfit_result = run_command_with_audit(rigidfit_cmd, refs.project_root, out_dir / "stage_rigidfit_ps_dvb.json", env=gromacs_env(), timeout_s=timeout_s)
        stages.append({"stage": "post_pdb2gmx_rigidfit", **rigidfit_result.__dict__})
        cleanup_start_gro = "conf_pdv_rigidfit.gro"
        if rigidfit_result.returncode == 0:
            precleanup_audit = prepare_ps_dvb_cleanup_start(
                refs=refs,
                workdir=workdir,
                out_dir=out_dir,
                start_gro=cleanup_start_gro,
                jobs=32,
                ntomp=32,
                timeout_s=timeout_s,
            )
            if precleanup_audit.get("passed"):
                cleanup_start_gro = str(precleanup_audit["out_gro"])

        if precleanup_audit and precleanup_audit.get("passed"):
            cleanup_cmd = [
                sys.executable,
                str(refs.ps_dvb / "run_ps_dvb_cleanup.py"),
                "--workdir",
                str(workdir),
                "--batch-dir",
                str(out_dir / "cleanup_batch"),
                "--start-gro",
                cleanup_start_gro,
                "--prefix",
                "mainline_ps_dvb_cleanup",
                "--summary",
                "mainline_ps_dvb_cleanup_summary.csv",
                "--audit",
                str(out_dir / "mainline_ps_dvb_cleanup_audit.json"),
                "--jobs",
                "8",
                "--ntomp",
                "8",
                "--final-em-mdp",
                "opt_2D_lbfgs_emtol100.mdp",
                "--final-fmax",
                "100",
                "--lammps-command",
                default_lammps_command(),
                "--intermol-python",
                default_intermol_python(),
                "--overwrite-link",
            ]
            cleanup_result = run_command_with_audit(cleanup_cmd, refs.project_root, out_dir / "stage_cleanup_ps_dvb.json", env=gromacs_env(), timeout_s=timeout_s)
            stages.append({"stage": "cleanup_execute", **cleanup_result.__dict__})
            if (out_dir / "mainline_ps_dvb_cleanup_audit.json").exists():
                cleanup_audit = evaluate_cleanup_file(out_dir / "mainline_ps_dvb_cleanup_audit.json", out_dir / "ps_dvb_cleanup_qc.json")

    charge_rows = audit_charge_constraints(refs)
    ps_charge_passed = any(
        row["requirement"].startswith("PS-DVB") and row["passed"]
        for row in charge_rows
    )
    passed = (
        build_result.returncode == 0
        and pdb2gmx_result.returncode == 0
        and replacement["passed"]
        and specbond["passed"]
        and ps_charge_passed
        and (not execute_cleanup or bool(precleanup_audit and precleanup_audit["passed"] and cleanup_audit and cleanup_audit["passed"]))
    )
    audit = {
        "created_at": utc_timestamp(),
        "workflow": "reproduce_ps_dvb",
        "out_dir": str(out_dir),
        "workdir": str(workdir),
        "execute_cleanup": execute_cleanup,
        "stages": stages,
        "replacement": replacement,
        "specbond": specbond,
        "charge_rows": charge_rows,
        "precleanup": precleanup_audit,
        "cleanup": cleanup_audit,
        "passed": passed,
    }
    write_json(out_dir / "reproduce_ps_dvb_audit.json", audit)
    return audit


def reproduce_20260702(
    refs: ReferencePaths,
    out_dir: Path,
    *,
    execute_cleanup: bool = False,
    timeout_s: float | None = None,
    quota_trials: int = 80,
) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    workdir = out_dir / "sample_00"
    if workdir.exists():
        shutil.rmtree(workdir)
    cmd = [
        sys.executable,
        str(refs.regression_20260702 / "run_regression_20260702.py"),
        "--workdir",
        str(workdir),
        "--force",
        "--cleanup-prefix",
        "mainline_20260702_cleanup",
        "--jobs",
        "8",
        "--ntomp",
        "8",
        "--lammps-np",
        "1",
        "--quota-trials",
        str(quota_trials),
    ]
    if not execute_cleanup:
        cmd.append("--skip-cleanup")
    else:
        cmd.extend(["--lammps-command", default_lammps_command()])
    result = run_command_with_audit(cmd, refs.project_root, out_dir / "stage_regression_20260702.json", env=gromacs_env(), timeout_s=timeout_s)
    if result.returncode != 0:
        audit = {
            "created_at": utc_timestamp(),
            "workflow": "reproduce_20260702",
            "out_dir": str(out_dir),
            "workdir": str(workdir),
            "execute_cleanup": execute_cleanup,
            "quota_trials": quota_trials,
            "stage": result.__dict__,
            "passed": False,
            "stop_reason": "regression command failed",
        }
        write_json(out_dir / "reproduce_20260702_audit.json", audit)
        return audit

    replacement = audit_fragment_replacement_outputs(
        insertion_csv=workdir / "insertion_map.csv",
        endpoint_csv=workdir / "endpoint_mapping.csv",
        out_structure=workdir / "conf.gro",
        expected_fragment_count=120,
        expected_endpoint_count=480,
        out_json=out_dir / "regression_20260702_fragment_replacement_audit.json",
    )
    specbond = write_special_bond_check(
        top_path=workdir / "topol.top",
        insertion_csv=workdir / "insertion_map.csv",
        endpoints=endpoints_from_pairs(["C01:C0Y", "C02:C0X", "C03:C0Y", "C04:C0X"]),
        out_csv=out_dir / "regression_20260702_specbond_check.csv",
        summary_json=out_dir / "regression_20260702_specbond_check.json",
    )
    cleanup_audit = None
    cleanup_summary = workdir / "mainline_20260702_cleanup_summary.json"
    if execute_cleanup and cleanup_summary.exists():
        cleanup_audit = evaluate_cleanup_file(cleanup_summary, out_dir / "regression_20260702_cleanup_qc.json")

    charge_rows = audit_charge_constraints(refs)
    charge_passed = any(
        row["requirement"].startswith("20260702") and row["passed"]
        for row in charge_rows
    )
    passed = (
        result.returncode == 0
        and replacement["passed"]
        and specbond["passed"]
        and charge_passed
        and (not execute_cleanup or bool(cleanup_audit and cleanup_audit["passed"]))
    )
    audit = {
        "created_at": utc_timestamp(),
        "workflow": "reproduce_20260702",
        "out_dir": str(out_dir),
        "workdir": str(workdir),
        "execute_cleanup": execute_cleanup,
        "quota_trials": quota_trials,
        "stage": result.__dict__,
        "replacement": replacement,
        "specbond": specbond,
        "charge_rows": charge_rows,
        "cleanup": cleanup_audit,
        "passed": passed,
    }
    write_json(out_dir / "reproduce_20260702_audit.json", audit)
    return audit
