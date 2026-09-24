#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]
if str(PROJECT_DIR) not in sys.path:
    sys.path.insert(0, str(PROJECT_DIR))

from crosspargen.audit import utc_timestamp, write_json
from crosspargen.membrane_geometry_qc import run_membrane_visual_geometry_qc
from crosspargen.pe_aromatic_cleanup import _qc


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _mdp_value(path: Path, key: str) -> str | None:
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw.split(";", 1)[0].strip()
        if "=" not in line:
            continue
        current, value = (part.strip() for part in line.split("=", 1))
        if current.lower() == key.lower():
            return value
    return None


def _maximum_force(path: Path) -> float | None:
    matches = re.findall(
        r"Maximum force\s+=\s+([0-9.eE+-]+)",
        path.read_text(encoding="utf-8", errors="replace"),
    )
    return float(matches[-1]) if matches else None


def _command_value(command: str | None, option: str) -> str | None:
    if not command:
        return None
    match = re.search(rf"(?:^|\s){re.escape(option)}\s+(\S+)", command)
    return match.group(1) if match else None


def _annealing_execution_record(
    run_dir: Path, annealing_log: str
) -> dict[str, object]:
    """Select the execution record that actually wrote the final coordinates."""
    candidates: list[tuple[Path, str]] = []
    for path in run_dir.glob("annealing*.stdout"):
        text = path.read_text(encoding="utf-8", errors="replace")
        if "Writing final coordinates" in text:
            candidates.append((path, text))
    if candidates:
        source, text = max(candidates, key=lambda item: item[0].stat().st_mtime_ns)
    else:
        source, text = run_dir / "annealing.log", annealing_log

    command_match = re.search(r"^Command line:\s*\n\s*(.+)$", text, re.MULTILINE)
    command = command_match.group(1).strip() if command_match else None
    mpi_match = re.search(r"(?:On|Using)\s+(\d+) MPI (?:rank|thread)(?:s)?", text)
    omp_match = re.search(
        r"(?:each using|Using)\s+(\d+) OpenMP threads", text, re.IGNORECASE
    )
    return {
        "command_source": str(source),
        "command_line": command,
        "allocation": {
            "ntmpi": (
                int(mpi_match.group(1))
                if mpi_match
                else int(_command_value(command, "-ntmpi") or 0) or None
            ),
            "ntomp": (
                int(omp_match.group(1))
                if omp_match
                else int(_command_value(command, "-ntomp") or 0) or None
            ),
        },
        "acceleration": {
            "nonbonded": _command_value(command, "-nb"),
            "pme": _command_value(command, "-pme"),
            "bonded": _command_value(command, "-bonded"),
        },
        "checkpoint_resume": bool(command and "-cpi" in command.split()),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Run the formal post-annealing uncrosslinked dry-film QC")
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--forcefield", type=Path, required=True)
    parser.add_argument("--chain-count", type=int, default=10)
    parser.add_argument("--jobs", type=int, default=32)
    args = parser.parse_args()
    run_dir = args.run_dir.resolve()
    forcefield = args.forcefield.resolve()
    qc_dir = run_dir / "post_annealing_qc"
    qc_dir.mkdir(parents=True, exist_ok=True)
    flat_top = qc_dir / "topol.top"
    expansion_audit = qc_dir / "topology_qc_expansion_audit.json"
    command = [
        sys.executable,
        str(PROJECT_DIR / "scripts/expand_repeated_topology_for_qc.py"),
        "--source",
        str(run_dir / "topol_single_chain.top"),
        "--output",
        str(flat_top),
        "--chain-count",
        str(args.chain_count),
        "--audit",
        str(expansion_audit),
    ]
    completed = subprocess.run(command, text=True, capture_output=True, check=False)
    (qc_dir / "expand_topology.stdout").write_text(
        completed.stdout + completed.stderr, encoding="utf-8"
    )
    if completed.returncode != 0:
        raise RuntimeError("Repeated-chain QC topology expansion failed")
    shutil.copy2(run_dir / "annealing.gro", qc_dir / "annealing.gro")
    forcefield_link = qc_dir / "10Q5.ff"
    if not forcefield_link.exists():
        forcefield_link.symlink_to(forcefield)

    geometry = _qc(qc_dir, "annealing.gro", "post_annealing", args.jobs)
    membrane = run_membrane_visual_geometry_qc(
        qc_dir,
        gro="annealing.gro",
        prefix="post_annealing_membrane_geometry_qc",
        pbc_dimensions="xy",
        # GRO coordinates are written to 0.001 nm. A coordinate rounded to
        # the upper box face must not become a physical out-of-box failure.
        out_of_box_tol_nm=5.1e-4,
    )
    annealing_log = (run_dir / "annealing.log").read_text(
        encoding="utf-8", errors="replace"
    )
    time_matches = re.findall(
        r"^\s*Time:\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)",
        annealing_log,
        flags=re.MULTILINE,
    )
    time_accounting = (
        {
            "core_time_s": float(time_matches[-1][0]),
            "wall_time_s": float(time_matches[-1][1]),
            "cpu_efficiency_percent": float(time_matches[-1][2]),
        }
        if time_matches
        else None
    )
    dt_ps = float(_mdp_value(run_dir / "annealing.mdp", "dt") or "nan")
    nsteps = int(_mdp_value(run_dir / "annealing.mdp", "nsteps") or "-1")
    engine_health = {
        "finished_mdrun": "Finished mdrun on rank" in annealing_log,
        "fatal_error_count": len(re.findall(r"Fatal error", annealing_log)),
        "lincs_warning_count": len(
            re.findall(r"LINCS WARNING|constraint warning", annealing_log, re.IGNORECASE)
        ),
        "nan_token_count": len(re.findall(r"\bnan\b", annealing_log, re.IGNORECASE)),
    }
    version_match = re.search(r"^GROMACS version:\s+(.+)$", annealing_log, re.MULTILINE)
    executable_match = re.search(r"^Executable:\s+(.+)$", annealing_log, re.MULTILINE)
    execution = _annealing_execution_record(run_dir, annealing_log)
    output_files = [
        run_dir / "input_box_topology_order.gro",
        run_dir / "topol.top",
        run_dir / "opt.gro",
        run_dir / "annealing.gro",
        run_dir / "annealing.mdp",
    ]
    rescue_path = run_dir / "first_dry_em_rescue_audit.json"
    rescue_audit = (
        json.loads(rescue_path.read_text(encoding="utf-8"))
        if rescue_path.is_file()
        else None
    )
    effective_opt_force = (
        float(rescue_audit["rescue"]["maximum_force_kj_mol_nm"])
        if rescue_audit and rescue_audit.get("accepted")
        else _maximum_force(run_dir / "opt.log")
    )
    success = bool(
        engine_health["finished_mdrun"]
        and engine_health["fatal_error_count"] == 0
        and engine_health["lincs_warning_count"] == 0
        and engine_health["nan_token_count"] == 0
        and nsteps == 11_000_000
        and dt_ps == 0.001
        and effective_opt_force is not None
        and effective_opt_force < 500.0
        and all(path.is_file() for path in output_files)
        and int(geometry.get("bond", {}).get("missing_param_count", -1)) == 0
        and int(geometry.get("bond", {}).get("fail_count", -1)) == 0
        and int(geometry.get("angle", {}).get("missing_params", -1)) == 0
        and int(geometry.get("angle", {}).get("fail_count", -1)) == 0
        and int(geometry.get("detect", {}).get("piercing_count", -1)) == 0
        and membrane.get("accepted_membrane_geometry") is True
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "formal_uncrosslinked_first_dry_post_annealing_qc",
        "success": success,
        "run_dir": str(run_dir),
        "coordinates": str(run_dir / "annealing.gro"),
        "production_topology": str(run_dir / "topol.top"),
        "geometry_qc_topology": str(flat_top),
        "schedule": {
            "dt_ps": dt_ps,
            "nsteps": nsteps,
            "total_time_ps": dt_ps * nsteps,
            "annealing_mdp": str(run_dir / "annealing.mdp"),
        },
        "engine_health": engine_health,
        "engine": {
            "gromacs_version": version_match.group(1).strip() if version_match else None,
            "executable": executable_match.group(1).strip() if executable_match else None,
            "command_line": execution["command_line"],
            "command_source": execution["command_source"],
            "allocation": execution["allocation"],
            "formal_annealing_acceleration": execution["acceleration"],
            "checkpoint_resume": execution["checkpoint_resume"],
        },
        "time_accounting": time_accounting,
        "opt_maximum_force_kj_mol_nm": effective_opt_force,
        "first_dry_em_method": "audited_l_bfgs_rescue" if rescue_audit else "steep",
        "first_dry_em_rescue_audit": rescue_audit,
        "sha256": {
            str(path.relative_to(run_dir)): _sha256(path)
            for path in output_files
            if path.is_file()
        },
        "topology_expansion_audit": json.loads(expansion_audit.read_text()),
        "geometry_qc": geometry,
        "membrane_geometry_qc": membrane,
    }
    write_json(run_dir / "post_annealing_audit.json", audit)
    write_json(run_dir / "first_dry_relaxation_audit.json", audit)
    print(json.dumps({"success": success, "audit": str(run_dir / "post_annealing_audit.json")}, indent=2))
    if not success:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
