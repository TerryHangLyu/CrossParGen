"""Common fragment parameterization interface for current academic OPLS.

The direct BOSS branch deliberately contains no LigParGen import or executable
call.  The legacy branch is retained for reference/regression and backward
compatibility.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path
from typing import Any, Callable

from rdkit import Chem

from .boss_backend import BossBackend


SUPPORTED_ACADEMIC_OPLS_BACKENDS = ("ligpargen-full", "boss-direct")


def backend_root_name(backend: str) -> str:
    if backend == "ligpargen-full":
        return "ligpargen_full"
    if backend == "boss-direct":
        return "boss_direct_full"
    raise ValueError(f"Unsupported current-academic-OPLS backend: {backend!r}")


def backend_forcefield_name(backend: str) -> str:
    if backend == "ligpargen-full":
        return "LIGPARGEN_FULL.ff"
    if backend == "boss-direct":
        return "BOSS_DIRECT.ff"
    raise ValueError(f"Unsupported current-academic-OPLS backend: {backend!r}")


def backend_parameter_source(backend: str) -> str:
    if backend == "ligpargen-full":
        return "LigParGen/BOSS"
    if backend == "boss-direct":
        return "direct BOSS 5.1 classical OPLS; no LigParGen runtime"
    raise ValueError(f"Unsupported current-academic-OPLS backend: {backend!r}")


def backend_type_prefix(backend: str) -> str:
    if backend == "ligpargen-full":
        return "LP"
    if backend == "boss-direct":
        return "BD"
    raise ValueError(f"Unsupported current-academic-OPLS backend: {backend!r}")


def parameterize_opls_fragment(
    molecule: Chem.Mol,
    work: Path,
    *,
    run_name: str,
    backend: str,
    target_charge: int,
    bossdir: str | None,
    charge_model: str,
    ligpargen_command: str | None,
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
    nonbonded_cutoff_angstrom: float = 12.0,
) -> dict[str, Any]:
    """Parameterize one connected, explicit-H molecule and normalize its output."""

    work.mkdir(parents=True, exist_ok=True)
    if backend == "boss-direct":
        direct_work = work / "direct_boss"
        # This directory is wholly owned by one fragment calculation.  Legacy
        # autozmat can segfault when an empty/stale ZMAT target survives a
        # failed attempt, so make retries deterministic without touching the
        # caller's fragment inputs or neighbouring radius calculations.
        if direct_work.exists():
            shutil.rmtree(direct_work)
        result = BossBackend(
            bossdir,
            nonbonded_cutoff_angstrom=nonbonded_cutoff_angstrom,
            runner=runner,
        ).parameterize(
            molecule,
            direct_work,
            target_charge=target_charge,
        )
        # The parser writes atom indices in the caller's RDKit order, so the
        # backend-to-local projection is intentionally the identity map.
        mapping = {index: index for index in range(molecule.GetNumAtoms())}
        return {
            "parsed": result,
            "backend_to_local": mapping,
            "command": result["manifest"]["toolchain"]["components"],
            "log": str(direct_work / "parameterization_manifest.json"),
            "work_dir": str(direct_work),
            "parameter_source": backend_parameter_source(backend),
            "charge_status": "typeQLJ_no_QM_placeholder_requires_xpoly_RESP",
            "production_ready": False,
            "runtime_ligpargen_dependency": False,
        }

    if backend != "ligpargen-full":
        raise ValueError(f"Unsupported current-academic-OPLS backend: {backend!r}")
    # Keep all legacy imports inside this branch. A boss-direct process never
    # imports LigParGen-facing adapters and never resolves its executable.
    from .ligpargen_junction_audit import (
        map_ligpargen_to_molecule,
        parse_ligpargen_itp,
    )
    from .ligpargen_provisional import (
        DEFAULTS_REQUIRED,
        _resolve_bossdir,
        _resolve_executable,
    )

    executable = _resolve_executable(ligpargen_command)
    boss = _resolve_bossdir(bossdir)
    if executable is None:
        raise FileNotFoundError("LigParGen executable was not found")
    if boss is None:
        raise FileNotFoundError("BOSSdir is unset or incomplete")
    mol_path = work / "local_model.mol"
    Chem.MolToMolFile(molecule, str(mol_path))
    command = [
        str(executable),
        "-i", str(mol_path),
        "-p", str(work),
        "-n", run_name,
        "-r", "XPF",
        "-c", str(target_charge),
        "-o", "0",
        "-cgen", charge_model,
        "-debug",
    ]
    environment = dict(os.environ)
    environment["BOSSdir"] = str(boss)
    completed = runner(
        command,
        cwd=work,
        env=environment,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )
    log_path = work / "ligpargen.log"
    log_path.write_text(completed.stdout or "", encoding="utf-8")
    if completed.returncode:
        raise RuntimeError(
            f"LigParGen exited with code {completed.returncode}; see {log_path}"
        )
    parsed = parse_ligpargen_itp(work / f"{run_name}.gmx.itp")
    if parsed["defaults"] != DEFAULTS_REQUIRED:
        raise ValueError(f"LigParGen OPLS defaults mismatch: {parsed['defaults']}")
    return {
        "parsed": parsed,
        "backend_to_local": map_ligpargen_to_molecule(molecule, parsed),
        "command": command,
        "log": str(log_path),
        "work_dir": str(work),
        "parameter_source": backend_parameter_source(backend),
        "charge_status": charge_model,
        "production_ready": True,
        "runtime_ligpargen_dependency": True,
    }


__all__ = [
    "SUPPORTED_ACADEMIC_OPLS_BACKENDS",
    "backend_forcefield_name",
    "backend_parameter_source",
    "backend_root_name",
    "backend_type_prefix",
    "parameterize_opls_fragment",
]
