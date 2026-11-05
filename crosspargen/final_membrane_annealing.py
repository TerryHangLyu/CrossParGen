from __future__ import annotations

from pathlib import Path
from typing import Any

from .annealing_energy_search import run_annealing_energy_search
from .audit import utc_timestamp, write_json
from .cleanup_engine import stage_topology_workspace
from .copolymer_cleanup import _core_geometry_accepted
from .membrane_geometry_qc import run_membrane_visual_geometry_qc
from .pe_aromatic_cleanup import _qc
from .topology import audit_network_connectivity


def run_non_crosslinked_final_annealing(
    package_dir: Path,
    *,
    cleanup_audit: dict[str, Any],
    system: str,
    chains: int,
    gmx_executable: str,
    request_gpu: bool,
    options: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Anneal a cleaned ordinary membrane until quenched energy saturates."""
    package_dir = package_dir.resolve()
    source_gro = Path(str(cleanup_audit.get("final_structure", ""))).resolve()
    source_topology = Path(str(cleanup_audit.get("final_topology", ""))).resolve()
    cleanup = cleanup_audit.get("cleanup", {})
    baseline_log = Path(
        str((cleanup.get("final_em") or {}).get("engine_log", ""))
    ).resolve()
    for required in (source_gro, source_topology, baseline_log):
        if not required.is_file():
            raise FileNotFoundError(required)

    settings = {
        "completed_cycles": 0,
        "min_cycles": 3,
        "max_cycles": 10,
        "patience": 2,
        "energy_tolerance_per_atom": 0.001,
        "pressure_bar": 100.0,
        "high_temperature_k": 1500.0,
        "ntomp": 8,
        "maxh_per_segment": 0.03,
    }
    settings.update(options or {})
    run_dir = package_dir / "ordinary_final_annealing_energy_search"
    search = run_annealing_energy_search(
        source_topology.parent,
        run_dir,
        topology=source_topology,
        seed_gro=source_gro,
        baseline_em_log=baseline_log,
        baseline_em_gro=source_gro,
        completed_cycles=int(settings["completed_cycles"]),
        min_cycles=int(settings["min_cycles"]),
        max_cycles=int(settings["max_cycles"]),
        patience=int(settings["patience"]),
        energy_tolerance_per_atom=float(settings["energy_tolerance_per_atom"]),
        pressure_bar=float(settings["pressure_bar"]),
        high_temperature_k=float(settings["high_temperature_k"]),
        gmx_executable=gmx_executable,
        ntomp=int(settings["ntomp"]),
        request_gpu=request_gpu,
        maxh_per_segment=float(settings["maxh_per_segment"]),
        execute=True,
        start_without_checkpoint=True,
    )
    best = Path(str(search.get("best_observed_minimum", ""))).resolve()
    qc_dir = run_dir / "best_observed_final_qc"
    if best.is_file():
        stage_topology_workspace(
            best,
            source_topology,
            qc_dir,
            resolver_roots=[package_dir / "generated_forcefield"],
        )
        geometry_qc = _qc(
            qc_dir,
            "conf.gro",
            f"{system}_ordinary_best_observed_qc",
            32,
        )
        connectivity = audit_network_connectivity(
            qc_dir / "topol.top",
            qc_dir / "conf.gro",
            crosslinker_resname=None,
            expected_component_count=chains,
        )
        membrane_qc = run_membrane_visual_geometry_qc(
            qc_dir,
            gro="conf.gro",
            top=(
                "topol_qc_expanded.top"
                if (qc_dir / "topol_qc_expanded.top").is_file()
                else "topol.top"
            ),
            prefix=f"{system}_ordinary_best_observed_membrane_geometry_qc",
        )
    else:
        geometry_qc = {"accepted": False, "blocker": "best_structure_missing"}
        connectivity = {"accepted": False, "blocker": "best_structure_missing"}
        membrane_qc = {"accepted_membrane_geometry": False}
    accepted = bool(
        search.get("accepted")
        and _core_geometry_accepted(geometry_qc)
        and connectivity.get("accepted")
        and membrane_qc.get("accepted_membrane_geometry")
        and int(membrane_qc.get("bond_count_checked", 0)) > 0
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "non_crosslinked_final_adaptive_annealing",
        "executed": True,
        "accepted": accepted,
        "settings": settings,
        "velocity_initialization": (
            "Fresh 300 K velocities are generated only for the first phase because "
            "the cleanup seed is an EM structure without a compatible MD checkpoint."
        ),
        "energy_search": search,
        "geometry_qc": geometry_qc,
        "connectivity": connectivity,
        "membrane_geometry_qc": membrane_qc,
        "final_structure": str(qc_dir / "conf.gro") if best.is_file() else None,
        "final_topology": str(qc_dir / "topol.top") if best.is_file() else None,
    }
    write_json(package_dir / "ordinary_final_annealing_audit.json", audit)
    return audit
