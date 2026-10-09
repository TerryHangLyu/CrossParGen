from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
from pathlib import Path
from typing import Any

from crosspargen.audit import utc_timestamp
from crosspargen.cleanup_engine import stage_topology_workspace
from crosspargen.fixed_z_box import audit_gro_wall_clearance
from crosspargen.membrane_geometry_qc import run_membrane_visual_geometry_qc
from crosspargen.pe_aromatic_cleanup import _qc
from crosspargen.topology import audit_network_connectivity
from thickness_contract import audit_material_thickness


MDP = """; Isolated final stability test for dynamic reachable crosslinking.
integrator              = md
dt                      = 0.001
nsteps                  = 100000

nstxout-compressed      = 5000
nstvout                 = 0
nstenergy               = 1000
nstlog                  = 1000

cutoff-scheme           = Verlet
nstlist                 = 20
rlist                   = 1.5
rcoulomb                = 1.2
rvdw                    = 1.2
rvdw-switch             = 0.9
vdw-modifier            = Potential-shift-Verlet
DispCorr                = EnerPres
coulombtype             = PME

tcoupl                  = V-rescale
tc-grps                 = System
tau-t                   = 0.5
ref-t                   = 300
pcoupl                  = no

constraints             = h-bonds
constraint-algorithm    = lincs
lincs-iter              = 1
lincs-order             = 4

pbc                     = xy
periodic-molecules      = yes
wall-r-linpot           = 0.2
ewald-geometry          = 3dc
nwall                   = 2
wall-atomtype           = W W
wall-type               = 12-6

gen-vel                 = yes
gen-temp                = 300
gen-seed                = 181120
"""


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def run(command: list[str], *, cwd: Path, stdout: Path) -> int:
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = "8"
    environment["OPENBLAS_NUM_THREADS"] = "1"
    environment["MKL_NUM_THREADS"] = "1"
    with stdout.open("w", encoding="utf-8") as handle:
        completed = subprocess.run(
            command,
            cwd=cwd,
            env=environment,
            stdout=handle,
            stderr=subprocess.STDOUT,
            text=True,
            check=False,
        )
    return int(completed.returncode)


def z_occupancy(path: Path, *, bins: int = 15) -> dict[str, Any]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    atom_count = int(lines[1].strip())
    box_z = float(lines[2 + atom_count].split()[2])
    z_values: list[float] = []
    for line in lines[2 : 2 + atom_count]:
        if line[5:10].strip().upper() == "CL":
            continue
        z_values.append(float(line[36:44]))
    counts = [0] * bins
    for z_nm in z_values:
        index = max(0, min(bins - 1, int(bins * z_nm / box_z)))
        counts[index] += 1
    occupied = sum(count > 0 for count in counts)
    return {
        "atom_count_without_counterions": len(z_values),
        "box_height_nm": box_z,
        "minimum_z_nm": min(z_values),
        "maximum_z_nm": max(z_values),
        "span_nm": max(z_values) - min(z_values),
        "bin_count": bins,
        "bin_population": counts,
        "occupied_bin_count": occupied,
        "occupied_bin_fraction": occupied / bins,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-gro", type=Path, required=True)
    parser.add_argument("--source-topology", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--minimum-robust-z-span-fraction", type=float, default=0.0)
    parser.add_argument("--minimum-occupied-z-bin-fraction", type=float, default=0.0)
    parser.add_argument("--maximum-interior-empty-z-bin-run", type=int)
    args = parser.parse_args()

    source_gro = args.source_gro.resolve()
    source_topology = args.source_topology.resolve()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    bundle = stage_topology_workspace(source_gro, source_topology, output_dir)
    (output_dir / "stability.mdp").write_text(MDP, encoding="utf-8")

    grompp = [
        str(args.gmx.resolve()), "grompp", "-f", "stability.mdp", "-c", "conf.gro",
        "-p", "topol.top", "-o", "stability.tpr", "-po", "stability_processed.mdp",
        "-maxwarn", "2",
    ]
    grompp_rc = run(grompp, cwd=output_dir, stdout=output_dir / "grompp.stdout")
    mdrun = [
        str(args.gmx.resolve()), "mdrun", "-deffnm", "stability", "-ntmpi", "1",
        "-ntomp", str(args.jobs), "-pin", "off", "-nb", "gpu", "-pme", "cpu",
        "-bonded", "cpu", "-gpu_id", "0",
    ]
    mdrun_rc = (
        run(mdrun, cwd=output_dir, stdout=output_dir / "mdrun.stdout")
        if grompp_rc == 0
        else None
    )
    final_gro = output_dir / "stability.gro"
    qc: dict[str, Any] | None = None
    visual: dict[str, Any] | None = None
    wall: dict[str, Any] | None = None
    connectivity: dict[str, Any] | None = None
    occupancy_after: dict[str, Any] | None = None
    thickness_after: dict[str, Any] | None = None
    if mdrun_rc == 0 and final_gro.is_file():
        qc = _qc(output_dir, final_gro.name, "stability", args.jobs)
        visual = run_membrane_visual_geometry_qc(
            output_dir,
            gro=final_gro.name,
            top="topol.top",
            prefix="stability_membrane_geometry",
            pbc_dimensions="xy",
        )
        wall = audit_gro_wall_clearance(final_gro)
        connectivity = audit_network_connectivity(
            output_dir / "topol.top",
            final_gro,
            excluded_resnames=("CL",),
            crosslinker_resname="XLK",
            expected_crosslinker_external_bonds=2,
            expected_component_count=1,
        )
        occupancy_after = z_occupancy(final_gro)
        thickness_after = audit_material_thickness(
            final_gro,
            minimum_robust_span_fraction=args.minimum_robust_z_span_fraction,
            minimum_occupied_bin_fraction=args.minimum_occupied_z_bin_fraction,
            maximum_interior_empty_run=args.maximum_interior_empty_z_bin_run,
        )
    accepted = bool(
        grompp_rc == 0
        and mdrun_rc == 0
        and final_gro.is_file()
        and qc
        and qc.get("accepted_geometry")
        and visual
        and visual.get("accepted_membrane_geometry")
        and wall
        and wall.get("accepted")
        and connectivity
        and connectivity.get("accepted")
        and thickness_after
        and thickness_after.get("accepted")
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "isolated_dynamic_reachable_final_stability",
        "policy_version": "original_ff_300K_nvt_100ps_fixed_z_walls_v1",
        "accepted": accepted,
        "source_gro": str(source_gro),
        "source_gro_sha256": sha256(source_gro),
        "source_topology": str(source_topology),
        "source_topology_sha256": sha256(source_topology),
        "topology_bundle": bundle,
        "mdp_sha256": sha256(output_dir / "stability.mdp"),
        "grompp_command": grompp,
        "grompp_returncode": grompp_rc,
        "mdrun_command": mdrun,
        "mdrun_returncode": mdrun_rc,
        "final_gro": str(final_gro) if final_gro.is_file() else None,
        "final_gro_sha256": sha256(final_gro) if final_gro.is_file() else None,
        "z_occupancy_before": z_occupancy(source_gro),
        "z_occupancy_after": occupancy_after,
        "material_thickness_before": audit_material_thickness(source_gro),
        "material_thickness_after": thickness_after,
        "geometry_qc": qc,
        "membrane_geometry_qc": visual,
        "wall_clearance": wall,
        "network_connectivity": connectivity,
    }
    temporary = output_dir / "stability_audit.json.tmp"
    temporary.write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n")
    temporary.replace(output_dir / "stability_audit.json")
    print(
        f"accepted={accepted} grompp={grompp_rc} mdrun={mdrun_rc} "
        f"audit={output_dir / 'stability_audit.json'}"
    )
    return 0 if accepted else 2


if __name__ == "__main__":
    raise SystemExit(main())
