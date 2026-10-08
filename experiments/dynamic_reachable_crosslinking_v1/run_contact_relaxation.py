from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
from pathlib import Path
from typing import Any

from crosspargen.audit import utc_timestamp

from run_staged_batch import selector_view


MDP = """; Isolated contact-graph relaxation for staged reachable crosslinking.
integrator              = md
dt                      = 0.001
nsteps                  = 200000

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

pcoupl                  = C-rescale
pcoupltype              = semiisotropic
tau-p                   = 10.0
compressibility         = 4.5e-5 0.0
ref-p                   = 100.0 0.0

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
gen-seed                = 915120

annealing               = single
annealing-npoints       = 4
annealing-time          = 0 50 150 200
annealing-temp          = 300 1000 1000 300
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


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-gro", type=Path, required=True)
    parser.add_argument("--source-topology", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--gmx", type=Path, required=True)
    args = parser.parse_args()

    source_gro = args.source_gro.resolve()
    source_topology = args.source_topology.resolve()
    source_dir = source_topology.parent
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    shutil.copy2(source_gro, output_dir / "input.gro")
    shutil.copy2(source_topology, output_dir / "topol.top")
    for name in ("crosspargen_wall_atomtypes.itp", "posre.itp"):
        shutil.copy2(source_dir / name, output_dir / name)
    for forcefield in source_dir.glob("*.ff"):
        target = output_dir / forcefield.name
        if target.exists():
            shutil.rmtree(target)
        shutil.copytree(forcefield, target)
    (output_dir / "contact_relaxation.mdp").write_text(MDP, encoding="utf-8")

    grompp = [
        str(args.gmx.resolve()),
        "grompp",
        "-f",
        "contact_relaxation.mdp",
        "-c",
        "input.gro",
        "-p",
        "topol.top",
        "-o",
        "contact_relaxation.tpr",
        "-po",
        "contact_relaxation_processed.mdp",
        "-maxwarn",
        "2",
    ]
    grompp_rc = run(grompp, cwd=output_dir, stdout=output_dir / "grompp.stdout")
    mdrun = [
        str(args.gmx.resolve()),
        "mdrun",
        "-deffnm",
        "contact_relaxation",
        "-ntmpi",
        "1",
        "-ntomp",
        "8",
        "-pin",
        "off",
        "-nb",
        "gpu",
        "-pme",
        "cpu",
        "-bonded",
        "cpu",
        "-gpu_id",
        "0",
    ]
    mdrun_rc = (
        run(mdrun, cwd=output_dir, stdout=output_dir / "mdrun.stdout")
        if grompp_rc == 0
        else None
    )
    final_gro = output_dir / "contact_relaxation.gro"
    accepted = grompp_rc == 0 and mdrun_rc == 0 and final_gro.is_file()
    view: dict[str, Any] | None = None
    if accepted:
        view = selector_view(final_gro, output_dir / "next_selector_source.gro")

    audit = {
        "created_at": utc_timestamp(),
        "phase": "isolated_dynamic_reachable_contact_relaxation",
        "policy_version": "reachable_contact_relax_200ps_300_1000_300K_v1",
        "accepted": accepted,
        "source_gro": str(source_gro),
        "source_gro_sha256": sha256(source_gro),
        "source_topology": str(source_topology),
        "source_topology_sha256": sha256(source_topology),
        "mdp_sha256": sha256(output_dir / "contact_relaxation.mdp"),
        "grompp_command": grompp,
        "grompp_returncode": grompp_rc,
        "mdrun_command": mdrun,
        "mdrun_returncode": mdrun_rc,
        "final_gro": str(final_gro) if final_gro.is_file() else None,
        "final_gro_sha256": sha256(final_gro) if final_gro.is_file() else None,
        "selector_view": view,
    }
    temporary = output_dir / "contact_relaxation_audit.json.tmp"
    temporary.write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n")
    temporary.replace(output_dir / "contact_relaxation_audit.json")
    print(
        f"accepted={accepted} grompp={grompp_rc} mdrun={mdrun_rc} "
        f"output={final_gro if final_gro.is_file() else None}"
    )
    return 0 if accepted else 1


if __name__ == "__main__":
    raise SystemExit(main())
