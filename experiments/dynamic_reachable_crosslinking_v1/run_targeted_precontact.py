from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import shutil
import subprocess
from pathlib import Path
from typing import Any

import numpy as np

import plan_staged_reachable as planner
from crosspargen.audit import utc_timestamp
from crosspargen.v5_balanced_selector import build_site_inventory
from run_staged_batch import selector_view


MDP_TEMPLATE = """; Isolated topology-directed precontact steering.
integrator              = md
dt                      = 0.001
nsteps                  = 100000

nstxout-compressed      = 2500
nstvout                 = 0
nstenergy               = 500
nstlog                   = 500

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
lincs-iter              = 2
lincs-order             = 6

pbc                     = xy
periodic-molecules      = yes
wall-r-linpot           = 0.2
ewald-geometry          = 3dc
nwall                   = 2
wall-atomtype           = W W
wall-type               = 12-6

gen-vel                 = yes
gen-temp                = 300
gen-seed                = 915140

annealing               = single
annealing-npoints       = 4
annealing-time          = 0 25 75 100
annealing-temp          = 300 600 600 300

pull                    = yes
pull-ngroups            = {pull_ngroups}
pull-ncoords            = {pull_ncoords}
pull-nstxout             = 100
pull-nstfout             = 100
pull-pbc-ref-prev-step-com = yes
{pull_block}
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


def choose_endpoints(
    selector_gro: Path,
    selector_config: Path,
    prior_plan: Path,
    pairs: list[tuple[int, int]],
) -> list[dict[str, Any]]:
    prior = planner.load_prior(prior_plan)
    used = {
        planner.endpoint_key(edge[side])
        for edge in prior
        for side in ("site_a", "site_b")
    }
    reserved = set(used)
    definition = planner.site_definition(selector_config)
    sites, _residues, box = build_site_inventory(
        selector_gro,
        chain_count=planner.CHAIN_COUNT,
        residues_per_chain=planner.RESIDUES_PER_CHAIN,
        site_definition=definition,
    )
    by_chain = {
        chain: [
            site
            for site in sites
            if int(site["chain_index"]) == chain
            and planner.branch_index(site) in planner.TARGET_BRANCHES
        ]
        for chain in range(planner.CHAIN_COUNT)
    }
    selected = []
    for chain_a, chain_b in pairs:
        candidates = []
        for site_a in by_chain[chain_a]:
            if planner.endpoint_key(site_a) in reserved:
                continue
            for site_b in by_chain[chain_b]:
                if planner.endpoint_key(site_b) in reserved:
                    continue
                delta = np.array(
                    [
                        float(site_b["x_A"]) - float(site_a["x_A"]),
                        float(site_b["y_A"]) - float(site_a["y_A"]),
                        float(site_b["z_A"]) - float(site_a["z_A"]),
                    ]
                )
                delta[0] -= round(delta[0] / float(box[0])) * float(box[0])
                delta[1] -= round(delta[1] / float(box[1])) * float(box[1])
                candidates.append(
                    (float(np.linalg.norm(delta)), delta.copy(), site_a, site_b)
                )
        if not candidates:
            raise RuntimeError(f"No unused endpoint pair for chains {chain_a}-{chain_b}")
        distance, delta, site_a, site_b = min(candidates, key=lambda row: row[0])
        reserved.add(planner.endpoint_key(site_a))
        reserved.add(planner.endpoint_key(site_b))
        selected.append(selected_row(site_a, site_b, delta, distance))
    return selected


def selected_row(
    site_a: dict[str, Any],
    site_b: dict[str, Any],
    delta: np.ndarray,
    distance: float,
) -> dict[str, Any]:
    if distance <= 0.0:
        raise ValueError("Targeted precontact endpoints must not be coincident")
    return {
        "pair": [int(site_a["chain_index"]), int(site_b["chain_index"])],
        "initial_distance_A": distance,
        "initial_delta_A": [float(value) for value in delta],
        "pull_direction": [float(value / distance) for value in delta],
        "site_a": dict(site_a),
        "site_b": dict(site_b),
    }


def choose_explicit_endpoints(
    selector_gro: Path,
    selector_config: Path,
    prior_plan: Path,
    endpoint_pairs: list[tuple[tuple[int, int], tuple[int, int]]],
) -> list[dict[str, Any]]:
    prior = planner.load_prior(prior_plan)
    reserved = {
        planner.endpoint_key(edge[side])
        for edge in prior
        for side in ("site_a", "site_b")
    }
    definition = planner.site_definition(selector_config)
    sites, _residues, box = build_site_inventory(
        selector_gro,
        chain_count=planner.CHAIN_COUNT,
        residues_per_chain=planner.RESIDUES_PER_CHAIN,
        site_definition=definition,
    )
    by_endpoint = {planner.endpoint_key(site): site for site in sites}
    selected = []
    for endpoint_a, endpoint_b in endpoint_pairs:
        if endpoint_a not in by_endpoint or endpoint_b not in by_endpoint:
            raise ValueError(
                "Explicit endpoint is absent from the selector structure: "
                f"{endpoint_a}-{endpoint_b}"
            )
        if endpoint_a in reserved or endpoint_b in reserved:
            raise ValueError(
                "Explicit endpoint is already reserved by the prior plan: "
                f"{endpoint_a}-{endpoint_b}"
            )
        if endpoint_a[0] == endpoint_b[0]:
            raise ValueError("Targeted precontact requires endpoints on different chains")
        site_a = by_endpoint[endpoint_a]
        site_b = by_endpoint[endpoint_b]
        delta = np.array(
            [
                float(site_b["x_A"]) - float(site_a["x_A"]),
                float(site_b["y_A"]) - float(site_a["y_A"]),
                float(site_b["z_A"]) - float(site_a["z_A"]),
            ]
        )
        delta[0] -= round(delta[0] / float(box[0])) * float(box[0])
        delta[1] -= round(delta[1] / float(box[1])) * float(box[1])
        distance = float(np.linalg.norm(delta))
        reserved.update((endpoint_a, endpoint_b))
        selected.append(selected_row(site_a, site_b, delta, distance))
    return selected


def parse_endpoint_pair(token: str) -> tuple[tuple[int, int], tuple[int, int]]:
    try:
        left, right = token.split("-", maxsplit=1)
        endpoint_a = tuple(int(value) for value in left.split(":", maxsplit=1))
        endpoint_b = tuple(int(value) for value in right.split(":", maxsplit=1))
    except (TypeError, ValueError) as exc:
        raise ValueError(
            "Explicit endpoints must use CHAIN:ZERO_BASED_SEQUENCE-"
            "CHAIN:ZERO_BASED_SEQUENCE notation"
        ) from exc
    if len(endpoint_a) != 2 or len(endpoint_b) != 2:
        raise ValueError("Each explicit endpoint requires a chain and sequence index")
    return endpoint_a, endpoint_b


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-gro", type=Path, required=True)
    parser.add_argument("--source-topology", type=Path, required=True)
    parser.add_argument("--selector-gro", type=Path, required=True)
    parser.add_argument("--selector-config", type=Path, required=True)
    parser.add_argument("--prior-plan", type=Path, required=True)
    target_group = parser.add_mutually_exclusive_group(required=True)
    target_group.add_argument("--pairs", nargs="+")
    target_group.add_argument("--endpoints", nargs="+")
    parser.add_argument("--target-distance-nm", type=float, default=1.5)
    parser.add_argument("--force-constant", type=float, default=2000.0)
    parser.add_argument(
        "--hold-target",
        action="store_true",
        help="Hold every component at the target for the full trajectory instead of ramping",
    )
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--gmx", type=Path, required=True)
    args = parser.parse_args()
    if not 100.0 <= args.force_constant <= 20000.0:
        raise ValueError("Pull force constant must be between 100 and 20000")

    source_gro = args.source_gro.resolve()
    source_topology = args.source_topology.resolve()
    selector_gro = args.selector_gro.resolve()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    if args.endpoints:
        endpoint_pairs = [parse_endpoint_pair(token) for token in args.endpoints]
        selected = choose_explicit_endpoints(
            selector_gro,
            args.selector_config.resolve(),
            args.prior_plan.resolve(),
            endpoint_pairs,
        )
    else:
        pairs = [tuple(int(value) for value in token.split("-")) for token in args.pairs]
        if any(len(pair) != 2 or pair[0] >= pair[1] for pair in pairs):
            raise ValueError("Pairs must use ascending CHAIN-CHAIN notation")
        selected = choose_endpoints(
            selector_gro,
            args.selector_config.resolve(),
            args.prior_plan.resolve(),
            pairs,
        )

    shutil.copy2(source_gro, output_dir / "input.gro")
    shutil.copy2(source_topology, output_dir / "topol.top")
    for name in ("crosspargen_wall_atomtypes.itp", "posre.itp"):
        shutil.copy2(source_topology.parent / name, output_dir / name)
    for forcefield in source_topology.parent.glob("*.ff"):
        target = output_dir / forcefield.name
        if target.exists():
            shutil.rmtree(target)
        shutil.copytree(forcefield, target)

    atom_count = int(source_gro.read_text(encoding="utf-8").splitlines()[1])
    index_lines = ["[ System ]"]
    index_lines.extend(
        " ".join(str(atom) for atom in range(start, min(start + 15, atom_count + 1)))
        for start in range(1, atom_count + 1, 15)
    )
    pull_lines = []
    coordinate = 0
    for pair_index, row in enumerate(selected, start=1):
        group_a = 2 * pair_index - 1
        group_b = 2 * pair_index
        name_a = f"PULL_{pair_index}_A"
        name_b = f"PULL_{pair_index}_B"
        atom_a = int(row["site_a"]["attachment_atom_number"])
        atom_b = int(row["site_b"]["attachment_atom_number"])
        index_lines.extend((f"[ {name_a} ]", str(atom_a), f"[ {name_b} ]", str(atom_b)))
        target_nm = float(args.target_distance_nm)
        if not 0.8 <= target_nm <= 2.0:
            raise ValueError("Target precontact distance must be between 0.8 and 2.0 nm")
        duration_ps = 100.0
        direction = row["pull_direction"]
        row["target_distance_nm"] = target_nm
        pull_lines.extend((
            f"pull-group{group_a}-name = {name_a}",
            f"pull-group{group_b}-name = {name_b}",
        ))
        if args.endpoints:
            component_rates = []
            delta = row["initial_delta_A"]
            for axis in range(3):
                coordinate += 1
                sign = -1.0 if float(delta[axis]) < 0.0 else 1.0
                vector = [0.0, 0.0, 0.0]
                vector[axis] = sign
                initial_component_nm = abs(float(delta[axis])) / 10.0
                target_component_nm = abs(float(direction[axis])) * target_nm
                rate = (
                    0.0
                    if args.hold_target
                    else (target_component_nm - initial_component_nm) / duration_ps
                )
                component_rates.append(rate)
                pull_lines.extend(
                    (
                        f"pull-coord{coordinate}-type = umbrella",
                        f"pull-coord{coordinate}-geometry = direction-periodic",
                        f"pull-coord{coordinate}-groups = {group_a} {group_b}",
                        f"pull-coord{coordinate}-dim = Y Y Y",
                        f"pull-coord{coordinate}-vec = "
                        f"{vector[0]:.1f} {vector[1]:.1f} {vector[2]:.1f}",
                        f"pull-coord{coordinate}-start = "
                        f"{'no' if args.hold_target else 'yes'}",
                        *(
                            (f"pull-coord{coordinate}-init = {target_component_nm:.8f}",)
                            if args.hold_target
                            else ()
                        ),
                        f"pull-coord{coordinate}-rate = {rate:.8f}",
                        f"pull-coord{coordinate}-k = {args.force_constant:.6f}",
                    )
                )
            row["pull_rate_nm_ps_components"] = component_rates
        else:
            coordinate += 1
            rate = (target_nm - float(row["initial_distance_A"]) / 10.0) / duration_ps
            row["pull_rate_nm_ps"] = rate
            pull_lines.extend((
                f"pull-coord{coordinate}-type = umbrella",
                f"pull-coord{coordinate}-geometry = direction-periodic",
                f"pull-coord{coordinate}-groups = {group_a} {group_b}",
                f"pull-coord{coordinate}-dim = Y Y Y",
                f"pull-coord{coordinate}-vec = "
                f"{direction[0]:.10f} {direction[1]:.10f} {direction[2]:.10f}",
                f"pull-coord{coordinate}-start = yes",
                f"pull-coord{coordinate}-rate = {rate:.8f}",
                f"pull-coord{coordinate}-k = {args.force_constant:.6f}",
            ))
    (output_dir / "precontact.ndx").write_text("\n".join(index_lines) + "\n")
    (output_dir / "precontact.mdp").write_text(
        MDP_TEMPLATE.format(
            pull_ngroups=2 * len(selected),
            pull_ncoords=coordinate,
            pull_block="\n".join(pull_lines),
        )
    )

    grompp = [
        str(args.gmx.resolve()), "grompp", "-f", "precontact.mdp", "-c", "input.gro",
        "-p", "topol.top", "-n", "precontact.ndx", "-o", "precontact.tpr",
        "-po", "precontact_processed.mdp", "-maxwarn", "2",
    ]
    grompp_rc = run(grompp, cwd=output_dir, stdout=output_dir / "grompp.stdout")
    mdrun = [
        str(args.gmx.resolve()), "mdrun", "-deffnm", "precontact", "-ntmpi", "1",
        "-ntomp", "8", "-pin", "off", "-nb", "gpu", "-pme", "cpu",
        "-bonded", "cpu", "-gpu_id", "0",
    ]
    mdrun_rc = run(mdrun, cwd=output_dir, stdout=output_dir / "mdrun.stdout") if grompp_rc == 0 else None
    final_gro = output_dir / "precontact.gro"
    accepted = grompp_rc == 0 and mdrun_rc == 0 and final_gro.is_file()
    view = selector_view(final_gro, output_dir / "next_selector_source.gro") if accepted else None
    audit = {
        "created_at": utc_timestamp(),
        "phase": "isolated_topology_directed_precontact",
        "policy_version": "targeted_precontact_original_ff_100ps_k2000_v7",
        "target_distance_nm": float(args.target_distance_nm),
        "force_constant_kJ_mol_nm2": float(args.force_constant),
        "hold_target": bool(args.hold_target),
        "target_selection_mode": "explicit_endpoints" if args.endpoints else "chain_pairs",
        "accepted": accepted,
        "source_gro": str(source_gro),
        "source_gro_sha256": sha256(source_gro),
        "source_topology": str(source_topology),
        "source_topology_sha256": sha256(source_topology),
        "selected_pairs": selected,
        "grompp_command": grompp,
        "grompp_returncode": grompp_rc,
        "mdrun_command": mdrun,
        "mdrun_returncode": mdrun_rc,
        "final_gro": str(final_gro) if final_gro.is_file() else None,
        "final_gro_sha256": sha256(final_gro) if final_gro.is_file() else None,
        "selector_view": view,
    }
    (output_dir / "precontact_audit.json").write_text(
        json.dumps(audit, indent=2, sort_keys=True) + "\n"
    )
    print(f"accepted={accepted} grompp={grompp_rc} mdrun={mdrun_rc}")
    return 0 if accepted else 1


if __name__ == "__main__":
    raise SystemExit(main())
