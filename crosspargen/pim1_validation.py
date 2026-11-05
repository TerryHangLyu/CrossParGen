from __future__ import annotations

from collections import Counter
import hashlib
from pathlib import Path
import shutil
import subprocess
import tempfile
from typing import Any

from .audit import read_json, utc_timestamp, write_json
from .gromacs_topology_bundle import inspect_topology_bundle
from .membrane_geometry_qc import run_membrane_visual_geometry_qc
from .pe_aromatic_cleanup import _qc
from .topology import audit_network_connectivity, parse_gromacs_system_topology


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _ladder_junction_audit(
    atoms: dict[int, dict[str, Any]],
    bonds: set[tuple[int, int]],
    instances: list[dict[str, Any]],
    *,
    chains: int,
    cus_per_chain: int,
) -> dict[str, Any]:
    atom_to_chain: dict[int, int] = {}
    residue_ids: list[set[int]] = []
    interface_counts: list[Counter[tuple[int, int]]] = []
    for chain_index, instance in enumerate(instances):
        members = range(int(instance["atom_start"]), int(instance["atom_end"]) + 1)
        residue_ids.append({int(atoms[atom_id]["resid"]) for atom_id in members})
        interface_counts.append(Counter())
        atom_to_chain.update({atom_id: chain_index for atom_id in members})

    interchain_bonds = 0
    nonadjacent_bonds = 0
    for atom_i, atom_j in bonds:
        chain_i = atom_to_chain.get(atom_i)
        chain_j = atom_to_chain.get(atom_j)
        if chain_i is None or chain_j is None:
            raise ValueError("PIM-1 topology has bonds to undefined atoms")
        if chain_i != chain_j:
            interchain_bonds += 1
            continue
        resid_i = int(atoms[atom_i]["resid"])
        resid_j = int(atoms[atom_j]["resid"])
        if resid_i == resid_j:
            continue
        if abs(resid_i - resid_j) != 1:
            nonadjacent_bonds += 1
        else:
            interface_counts[chain_i][(min(resid_i, resid_j), max(resid_i, resid_j))] += 1

    per_chain = []
    for index, instance in enumerate(instances):
        residues = sorted(residue_ids[index])
        expected_pairs = list(zip(residues, residues[1:]))
        actual = interface_counts[index]
        per_chain.append(
            {
                "chain_index": index,
                "atom_count": int(instance["atom_end"]) - int(instance["atom_start"]) + 1,
                "residue_count": len(residues),
                "junction_count": len(actual),
                "junction_bond_counts": [actual[pair] for pair in expected_pairs],
                "accepted": len(residues) == cus_per_chain
                and len(actual) == cus_per_chain - 1
                and all(actual[pair] == 2 for pair in expected_pairs),
            }
        )
    return {
        "accepted": len(instances) == chains
        and len(atoms) == sum(row["atom_count"] for row in per_chain)
        and all(row["accepted"] for row in per_chain)
        and interchain_bonds == 0
        and nonadjacent_bonds == 0,
        "chain_count": len(instances),
        "atom_count": len(atoms),
        "bond_count": len(bonds),
        "interchain_bond_count": interchain_bonds,
        "nonadjacent_inter_residue_bond_count": nonadjacent_bonds,
        "per_chain": per_chain,
    }


def validate_pim1_published_membrane(
    package_dir: Path,
    *,
    mdp: Path,
    gmx_executable: str,
    chains: int = 14,
    cus_per_chain: int = 10,
    jobs: int = 8,
) -> dict[str, Any]:
    """Recheck the published ordinary PIM-1 ladder without running MD."""
    package_dir = package_dir.resolve()
    target = package_dir / "make_membrane_uncrosslinked"
    gro = target / "selected_dry_uncrosslinked_membrane.gro"
    top = target / "topol.top"
    mdp = mdp.resolve()
    completion = read_json(package_dir / "dry2d_completion_audit.json")
    bundle = inspect_topology_bundle(top)
    if not bundle["accepted"]:
        raise RuntimeError("PIM-1 published topology include closure is incomplete")
    atoms, bonds, topology = parse_gromacs_system_topology(top)
    graph = _ladder_junction_audit(
        atoms, bonds, topology.get("instances", []),
        chains=chains, cus_per_chain=cus_per_chain,
    )
    geometry = _qc(target, gro.name, "pim1_published_final", jobs)
    visual = run_membrane_visual_geometry_qc(
        target,
        gro=gro.name,
        top="topol_qc_expanded.top",
        prefix="pim1_published_visual",
    )
    connectivity = audit_network_connectivity(
        top, gro, crosslinker_resname=None, expected_component_count=chains
    )
    with tempfile.TemporaryDirectory(prefix="crosspargen_pim1_portable_") as temp:
        isolated = Path(temp) / "bundle"
        shutil.copytree(target, isolated)
        result = subprocess.run(
            [
                gmx_executable, "grompp", "-f", str(mdp), "-c", gro.name,
                "-p", "topol.top", "-o", str(Path(temp) / "test.tpr"),
                "-po", str(Path(temp) / "mdout.mdp"), "-maxwarn", "0",
            ],
            cwd=isolated,
            capture_output=True,
            text=True,
            check=False,
        )
        grompp = {
            "returncode": result.returncode,
            "tpr_created": (Path(temp) / "test.tpr").is_file(),
            "stderr_tail": result.stderr[-2000:],
        }

    selected_count = int(gro.read_text(encoding="utf-8").splitlines()[1].strip())
    accepted = bool(
        completion.get("accepted")
        and completion.get("polymer_mode") == "ordinary_polymer"
        and int(completion.get("chains", -1)) == chains
        and int(completion.get("cus_per_chain", -1)) == cus_per_chain
        and graph["accepted"]
        and selected_count == graph["atom_count"]
        and geometry["accepted_geometry"]
        and connectivity["accepted"]
        and visual["bond_count_checked"] == graph["bond_count"]
        and visual["ring_count"] > 0
        and visual["ring_planarity_fail_count"] == 0
        and visual["nonperiodic_out_of_box_atom_count"] == 0
        and grompp["returncode"] == 0
        and grompp["tpr_created"]
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "pim1_published_membrane_independent_validation",
        "accepted": accepted,
        "dynamics_reexecuted": False,
        "source_completion_accepted": bool(completion.get("accepted")),
        "published_gro": str(gro),
        "published_gro_sha256": _sha256(gro),
        "published_topology": str(top),
        "published_topology_sha256": _sha256(top),
        "mdp": str(mdp),
        "mdp_sha256": _sha256(mdp),
        "topology_bundle": {
            "accepted": bundle["accepted"],
            "missing_include_files": bundle["missing_include_files"],
            "file_count": len(bundle["files"]),
        },
        "ladder_graph": graph,
        "geometry_qc": geometry,
        "connectivity": connectivity,
        "ring_qc": visual,
        "isolated_grompp": grompp,
    }
    write_json(target / "pim1_final_validation_audit.json", audit)
    return audit
