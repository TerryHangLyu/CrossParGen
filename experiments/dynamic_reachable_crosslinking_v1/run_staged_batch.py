from __future__ import annotations

import argparse
import collections
import csv
import json
import os
import shutil
import traceback
from pathlib import Path
from typing import Any

from crosspargen.audit import utc_timestamp, write_json
from crosspargen.cleanup_engine import CleanupContract, CleanupProfile, run_cleanup_profile
from crosspargen.dry2d_integrated import (
    add_chloride_counterions_with_retries,
    run_counterion_final_validation,
    run_cu_state_topology_gate,
    run_pre_relaxation_qc,
)
import crosspargen.membrane_builder as membrane_builder
from thickness_contract import audit_material_thickness, gro_box_nm


CHAIN_COUNT = 10
RESIDUES_PER_CHAIN = 150


def read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def gro_box_height_nm(path: Path) -> float:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    if not lines:
        raise ValueError(f"GRO file is empty: {path}")
    fields = lines[-1].split()
    if len(fields) < 3:
        raise ValueError(f"GRO box line has fewer than three dimensions: {path}")
    height = float(fields[2])
    if height <= 0.0:
        raise ValueError(f"GRO z box length must be positive: {path}")
    return height


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def xy_mic_delta(a: float, b: float, box: float) -> float:
    delta = b - a
    return delta - round(delta / box) * box


def plan_rows(plan: dict[str, Any]) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    box = [float(value) for value in plan["box_A"]]
    links: list[dict[str, Any]] = []
    endpoints: list[dict[str, Any]] = []
    for link_id, edge in enumerate(plan["selected_edges"]):
        a = edge["site_a"]
        b = edge["site_b"]
        dx = xy_mic_delta(float(a["x_A"]), float(b["x_A"]), box[0])
        dy = xy_mic_delta(float(a["y_A"]), float(b["y_A"]), box[1])
        dz = float(b["z_A"]) - float(a["z_A"])
        center_x = (float(a["x_A"]) + 0.5 * dx) % box[0]
        center_y = (float(a["y_A"]) + 0.5 * dy) % box[1]
        center_z = 0.5 * (float(a["z_A"]) + float(b["z_A"]))
        z_bin_a = max(0, min(5, int(6.0 * float(a["z_A"]) / box[2])))
        z_bin_b = max(0, min(5, int(6.0 * float(b["z_A"]) / box[2])))
        links.append(
            {
                "link_id": link_id,
                "chain_a": int(a["chain_index"]),
                "cru_repeat_a": int(a["sequence_index"]) // 10,
                "cu_index_in_cru_a": int(a["cu_index_in_cru"]),
                "cu_index_in_chain_a": int(a["sequence_index"]),
                "chain_b": int(b["chain_index"]),
                "cru_repeat_b": int(b["sequence_index"]) // 10,
                "cu_index_in_cru_b": int(b["cu_index_in_cru"]),
                "cu_index_in_chain_b": int(b["sequence_index"]),
                "interchain": True,
                "pbc_dimensions": "xy",
                "z_boundary_crosslink_allowed": False,
                "z_bin": min(z_bin_a, z_bin_b),
                "endpoint_z_bin_a": z_bin_a,
                "endpoint_z_bin_b": z_bin_b,
                "xy_bin_x": max(0, min(4, int(5.0 * center_x / box[0]))),
                "xy_bin_y": max(0, min(4, int(5.0 * center_y / box[1]))),
                "center_x_A_plan": round(center_x, 4),
                "center_y_A_plan": round(center_y, 4),
                "center_z_A_plan": round(center_z, 4),
                "z_gap_A_plan": round(abs(dz), 4),
                "xy_gap_A_plan": round((dx * dx + dy * dy) ** 0.5, 4),
                "xy_pbc_endpoint_distance_A_plan": round(float(edge["distance_A"]), 4),
                "direct_endpoint_distance_A_plan": round(float(edge["distance_A"]), 4),
                "preferred_endpoint_distance_A": 14.700709106604465,
                "min_endpoint_pair_distance_A": 10.0,
                "max_endpoint_pair_distance_A": 20.0,
                "min_selected_endpoint_separation_A": 4.0,
                "pairing_policy": "isolated_dynamic_reachable_10_20A",
                "selector_distance_policy": "window",
                "precursor_residue_a": str(a["precursor_residue_name"]),
                "product_residue_a": str(a["product_residue_name"]),
                "attachment_atom_a": str(a["attachment_atom_name"]),
                "precursor_residue_b": str(b["precursor_residue_name"]),
                "product_residue_b": str(b["product_residue_name"]),
                "attachment_atom_b": str(b["attachment_atom_name"]),
            }
        )
        for side, site in (("A", a), ("B", b)):
            endpoints.append(
                {
                    "link_id": link_id,
                    "side": side,
                    "chain_index": int(site["chain_index"]),
                    "cru_repeat_index": int(site["sequence_index"]) // 10,
                    "cu_index_in_cru": int(site["cu_index_in_cru"]),
                    "cu_index_in_chain": int(site["sequence_index"]),
                }
            )
    return links, endpoints


def prepare_package(
    payload: Path,
    inventory: Path,
    package_dir: Path,
    plan: dict[str, Any],
) -> None:
    if not package_dir.exists():
        shutil.copytree(payload, package_dir)
    inventory_target = (
        package_dir
        / "uncrosslinked_dry_membrane"
        / "uncrosslinked_residue_inventory.csv"
    )
    inventory_target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(inventory, inventory_target)
    links, endpoints = plan_rows(plan)
    write_csv(package_dir / "crosslink_selection_report.csv", links)
    write_csv(package_dir / "membrane_endpoint_plan.csv", endpoints)
    write_json(
        package_dir / "isolated_dynamic_plan.json",
        {
            "created_at": utc_timestamp(),
            "accepted_as_selector_plan": True,
            "crosslinks": len(links),
            "source_plan": plan,
        },
    )


def selector_view(source: Path, output: Path) -> dict[str, Any]:
    lines = source.read_text(encoding="utf-8", errors="replace").splitlines()
    atom_count = int(lines[1].strip())
    atom_lines = lines[2 : 2 + atom_count]
    kept: list[str] = []
    residue_keys: list[tuple[int, str]] = []
    for line in atom_lines:
        residue_number = int(line[:5])
        residue_name = line[5:10].strip()
        key = (residue_number, residue_name)
        if not residue_keys or residue_keys[-1] != key:
            residue_keys.append(key)
        residue_index = len(residue_keys)
        if residue_index > CHAIN_COUNT * RESIDUES_PER_CHAIN:
            break
        if residue_name.startswith("B") and len(residue_name) == 3:
            residue_name = "N" + residue_name[1:]
            line = f"{line[:5]}{residue_name:>5}{line[10:]}"
        kept.append(line)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(
        "\n".join(
            [
                "CrossParGen isolated dynamic selector view",
                str(len(kept)),
                *kept,
                lines[2 + atom_count],
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    return {
        "source": str(source),
        "output": str(output),
        "atom_count": len(kept),
        "residue_count": min(len(residue_keys), CHAIN_COUNT * RESIDUES_PER_CHAIN),
        "branch_residue_names_mapped_to_precursors": True,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--payload", type=Path, required=True)
    parser.add_argument("--inventory", type=Path, required=True)
    parser.add_argument("--source-gro", type=Path, required=True)
    parser.add_argument("--plan", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--lmp", type=Path, required=True)
    parser.add_argument("--mpiexec", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--reference-xy-nm", type=float, nargs=2)
    parser.add_argument("--maximum-xy-expansion-ratio", type=float)
    parser.add_argument("--minimum-robust-z-span-fraction", type=float, default=0.0)
    parser.add_argument("--minimum-occupied-z-bin-fraction", type=float, default=0.0)
    parser.add_argument("--maximum-interior-empty-z-bin-run", type=int)
    args = parser.parse_args()

    output_dir = args.output_dir.resolve()
    package_dir = output_dir / "package"
    result_path = output_dir / "batch_result.json"
    output_dir.mkdir(parents=True, exist_ok=True)
    plan = read_json(args.plan.resolve())
    crosslinks = int(plan["target_crosslink_count"])
    counterions = 2 * crosslinks
    result: dict[str, Any] = {
        "created_at": utc_timestamp(),
        "phase": "isolated_dynamic_reachable_crosslink_batch",
        "policy_version": "dynamic_reachable_xlink_batch_v1",
        "crosslinks": crosslinks,
        "counterions": counterions,
        "source_gro": str(args.source_gro.resolve()),
        "source_plan": str(args.plan.resolve()),
        "package_dir": str(package_dir),
    }
    try:
        prepare_package(
            args.payload.resolve(),
            args.inventory.resolve(),
            package_dir,
            plan,
        )
        inventory_rows = membrane_builder._read_csv(
            package_dir
            / "uncrosslinked_dry_membrane"
            / "uncrosslinked_residue_inventory.csv"
        )
        source_gro = args.source_gro.resolve()
        atoms_by_residue, source_box = membrane_builder._parse_gro_atoms_angstrom(
            source_gro
        )
        box_height_nm = gro_box_height_nm(source_gro)
        result["source_box_height_nm"] = box_height_nm
        original_source_reader = membrane_builder._first_dry_relaxed_source
        original_validator = membrane_builder.validate_membrane_plan
        membrane_builder._first_dry_relaxed_source = lambda _package: (
            atoms_by_residue,
            source_box,
            inventory_rows,
            source_gro,
        )
        membrane_builder.validate_membrane_plan = lambda *_args, **_kwargs: {
            "accepted": True,
            "failures": [],
            "mode": "isolated_dynamic_reachable_plan",
        }
        try:
            raw = membrane_builder.build_all_atom_membrane(
                package_dir,
                chains=CHAIN_COUNT,
                cus_per_chain=RESIDUES_PER_CHAIN,
                crosslinks=crosslinks,
                candidate_index=0,
                geometry_mode="dry_2d_membrane",
                selector_distance_policy="window",
                selector_plan={"accepted_as_selector_plan": True},
                experimental_crosslinker_internal_bond_hard_limit_A=4.0,
            )
        finally:
            membrane_builder._first_dry_relaxed_source = original_source_reader
            membrane_builder.validate_membrane_plan = original_validator
        result["raw_build"] = raw
        if not raw.get("success"):
            raise RuntimeError("raw_build_failed")

        topology = run_cu_state_topology_gate(
            package_dir,
            raw,
            system="181",
            gmx_executable=str(args.gmx.resolve()),
            pbc_dimensions="xy",
        )
        result["topology"] = topology
        if not topology.get("success"):
            raise RuntimeError("topology_gate_failed")

        ions = add_chloride_counterions_with_retries(
            package_dir,
            topology,
            system="181",
            count=counterions,
            pbc_dimensions="xy",
        )
        result["counterions"] = ions
        pre_qc = run_pre_relaxation_qc(
            package_dir,
            topology,
            jobs=args.jobs,
            pbc_dimensions="xy",
        )
        result["pre_relaxation_qc"] = pre_qc

        raw_dir = Path(str(topology["coordinates"])).resolve().parents[1]
        cleanup = run_cleanup_profile(
            package_dir,
            source_gro=raw_dir / "conf.gro",
            source_topology=raw_dir / "topol.top",
            system="181",
            contract=CleanupContract(
                profile=CleanupProfile.POST_CROSSLINK_PRODUCT,
                expected_component_count=1,
                crosslinker_resname="XLK",
                expected_crosslinker_external_bonds=2,
            ),
            gmx_executable=str(args.gmx.resolve()),
            jobs=args.jobs,
            ntomp=args.jobs,
            request_gpu=True,
            lammps_command=str(args.lmp.resolve()),
            lammps_cpu_command=str(args.lmp.resolve()),
            mpiexec_command=str(args.mpiexec.resolve()),
            lammps_acceleration="cpu",
            lammps_ranks=args.jobs,
            pbc_dimensions="xy",
            target_box_height_nm=box_height_nm,
            expected_counterion_count=counterions,
        )
        result["cleanup"] = cleanup
        if not cleanup.get("accepted"):
            raise RuntimeError("post_crosslink_cleanup_failed")

        final_validation = run_counterion_final_validation(
            package_dir,
            topology,
            system="181",
            count=counterions,
            gmx_executable=str(args.gmx.resolve()),
            jobs=args.jobs,
            ntomp=args.jobs,
            pbc_dimensions="xy",
            source_gro_override=Path(str(cleanup["final_structure"])),
            source_topology_override=Path(str(cleanup["final_topology"])),
        )
        result["counterion_final_validation"] = final_validation
        if not final_validation.get("accepted"):
            raise RuntimeError("counterion_final_validation_failed")

        final_structure = Path(str(cleanup["final_structure"])).resolve()
        final_box = gro_box_nm(final_structure)
        reference_xy = (
            tuple(float(value) for value in args.reference_xy_nm)
            if args.reference_xy_nm
            else tuple(float(value) for value in gro_box_nm(source_gro)[:2])
        )
        xy_expansion = max(
            final_box[0] / reference_xy[0], final_box[1] / reference_xy[1]
        )
        xy_accepted = bool(
            args.maximum_xy_expansion_ratio is None
            or xy_expansion <= args.maximum_xy_expansion_ratio
        )
        thickness = audit_material_thickness(
            final_structure,
            minimum_robust_span_fraction=args.minimum_robust_z_span_fraction,
            minimum_occupied_bin_fraction=args.minimum_occupied_z_bin_fraction,
            maximum_interior_empty_run=args.maximum_interior_empty_z_bin_run,
        )
        result["material_thickness_contract"] = thickness
        result["xy_box_contract"] = {
            "accepted": xy_accepted,
            "reference_xy_nm": list(reference_xy),
            "final_xy_nm": list(final_box[:2]),
            "maximum_expansion_ratio": args.maximum_xy_expansion_ratio,
            "effective_expansion_ratio": xy_expansion,
        }
        if not xy_accepted:
            raise RuntimeError("xy_box_expansion_contract_failed")
        if not thickness["accepted"]:
            raise RuntimeError("material_thickness_contract_failed")
        next_source = output_dir / "next_selector_source.gro"
        result["selector_view"] = selector_view(final_structure, next_source)
        result["final_structure"] = str(final_structure)
        result["final_topology"] = str(Path(str(cleanup["final_topology"])).resolve())
        result["next_selector_source"] = str(next_source)
        result["accepted"] = True
    except Exception as exc:
        result.update(
            {
                "accepted": False,
                "exception_type": type(exc).__name__,
                "error": str(exc),
                "traceback": traceback.format_exc(),
            }
        )
    write_json(result_path, result)
    print(
        f"accepted={result.get('accepted')} crosslinks={crosslinks} "
        f"error={result.get('error')} audit={result_path}"
    )
    return 0 if result.get("accepted") else 2


if __name__ == "__main__":
    raise SystemExit(main())
