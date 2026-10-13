from __future__ import annotations

import argparse
import hashlib
import json
import math
import shutil
import traceback
from pathlib import Path
from typing import Any

import numpy as np

from crosspargen.audit import utc_timestamp, write_json
from crosspargen.cleanup_engine import CleanupContract, CleanupProfile, run_cleanup_profile
from crosspargen.dry2d_integrated import (
    add_chloride_counterions_with_retries,
    run_counterion_final_validation,
    run_cu_state_topology_gate,
    run_pre_relaxation_qc,
)
import crosspargen.membrane_builder as membrane_builder


POLICY_VERSION = "a03_endpoint_anchored_affine_stretch_probe_v1"
CHAIN_COUNT = 10
RESIDUES_PER_CHAIN = 150
CROSSLINK_COUNT = 120
COUNTERION_COUNT = 2 * CROSSLINK_COUNT


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def gro_box_height_nm(path: Path) -> float:
    fields = path.read_text(encoding="utf-8", errors="replace").splitlines()[-1].split()
    if len(fields) < 3:
        raise ValueError(f"GRO box line is incomplete: {path}")
    return float(fields[2])


def prepare_package(
    payload: Path,
    source_package: Path,
    package_dir: Path,
) -> dict[str, Any]:
    if not package_dir.exists():
        shutil.copytree(payload, package_dir)
    copied: list[dict[str, Any]] = []
    for relative in (
        Path("crosslink_selection_report.csv"),
        Path("membrane_endpoint_plan.csv"),
        Path("uncrosslinked_dry_membrane/uncrosslinked_residue_inventory.csv"),
    ):
        source = source_package / relative
        if not source.is_file():
            raise FileNotFoundError(source)
        target = package_dir / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)
        copied.append(
            {
                "relative_path": str(relative),
                "source": str(source),
                "source_sha256": sha256(source),
                "published_sha256": sha256(target),
            }
        )
    audit = {
        "created_at": utc_timestamp(),
        "accepted": all(
            row["source_sha256"] == row["published_sha256"] for row in copied
        ),
        "policy_version": POLICY_VERSION,
        "payload": str(payload),
        "source_package": str(source_package),
        "copied_inputs": copied,
        "production_source_mutated": False,
    }
    write_json(package_dir / "isolated_probe_input_audit.json", audit)
    return audit


def affine_endpoint_placement(
    template: dict[str, np.ndarray],
    bonds: list[tuple[str, str, float | str]],
    _elements: dict[str, str],
    _formal_charges: dict[str, int],
    endpoint_names: tuple[str, str],
    target_a: np.ndarray,
    target_b: np.ndarray,
    *,
    internal_bond_hard_limit_A: float | None = None,
) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    """Place endpoints exactly and distribute their displacement through the linker.

    This deliberately permits unphysical initial internal bond lengths. It is only
    used by this isolated probe to test whether the normal cleanup state machine can
    recover them; production placement and acceptance gates remain unchanged.
    """

    endpoint_a, endpoint_b = endpoint_names
    source_a = np.asarray(template[endpoint_a], dtype=float)
    source_b = np.asarray(template[endpoint_b], dtype=float)
    source_vector = source_b - source_a
    target_vector = np.asarray(target_b, dtype=float) - np.asarray(target_a, dtype=float)
    source_length = float(np.linalg.norm(source_vector))
    target_length = float(np.linalg.norm(target_vector))
    if source_length <= 1.0e-12 or target_length <= 1.0e-12:
        raise ValueError("Crosslinker source or target endpoints are degenerate")

    source_unit = source_vector / source_length
    rotation = membrane_builder._rotation_from_vectors(source_vector, target_vector)
    fitted: dict[str, np.ndarray] = {}
    for name, coordinate in template.items():
        relative = np.asarray(coordinate, dtype=float) - source_a
        axial_length = float(np.dot(relative, source_unit))
        axial_fraction = axial_length / source_length
        perpendicular = relative - axial_length * source_unit
        fitted[name] = (
            np.asarray(target_a, dtype=float)
            + axial_fraction * target_vector
            + rotation @ perpendicular
        )
    fitted[endpoint_a] = np.asarray(target_a, dtype=float).copy()
    fitted[endpoint_b] = np.asarray(target_b, dtype=float).copy()

    bond_rows: list[dict[str, Any]] = []
    for atom_a, atom_b, order in bonds:
        bond_rows.append(
            {
                "atom_a": atom_a,
                "atom_b": atom_b,
                "order": str(order),
                "length_A": float(np.linalg.norm(fitted[atom_b] - fitted[atom_a])),
            }
        )
    maximum_internal_bond_A = max(
        (row["length_A"] for row in bond_rows), default=0.0
    )
    return fitted, {
        "method": "isolated_endpoint_anchored_affine_axial_stretch",
        "policy_version": POLICY_VERSION,
        "isolated_experiment": True,
        "production_policy_changed": False,
        "source_endpoint_distance_A": source_length,
        "target_endpoint_distance_A": target_length,
        "endpoint_distance_scale": target_length / source_length,
        "maximum_internal_bond_A": maximum_internal_bond_A,
        "pre_cleanup_internal_bond_warning_A": 2.0,
        "pre_cleanup_internal_bond_hard_limit_A": internal_bond_hard_limit_A,
        "pre_cleanup_internal_bond_hard_limit_enforced": False,
        "bonded_cleanup_required": True,
        "initial_internal_bond_lengths": bond_rows,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--payload", type=Path, required=True)
    parser.add_argument("--source-package", type=Path, required=True)
    parser.add_argument("--source-gro", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--lmp", type=Path, required=True)
    parser.add_argument("--mpiexec", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=8)
    args = parser.parse_args()

    output_dir = args.output_dir.resolve()
    package_dir = output_dir / "package"
    result_path = output_dir / "probe_result.json"
    output_dir.mkdir(parents=True, exist_ok=True)
    source_gro = args.source_gro.resolve()
    source_package = args.source_package.resolve()
    result: dict[str, Any] = {
        "created_at": utc_timestamp(),
        "phase": "a03_stretched_linker_repair_isolated_probe",
        "policy_version": POLICY_VERSION,
        "production_source_mutated": False,
        "chains": CHAIN_COUNT,
        "cus_per_chain": RESIDUES_PER_CHAIN,
        "crosslinks": CROSSLINK_COUNT,
        "counterion_species": "BR",
        "counterion_count": COUNTERION_COUNT,
        "source_gro": str(source_gro),
        "source_gro_sha256": sha256(source_gro),
        "source_package": str(source_package),
        "output_dir": str(output_dir),
        "package_dir": str(package_dir),
        "stages": {},
    }
    write_json(result_path, result)

    try:
        result["stages"]["input"] = prepare_package(
            args.payload.resolve(), source_package, package_dir
        )
        inventory_rows = membrane_builder._read_csv(
            package_dir
            / "uncrosslinked_dry_membrane"
            / "uncrosslinked_residue_inventory.csv"
        )
        atoms_by_residue, source_box = membrane_builder._parse_gro_atoms_angstrom(
            source_gro
        )

        original_source_reader = membrane_builder._first_dry_relaxed_source
        original_validator = membrane_builder.validate_membrane_plan
        original_relaxer = membrane_builder._relax_crosslinker_to_endpoints
        membrane_builder._first_dry_relaxed_source = lambda _package: (
            atoms_by_residue,
            source_box,
            inventory_rows,
            source_gro,
        )
        membrane_builder.validate_membrane_plan = lambda *_args, **_kwargs: {
            "accepted": True,
            "failures": [],
            "mode": "isolated_reuse_of_production_selector_outputs",
        }
        membrane_builder._relax_crosslinker_to_endpoints = affine_endpoint_placement
        try:
            raw = membrane_builder.build_all_atom_membrane(
                package_dir,
                chains=CHAIN_COUNT,
                cus_per_chain=RESIDUES_PER_CHAIN,
                crosslinks=CROSSLINK_COUNT,
                candidate_index=0,
                geometry_mode="dry_2d_membrane",
                selector_distance_policy="window",
                selector_plan={"accepted_as_selector_plan": True},
                experimental_crosslinker_internal_bond_hard_limit_A=None,
            )
        finally:
            membrane_builder._first_dry_relaxed_source = original_source_reader
            membrane_builder.validate_membrane_plan = original_validator
            membrane_builder._relax_crosslinker_to_endpoints = original_relaxer
        result["stages"]["raw_build"] = raw
        write_json(result_path, result)
        if not raw.get("success"):
            raise RuntimeError("raw_build_failed")

        topology = run_cu_state_topology_gate(
            package_dir,
            raw,
            system="A03",
            gmx_executable=str(args.gmx.resolve()),
            pbc_dimensions="xy",
        )
        result["stages"]["topology"] = topology
        write_json(result_path, result)
        if not topology.get("success"):
            raise RuntimeError("topology_gate_failed")

        counterions = add_chloride_counterions_with_retries(
            package_dir,
            topology,
            system="A03",
            count=COUNTERION_COUNT,
            pbc_dimensions="xy",
            counterion_species="BR",
        )
        result["stages"]["counterions"] = counterions
        write_json(result_path, result)

        pre_qc = run_pre_relaxation_qc(
            package_dir,
            topology,
            jobs=args.jobs,
            pbc_dimensions="xy",
        )
        result["stages"]["pre_relaxation_qc"] = pre_qc
        write_json(result_path, result)

        raw_dir = Path(str(topology["coordinates"])).resolve().parents[1]
        cleanup = run_cleanup_profile(
            package_dir,
            source_gro=raw_dir / "conf.gro",
            source_topology=raw_dir / "topol.top",
            system="A03",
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
            target_box_height_nm=gro_box_height_nm(source_gro),
            expected_counterion_count=COUNTERION_COUNT,
            expected_counterion_species="BR",
        )
        result["stages"]["cleanup"] = cleanup
        write_json(result_path, result)
        if not cleanup.get("accepted"):
            raise RuntimeError("post_crosslink_cleanup_failed")

        final_validation = run_counterion_final_validation(
            package_dir,
            topology,
            system="A03",
            count=COUNTERION_COUNT,
            gmx_executable=str(args.gmx.resolve()),
            jobs=args.jobs,
            ntomp=args.jobs,
            pbc_dimensions="xy",
            source_gro_override=Path(str(cleanup["final_structure"])),
            source_topology_override=Path(str(cleanup["final_topology"])),
            counterion_species="BR",
        )
        result["stages"]["final_validation"] = final_validation
        result["accepted"] = bool(
            final_validation.get("accepted", final_validation.get("passed", False))
        )
        result["completed_at"] = utc_timestamp()
        write_json(result_path, result)
        return 0 if result["accepted"] else 2
    except Exception as exc:
        result["accepted"] = False
        result["failed_at"] = utc_timestamp()
        result["failure"] = f"{type(exc).__name__}: {exc}"
        result["traceback"] = traceback.format_exc()
        write_json(result_path, result)
        traceback.print_exc()
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
