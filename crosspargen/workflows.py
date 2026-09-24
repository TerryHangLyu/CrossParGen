from __future__ import annotations

from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

from .audit import write_csv_rows, write_json


@dataclass(frozen=True)
class Artifact:
    name: str
    path: str
    kind: str
    required: bool = True


@dataclass(frozen=True)
class StageSpec:
    name: str
    purpose: str
    implementation_status: str
    inputs: list[Artifact] = field(default_factory=list)
    outputs: list[Artifact] = field(default_factory=list)
    acceptance: dict[str, Any] = field(default_factory=dict)
    reference_files: list[str] = field(default_factory=list)


@dataclass(frozen=True)
class WorkflowSpec:
    name: str
    system: dict[str, Any]
    charge_constraints: dict[str, int]
    stages: list[StageSpec]
    reference_goal: str = "../goal_20260713_1.md"

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


STRICT_CLEANUP_ACCEPTANCE = {
    "accepted": True,
    "lbfgs_ok": True,
    "fmax_lt": 500.0,
    "missing_params": 0,
    "bond_fail_count": 0,
    "piercing_count": 0,
}


def ps_dvb_spec() -> WorkflowSpec:
    return WorkflowSpec(
        name="ps_dvb_10x150_x120",
        system={
            "polymer": "polystyrene",
            "chain_count": 10,
            "degree_of_polymerization": 150,
            "crosslinker": "p-divinylbenzene",
            "crosslinker_count": 120,
            "selected_repeat_count": 240,
            "chemistry_note": "p-DVB is incorporated through both vinyl groups into two polymer backbones",
        },
        charge_constraints={"crosslinked_fragment_net_charge": 0},
        stages=[
            StageSpec(
                name="input_chemistry",
                purpose="Validate PS source, p-DVB product fragment, mapping, charge constraints, and force-field overlay.",
                implementation_status="reference_adapter",
                inputs=[
                    Artifact("source_ps", "../ps_dvb_crosslink_20260713/inputs/uncrosslinked_ps_10x150.pdb", "pdb"),
                    Artifact("product_fragment", "../ps_dvb_crosslink_20260713/inputs/ps_dvb_product_fragment.pdb", "pdb"),
                    Artifact("mapping", "../ps_dvb_crosslink_20260713/inputs/ps_dvb_fragment_mapping.json", "json"),
                    Artifact("charge_constraints", "../ps_dvb_crosslink_20260713/inputs/ps_dvb_charge_constraints.json", "json"),
                ],
                outputs=[Artifact("validation_audit", "input_chemistry_audit.json", "json")],
                acceptance={"validation_ok": True, "net_charge": 0},
                reference_files=["../ps_dvb_crosslink_20260713/validate_ps_dvb_inputs.py"],
            ),
            StageSpec(
                name="resp_and_residue_files",
                purpose="Prepare capped RESP records and RTP/force-field overlay for PS, neighboring states, and PDV.",
                implementation_status="reference_adapter",
                outputs=[
                    Artifact("rtp_charge_audit", "rtp_charge_audit.json", "json"),
                    Artifact("forcefield_overlay", "10Q5_ps_dvb_overlay", "directory"),
                ],
                acceptance={"PDV_net_charge": 0, "topology_total_charge": 0},
                reference_files=[
                    "../ps_dvb_crosslink_20260713/postprocess_ps_dvb_capped_resp_charges.py",
                    "../ps_dvb_crosslink_20260713/audit_ps_dvb_rtp_charges.py",
                ],
            ),
            StageSpec(
                name="fragment_replacement",
                purpose="Replace selected styrene repeat units with 120 predefined PS-DVB product fragments.",
                implementation_status="reference_adapter",
                outputs=[
                    Artifact("crosslinked_pdb", "out_ps_dvb_crosslinked.pdb", "pdb"),
                    Artifact("insertion_map", "ps_dvb_insertion_map.csv", "csv"),
                    Artifact("endpoint_mapping", "ps_dvb_endpoint_mapping.csv", "csv"),
                    Artifact("build_audit", "ps_dvb_crosslinked_pdb_build_audit.json", "json"),
                ],
                acceptance={"inserted_fragment_count": 120, "endpoint_row_count": 480},
                reference_files=["../ps_dvb_crosslink_20260713/build_ps_dvb_crosslinked_pdb.py"],
            ),
            StageSpec(
                name="topology",
                purpose="Run pdb2gmx with generated specbond rules and verify every expected special bond.",
                implementation_status="reference_adapter",
                outputs=[
                    Artifact("conf_gro", "conf.gro", "gro"),
                    Artifact("topol_top", "topol.top", "topology"),
                    Artifact("specbond_check", "ps_dvb_specbond_written_check.json", "json"),
                ],
                acceptance={"special_bonds_checked": 480, "special_bonds_missing": 0},
                reference_files=[
                    "../ps_dvb_crosslink_20260713/run_ps_dvb_pdb2gmx.py",
                    "../ps_dvb_crosslink_20260713/check_special_bonds_generic.py",
                ],
            ),
            StageSpec(
                name="cleanup",
                purpose="Run strict QC-driven cleanup and final GROMACS L-BFGS EM.",
                implementation_status="reference_adapter",
                outputs=[
                    Artifact("final_em_gro", "ps_dvb_spacing4_emtol100_localrunner_cleanup_final_em.gro", "gro"),
                    Artifact("cleanup_audit", "cleanup_audit.json", "json"),
                    Artifact("cleanup_summary", "cleanup_summary.csv", "csv"),
                ],
                acceptance=STRICT_CLEANUP_ACCEPTANCE,
                reference_files=[
                    "../ps_dvb_crosslink_20260713/run_ps_dvb_cleanup.py",
                    "../ps_dvb_crosslink_20260713/run_pushring_intermol_soft_loop_final_mdp.py",
                    "../xlink50_pushout_intermol_20260711/pushring_lammps50_fix11149_guided_v4_repaired_from_baseline_summary_all50.csv",
                ],
            ),
        ],
    )


def regression_20260702_spec() -> WorkflowSpec:
    return WorkflowSpec(
        name="regression_20260702_x120",
        system={
            "source": "../20260702/dry_membrane_candidate_source",
            "reactive_residue": "2R",
            "crosslinked_fragment": "2C5",
            "crosslinker_count": 120,
        },
        charge_constraints={"crosslinked_fragment_net_charge": 2},
        stages=[
            StageSpec(
                name="input_copy_and_chain_rebuild",
                purpose="Copy source GRO/TOP/10Q5.ff/specbond/residuetypes into a mainline run directory and rebuild chain PDB.",
                implementation_status="reference_adapter",
                inputs=[
                    Artifact("source_gro", "../20260702/dry_membrane_candidate_source/common_uncrosslinked.gro", "gro"),
                    Artifact("source_top", "../20260702/dry_membrane_candidate_source/start.top", "topology"),
                    Artifact("source_forcefield", "../20260702/dry_membrane_candidate_source/10Q5.ff", "directory"),
                ],
                outputs=[
                    Artifact("input_copy_audit", "input_copy_audit.json", "json"),
                    Artifact("main_chains", "main_chains.pdb", "pdb"),
                ],
                acceptance={"non_water_atoms": 25520, "molecules": 10},
                reference_files=["../regression_20260702_generalized_20260713/gro_top_to_main_pdb.py"],
            ),
            StageSpec(
                name="fragment_replacement",
                purpose="Run the generalized 20260702 fragment replacement with balanced selection.",
                implementation_status="reference_adapter",
                outputs=[
                    Artifact("conf_gro", "conf.gro", "gro"),
                    Artifact("topol_top", "topol.top", "topology"),
                    Artifact("insertion_map", "insertion_map.csv", "csv"),
                ],
                acceptance={"inserted_fragment_count": 120},
                reference_files=["../regression_20260702_generalized_20260713/run_regression_20260702.py"],
            ),
            StageSpec(
                name="topology",
                purpose="Verify that all expected 2CU/2CD-2C5 special bonds were written by pdb2gmx.",
                implementation_status="reference_adapter",
                outputs=[Artifact("specbond_written_check", "specbond_written_check.json", "json")],
                acceptance={"special_bonds_checked": 480, "special_bonds_missing": 0},
                reference_files=["../regression_20260702_generalized_20260713/check_specbond_in_top.py"],
            ),
            StageSpec(
                name="cleanup",
                purpose="Replace old long LAMMPS NPT cleanup with latest strict QC-driven cleanup loop.",
                implementation_status="reference_adapter",
                outputs=[
                    Artifact("final_em_gro", "generalized_cleanup_conda_lmp_final_em.gro", "gro"),
                    Artifact("cleanup_summary", "generalized_cleanup_conda_lmp_summary.json", "json"),
                ],
                acceptance=STRICT_CLEANUP_ACCEPTANCE,
                reference_files=["../pe_cc_smoke/run_pushring_intermol_soft_loop.py"],
            ),
        ],
    )


def all_specs() -> list[WorkflowSpec]:
    return [ps_dvb_spec(), regression_20260702_spec()]


def write_blueprints(out_dir: Path) -> list[Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    paths: list[Path] = []
    rows: list[dict[str, Any]] = []
    for spec in all_specs():
        path = out_dir / f"{spec.name}_workflow.json"
        write_json(path, spec.to_dict())
        paths.append(path)
        for index, stage in enumerate(spec.stages, start=1):
            rows.append(
                {
                    "workflow": spec.name,
                    "stage_index": index,
                    "stage": stage.name,
                    "implementation_status": stage.implementation_status,
                    "acceptance": "; ".join(f"{key}={value}" for key, value in stage.acceptance.items()),
                }
            )
    csv_path = out_dir / "workflow_stage_table.csv"
    write_csv_rows(csv_path, rows)
    paths.append(csv_path)
    return paths
