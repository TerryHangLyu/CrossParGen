from __future__ import annotations

import json
from pathlib import Path

from crosspargen.cu_state_resp import (
    reuse_constrained_resp_charges_by_source_atom,
    reuse_equivalent_orca_outputs,
)


STRICT_OUTPUT = """
THE OPTIMIZATION HAS CONVERGED
VIBRATIONAL FREQUENCIES
     0:       0.00 cm**-1
     6:      12.34 cm**-1
RESP CHARGES
ORCA TERMINATED NORMALLY
"""


def _write_package(
    path: Path,
    *,
    key: str,
    xyz: str = "same\n",
    graph_x: float = 1.0,
    nprocs: int = 8,
) -> Path:
    model_dir = path / "cu_state_resp_models"
    model_dir.mkdir(parents=True)
    (path / "cu_state_resp_model_plan.json").write_text(
        json.dumps({"models": [{"model": "m0", "equivalence_key": key}]}),
        encoding="utf-8",
    )
    (model_dir / "m0.inp").write_text(
        f"! test\n%pal nprocs {nprocs} end\n* xyzfile 0 1 m0.xyz\n",
        encoding="utf-8",
    )
    (model_dir / "m0.xyz").write_text(xyz, encoding="utf-8")
    (model_dir / "m0_graph.json").write_text(
        json.dumps(
            {
                "nodes": [
                    {
                        "atom_index": 0,
                        "atom_id": "A1",
                        "mol2_name": "C_A1",
                        "element": "C",
                        "local_atom_name": "C01",
                        "project_role": "retained",
                        "residue_state": path.name,
                        "x": graph_x,
                        "y": 0.0,
                        "z": 0.0,
                    }
                ],
                "edges": [],
            }
        ),
        encoding="utf-8",
    )
    return path


def test_strict_equivalent_orca_output_is_reused_with_hash_audit(
    tmp_path: Path,
) -> None:
    source = _write_package(tmp_path / "source", key="same-key")
    target = _write_package(tmp_path / "target", key="same-key")
    (source / "cu_state_resp_models/m0.out").write_text(
        STRICT_OUTPUT, encoding="utf-8"
    )

    audit = reuse_equivalent_orca_outputs(source, target)

    assert audit["accepted"] is True
    assert audit["reused_models"] == ["m0"]
    assert (target / "cu_state_resp_models/m0.out").read_text() == STRICT_OUTPUT
    assert audit["records"][0]["source_output_sha256"] == (
        audit["records"][0]["target_output_sha256"]
    )


def test_orca_rewritten_working_xyz_does_not_invalidate_immutable_graph(
    tmp_path: Path,
) -> None:
    source = _write_package(tmp_path / "source", key="same-key", xyz="source\n")
    target = _write_package(tmp_path / "target", key="same-key", xyz="target\n")
    (source / "cu_state_resp_models/m0.out").write_text(
        STRICT_OUTPUT, encoding="utf-8"
    )

    audit = reuse_equivalent_orca_outputs(source, target)

    assert audit["accepted"] is True
    record = audit["records"][0]
    assert record["model_graph_gate"]["match"] is True
    assert record["input_files"]["xyz"]["match"] is False


def test_equivalent_key_does_not_override_model_graph_mismatch(
    tmp_path: Path,
) -> None:
    source = _write_package(tmp_path / "source", key="same-key", graph_x=1.0)
    target = _write_package(tmp_path / "target", key="same-key", graph_x=2.0)
    (source / "cu_state_resp_models/m0.out").write_text(
        STRICT_OUTPUT, encoding="utf-8"
    )

    audit = reuse_equivalent_orca_outputs(source, target)

    assert audit["accepted"] is False
    assert audit["records"][0]["reason"] == "immutable_model_graph_mismatch"
    assert not (target / "cu_state_resp_models/m0.out").exists()


def test_mpi_rank_count_does_not_change_orca_chemistry_protocol(
    tmp_path: Path,
) -> None:
    source = _write_package(tmp_path / "source", key="same-key", nprocs=4)
    target = _write_package(tmp_path / "target", key="same-key", nprocs=8)
    (source / "cu_state_resp_models/m0.out").write_text(
        STRICT_OUTPUT, encoding="utf-8"
    )

    audit = reuse_equivalent_orca_outputs(source, target)

    assert audit["accepted"] is True
    assert audit["records"][0]["orca_protocol_gate"]["match"] is True


def test_equivalent_output_with_significant_imaginary_frequency_is_rejected(
    tmp_path: Path,
) -> None:
    source = _write_package(tmp_path / "source", key="same-key")
    target = _write_package(tmp_path / "target", key="same-key")
    (source / "cu_state_resp_models/m0.out").write_text(
        STRICT_OUTPUT.replace("12.34 cm**-1", "-42.00 cm**-1"), encoding="utf-8"
    )

    audit = reuse_equivalent_orca_outputs(source, target)

    assert audit["accepted"] is False
    record = audit["records"][0]
    assert record["reason"] == "source_output_failed_strict_opt_freq_resp_gate"
    assert record["source_run"]["frequency_summary"][
        "significant_imaginary_frequencies_cm-1"
    ] == [-42.0]


def test_constrained_resp_is_reused_across_rtp_atom_renaming(
    tmp_path: Path,
) -> None:
    source = tmp_path / "source"
    target = tmp_path / "target"
    source.mkdir()
    target.mkdir()
    output = source / "strict.out"
    output.write_text(STRICT_OUTPUT, encoding="utf-8")
    (source / "cu_state_resp_fit_audit.json").write_text(
        json.dumps(
            {
                "success": True,
                "production_ready": True,
                "uncovered_projected_atom_count": 0,
                "maximum_post_constraint_residual_e": 1.0e-15,
                "models": [
                    {
                        "model_id": "m0",
                        "success": True,
                        "run": {
                            "output": str(output),
                            "terminated_normally": True,
                            "optimization_converged": True,
                            "frequency_completed": True,
                            "frequency_summary": {"accepted": True},
                            "resp_table_present": True,
                        },
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    projection_header = (
        "target_state,rtp_atom_name,source_atom,element,formal_charge\n"
    )
    (source / "cu_state_projected_atom_types.csv").write_text(
        projection_header + "CU0_NORMAL,C01,C_R1_CU0_C1,C,0\n",
        encoding="utf-8",
    )
    (target / "cu_state_projected_atom_types.csv").write_text(
        projection_header + "CU0_NORMAL,CPL,C_R1_CU0_C1,C,0\n",
        encoding="utf-8",
    )
    (source / "cu_state_residue_charge_table.csv").write_text(
        "model_id,target_state,rtp_atom_name,atom_id,element,project_role,"
        "rtp_charge_3dp,raw_orca_resp_charge,constrained_resp_charge,charge_source\n"
        "m0,CU0_NORMAL,C01,A1,C,retained,0.125,0.130,0.125,"
        "orca_native_resp_constrained\n",
        encoding="utf-8",
    )

    audit = reuse_constrained_resp_charges_by_source_atom(source, target)

    assert audit["accepted"] is True
    assert audit["migrated_charge_row_count"] == 1
    migrated = (target / "cu_state_residue_charge_table.csv").read_text(
        encoding="utf-8"
    )
    assert "CU0_NORMAL,CPL,C_R1_CU0_C1" in migrated
    fit = json.loads((target / "cu_state_resp_fit_audit.json").read_text())
    assert fit["phase"] == "cu_state_reused_qm_resp"
    assert fit["validated_source_execution_reuse"] is True
