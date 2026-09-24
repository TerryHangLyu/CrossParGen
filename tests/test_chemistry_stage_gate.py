import json
from pathlib import Path

from crosspargen.chemistry_stage_gate import write_chemistry_stage_gate


def _write(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload), encoding="utf-8")


def test_stage_gate_requires_strict_resp_and_real_topology(tmp_path: Path) -> None:
    package = tmp_path / "package"
    _write(package / "target_system.json", {"system_label": "X", "chains": 10, "cus_per_chain": 150, "crosslinks": 120})
    _write(package / "chemical_input_audit.json", {"accepted": True})
    _write(
        package / "cu_state_resp_fit_audit.json",
        {
            "success": True,
            "production_ready": True,
            "uncovered_projected_atom_count": 0,
            "models": [
                {
                    "model_id": "normal",
                    "success": True,
                    "validation_mode": "strict_opt_freq_resp",
                    "run": {"frequency_summary": {"accepted": True, "significant_imaginary_frequencies_cm-1": []}},
                }
            ],
        },
    )
    _write(package / "cu_state_projected_atom_types_audit.json", {"success": True, "production_ready": True, "missing_atom_type_count": 0})
    _write(package / "foyer_gromacs_type_mapping_audit.json", {"accepted": True})
    _write(package / "cu_state_forcefield/cu_state_improper_generation_audit.json", {"accepted": True, "unresolved_count": 0})
    _write(package / "generated_forcefield/cu_state_gromacs_forcefield_package_audit.json", {"success": True, "missing_atomtype_rows": [], "missing_atomtypes_atp_rows": []})
    source = tmp_path / "fit.json"
    _write(source, {"accepted": True})
    _write(
        package / "generated_forcefield/effective_central_bond_parameters.json",
        {
            "accepted": True,
            "provenance": "test",
            "source_angle_audit": str(source),
            "source_fit_audit": str(source),
            "proper_models": [{"name": "junction"}],
            "global_proper_models": [{"name": "ordinary", "source_fit_audit": str(source)}],
        },
    )
    topology = tmp_path / "topology.json"
    _write(
        topology,
        {
            "success": True,
            "pdb2gmx_returncode": 0,
            "grompp_returncode": 0,
            "missing_params": 0,
            "specbond_check": {"passed": True, "missing": 0, "checked": 2},
            "cross_special_bond_improper_augmentation": {"accepted": True},
            "effective_central_bond_parameter_installation": {"accepted": True, "added_periodic_proper_count": 3},
        },
    )

    audit = write_chemistry_stage_gate(
        package,
        topology,
        expected_chains=10,
        expected_cus_per_chain=150,
        expected_crosslinks=120,
    )
    assert audit["accepted_for_formal_dry2d_build"] is True
    assert audit["failed_checks"] == []


def test_stage_gate_rejects_significant_imaginary_frequency(tmp_path: Path) -> None:
    package = tmp_path / "package"
    topology = tmp_path / "topology.json"
    _write(package / "target_system.json", {"system_label": "X"})
    _write(package / "chemical_input_audit.json", {"accepted": True})
    _write(
        package / "cu_state_resp_fit_audit.json",
        {
            "success": True,
            "production_ready": True,
            "uncovered_projected_atom_count": 0,
            "models": [{"success": True, "validation_mode": "strict_opt_freq_resp", "run": {"frequency_summary": {"accepted": False, "significant_imaginary_frequencies_cm-1": [-50.0]}}}],
        },
    )
    _write(topology, {})
    audit = write_chemistry_stage_gate(package, topology)
    assert audit["accepted_for_formal_dry2d_build"] is False
    assert "strict_orca_resp" in audit["failed_checks"]


def test_stage_gate_accepts_explicit_no_frequency_resp_validation(tmp_path: Path) -> None:
    package = tmp_path / "package"
    topology = tmp_path / "topology.json"
    _write(package / "target_system.json", {"system_label": "X"})
    _write(package / "chemical_input_audit.json", {"accepted": True})
    _write(
        package / "cu_state_resp_fit_audit.json",
        {
            "success": True,
            "production_ready": True,
            "frequency_requested": False,
            "uncovered_projected_atom_count": 0,
            "models": [{
                "success": True,
                "validation_mode": "optimization_resp_without_frequency",
                "run": {
                    "optimization_converged": True,
                    "frequency_completed": False,
                    "resp_table_present": True,
                },
            }],
        },
    )
    _write(topology, {})
    audit = write_chemistry_stage_gate(package, topology)
    check = next(row for row in audit["checks"] if row["name"] == "strict_orca_resp")
    assert check["passed"] is True
    assert check["detail"]["frequency_requested"] is False
