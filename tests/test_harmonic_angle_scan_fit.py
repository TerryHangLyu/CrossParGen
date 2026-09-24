import json
from pathlib import Path

from crosspargen.audit import write_json
from crosspargen.harmonic_angle_scan_fit import fit_harmonic_angle_scan


def test_harmonic_angle_scan_fit_recovers_parameters(tmp_path: Path) -> None:
    steps = []
    for angle in (100.0, 105.0, 110.0, 115.0, 120.0):
        displacement = (angle - 110.0) * 3.141592653589793 / 180.0
        steps.append(
            {
                "target_value_degrees": angle,
                "relative_qm_energy_kj_mol": 0.5 * 500.0 * displacement**2,
            }
        )
    source = tmp_path / "scan.json"
    source.write_text(
        json.dumps(
            {
                "accepted": True,
                "expected_coordinate_kind": "angle",
                "steps": steps,
            }
        ),
        encoding="utf-8",
    )
    audit = fit_harmonic_angle_scan(source, expected_class_tuple=("A", "B", "C"))
    assert audit["accepted"] is True
    assert abs(audit["equilibrium_angle_degrees"] - 110.0) < 1e-8
    assert abs(audit["force_constant_kj_mol_rad2"] - 500.0) < 1e-8
    write_json(tmp_path / "audit.json", audit)
