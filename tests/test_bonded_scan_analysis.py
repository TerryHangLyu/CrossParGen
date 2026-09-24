from pathlib import Path

from crosspargen.bonded_scan_analysis import parse_orca_relaxed_scan


def test_scan_parser_uses_last_energy_in_each_step(tmp_path: Path) -> None:
    output = tmp_path / "scan.out"
    output.write_text(
        """
* RELAXED SURFACE SCAN STEP 1 *
* Dihedral ( 1, 2, 3, 4) : 60.000000 *
FINAL SINGLE POINT ENERGY -10.0
FINAL SINGLE POINT ENERGY -11.0
THE OPTIMIZATION HAS CONVERGED
* RELAXED SURFACE SCAN STEP 2 *
* Dihedral ( 1, 2, 3, 4) : 90.000000 *
FINAL SINGLE POINT ENERGY -10.5
THE OPTIMIZATION HAS CONVERGED
ORCA TERMINATED NORMALLY
""",
        encoding="utf-8",
    )
    audit = parse_orca_relaxed_scan(output)
    assert audit["accepted"] is True
    assert audit["step_count"] == 2
    assert audit["steps"][0]["energy_hartree"] == -11.0
    assert audit["steps"][0]["relative_qm_energy_kj_mol"] == 0.0
    assert audit["steps"][1]["relative_qm_energy_kj_mol"] > 0.0


def test_scan_parser_rejects_truncated_expected_scan(tmp_path: Path) -> None:
    output = tmp_path / "scan.out"
    output.write_text(
        """
* RELAXED SURFACE SCAN STEP 1 *
* Dihedral ( 1, 2, 3, 4) : 60.000000 *
FINAL SINGLE POINT ENERGY -10.0
THE OPTIMIZATION HAS CONVERGED
ORCA TERMINATED NORMALLY
""",
        encoding="utf-8",
    )
    audit = parse_orca_relaxed_scan(
        output, expected_steps=2, expected_kind="dihedral"
    )
    assert audit["accepted"] is False
    assert audit["expected_step_count_met"] is False


def test_scan_parser_rejects_nonsequential_or_inconsistent_scan(tmp_path: Path) -> None:
    output = tmp_path / "scan.out"
    output.write_text(
        """
* RELAXED SURFACE SCAN STEP 1 *
* Angle ( 1, 2, 3) : 100.000000 *
FINAL SINGLE POINT ENERGY -10.0
THE OPTIMIZATION HAS CONVERGED
* RELAXED SURFACE SCAN STEP 3 *
* Angle ( 1, 2, 4) : 100.000000 *
FINAL SINGLE POINT ENERGY -9.0
THE OPTIMIZATION HAS CONVERGED
ORCA TERMINATED NORMALLY
""",
        encoding="utf-8",
    )
    audit = parse_orca_relaxed_scan(
        output, expected_steps=2, expected_kind="angle"
    )
    assert audit["accepted"] is False
    assert audit["sequential_step_numbers"] is False
    assert audit["unique_target_values"] is False
    assert audit["consistent_scanned_atoms"] is False
