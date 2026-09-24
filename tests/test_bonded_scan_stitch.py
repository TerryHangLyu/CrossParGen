from pathlib import Path

from crosspargen.bonded_scan_stitch import (
    stitch_orca_relaxed_scans,
    write_stitched_scan,
)


def _write_segment(
    path: Path, targets: list[float], *, normal: bool = True, converged: bool = True
) -> None:
    blocks = []
    for step, target in enumerate(targets, start=1):
        blocks.append(
            f"""
* RELAXED SURFACE SCAN STEP {step} *
* Dihedral ( 1, 2, 3, 4) : {target:.6f} *
FINAL SINGLE POINT ENERGY {-10.0 + target / 1000.0:.8f}
{'THE OPTIMIZATION HAS CONVERGED' if converged else 'THE OPTIMIZATION DID NOT CONVERGE'}
"""
        )
    if normal:
        blocks.append("ORCA TERMINATED NORMALLY\n")
    path.write_text("".join(blocks), encoding="utf-8")


def test_stitch_accepts_recovered_interrupted_scan(tmp_path: Path) -> None:
    first = tmp_path / "first.out"
    resumed = tmp_path / "resumed.out"
    _write_segment(first, [0.0, 30.0], normal=False)
    _write_segment(resumed, [60.0, 90.0], normal=True)
    audit = stitch_orca_relaxed_scans(
        [first, resumed],
        expected_kind="dihedral",
        expected_targets=[0.0, 30.0, 60.0, 90.0],
    )
    assert audit["accepted"] is True
    assert audit["recovered_from_abnormal_segment"] is True
    assert len(audit["steps"]) == 4
    for stem in ("first", "resumed"):
        for step in (1, 2):
            (tmp_path / f"{stem}.{step:03d}.xyz").write_text(
                f"2\n{stem} {step}\nC 0 0 0\nH 0 0 {step}\n",
                encoding="utf-8",
            )
    out_json = tmp_path / "stitched.json"
    out_allxyz = tmp_path / "stitched.allxyz"
    out_energy = tmp_path / "stitched.dat"
    write_stitched_scan(
        audit,
        out_json,
        tmp_path / "stitched.csv",
        out_allxyz,
        out_energy,
    )
    assert audit["accepted"] is True
    assert out_allxyz.read_text(encoding="utf-8").count("CrossParGen stitched") == 4
    assert len(out_energy.read_text(encoding="utf-8").splitlines()) == 4


def test_stitch_rejects_missing_or_duplicate_targets(tmp_path: Path) -> None:
    first = tmp_path / "first.out"
    resumed = tmp_path / "resumed.out"
    _write_segment(first, [0.0, 30.0], normal=False)
    _write_segment(resumed, [30.0, 60.0], normal=True)
    audit = stitch_orca_relaxed_scans(
        [first, resumed],
        expected_kind="dihedral",
        expected_targets=[0.0, 30.0, 60.0, 90.0],
    )
    assert audit["accepted"] is False
    assert audit["missing_targets_degrees"] == [90.0]
    assert audit["ambiguous_targets_degrees"] == [30.0]
