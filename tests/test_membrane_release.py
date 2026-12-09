from pathlib import Path
import os
import shutil

import pytest

from crosspargen.dry2d_integrated import run_candidate_set_selection
from crosspargen.membrane_release import record_membrane_release, validate_membrane_release


def _release(root: Path, *, slab: bool = False) -> tuple[Path, Path, Path]:
    forcefield = root / "example.ff"
    forcefield.mkdir(parents=True)
    (forcefield / "nonbonded.itp").write_text(
        "[ atomtypes ]\nC 12.01 0 A 0.34 0.4\nW 0 0 A 0.319 0.65\n",
        encoding="ascii",
    )
    (forcefield / "forcefield.itp").write_text(
        '[ defaults ]\n1 3 yes 0.5 0.5\n#include "nonbonded.itp"\n',
        encoding="ascii",
    )
    (root / "polymer.itp").write_text(
        "[ moleculetype ]\nPOLY 3\n[ atoms ]\n"
        "1 C 1 POLY C1 1 0 12.01\n2 C 1 POLY C2 2 0 12.01\n"
        "[ bonds ]\n1 2 1 0.15 200000\n",
        encoding="ascii",
    )
    top = root / "topol.top"
    top.write_text(
        '#include "example.ff/forcefield.itp"\n#include "polymer.itp"\n'
        "[ system ]\nCrosslinked test fragment\n[ molecules ]\nPOLY 1\n",
        encoding="ascii",
    )
    gro = root / "selected_dry_crosslinked_membrane.gro"
    gro.write_text(
        "Fixture\n2\n" + "".join(
            f"{1:5d}{'POLY':<5}{'C' + str(i):>5}{i:5d}{x:8.3f}{1.0:8.3f}{1.0:8.3f}\n"
            for i, x in [(1, 1.00), (2, 1.15)]
        ) + "   4.00000   4.00000   4.00000\n",
        encoding="ascii",
    )
    mdp = root / "em.mdp"
    mdp.write_text(
        "integrator = steep\nnsteps = 0\ncutoff-scheme = Verlet\n"
        "coulombtype = Cut-off\nrcoulomb = 1.0\nrvdw = 1.0\n"
        + (
            "pbc = xy\nnwall = 2\nwall-type = 12-6\nwall-atomtype = W W\n"
            if slab else "pbc = xyz\n"
        ),
        encoding="ascii",
    )
    return gro, top, mdp


@pytest.fixture
def gmx():
    executable = os.environ.get("CROSSPARGEN_TEST_GMX") or shutil.which("gmx")
    if not executable:
        if os.environ.get("CROSSPARGEN_REQUIRE_RELEASE_GROMPP") == "1":
            pytest.fail("GROMACS is required for the release preprocessing tests")
        pytest.skip("GROMACS is not installed")
    return executable


@pytest.mark.parametrize("slab", [True, False], ids=["dry2d-with-walls", "periodic-bulk3d"])
def test_membrane_release_real_grompp_in_relocated_directory(tmp_path, gmx, slab):
    gro, top, mdp = _release(tmp_path / "original", slab=slab)
    report = validate_membrane_release(gro, top, mdp, gmx=gmx)
    assert report["accepted"], report.get("error") or report
    assert report["grompp_returncode"] == 0
    assert "example.ff/nonbonded.itp" in {row["path"] for row in report["files"]}
    assert not (top.parent / "release.tpr").exists()


def test_release_rejects_missing_nested_include_before_grompp(tmp_path):
    gro, top, mdp = _release(tmp_path)
    (tmp_path / "example.ff/nonbonded.itp").unlink()
    report = validate_membrane_release(gro, top, mdp, gmx="not-in-path")
    assert report["failure_reason"] == "nonportable_topology"


def test_release_rejects_coordinates_that_do_not_match_topology(tmp_path, gmx):
    gro, top, mdp = _release(tmp_path)
    title, _, atom, _, box = gro.read_text().splitlines()
    gro.write_text(f"{title}\n1\n{atom}\n{box}\n", encoding="ascii")
    report = validate_membrane_release(gro, top, mdp, gmx=gmx)
    assert report["accepted"] is False
    assert report["failure_reason"] == "release_grompp_failed", report


def test_multi_candidate_publication_keeps_nested_topology(tmp_path, gmx):
    package = tmp_path / "candidate/package"
    gro, top, mdp = _release(package / "make_membrane_crosslinked", slab=True)
    report = record_membrane_release(gro, mdp, gmx=gmx, source_structure=gro)
    assert report["accepted"], report.get("error") or report
    result = run_candidate_set_selection(
        tmp_path / "run", system="TEST", min_successful_candidates=1,
        candidate_results=[{
            "package_dir": str(package), "accepted": True,
            "candidate_final_selection": {"accepted": True},
            "dry_stage_complete": {"accepted": True},
        }],
    )
    assert result["accepted"], result
    assert (Path(result["target_dir"]) / "example.ff/nonbonded.itp").is_file()
    assert (Path(result["target_dir"]) / "release_validation.mdp").is_file()
