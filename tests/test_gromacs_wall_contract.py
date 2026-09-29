from __future__ import annotations

from pathlib import Path

import pytest

from crosspargen.dry2d_integrated import _primary_failure_from_stages
from crosspargen.cleanup_engine import stage_topology_workspace
from crosspargen.gromacs_wall import (
    GROMACS_DRY2D_WALL_POLICY_VERSION,
    GROMACS_WALL_OVERLAY_FILENAME,
    inspect_gromacs_wall_contract,
    preflight_gromacs_wall_contract,
    provision_gromacs_wall_contract,
)


def _write_topology_fixture(directory: Path) -> tuple[Path, Path]:
    forcefield = directory / "TEST.ff"
    forcefield.mkdir()
    (forcefield / "forcefield.itp").write_text(
        "[ defaults ]\n1 3 yes 0.5 0.5\n"
        '#include "ffnonbonded.itp"\n',
        encoding="ascii",
    )
    (forcefield / "ffnonbonded.itp").write_text(
        "[ atomtypes ]\nC C 12.0 0.0 A 0.35 0.28\n",
        encoding="ascii",
    )
    (directory / "chain.itp").write_text(
        "[ moleculetype ]\nCHAIN 3\n[ atoms ]\n1 C 1 RES C1 1 0.0 12.0\n",
        encoding="ascii",
    )
    topology = directory / "topol.top"
    topology.write_text(
        '#include "TEST.ff/forcefield.itp"\n'
        '#include "chain.itp"\n'
        "[ system ]\ntest\n[ molecules ]\nCHAIN 1\n",
        encoding="ascii",
    )
    mdp = directory / "wall.mdp"
    mdp.write_text(
        "integrator = steep\npbc = xy\nnwall = 2\nwall-atomtype = W W\n",
        encoding="ascii",
    )
    return topology, mdp


def test_wall_contract_is_idempotent_unique_and_ordered(tmp_path: Path) -> None:
    topology, mdp = _write_topology_fixture(tmp_path)

    first = provision_gromacs_wall_contract(topology, mdp_paths=[mdp])
    second = provision_gromacs_wall_contract(topology, mdp_paths=[mdp])

    text = topology.read_text(encoding="ascii")
    assert first["accepted"] is True
    assert second["accepted"] is True
    assert second["policy"]["policy_version"] == GROMACS_DRY2D_WALL_POLICY_VERSION
    assert text.count(GROMACS_WALL_OVERLAY_FILENAME) == 1
    assert second["wall_atomtype_definition_count"] == 1
    assert second["overlay_include_before_first_moleculetype"] is True
    assert second["missing_atomtypes"] == []


def test_wall_contract_rebinds_stale_absolute_forcefield_include(
    tmp_path: Path,
) -> None:
    current = tmp_path / "package" / "generated_forcefield" / "TEST.ff"
    current.mkdir(parents=True)
    (current / "forcefield.itp").write_text(
        "[ defaults ]\n1 3 yes 0.5 0.5\n"
        '#include "ffnonbonded.itp"\n',
        encoding="ascii",
    )
    (current / "ffnonbonded.itp").write_text(
        "[ atomtypes ]\nC C 12.0 0.0 A 0.35 0.28\n",
        encoding="ascii",
    )
    workdir = tmp_path / "package" / "first_dry_relaxation"
    workdir.mkdir()
    (workdir / "chain.itp").write_text(
        "[ moleculetype ]\nCHAIN 3\n[ atoms ]\n1 C 1 RES C1 1 0.0 12.0\n",
        encoding="ascii",
    )
    topology = workdir / "topol.top"
    topology.write_text(
        '#include "/scratch/old-job/package/generated_forcefield/TEST.ff/forcefield.itp"\n'
        '#include "chain.itp"\n'
        "[ system ]\ntest\n[ molecules ]\nCHAIN 1\n",
        encoding="ascii",
    )

    audit = provision_gromacs_wall_contract(
        topology,
        forcefield_dir=current,
    )

    expected = 'TEST.ff/forcefield.itp'
    assert f'#include "{expected}"' in topology.read_text(encoding="ascii")
    assert (workdir / "TEST.ff" / "forcefield.itp").is_file()
    assert (workdir / "TEST.ff" / "ffnonbonded.itp").is_file()
    assert audit["accepted"] is True
    assert audit["forcefield_include_rebind"]["applied"] is True
    assert audit["forcefield_include_rebind"]["forcefield_bundle"]["accepted"] is True
    assert audit["missing_include_files"] == []


def test_wall_contract_rejects_forcefield_name_mismatch(tmp_path: Path) -> None:
    topology, _mdp = _write_topology_fixture(tmp_path)
    (tmp_path / "TEST.ff" / "forcefield.itp").unlink()
    other = tmp_path / "OTHER.ff"
    other.mkdir()
    (other / "forcefield.itp").write_text("[ defaults ]\n", encoding="ascii")

    with pytest.raises(
        RuntimeError,
        match="managed_gromacs_forcefield_include_name_mismatch",
    ):
        provision_gromacs_wall_contract(topology, forcefield_dir=other)


def test_legacy_xpoly_wall_overlay_is_migrated(tmp_path: Path) -> None:
    topology, mdp = _write_topology_fixture(tmp_path)
    legacy = tmp_path / "xpoly_wall_atomtypes.itp"
    legacy.write_text(
        "[ atomtypes ]\nW W 0.0 0.0 A 0.3190 0.6500\n",
        encoding="ascii",
    )
    topology.write_text(
        topology.read_text(encoding="ascii").replace(
            '#include "chain.itp"',
            '#include "xpoly_wall_atomtypes.itp"\n#include "chain.itp"',
        ),
        encoding="ascii",
    )

    audit = provision_gromacs_wall_contract(topology, mdp_paths=[mdp])

    assert audit["legacy_overlay_detected"] is True
    assert audit["legacy_overlay_migrated"] is True
    assert "xpoly_wall_atomtypes.itp" not in topology.read_text(encoding="ascii")
    assert GROMACS_WALL_OVERLAY_FILENAME in topology.read_text(encoding="ascii")
    assert (tmp_path / GROMACS_WALL_OVERLAY_FILENAME).is_file()


def test_conflicting_wall_atomtype_fails_closed(tmp_path: Path) -> None:
    topology, mdp = _write_topology_fixture(tmp_path)
    conflict = tmp_path / "conflict.itp"
    conflict.write_text(
        "[ atomtypes ]\nW W 0.0 0.2 A 0.3190 0.6500\n",
        encoding="ascii",
    )
    topology.write_text(
        topology.read_text(encoding="ascii").replace(
            '#include "chain.itp"', '#include "conflict.itp"\n#include "chain.itp"'
        ),
        encoding="ascii",
    )

    with pytest.raises(RuntimeError, match="conflicting_gromacs_wall_atomtype"):
        provision_gromacs_wall_contract(topology, mdp_paths=[mdp])


def test_matching_forcefield_wall_type_replaces_runtime_overlay(tmp_path: Path) -> None:
    topology, mdp = _write_topology_fixture(tmp_path)
    provision_gromacs_wall_contract(topology, mdp_paths=[mdp])
    ffnonbonded = tmp_path / "TEST.ff" / "ffnonbonded.itp"
    ffnonbonded.write_text(
        ffnonbonded.read_text(encoding="ascii")
        + "W W 0.0 0.0 A 0.3190 0.6500\n",
        encoding="ascii",
    )

    audit = provision_gromacs_wall_contract(topology, mdp_paths=[mdp])

    assert audit["accepted"] is True
    assert audit["applied"] is False
    assert audit["wall_atomtype_definition_count"] == 1
    assert GROMACS_WALL_OVERLAY_FILENAME not in topology.read_text(encoding="ascii")
    assert audit["include_edit"]["managed_includes_removed"] == [
        GROMACS_WALL_OVERLAY_FILENAME
    ]


def test_missing_wall_type_is_reported_before_grompp(tmp_path: Path) -> None:
    topology, mdp = _write_topology_fixture(tmp_path)
    audit_path = tmp_path / "preflight.json"

    with pytest.raises(RuntimeError, match="missing_gromacs_wall_atomtype=W"):
        preflight_gromacs_wall_contract(
            topology, mdp, audit_path=audit_path, stage="final_lbfgs"
        )

    audit = inspect_gromacs_wall_contract(topology, mdp_paths=[mdp])
    assert audit["accepted"] is False
    assert audit["missing_atomtypes"] == ["W"]
    assert audit_path.is_file()


def test_missing_recursive_include_fails_wall_preflight(tmp_path: Path) -> None:
    topology, mdp = _write_topology_fixture(tmp_path)
    provision_gromacs_wall_contract(topology, mdp_paths=[mdp])
    (tmp_path / "chain.itp").unlink()

    with pytest.raises(RuntimeError, match="missing_includes=1"):
        preflight_gromacs_wall_contract(topology, mdp)

    audit = inspect_gromacs_wall_contract(topology, mdp_paths=[mdp])
    assert audit["accepted"] is False
    assert audit["missing_include_files"] == [
        {"included_from": str(topology.resolve()), "include": "chain.itp"}
    ]


def test_stage_topology_workspace_materializes_mutable_topology(tmp_path: Path) -> None:
    source = tmp_path / "source"
    workdir = tmp_path / "workdir"
    source.mkdir()
    topology, _mdp = _write_topology_fixture(source)
    gro = source / "conf.gro"
    gro.write_text("test\n0\n1 1 1\n", encoding="ascii")

    stage_topology_workspace(gro, topology, workdir)

    staged = workdir / "topol.top"
    assert staged.is_file()
    assert not staged.is_symlink()
    staged.write_text(staged.read_text(encoding="ascii") + "; local\n", encoding="ascii")
    assert "; local" not in topology.read_text(encoding="ascii")

    topology.write_text(
        topology.read_text(encoding="ascii") + "; refreshed source\n",
        encoding="ascii",
    )
    stage_topology_workspace(gro, topology, workdir)
    refreshed = staged.read_text(encoding="ascii")
    assert "; refreshed source" in refreshed
    assert "; local" not in refreshed


def test_wall_free_bulk_topology_does_not_require_or_gain_w(tmp_path: Path) -> None:
    topology, _mdp = _write_topology_fixture(tmp_path)
    bulk_mdp = tmp_path / "bulk.mdp"
    bulk_mdp.write_text("integrator = steep\npbc = xyz\nnwall = 0\n", encoding="ascii")

    audit = inspect_gromacs_wall_contract(topology, mdp_paths=[bulk_mdp])

    assert audit["accepted"] is True
    assert audit["required_atomtypes"] == []
    assert not (tmp_path / GROMACS_WALL_OVERLAY_FILENAME).exists()


def test_primary_failure_reports_missing_wall_type_not_candidate_cascade(
    tmp_path: Path,
) -> None:
    log = tmp_path / "grompp.log"
    log.write_text("Specified wall atom type W is not defined\n", encoding="ascii")

    failure = _primary_failure_from_stages(
        topology={"success": True},
        counterions={"passed": True},
        cleanup={
            "accepted": False,
            "final_topology": str(tmp_path / "topol.top"),
            "cleanup": {
                "final_em": {
                    "grompp_returncode": 1,
                    "grompp_command": ["gmx", "grompp", "-f", "final_lbfgs.mdp"],
                    "grompp_log": str(log),
                }
            },
        },
        formal_annealing={"accepted": False},
        post_annealing_qc={"accepted": False},
    )

    assert failure["primary_failure_code"] == "missing_gromacs_wall_atomtype"
    assert failure["missing_atomtypes"] == ["W"]
    assert failure["failed_mdp"] == "final_lbfgs.mdp"
