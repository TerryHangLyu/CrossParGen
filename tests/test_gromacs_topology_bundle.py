from __future__ import annotations

import hashlib
from pathlib import Path

import pytest

from crosspargen.cleanup_engine import stage_topology_workspace
from crosspargen.dry2d_integrated import (
    _stage_formal_annealing_topology_bundle,
)
from crosspargen.gromacs_topology_bundle import (
    assess_topology_bundle_migration,
    inspect_topology_bundle,
    materialize_topology_bundle,
    migrate_topology_bundle_from_provenance,
)
from crosspargen.gromacs_wall import provision_gromacs_wall_contract


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_nested_bundle(root: Path) -> Path:
    (root / "restraints" / "nested").mkdir(parents=True)
    topology = root / "topol.top"
    topology.write_text(
        '#ifdef POSRES\n#include "restraints/posre.itp"\n#endif\n'
        "[ system ]\nprobe\n",
        encoding="ascii",
    )
    (root / "restraints" / "posre.itp").write_text(
        '#include "nested/constants.itp"\n[ position_restraints ]\n'
        "1 1 1000 1000 1000\n",
        encoding="ascii",
    )
    (root / "restraints" / "nested" / "constants.itp").write_text(
        "; generated restraint constants\n",
        encoding="ascii",
    )
    return topology


def test_materialize_preserves_complete_nested_include_closure(tmp_path: Path) -> None:
    source = tmp_path / "probe"
    target = tmp_path / "published"
    topology = _write_nested_bundle(source)

    audit = materialize_topology_bundle(topology, target / "topol.top")

    assert audit["accepted"] is True
    assert (target / "restraints" / "posre.itp").is_file()
    assert (target / "restraints" / "nested" / "constants.itp").is_file()
    assert not (target / "restraints" / "posre.itp").is_symlink()
    assert inspect_topology_bundle(target / "topol.top")["accepted"] is True


def test_cleanup_staging_materializes_nested_dependencies_as_regular_files(
    tmp_path: Path,
) -> None:
    source = tmp_path / "published"
    workdir = tmp_path / "workdir"
    topology = _write_nested_bundle(source)
    gro = source / "conf.gro"
    gro.write_text("probe\n0\n3 3 10\n", encoding="ascii")

    audit = stage_topology_workspace(gro, topology, workdir)

    assert audit["accepted"] is True
    assert inspect_topology_bundle(workdir / "topol.top")["accepted"] is True
    assert not (workdir / "restraints" / "posre.itp").is_symlink()
    assert not (workdir / "restraints" / "nested" / "constants.itp").is_symlink()


def test_formal_annealing_staging_materializes_complete_include_closure(
    tmp_path: Path,
) -> None:
    package = tmp_path / "package"
    source = package / "crosslinked_full_2d_raw"
    workdir = package / "formal_annealing"
    forcefield = package / "generated_forcefield" / "TEST.ff"
    forcefield.mkdir(parents=True)
    topology = _write_nested_bundle(source)

    audit = _stage_formal_annealing_topology_bundle(
        topology,
        workdir,
        forcefield,
    )

    assert audit["accepted"] is True
    assert audit["phase"] == "formal_annealing_topology_bundle_staging"
    assert (workdir / "topol.top").is_file()
    assert (workdir / "restraints" / "posre.itp").is_file()
    assert (workdir / "restraints" / "nested" / "constants.itp").is_file()
    assert (workdir / "topology_bundle_staging_audit.json").is_file()
    assert inspect_topology_bundle(workdir / "topol.top")["accepted"] is True


@pytest.mark.parametrize("system", ["091", "181", "271", "361"])
def test_legacy_run_dir_restores_complete_bundle_from_trusted_probe(
    tmp_path: Path, system: str
) -> None:
    probe = tmp_path / system / "pdb2gmx_probe_current_resp"
    published = tmp_path / system / "crosslinked_full_2d_raw"
    source_topology = _write_nested_bundle(probe)
    published.mkdir(parents=True)
    published_topology = published / "topol.top"
    published_topology.write_bytes(source_topology.read_bytes())

    assessment = assess_topology_bundle_migration(
        published_topology,
        source_topology,
        trusted_provenance_sha256=_sha256(source_topology),
    )
    audit = migrate_topology_bundle_from_provenance(
        published_topology,
        source_topology,
        trusted_provenance_sha256=_sha256(source_topology),
    )

    assert assessment["repairable"] is True
    assert audit["accepted"] is True
    assert audit["applied"] is True
    assert (published / "restraints" / "posre.itp").is_file()
    assert (published / "restraints" / "nested" / "constants.itp").is_file()


def test_untrusted_probe_cannot_repair_published_bundle(tmp_path: Path) -> None:
    probe = tmp_path / "probe"
    published = tmp_path / "published"
    source_topology = _write_nested_bundle(probe)
    published.mkdir()
    published_topology = published / "topol.top"
    published_topology.write_bytes(source_topology.read_bytes())

    audit = migrate_topology_bundle_from_provenance(
        published_topology,
        source_topology,
        trusted_provenance_sha256="wrong-hash",
    )

    assert audit["accepted"] is False
    assert audit["applied"] is False
    assert not (published / "restraints" / "posre.itp").exists()


def test_path_traversal_include_is_rejected(tmp_path: Path) -> None:
    source = tmp_path / "source"
    source.mkdir()
    (tmp_path / "outside.itp").write_text("[ atomtypes ]\n", encoding="ascii")
    topology = source / "topol.top"
    topology.write_text('#include "../outside.itp"\n', encoding="ascii")

    inspection = inspect_topology_bundle(topology)

    assert inspection["accepted"] is False
    assert inspection["unsafe_include_paths"]
    with pytest.raises(RuntimeError, match="incomplete_gromacs_topology_source_bundle"):
        materialize_topology_bundle(topology, tmp_path / "target" / "topol.top")


def test_symlink_escape_requires_an_explicit_managed_resolver_root(
    tmp_path: Path,
) -> None:
    source = tmp_path / "source"
    managed = tmp_path / "managed"
    source.mkdir()
    managed.mkdir()
    (managed / "external.itp").write_text("[ atomtypes ]\n", encoding="ascii")
    (source / "external.itp").symlink_to(managed / "external.itp")
    topology = source / "topol.top"
    topology.write_text('#include "external.itp"\n', encoding="ascii")

    rejected = inspect_topology_bundle(topology)
    accepted = inspect_topology_bundle(topology, resolver_roots=[managed])
    target = tmp_path / "target" / "topol.top"
    materialized = materialize_topology_bundle(
        topology, target, resolver_roots=[managed]
    )

    assert rejected["accepted"] is False
    assert rejected["unsafe_include_paths"][0]["kind"] == "unsafe_symlink_escape"
    assert accepted["accepted"] is True
    assert materialized["accepted"] is True
    assert (target.parent / "external.itp").is_file()
    assert not (target.parent / "external.itp").is_symlink()


def test_absolute_include_recursively_resolves_from_external_parent(
    tmp_path: Path,
) -> None:
    external = tmp_path / "external"
    source = tmp_path / "source"
    external.mkdir()
    source.mkdir()
    (external / "nested.itp").write_text("[ atomtypes ]\n", encoding="ascii")
    external_top = external / "forcefield.itp"
    external_top.write_text('#include "nested.itp"\n', encoding="ascii")
    topology = source / "topol.top"
    topology.write_text(f'#include "{external_top}"\n', encoding="ascii")

    inspection = inspect_topology_bundle(topology)

    assert inspection["accepted"] is True
    assert any(
        row["kind"] == "external_dependency"
        and row["resolved"] == str((external / "nested.itp").resolve())
        for row in inspection["includes"]
    )


def test_absolute_managed_include_is_rewritten_as_portable_bundle(
    tmp_path: Path,
) -> None:
    managed = tmp_path / "managed"
    source = tmp_path / "source"
    target = tmp_path / "published" / "topol.top"
    (managed / "TEST.ff").mkdir(parents=True)
    source.mkdir()
    forcefield = managed / "TEST.ff" / "forcefield.itp"
    forcefield.write_text('#include "ffnonbonded.itp"\n', encoding="ascii")
    (forcefield.parent / "ffnonbonded.itp").write_text(
        "[ atomtypes ]\n", encoding="ascii"
    )
    topology = source / "topol.top"
    topology.write_text(f'#include "{forcefield.resolve()}"\n', encoding="ascii")

    audit = materialize_topology_bundle(
        topology, target, resolver_roots=[managed]
    )

    assert audit["accepted"] is True
    assert audit["portable_without_resolver_roots"] is True
    assert audit["rewritten_absolute_includes"]
    assert str(managed.resolve()) not in target.read_text(encoding="ascii")
    assert (target.parent / "TEST.ff" / "forcefield.itp").is_file()
    assert (target.parent / "TEST.ff" / "ffnonbonded.itp").is_file()
    assert inspect_topology_bundle(target)["accepted"] is True


def test_managed_resolver_dependency_is_materialized_into_portable_bundle(
    tmp_path: Path,
) -> None:
    source = tmp_path / "source"
    managed = tmp_path / "managed"
    target = tmp_path / "target" / "topol.top"
    source.mkdir()
    (managed / "TEST.ff").mkdir(parents=True)
    (managed / "TEST.ff" / "forcefield.itp").write_text(
        '#include "ffnonbonded.itp"\n', encoding="ascii"
    )
    (managed / "TEST.ff" / "ffnonbonded.itp").write_text(
        "[ atomtypes ]\n", encoding="ascii"
    )
    topology = source / "topol.top"
    topology.write_text(
        '#include "TEST.ff/forcefield.itp"\n', encoding="ascii"
    )

    audit = materialize_topology_bundle(
        topology, target, resolver_roots=[managed]
    )

    assert audit["accepted"] is True
    assert (target.parent / "TEST.ff" / "forcefield.itp").is_file()
    assert (target.parent / "TEST.ff" / "ffnonbonded.itp").is_file()
    assert inspect_topology_bundle(target)["accepted"] is True


def test_published_bundle_passes_wall_contract_and_bulk_remains_wall_free(
    tmp_path: Path,
) -> None:
    source = tmp_path / "source"
    source.mkdir()
    (source / "forcefield.itp").write_text(
        "[ defaults ]\n1 3 yes 0.5 0.5\n[ atomtypes ]\n"
        "C C 12.0 0.0 A 0.35 0.28\n",
        encoding="ascii",
    )
    (source / "posre.itp").write_text(
        "[ position_restraints ]\n1 1 1000 1000 1000\n", encoding="ascii"
    )
    topology = source / "topol.top"
    topology.write_text(
        '#include "forcefield.itp"\n#ifdef POSRES\n#include "posre.itp"\n#endif\n'
        "[ system ]\nprobe\n",
        encoding="ascii",
    )
    published = tmp_path / "published" / "topol.top"
    materialize_topology_bundle(topology, published)
    wall_mdp = tmp_path / "wall.mdp"
    wall_mdp.write_text(
        "integrator=steep\npbc=xy\nnwall=2\nwall-atomtype=W W\n",
        encoding="ascii",
    )

    wall = provision_gromacs_wall_contract(published, mdp_paths=[wall_mdp])

    assert wall["accepted"] is True
    assert wall["missing_include_files"] == []
    bulk_source = tmp_path / "bulk_source"
    bulk_topology = _write_nested_bundle(bulk_source)
    bulk_target = tmp_path / "bulk_target" / "topol.top"
    bulk = materialize_topology_bundle(bulk_topology, bulk_target)
    assert bulk["accepted"] is True
    assert "crosspargen_wall_atomtypes.itp" not in bulk_target.read_text(
        encoding="ascii"
    )
