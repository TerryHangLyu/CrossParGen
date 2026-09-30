from __future__ import annotations

import os

import pytest

from crosspargen import runtime_resources
from crosspargen.annealing_energy_search import _normalized_scientific_configuration


def test_resource_options_default_to_eight() -> None:
    result = runtime_resources.resolve_build_resource_options(
        gromacs_ntomp=None,
        annealing_ntomp=None,
        lammps_ranks=None,
    )

    assert result["effective_gromacs_ntomp"] == 8
    assert result["effective_lammps_ranks"] == 8
    assert result["effective_lammps_cpu_ranks"] == 8
    assert result["effective_lammps_gpu_ranks"] == 1
    assert result["effective_lammps_kokkos_threads"] == 1
    assert result["gromacs_resource_source"] == "default"
    assert result["lammps_resource_source"] == "default"


def test_legacy_annealing_ntomp_controls_all_gromacs_stages() -> None:
    result = runtime_resources.resolve_build_resource_options(
        gromacs_ntomp=None,
        annealing_ntomp=12,
        lammps_ranks=12,
    )

    assert result["effective_gromacs_ntomp"] == 12
    assert result["gromacs_resource_source"] == "cli:annealing_ntomp_legacy_alias"
    assert result["effective_lammps_ranks"] == 12


def test_conflicting_gromacs_alias_values_are_rejected() -> None:
    with pytest.raises(ValueError, match="different values"):
        runtime_resources.resolve_build_resource_options(
            gromacs_ntomp=12,
            annealing_ntomp=8,
            lammps_ranks=12,
        )


def test_conflicting_lammps_cpu_alias_values_are_rejected() -> None:
    with pytest.raises(ValueError, match="different values"):
        runtime_resources.resolve_build_resource_options(
            gromacs_ntomp=12,
            annealing_ntomp=None,
            lammps_ranks=8,
            lammps_cpu_ranks=12,
        )


def test_lammps_gpu_and_kokkos_resources_are_independent() -> None:
    result = runtime_resources.resolve_build_resource_options(
        gromacs_ntomp=12,
        annealing_ntomp=None,
        lammps_ranks=None,
        lammps_cpu_ranks=12,
        lammps_gpu_ranks=1,
        lammps_kokkos_threads=12,
    )

    assert result["effective_lammps_cpu_ranks"] == 12
    assert result["effective_lammps_gpu_ranks"] == 1
    assert result["effective_lammps_kokkos_threads"] == 12


def test_noncontiguous_twelve_core_affinity_is_accepted(monkeypatch) -> None:
    cpus = [2, 4, 7, 11, 16, 22, 29, 37, 46, 56, 67, 79]
    monkeypatch.setattr(
        runtime_resources,
        "reserved_cpu_candidates",
        lambda: (cpus, "test_noncontiguous_cpuset"),
    )
    monkeypatch.setattr(
        runtime_resources, "physical_core_key", lambda cpu: (0, cpu)
    )
    monkeypatch.setattr(os, "sched_getaffinity", lambda _pid: set(cpus))
    request = runtime_resources.resolve_build_resource_options(
        gromacs_ntomp=12,
        annealing_ntomp=None,
        lammps_ranks=12,
    )

    audit = runtime_resources.validate_build_resources(request)

    assert audit["accepted"] is True
    assert audit["parent_cpus_allowed_list"] == cpus
    assert audit["available_physical_core_cpu_ids"] == cpus
    assert audit["effective_cleanup_jobs"] == 12
    assert audit["cleanup_jobs_source"] == (
        "derived_from_validated_build_resources"
    )


def test_cleanup_jobs_follow_requested_width_without_using_extra_cores(
    monkeypatch,
) -> None:
    cpus = [2, 4, 7, 11, 16, 22, 29, 37, 46, 56, 67, 79]
    monkeypatch.setattr(
        runtime_resources,
        "reserved_cpu_candidates",
        lambda: (cpus, "test_noncontiguous_cpuset"),
    )
    monkeypatch.setattr(
        runtime_resources, "physical_core_key", lambda cpu: (0, cpu)
    )
    monkeypatch.setattr(os, "sched_getaffinity", lambda _pid: set(cpus))
    request = runtime_resources.resolve_build_resource_options(
        gromacs_ntomp=8,
        annealing_ntomp=None,
        lammps_ranks=8,
    )

    audit = runtime_resources.validate_build_resources(request)

    assert audit["accepted"] is True
    assert audit["available_physical_core_count"] == 12
    assert audit["effective_cleanup_jobs"] == 8


def test_thirteen_ranks_fail_with_twelve_allowed_cores(monkeypatch) -> None:
    cpus = [2, 4, 7, 11, 16, 22, 29, 37, 46, 56, 67, 79]
    monkeypatch.setattr(
        runtime_resources,
        "reserved_cpu_candidates",
        lambda: (cpus, "test_noncontiguous_cpuset"),
    )
    monkeypatch.setattr(
        runtime_resources, "physical_core_key", lambda cpu: (0, cpu)
    )
    monkeypatch.setattr(os, "sched_getaffinity", lambda _pid: set(cpus))
    request = runtime_resources.resolve_build_resource_options(
        gromacs_ntomp=12,
        annealing_ntomp=None,
        lammps_ranks=13,
    )

    audit = runtime_resources.validate_build_resources(request)

    assert audit["accepted"] is False
    assert "requested 13 MPI ranks" in audit["failures"][0]


def test_checkpoint_scientific_compatibility_ignores_ntomp() -> None:
    previous = {
        "topology_sha256": "abc",
        "phase_schedule": [{"name": "heat", "dt_fs": 1.0}],
        "ntomp": 8,
        "gromacs": {"available": True, "executable": "/opt/gmx", "source": "old"},
    }
    current = {
        **previous,
        "ntomp": 12,
        "gromacs": {"available": True, "executable": "/opt/gmx", "source": "new"},
    }

    assert _normalized_scientific_configuration(previous) == (
        _normalized_scientific_configuration(current)
    )
