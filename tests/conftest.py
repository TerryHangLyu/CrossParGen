import pytest

from crosspargen import runtime_resources


@pytest.fixture
def mock_build_cpu_topology(monkeypatch: pytest.MonkeyPatch) -> None:
    """Give mocked workflow tests a fixed CPU budget without bypassing validation."""
    cpus = list(range(16))
    monkeypatch.setattr(
        runtime_resources, "reserved_cpu_candidates", lambda: (cpus, "test_cpuset")
    )
    monkeypatch.setattr(runtime_resources, "physical_core_key", lambda cpu: (0, cpu))
    monkeypatch.setattr(runtime_resources.os, "sched_getaffinity", lambda _pid: set(cpus))
