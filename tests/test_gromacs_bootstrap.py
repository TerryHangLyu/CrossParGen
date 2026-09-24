from __future__ import annotations

import hashlib
import io
from pathlib import Path

from crosspargen import gromacs_bootstrap as bootstrap


GMX_CUDA_THREAD_MPI = """
GROMACS version:     2024.4
MPI library:         thread_mpi
GPU support:         CUDA
"""


def test_parse_gromacs_accepts_cuda_thread_mpi() -> None:
    result = bootstrap.parse_gromacs_version_output(GMX_CUDA_THREAD_MPI)

    assert result["qualified"] is True
    assert result["version"] == "2024.4"
    assert result["mpi_library"] == "thread_mpi"


def test_parse_gromacs_rejects_external_mpi_and_cpu_build() -> None:
    result = bootstrap.parse_gromacs_version_output(
        "GROMACS version: 2024.5\nMPI library: OpenMPI\nGPU support: disabled\n"
    )

    assert result["qualified"] is False
    assert "gromacs_cuda_support_missing" in result["rejection_reasons"]
    assert "gromacs_is_not_thread_mpi" in result["rejection_reasons"]


def test_default_module_candidates_include_upper_and_lower_case(monkeypatch) -> None:
    attempted = []

    def fake_module_environment(module_name):
        attempted.append(module_name)
        return None, "not found"

    monkeypatch.setattr(bootstrap, "_module_environment", fake_module_environment)

    result = bootstrap.discover_system_gromacs(environment={"PATH": ""})

    assert result["found"] is False
    assert attempted == ["GROMACS", "gromacs"]


def test_cuda_version_gate_matches_gromacs_2024_5_requirements() -> None:
    assert bootstrap.parse_nvcc_version_output("release 12.4, V12.4.131")[
        "basic_version_gate"
    ]
    rejected = bootstrap.parse_nvcc_version_output("release 11.3, V11.3.109")
    assert rejected["basic_version_gate"] is False
    assert "cuda_11.3_is_unsupported_by_gromacs_2024.5" in rejected[
        "rejection_reasons"
    ]


def test_plan_prefers_qualified_system_gromacs(monkeypatch, tmp_path: Path) -> None:
    monkeypatch.setattr(
        bootstrap,
        "discover_system_gromacs",
        lambda **kwargs: {
            "found": True,
            "selected": {"qualified": True, "executable": "/site/bin/gmx"},
            "candidates": [],
        },
    )
    def cuda_must_not_run(**kwargs):
        raise AssertionError("CUDA discovery must not run after GROMACS is accepted")

    monkeypatch.setattr(bootstrap, "discover_cuda_toolkit", cuda_must_not_run)

    plan = bootstrap.plan_gromacs_bootstrap(prefix=tmp_path)

    assert plan["strategy"] == "reuse_system_gromacs"
    assert plan["automatic_conda_cuda_fallback"] is False
    assert plan["cuda_toolkit"]["not_checked_reason"] == (
        "qualified_system_gromacs_found"
    )


def test_plan_builds_with_host_cuda_when_gromacs_is_missing(
    monkeypatch, tmp_path: Path
) -> None:
    monkeypatch.setattr(
        bootstrap,
        "discover_system_gromacs",
        lambda **kwargs: {"found": False, "selected": None, "candidates": []},
    )
    monkeypatch.setattr(
        bootstrap,
        "discover_cuda_toolkit",
        lambda **kwargs: {
            "found": True,
            "selected": {"qualified": True, "root": "/usr/local/cuda"},
            "candidates": [],
            "_selected_environment": {},
        },
    )

    plan = bootstrap.plan_gromacs_bootstrap(prefix=tmp_path)

    assert plan["status"] == "ready"
    assert plan["strategy"] == "build_gromacs_2024.5_with_system_cuda"


def test_plan_blocks_instead_of_installing_cuda(monkeypatch, tmp_path: Path) -> None:
    monkeypatch.setattr(
        bootstrap,
        "discover_system_gromacs",
        lambda **kwargs: {"found": False, "selected": None, "candidates": []},
    )
    monkeypatch.setattr(
        bootstrap,
        "discover_cuda_toolkit",
        lambda **kwargs: {
            "found": False,
            "selected": None,
            "candidates": [],
            "_selected_environment": {},
        },
    )

    plan = bootstrap.plan_gromacs_bootstrap(prefix=tmp_path)

    assert plan["status"] == "blocked"
    assert plan["blocker"] == "cuda_toolkit_not_found"
    assert plan["automatic_conda_cuda_fallback"] is False


def test_force_source_build_skips_system_gromacs(monkeypatch, tmp_path: Path) -> None:
    def gromacs_must_not_run(**kwargs):
        raise AssertionError("System GROMACS discovery must be skipped")

    monkeypatch.setattr(bootstrap, "discover_system_gromacs", gromacs_must_not_run)
    monkeypatch.setattr(
        bootstrap,
        "discover_cuda_toolkit",
        lambda **kwargs: {
            "found": True,
            "selected": {"qualified": True, "root": "/usr/local/cuda"},
            "candidates": [],
            "_selected_environment": {},
        },
    )

    plan = bootstrap.plan_gromacs_bootstrap(
        prefix=tmp_path, force_source_build=True
    )

    assert plan["strategy"] == "build_gromacs_2024.5_with_system_cuda"
    assert plan["force_source_build"] is True
    assert plan["system_gromacs"]["not_checked_reason"] == (
        "force_source_build_requested"
    )


def test_source_build_explicitly_selects_cuda_thread_mpi(
    monkeypatch, tmp_path: Path
) -> None:
    prefix = tmp_path / "env"
    prefix.mkdir()
    work = tmp_path / "work"
    source = work / "gromacs-2024.5"
    source.mkdir(parents=True)
    archive = work / "gromacs-2024.5.tar.gz"
    archive.write_bytes(b"test archive")
    cuda_root = tmp_path / "cuda"
    (cuda_root / "bin").mkdir(parents=True)
    (cuda_root / "include").mkdir()
    (cuda_root / "lib64").mkdir()
    (cuda_root / "include" / "cuda_runtime.h").touch()
    (cuda_root / "include" / "device_functions.h").touch()
    (cuda_root / "lib64" / "libcudart_static.a").touch()
    plan = {
        "schema_version": 1,
        "created_at": "test",
        "status": "ready",
        "strategy": "build_gromacs_2024.5_with_system_cuda",
        "blocker": None,
        "install_prefix": str(prefix),
        "system_gromacs": {"found": False, "selected": None, "candidates": []},
        "cuda_toolkit": {
            "found": True,
            "selected": {
                "qualified": True,
                "root": str(cuda_root),
                "module": None,
            },
            "candidates": [],
        },
    }
    commands = []

    monkeypatch.setattr(bootstrap, "_sha256", lambda path: bootstrap.GROMACS_SOURCE_SHA256)
    monkeypatch.setattr(
        bootstrap,
        "_check_build_prerequisites",
        lambda environment: {
            "qualified": True,
            "cmake": {"qualified": True},
            "cxx": {"qualified": True},
        },
    )
    monkeypatch.setattr(bootstrap.shutil, "which", lambda name, path=None: "/usr/bin/cmake")

    def fake_run(command, **kwargs):
        commands.append(list(command))
        return {"command": list(command), "returncode": 0, "output": ""}

    monkeypatch.setattr(bootstrap, "_run", fake_run)
    monkeypatch.setattr(
        bootstrap,
        "_probe_gromacs_executable",
        lambda *args, **kwargs: {"qualified": True, "version": "2024.5"},
    )

    result = bootstrap.execute_gromacs_bootstrap(
        plan=plan,
        work_dir=work,
        jobs=8,
        source_root=tmp_path,
        source_archive=archive,
    )

    configure = commands[0]
    assert "-DGMX_GPU=CUDA" in configure
    assert "-DGMX_MPI=OFF" in configure
    assert "-DGMX_THREAD_MPI=ON" in configure
    assert "-DGMX_OPENMP=ON" in configure
    assert f"-DCMAKE_INSTALL_PREFIX={prefix}" in configure
    assert f"-DCUDA_TOOLKIT_INCLUDE={cuda_root / 'include'}" in configure
    assert (
        f"-DCUDA_cudart_static_LIBRARY={cuda_root / 'lib64' / 'libcudart_static.a'}"
        in configure
    )
    assert result["success"] is True


def test_cuda_layout_supports_targets_arch_directory(tmp_path: Path) -> None:
    root = tmp_path / "cuda"
    include = root / "targets" / "x86_64-linux" / "include"
    library = root / "targets" / "x86_64-linux" / "lib"
    include.mkdir(parents=True)
    library.mkdir(parents=True)
    (include / "cuda_runtime.h").touch()
    (include / "device_functions.h").touch()
    (library / "libcudart.so.12").touch()

    layout = bootstrap._cuda_install_layout(root)

    assert layout["include_dir"] == str(include)
    assert layout["library_dir"] == str(library)
    assert layout["cudart_shared"] == str(library / "libcudart.so.12")


def test_source_download_resumes_existing_partial(monkeypatch, tmp_path: Path) -> None:
    archive = tmp_path / "gromacs-2024.5.tar.gz"
    partial = tmp_path / "gromacs-2024.5.tar.gz.partial"
    partial.write_bytes(b"abc")
    payload = b"abcdef"
    observed_range = []

    class Response(io.BytesIO):
        status = 206
        headers = {"Content-Range": "bytes 3-5/6", "Content-Length": "3"}

        def getcode(self):
            return self.status

    def fake_urlopen(request, timeout):
        observed_range.append(request.get_header("Range"))
        return Response(b"def")

    monkeypatch.setattr(bootstrap.urllib.request, "urlopen", fake_urlopen)
    monkeypatch.setattr(
        bootstrap,
        "GROMACS_SOURCE_SHA256",
        hashlib.sha256(payload).hexdigest(),
    )

    bootstrap._download_source(archive, attempts=1, retry_delay=0)

    assert observed_range == ["bytes=3-"]
    assert archive.read_bytes() == payload
    assert not partial.exists()
