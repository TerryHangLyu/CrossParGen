from __future__ import annotations

from pathlib import Path

from crosspargen import doctor
from crosspargen.cli import build_parser


def test_gromacs_gpu_profile_is_registered_with_cli() -> None:
    args = build_parser().parse_args(["doctor", "--profile", "gromacs-gpu-dry2d"])

    assert args.profile == "gromacs-gpu-dry2d"


def test_core_profile_reports_required_packages(monkeypatch) -> None:
    monkeypatch.setattr(doctor, "_distribution_version", lambda name: doctor.__version__ if name == "crosspargen" else "test")
    report = doctor.build_doctor_report(profile="core")

    assert report["profile"] == "core"
    assert report["python_packages"]["numpy"]["required"] is True
    assert report["python_packages"]["rdkit"]["required"] is True
    assert report["python_packages"]["foyer"]["required"] is False
    assert report["python_packages"]["polyconf"]["required"] is False
    assert not any(item.startswith("executable:") for item in report["failures"])


def test_dry2d_profile_requires_polyconf(monkeypatch) -> None:
    monkeypatch.setattr(
        doctor,
        "_distribution_version",
        lambda name: doctor.__version__ if name == "crosspargen" else "test",
    )
    real_find_spec = doctor.importlib.util.find_spec

    def fake_find_spec(name: str, *args, **kwargs):
        if name == "polyconf":
            return None
        return real_find_spec(name, *args, **kwargs)

    monkeypatch.setattr(doctor.importlib.util, "find_spec", fake_find_spec)
    report = doctor.build_doctor_report(profile="dry2d")

    assert report["python_packages"]["polyconf"]["required"] is True
    assert "python:polyconf" in report["failures"]
    assert report["success"] is False


def test_dry2d_profile_requires_bundled_cleanup_runtime(monkeypatch) -> None:
    monkeypatch.setattr(
        doctor,
        "validate_cleanup_runtime",
        lambda: {
            "accepted": False,
            "runtime_dir": "/missing/pe_cc_smoke",
            "required_file_count": 15,
            "missing": ["lammps_soft_relax.py"],
        },
    )

    report = doctor.build_doctor_report(profile="dry2d")

    runtime = report["bundled_components"]["cleanup_runtime"]
    assert runtime["required"] is True
    assert runtime["status"] == "fail"
    assert "bundled:cleanup_runtime" in report["failures"]
    assert report["success"] is False


def test_dry2d_profile_requires_bundled_selector_runtime(monkeypatch) -> None:
    monkeypatch.setattr(
        doctor,
        "validate_selector_runtime",
        lambda: {
            "accepted": False,
            "selector_path": "/missing/pinned_v5_selector.py",
            "expected_sha256": "expected",
            "actual_sha256": None,
            "missing": ["pinned_v5_selector.py"],
        },
    )

    report = doctor.build_doctor_report(profile="dry2d")

    runtime = report["bundled_components"]["selector_runtime"]
    assert runtime["required"] is True
    assert runtime["status"] == "fail"
    assert "bundled:selector_runtime" in report["failures"]
    assert report["success"] is False


def test_dry2d_profile_requires_package_internal_uniformity_runtime(
    monkeypatch,
) -> None:
    monkeypatch.setattr(
        doctor,
        "validate_uniformity_qc_runtime",
        lambda: {
            "accepted": False,
            "implementation_source": "/home/user/Algorithms_for_building_2D_membrane/dry_membrane_qc_v5.py",
            "inside_crosspargen_package": False,
            "missing_functions": [],
        },
    )

    report = doctor.build_doctor_report(profile="dry2d")

    runtime = report["bundled_components"]["uniformity_qc_runtime"]
    assert runtime["required"] is True
    assert runtime["status"] == "fail"
    assert "bundled:uniformity_qc_runtime" in report["failures"]
    assert report["success"] is False


def test_strict_mode_rejects_distribution_version_mismatch(monkeypatch) -> None:
    def fake_version(name: str) -> str | None:
        if name == "crosspargen":
            return "0.1.0"
        return "test"

    monkeypatch.setattr(doctor, "_distribution_version", fake_version)
    report = doctor.build_doctor_report(profile="core", strict=True)

    assert report["identity"]["status"] == "warn"
    assert "CrossParGen:distribution-version-mismatch" in report["warnings"]
    assert report["success"] is False


def test_write_doctor_report_creates_json(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(doctor, "_distribution_version", lambda name: doctor.__version__ if name == "crosspargen" else "test")
    path = tmp_path / "audit" / "doctor.json"
    report = doctor.write_doctor_report(path, profile="core")

    assert path.is_file()
    assert report["identity"]["module_file"].endswith("crosspargen/__init__.py")


def test_gpu_profile_requires_cuda_gromacs(monkeypatch) -> None:
    monkeypatch.setattr(
        doctor,
        "_distribution_version",
        lambda name: doctor.__version__ if name == "crosspargen" else "test",
    )

    def fake_probe(key, command, version_args, required):
        output = "GPU support:         disabled\n" if key == "gmx" else ""
        return {
            "key": key,
            "required": key in required,
            "available": True,
            "executable": f"/env/bin/{key}",
            "executable_prefix": "/env",
            "within_active_environment": True,
            "returncode": 0,
            "version_output": output,
            "status": "pass",
        }

    monkeypatch.setattr(doctor, "_executable_probe", fake_probe)
    report = doctor.build_doctor_report(profile="gpu-dry2d")

    assert report["capabilities"]["gromacs_cuda_build"] is False
    assert "capability:gromacs-cuda-build" in report["failures"]
    assert report["success"] is False


def test_gromacs_gpu_profile_allows_lammps_cpu_fallback(monkeypatch) -> None:
    monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "3")
    monkeypatch.setattr(
        doctor,
        "_distribution_version",
        lambda name: doctor.__version__ if name == "crosspargen" else "test",
    )

    def fake_probe(key, command, version_args, required):
        output = "GPU support: CUDA\n" if key == "gmx" else ""
        return {
            "key": key,
            "required": key in required,
            "available": True,
            "executable": f"/env/bin/{key}",
            "executable_prefix": "/env",
            "within_active_environment": True,
            "within_managed_environment": True,
            "returncode": 0,
            "version_output": output,
            "status": "pass",
        }

    monkeypatch.setattr(doctor, "_executable_probe", fake_probe)
    report = doctor.build_doctor_report(profile="gromacs-gpu-dry2d")

    assert report["capabilities"]["gromacs_cuda_build"] is True
    assert report["capabilities"]["nvidia_gpu_visible"] is True
    assert report["capabilities"]["lammps_soft_gpu_acceleration_available"] is False
    assert "capability:lammps-soft-gpu-acceleration" not in report["failures"]
    assert "capability:lammps-gpu-runtime-safety" not in report["failures"]
    assert report["success"] is True


def test_managed_gpu_profile_accepts_lammps_sidecar(monkeypatch) -> None:
    monkeypatch.setattr(
        doctor,
        "_distribution_version",
        lambda name: doctor.__version__ if name == "crosspargen" else "test",
    )
    monkeypatch.setattr(doctor.site, "ENABLE_USER_SITE", False)

    def fake_probe(key, command, version_args, required):
        is_gmx = key == "gmx"
        is_sidecar = key in {"lammps", "mpiexec"}
        prefix = "/envs/crosspargen-lammps" if is_sidecar else "/envs/crosspargen-gpu"
        output = "GPU support: CUDA\n" if is_gmx else ""
        if key == "lammps":
            output = (
                "GPU package API: CUDA\n"
                "Installed packages:\nGPU MOLECULE\n"
                "List of individual style options included\n"
                "soft soft/gpu\n"
            )
        return {
            "key": key,
            "required": key in required,
            "available": True,
            "executable": f"{prefix}/bin/{key}",
            "executable_prefix": prefix,
            "within_active_environment": not is_sidecar,
            "within_managed_environment": True,
            "returncode": 0,
            "version_output": output,
            "status": "pass",
        }

    monkeypatch.setattr(doctor, "_executable_probe", fake_probe)
    report = doctor.build_doctor_report(
        profile="gpu-dry2d", require_managed_env_tools=True
    )

    assert report["capabilities"]["gromacs_cuda_build"] is True
    assert report["capabilities"]["lammps_mpiexec_same_prefix"] is True
    assert not any(item.startswith("environment:") for item in report["failures"])


def test_managed_gpu_profile_can_allow_system_gromacs(monkeypatch) -> None:
    monkeypatch.setattr(
        doctor,
        "_distribution_version",
        lambda name: doctor.__version__ if name == "crosspargen" else "test",
    )

    def fake_probe(key, command, version_args, required):
        is_gmx = key == "gmx"
        is_sidecar = key in {"lammps", "mpiexec"}
        prefix = "/site/gromacs" if is_gmx else "/envs/crosspargen-lammps"
        output = "GPU support: CUDA\n" if is_gmx else ""
        if key == "lammps":
            output = (
                "GPU package API: CUDA\n"
                "Installed packages:\nGPU MOLECULE\n"
                "List of individual style options included\n"
                "soft soft/gpu\n"
            )
        return {
            "key": key,
            "required": key in required,
            "available": True,
            "executable": f"{prefix}/bin/{key}",
            "executable_prefix": prefix,
            "within_active_environment": False,
            "within_managed_environment": is_sidecar,
            "returncode": 0,
            "version_output": output,
            "status": "pass",
        }

    monkeypatch.setattr(doctor, "_executable_probe", fake_probe)
    rejected = doctor.build_doctor_report(
        profile="gpu-dry2d", require_managed_env_tools=True
    )
    accepted = doctor.build_doctor_report(
        profile="gpu-dry2d",
        require_managed_env_tools=True,
        allow_system_gmx=True,
    )

    assert "environment:gmx-outside-active-environment" in rejected["failures"]
    assert "environment:gmx-outside-active-environment" not in accepted["failures"]
    assert accepted["allow_system_gmx"] is True


def test_managed_profile_rejects_enabled_user_site(monkeypatch) -> None:
    monkeypatch.setattr(doctor.site, "ENABLE_USER_SITE", True)
    report = doctor.build_doctor_report(
        profile="core", require_managed_env_tools=True
    )

    assert "environment:python-user-site-enabled" in report["failures"]
    assert report["python_isolation"]["user_site_enabled"] is True
    assert report["success"] is False
