from __future__ import annotations

import json
import subprocess
import tarfile
from pathlib import Path

import pytest

from crosspargen.cli import build_parser, main
from crosspargen.slurm_bundle import (
    _resolve_prefixes,
    _submission_wrapper,
    create_slurm_bundle,
)


def _fake_environment(root: Path, kind: str) -> Path:
    prefix = root / kind
    (prefix / "bin").mkdir(parents=True)
    (prefix / "conda-meta").mkdir()
    names = {
        "main": ("python", "gmx"),
        "qm": ("python", "xtb"),
        "lammps": ("lmp", "mpiexec"),
    }[kind]
    for name in names:
        path = prefix / "bin" / name
        path.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
        path.chmod(0o755)
    unpack = prefix / "bin" / "conda-unpack"
    unpack.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    unpack.chmod(0o755)
    activate = prefix / "bin" / "activate"
    activate.write_text(
        "#!/usr/bin/env bash\n"
        "export CONDA_PREFIX=\"$(cd \"$(dirname \"${BASH_SOURCE[0]}\")/..\" && pwd)\"\n"
        "export PATH=\"$CONDA_PREFIX/bin:$PATH\"\n",
        encoding="utf-8",
    )
    return prefix


def _fake_source(root: Path) -> Path:
    source = root / "source"
    for directory in (
        "crosspargen",
        "pe_cc_smoke",
        "xpoly_mainline",
        "configs",
        "scripts",
    ):
        (source / directory).mkdir(parents=True)
        (source / directory / "asset.txt").write_text(directory, encoding="utf-8")
    (source / "pyproject.toml").write_text("[project]\nname='x'\n", encoding="utf-8")
    return source


def _fake_pack(_: str, prefix: Path, destination: Path) -> None:
    with tarfile.open(destination, "w:gz") as handle:
        for item in prefix.iterdir():
            handle.add(item, arcname=item.name)


def test_slurm_bundle_cli_is_registered() -> None:
    args = build_parser().parse_args(
        ["slurm-bundle", "--out", "bundle.tar", "--force"]
    )
    assert args.out == "bundle.tar"
    assert args.force is True


def test_prefix_discovery_uses_running_interpreter_not_stale_conda_prefix(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    interpreter_prefix = tmp_path / "envs" / "crosspargen-main"
    monkeypatch.setattr("crosspargen.slurm_bundle.sys.prefix", str(interpreter_prefix))

    prefixes = _resolve_prefixes(
        main_prefix=None,
        qm_prefix=None,
        lammps_prefix=None,
        environment={"CONDA_PREFIX": str(tmp_path / "unrelated-base")},
    )

    assert prefixes["main"] == interpreter_prefix.resolve()
    assert prefixes["qm"] == (interpreter_prefix.parent / "crosspargen-qm").resolve()
    assert prefixes["lammps"] == (interpreter_prefix.parent / "crosspargen-lammps").resolve()


def test_create_slurm_bundle_materializes_offline_payload(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    prefixes = {
        key: _fake_environment(tmp_path / "envs", key)
        for key in ("main", "qm", "lammps")
    }
    source = _fake_source(tmp_path)
    out = tmp_path / "crosspargen-slurm-bundle.tar"
    monkeypatch.setattr(
        "crosspargen.slurm_bundle._conda_pack_executable",
        lambda requested: "/fake/conda-pack",
    )
    monkeypatch.setattr(
        "crosspargen.slurm_bundle._gromacs_build_metadata",
        lambda executable: {
            "returncode": 0,
            "version": "2024.5",
            "simd": "AVX2_256",
            "gpu_support": "CUDA",
            "cuda_runtime": "12.40",
        },
    )

    result = create_slurm_bundle(
        out=out,
        source_root=source,
        main_prefix=prefixes["main"],
        qm_prefix=prefixes["qm"],
        lammps_prefix=prefixes["lammps"],
        pack_environment=_fake_pack,
    )

    assert result["success"] is True
    assert out.is_file()
    assert Path(str(out) + ".audit.json").is_file()
    with tarfile.open(out) as handle:
        names = set(handle.getnames())
        assert "crosspargen-slurm-bundle/install_on_server.sh" in names
        assert "crosspargen-slurm-bundle/activate_crosspargen.sh" in names
        assert "crosspargen-slurm-bundle/submit_crosspargen.slurm" in names
        assert "crosspargen-slurm-bundle/submit_crosspargen_job.sh" in names
        assert "crosspargen-slurm-bundle/job_command.sh" in names
        assert "crosspargen-slurm-bundle/app/crosspargen/asset.txt" in names
        assert "crosspargen-slurm-bundle/app/pe_cc_smoke/asset.txt" in names
        assert "crosspargen-slurm-bundle/app/xpoly_mainline/asset.txt" in names
        manifest_member = handle.extractfile(
            "crosspargen-slurm-bundle/bundle_manifest.json"
        )
        assert manifest_member is not None
        manifest = json.load(manifest_member)
        assert manifest["server_requirements"]["conda_required"] is False
        assert manifest["server_requirements"]["gromacs_simd"] == "AVX2_256"
        assert set(manifest["environments"]) == {"main", "qm", "lammps"}
        assert manifest["source_revision"]["available"] is False


def test_create_slurm_bundle_rejects_incomplete_environment(tmp_path: Path) -> None:
    main = _fake_environment(tmp_path / "envs", "main")
    qm = _fake_environment(tmp_path / "envs", "qm")
    lammps = _fake_environment(tmp_path / "envs", "lammps")
    (lammps / "bin" / "lmp").unlink()

    with pytest.raises(RuntimeError, match="missing.*lmp"):
        create_slurm_bundle(
            out=tmp_path / "bundle.tar",
            source_root=_fake_source(tmp_path),
            main_prefix=main,
            qm_prefix=qm,
            lammps_prefix=lammps,
            conda_pack="unused",
        )


def test_generated_server_installer_needs_neither_conda_nor_network(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    prefixes = {
        key: _fake_environment(tmp_path / "envs", key)
        for key in ("main", "qm", "lammps")
    }
    out = tmp_path / "bundle.tar"
    monkeypatch.setattr(
        "crosspargen.slurm_bundle._conda_pack_executable",
        lambda requested: "/fake/conda-pack",
    )
    monkeypatch.setattr(
        "crosspargen.slurm_bundle._gromacs_build_metadata",
        lambda executable: {
            "returncode": 0,
            "version": "2024.5",
            "simd": "AVX2_256",
            "gpu_support": "CUDA",
            "cuda_runtime": "12.40",
        },
    )
    create_slurm_bundle(
        out=out,
        source_root=_fake_source(tmp_path),
        main_prefix=prefixes["main"],
        qm_prefix=prefixes["qm"],
        lammps_prefix=prefixes["lammps"],
        pack_environment=_fake_pack,
    )

    upload = tmp_path / "upload"
    upload.mkdir()
    with tarfile.open(out) as handle:
        handle.extractall(upload, filter="data")
    bundle = upload / "crosspargen-slurm-bundle"
    completed = subprocess.run(
        ["bash", str(bundle / "install_on_server.sh"), "."],
        cwd=bundle,
        env={"PATH": "/usr/bin:/bin"},
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )

    assert completed.returncode == 0, completed.stdout
    runtime = bundle.resolve()
    assert (runtime / "envs/main/bin/python").is_file()
    assert (runtime / "envs/qm/bin/xtb").is_file()
    assert (runtime / "envs/lammps/bin/lmp").is_file()
    assert (bundle / ".runtime_path").read_text().strip() == str(runtime)

    activation = subprocess.run(
        [
            "bash",
            "-c",
            (
                "set -Eeuo pipefail; "
                "trap 'exit $?' ERR; "
                "unset -f deactivate 2>/dev/null || true; "
                "export CONDA_PREFIX=/foreign/submit-host/conda; cd /; "
                f"source {bundle / 'activate_crosspargen.sh'}; "
                'test "$CONDA_PREFIX" = "$CROSSPARGEN_BUNDLE_RUNTIME/envs/main"; '
                'case "$-" in *e*u*) exit 0;; *) exit 9;; esac'
            ),
        ],
        env={"PATH": "/usr/bin:/bin"},
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )
    assert activation.returncode == 0, activation.stdout


def test_slurm_bundle_cli_reports_packaging_error_without_traceback(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    status = main(
        [
            "slurm-bundle",
            "--out",
            str(tmp_path / "bundle.tar"),
            "--main-prefix",
            str(tmp_path / "missing-main"),
        ]
    )
    captured = capsys.readouterr()

    assert status == 2
    assert "Slurm bundle creation failed" in captured.err
    assert "Traceback" not in captured.err


def test_slurm_template_stages_work_on_node_local_scratch() -> None:
    from crosspargen.slurm_bundle import _activation_script, _slurm_script

    script = _slurm_script()
    assert "#SBATCH --cpus-per-task=8" in script
    assert "#SBATCH --threads-per-core=1" in script
    assert "#SBATCH --gres=gpu:1" in script
    assert "#SBATCH --signal=B:USR1@300" in script
    assert "#SBATCH --output=slurm_logs/%x_%j.out" in script
    assert "#SBATCH --error=slurm_logs/%x_%j.err" in script
    assert "CROSSPARGEN_SCRATCH_ROOT:-/scratch/${USER}" in script
    assert 'rsync -a --partial --exclude=/slurm_logs/ "$persistent_job_dir/" "$scratch_work/"' in script
    assert 'rsync -a --partial --exclude=/slurm_logs/ "$scratch_work/" "$persistent_job_dir/"' in script
    assert "trap sync_back EXIT" in script
    assert 'CROSSPARGEN_GPU_DOCTOR_PROFILE:-gromacs-gpu-dry2d' in script
    assert '--profile "$gpu_doctor_profile"' in script
    assert "module load GROMACS" not in script
    assert 'bundle_root_requested="${1:-${CROSSPARGEN_BUNDLE_ROOT:-}}"' in script
    assert 'persistent_job_dir="${2:-${CROSSPARGEN_JOB_DIR:-${SLURM_SUBMIT_DIR:-}}}"' in script
    assert "BASH_SOURCE[0]" not in script
    wrapper = _submission_wrapper()
    assert 'mkdir -p "$job_dir/slurm_logs"' in wrapper
    assert 'compute_bundle_root="${CROSSPARGEN_COMPUTE_BUNDLE_ROOT:-$bundle_root}"' in wrapper
    assert 'compute_job_dir="${CROSSPARGEN_COMPUTE_JOB_DIR:-$job_dir}"' in wrapper
    assert '--chdir="$compute_job_dir"' in wrapper
    assert '"$bundle_root/submit_crosspargen.slurm"' in wrapper
    assert wrapper.rstrip().endswith('"$compute_job_dir"')
    activation = _activation_script()
    assert '$_xpoly_bundle_root/$_xpoly_runtime_recorded' in activation
