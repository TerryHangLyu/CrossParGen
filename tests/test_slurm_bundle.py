from __future__ import annotations

import json
import os
import shutil
import signal
import subprocess
import tarfile
import time
from pathlib import Path

import pytest

from crosspargen.cli import build_parser, main
from crosspargen.slurm_bundle import (
    _cancellation_wrapper,
    _resolve_prefixes,
    _slurm_script,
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
        assert "crosspargen-slurm-bundle/cancel_crosspargen_job.sh" in names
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


def test_slurm_template_uses_one_transactional_workspace_lifecycle() -> None:
    from crosspargen.slurm_bundle import _activation_script

    script = _slurm_script()
    assert "#SBATCH --cpus-per-task=8" in script
    assert "#SBATCH --threads-per-core=1" in script
    assert "#SBATCH --gres=gpu:1" in script
    assert "#SBATCH --signal=B:USR1@300" in script
    assert "#SBATCH --output=slurm_logs/%x_%j.out" in script
    assert "#SBATCH --error=slurm_logs/%x_%j.err" in script
    assert 'workspace_parent="$CROSSPARGEN_SCRATCH_ROOT"' in script
    assert 'workspace_parent="$SLURM_TMPDIR"' in script
    assert 'workspace_bundle_root="$workspace_root/crosspargen-slurm-bundle"' in script
    assert 'workspace_runtime="$workspace_root/runtime"' in script
    assert 'rsync -a --partial "$source_bundle_root/" "$workspace_bundle_root/"' in script
    assert 'bash "$workspace_bundle_root/install_on_server.sh" "$workspace_runtime"' in script
    assert 'source "$workspace_bundle_root/activate_crosspargen.sh"' in script
    assert 'rsync -a --partial --exclude=/slurm_logs/ "$persistent_job_dir/" "$work_dir/"' in script
    assert 'rsync -a --partial --exclude=/slurm_logs/ "$work_dir/" "$persistent_job_dir/"' in script
    assert "trap sync_back EXIT" in script
    assert "CROSSPARGEN_STOP_GRACE_SECONDS:-120" in script
    assert "trap 'stop_child 129 HUP' HUP" in script
    assert "trap 'stop_child 130 INT' INT" in script
    assert "trap 'stop_child 143 TERM' TERM" in script
    assert "trap 'stop_child 99 USR1' USR1" in script
    assert "result synchronization failed; retained workspace" in script
    assert "CROSSPARGEN_SLURM_STAGING_MODE" not in script
    assert "transactional_private_workspace_v1" in script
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


def test_bundle_guidance_requires_explicit_cpu_for_cuda_linked_lammps() -> None:
    from crosspargen.slurm_bundle import _bundle_readme, _job_command_script

    readme = _bundle_readme()
    job_command = _job_command_script()

    for text in (readme, job_command):
        assert "--lammps-acceleration cpu" in text
        assert "fails closed" in text
    assert "GROMACS and LAMMPS acceleration are independent" in readme


def _write_fake_node_local_bundle(bundle: Path) -> None:
    bundle.mkdir()
    fake_python = bundle / "fake-python"
    fake_python.write_text("#!/usr/bin/env bash\nexit 0\n", encoding="utf-8")
    fake_python.chmod(0o755)
    installer = bundle / "install_on_server.sh"
    installer.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        "bundle_root=\"$(cd \"$(dirname \"${BASH_SOURCE[0]}\")\" && pwd -P)\"\n"
        "runtime=\"${1:?}\"\n"
        "mkdir -p \"$runtime/envs/main/bin\"\n"
        "cp \"$bundle_root/fake-python\" \"$runtime/envs/main/bin/python\"\n",
        encoding="utf-8",
    )
    installer.chmod(0o755)
    activation = bundle / "activate_crosspargen.sh"
    activation.write_text(
        "#!/usr/bin/env bash\n"
        "bundle_root=\"$(cd \"$(dirname \"${BASH_SOURCE[0]}\")\" && pwd -P)\"\n"
        "export CROSSPARGEN_BUNDLE_ROOT=\"$bundle_root\"\n"
        "export CONDA_PREFIX=\"$CROSSPARGEN_BUNDLE_RUNTIME/envs/main\"\n"
        "export PATH=\"$CONDA_PREFIX/bin:$PATH\"\n",
        encoding="utf-8",
    )
    activation.chmod(0o755)


def _node_local_batch_fixture(
    tmp_path: Path,
    *,
    body: str,
    job_id: str,
    use_slurm_tmpdir: bool = False,
) -> tuple[list[str], dict[str, str], Path, Path]:
    if shutil.which("rsync") is None or shutil.which("setsid") is None:
        pytest.skip("rsync and setsid are required for the Slurm shell integration test")
    source_bundle = tmp_path / "shared-bundle"
    _write_fake_node_local_bundle(source_bundle)
    persistent = tmp_path / "persistent-job"
    persistent.mkdir()
    job_script = persistent / "job_command.sh"
    job_script.write_text(
        "#!/usr/bin/env bash\nset -euo pipefail\n" + body,
        encoding="utf-8",
    )
    job_script.chmod(0o755)
    batch = tmp_path / "submit_crosspargen.slurm"
    batch.write_text(_slurm_script(), encoding="utf-8")
    batch.chmod(0o755)
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    environment = os.environ.copy()
    environment.update(
        {
            "CROSSPARGEN_REQUIRE_GPU": "0",
            "SLURM_CPUS_PER_TASK": "2",
            "SLURM_JOB_ID": job_id,
            "USER": "test-user",
        }
    )
    environment.pop("CROSSPARGEN_SCRATCH_ROOT", None)
    environment.pop("SLURM_TMPDIR", None)
    if use_slurm_tmpdir:
        environment["SLURM_TMPDIR"] = str(scratch)
    else:
        environment["CROSSPARGEN_SCRATCH_ROOT"] = str(scratch)
    return (
        ["bash", str(batch), str(source_bundle), str(persistent)],
        environment,
        persistent,
        scratch,
    )


@pytest.mark.parametrize("job_status", [0, 7])
def test_node_local_batch_syncs_and_cleans_on_success_or_error(
    tmp_path: Path,
    job_status: int,
) -> None:
    command, environment, persistent, scratch = _node_local_batch_fixture(
        tmp_path,
        job_id=f"shell-{job_status}",
        body=(
            'test "$CROSSPARGEN_BUNDLE_ROOT" = "$(dirname "$CROSSPARGEN_SCRATCH_JOB_DIR")/crosspargen-slurm-bundle" || exit 91\n'
            'printf "result-from-scratch\\n" > result.txt\n'
            f"exit {job_status}\n"
        ),
    )
    completed = subprocess.run(
        command,
        env=environment,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )

    assert completed.returncode == job_status, completed.stdout
    assert (persistent / "result.txt").read_text() == "result-from-scratch\n"
    assert list(scratch.iterdir()) == []
    workspace_audits = list((persistent / "job_audits").glob("slurm-workspace-*.txt"))
    assert len(workspace_audits) == 1
    audit_text = workspace_audits[0].read_text()
    assert "workspace_lifecycle=transactional_private_workspace_v1" in audit_text
    assert "active_runtime=" in audit_text
    assert "exit_sync=rsync_then_remove_workspace" in audit_text


def test_transactional_workspace_uses_slurm_tmpdir_without_a_mode_choice(
    tmp_path: Path,
) -> None:
    command, environment, persistent, workspace_parent = _node_local_batch_fixture(
        tmp_path,
        job_id="shell-slurm-tmpdir",
        use_slurm_tmpdir=True,
        body=(
            'test "$CROSSPARGEN_WORK_JOB_DIR" = "$CROSSPARGEN_SCRATCH_JOB_DIR" || exit 91\n'
            'printf "slurm-tmpdir-result\\n" > result.txt\n'
        ),
    )
    completed = subprocess.run(
        command,
        env=environment,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )

    assert completed.returncode == 0, completed.stdout
    assert (persistent / "result.txt").read_text() == "slurm-tmpdir-result\n"
    assert list(workspace_parent.iterdir()) == []
    audit = next((persistent / "job_audits").glob("slurm-workspace-*.txt"))
    assert "workspace_parent_source=SLURM_TMPDIR" in audit.read_text()


def test_node_local_batch_syncs_and_cleans_after_usr1(tmp_path: Path) -> None:
    command, environment, persistent, scratch = _node_local_batch_fixture(
        tmp_path,
        job_id="shell-signal",
        body=(
            'printf "ready\\n" > signal-result.txt\n'
            'printf "ready\\n" > "$CROSSPARGEN_SCRATCH_JOB_DIR/ready-for-signal"\n'
            "while true; do sleep 1; done\n"
        ),
    )
    process = subprocess.Popen(
        command,
        env=environment,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    deadline = time.monotonic() + 10
    marker: Path | None = None
    while time.monotonic() < deadline:
        candidates = list(scratch.glob("CrossParGen-*/work/ready-for-signal"))
        if candidates:
            marker = candidates[0]
            break
        if process.poll() is not None:
            break
        time.sleep(0.05)
    assert marker is not None
    os.kill(process.pid, signal.SIGUSR1)
    output, _ = process.communicate(timeout=10)

    assert process.returncode == 99, output
    assert (persistent / "signal-result.txt").read_text() == "ready\n"
    assert list(scratch.iterdir()) == []


def test_graceful_cancellation_wrapper_targets_only_batch_shell(
    tmp_path: Path,
) -> None:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    arguments = tmp_path / "scancel-arguments.txt"
    scancel = bin_dir / "scancel"
    scancel.write_text(
        '#!/usr/bin/env bash\nprintf "%s\\n" "$@" > "$SCANCEL_ARGUMENTS"\n',
        encoding="utf-8",
    )
    scancel.chmod(0o755)
    wrapper = tmp_path / "cancel_crosspargen_job.sh"
    wrapper.write_text(_cancellation_wrapper(), encoding="utf-8")
    wrapper.chmod(0o755)
    environment = os.environ.copy()
    environment["PATH"] = f"{bin_dir}:{environment['PATH']}"
    environment["SCANCEL_ARGUMENTS"] = str(arguments)

    completed = subprocess.run(
        [str(wrapper), "12345"],
        env=environment,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )

    assert completed.returncode == 0, completed.stdout
    assert arguments.read_text().splitlines() == [
        "--batch",
        "--signal=USR1",
        "12345",
    ]
